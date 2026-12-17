#!/usr/bin/env Rscript
# vko_annotate.R — 没有细胞注释时：聚类并给出注释建议；用户确认后写入注释列
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_annotate.R suggest --project DIR [--resolution 0.8] [--dims 20] [--max-cells 60000]
      聚类后给出注释建议，依据 SingleR + Human Primary Cell Atlas 和 MSigDB C8 细胞类型基因集，注明来源。只是建议，需要用户确认。
  Rscript vko_annotate.R apply --project DIR --map cluster_labels.csv
      cluster_labels.csv 两列 cluster,label，由用户确认或修改后提供；写入 meta 的 vko_celltype 列。"
args <- commandArgs(trailingOnly = TRUE)
cmd <- if (length(args) && !startsWith(args[1], "--")) args[1] else ""
opt <- parse_args(list(project = "", resolution = "0.8", dims = "20", max_cells = "60000", map = ""), usage, args = args[-1])
if (!cmd %in% c("suggest", "apply")) die(2, "缺少子命令\n%s", usage)
gate(opt)
if (!nzchar(opt$project)) die(2, "请用 --project 指定项目目录")
project <- normalizePath(opt$project, winslash = "/")
need_pkgs(c("Matrix", "data.table", "jsonlite"))
quiet_lib("Matrix")
st <- read_state(project)
meta_f <- file.path(project, "input", "meta.tsv")
meta <- data.table::fread(meta_f, data.table = FALSE, sep = "\t", quote = "")
adir <- ensure_dir(file.path(project, "annotation"))

if (cmd == "suggest") {
  need_pkgs(c("Seurat", "ggplot2"))
  quiet_lib(c("Seurat", "ggplot2"))
  counts <- readRDS(file.path(project, "input", "expression.rds"))
  maxc <- as_int(opt$max_cells, "max-cells")
  cells <- colnames(counts)
  if (length(cells) > maxc) {
    set.seed(1); cells <- sort(sample(cells, maxc))
    say("细胞数 %d 超过 %d，先抽样 %d 个细胞聚类，其余细胞按最近的聚类中心归类。", ncol(counts), maxc, maxc)
  }
  so <- suppressWarnings(Seurat::CreateSeuratObject(counts[, cells], min.cells = 3))
  so <- Seurat::NormalizeData(so, verbose = FALSE)
  so <- Seurat::FindVariableFeatures(so, nfeatures = 2000, verbose = FALSE)
  so <- Seurat::ScaleData(so, verbose = FALSE)
  dims <- seq_len(as_int(opt$dims, "dims"))
  so <- Seurat::RunPCA(so, npcs = max(30, max(dims)), verbose = FALSE)
  so <- Seurat::FindNeighbors(so, dims = dims, verbose = FALSE)
  so <- Seurat::FindClusters(so, resolution = as_num(opt$resolution, "resolution"), verbose = FALSE)
  so <- suppressWarnings(Seurat::RunUMAP(so, dims = dims, verbose = FALSE))
  cl <- as.character(Seurat::Idents(so))
  ln <- Seurat::GetAssayData(so, layer = "data")
  # 每群的标志基因：平均表达差和表达比例
  lv <- sort(unique(cl))
  avg <- sapply(lv, function(k) Matrix::rowMeans(ln[, cl == k, drop = FALSE]))
  pct <- sapply(lv, function(k) Matrix::rowMeans(ln[, cl == k, drop = FALSE] > 0))
  top_markers <- sapply(seq_along(lv), function(i) {
    others <- if (length(lv) > 1) rowMeans(avg[, -i, drop = FALSE]) else 0
    d <- avg[, i] - others; d[pct[, i] < 0.25] <- -Inf
    paste(head(names(sort(d, decreasing = TRUE)), 10), collapse = ",")
  })
  source_lib("lib_annot.R")
  say("参考图谱注释：SingleR + Human Primary Cell Atlas（首次运行需要联网下载参考数据）")
  sr <- annotate_singler(ln, cl)
  if (!is.data.frame(sr)) say("  [提示] %s，只用标记基因集给建议", attr(sr, "reason") %||% "参考图谱注释不可用")
  say("标记基因集注释：MSigDB C8 细胞类型基因集")
  mk <- annotate_c8(avg, pct)
  if (!is.data.frame(mk)) say("  [提示] %s", attr(mk, "reason") %||% "标记基因集注释不可用")
  if (!is.data.frame(sr) && !is.data.frame(mk)) die(5, "两种注释依据都不可用，请检查网络后重试，或改用自己的注释文件")
  sug <- combine_annotation(lv, sr, mk)
  sug$n_cells <- as.integer(table(factor(cl, levels = lv)))
  sug$top_markers <- top_markers
  tgt_det <- sapply(lv, function(k) if (st$target %in% rownames(counts)) mean(counts[st$target, cells[cl == k]] > 0) else NA)
  sug$target_detection <- round(tgt_det, 4)
  sug$confidence <- ifelse(sug$agreement == "agree" & sug$label_source == "SingleR + HPCA", "high",
                           ifelse(sug$label_source == "none", "low", ifelse(sug$agreement == "disagree", "low", "medium")))
  front <- c("cluster", "n_cells", "suggested_label", "confidence", "agreement", "label_source", "target_detection",
             "singler_label", "singler_pruned", "singler_delta", "marker_label", "marker_pmid", "marker_score", "marker_margin",
             "marker_second", "marker_genes", "lineage_reference", "lineage_marker", "top_markers", "marker_set")
  sug <- sug[, c(intersect(front, names(sug)), setdiff(names(sug), front))]
  write_csv(sug, file.path(adir, "annotation_suggestions.csv"))
  write_csv(data.frame(cluster = lv, label = sug$suggested_label), file.path(adir, "cluster_labels_template.csv"))
  src <- c(if (is.data.frame(sr)) c(ANNOT_REFS$singler, ANNOT_REFS$hpca), if (is.data.frame(mk)) ANNOT_REFS$msigdb)
  writeLines(c("Annotation suggestion sources", src,
               if (is.data.frame(mk)) c("", "Marker gene sets used per cluster (MSigDB C8, source PMID):",
                                         sprintf("cluster %s: %s, PMID %s", mk$cluster, mk$marker_set, mk$marker_pmid))),
             file.path(adir, "annotation_sources.txt"))
  assign_all <- stats::setNames(rep(NA_character_, ncol(counts)), colnames(counts))
  assign_all[cells] <- cl
  if (length(cells) < ncol(counts)) {
    rest <- setdiff(colnames(counts), cells)
    hv <- intersect(Seurat::VariableFeatures(so), rownames(counts))
    cent <- sapply(lv, function(k) Matrix::rowMeans(ln[hv, cl == k, drop = FALSE]))
    xr <- counts[hv, rest]; lib <- pmax(Matrix::colSums(counts[, rest]), 1)
    xr <- log1p(t(t(as.matrix(xr)) / lib) * 1e4)
    assign_all[rest] <- lv[apply(stats::cor(xr, cent), 1, which.max)]
  }
  meta$vko_cluster <- assign_all[meta$vko_cell]
  meta$vko_suggested <- sug$suggested_label[match(meta$vko_cluster, sug$cluster)]
  data.table::fwrite(meta, meta_f, sep = "\t", quote = FALSE, na = "NA")
  um <- as.data.frame(Seurat::Embeddings(so, "umap")); names(um) <- c("UMAP_1", "UMAP_2")
  um$cluster <- cl; um$label <- sug$suggested_label[match(cl, sug$cluster)]
  write_tsv(cbind(cell = rownames(um), um), file.path(adir, "umap.tsv"))
  cen <- stats::aggregate(um[, 1:2], list(cluster = um$cluster), stats::median)
  cen$lab <- paste0(cen$cluster, ": ", sug$suggested_label[match(cen$cluster, sug$cluster)])
  p <- ggplot2::ggplot(um, ggplot2::aes(UMAP_1, UMAP_2, colour = cluster)) +
    ggplot2::geom_point(size = 0.3, alpha = 0.6) +
    ggplot2::geom_text(data = cen, ggplot2::aes(label = lab), colour = "black", size = 2.6) +
    ggplot2::theme_classic(base_size = 9) + ggplot2::guides(colour = "none") +
    ggplot2::labs(title = "Clusters with suggested labels (to be confirmed)")
  grDevices::pdf(file.path(adir, "umap_suggested_labels.pdf"), width = 7, height = 6, useDingbats = FALSE)
  print(p); grDevices::dev.off()
  update_state(project, stage = "annotation_suggested",
               annotation = list(resolution = opt$resolution, n_clusters = length(lv), sources = src,
                                 singler = is.data.frame(sr), c8 = is.data.frame(mk), c8_version = attr(mk, "version") %||% ""))
  show <- sug[, intersect(c("cluster", "n_cells", "suggested_label", "confidence", "agreement", "marker_label", "marker_pmid", "target_detection"), names(sug))]
  show$marker_label <- substr(show$marker_label %||% "", 1, 45)
  print(show, row.names = FALSE, right = FALSE)
  cat(sprintf("\n建议表: %s\n来源: %s\nUMAP 图: %s\n", file.path(adir, "annotation_suggestions.csv"), file.path(adir, "annotation_sources.txt"),
              file.path(adir, "umap_suggested_labels.pdf")))
  cat("AGENT NOTE: 建议标签来自 SingleR + Human Primary Cell Atlas，另用 MSigDB C8 标记基因集（各自注明 PMID）核对，agreement 列给出两者是否一致。",
      "肿瘤细胞与正常上皮无法只靠参考图谱区分。建议只供参考，由用户决定用建议注释（meta 列 vko_suggested）还是自己的注释。\n")
  quit(save = "no", status = 0)
}

if (cmd == "apply") {
  if (!nzchar(opt$map) || !file.exists(opt$map)) die(2, "请用 --map 给出用户确认的 cluster,label 表")
  if (!"vko_cluster" %in% names(meta)) die(2, "meta 里没有 vko_cluster 列，请先运行 suggest")
  mp <- data.table::fread(opt$map, data.table = FALSE, colClasses = "character")
  names(mp)[1:2] <- c("cluster", "label")
  miss <- setdiff(unique(as.character(meta$vko_cluster)), mp$cluster)
  if (length(miss)) die(2, "映射表缺少这些聚类：%s", paste(miss, collapse = ", "))
  meta$vko_celltype <- mp$label[match(as.character(meta$vko_cluster), mp$cluster)]
  data.table::fwrite(meta, meta_f, sep = "\t", quote = FALSE, na = "NA")
  file.copy(opt$map, file.path(adir, "cluster_labels_confirmed.csv"), overwrite = TRUE)
  update_state(project, stage = "annotated", annotation_confirmed = TRUE)
  tab <- sort(table(meta$vko_celltype), decreasing = TRUE)
  print(data.frame(label = names(tab), n_cells = as.integer(tab)), row.names = FALSE)
  say("已写入 meta 的 vko_celltype 列。后续选细胞类型时用 --celltype-col vko_celltype。")
}
