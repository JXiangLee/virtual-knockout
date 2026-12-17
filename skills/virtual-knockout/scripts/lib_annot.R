# lib_annot.R — 细胞注释建议的两条依据：参考图谱（SingleR + celldex HPCA）和带文献出处的标记基因集（MSigDB C8）

ANNOT_REFS <- list(
  singler = "SingleR: Aran D et al. Nat Immunol 2019;20:163-172. PMID 30643263. doi:10.1038/s41590-018-0276-y",
  hpca = "Human Primary Cell Atlas (celldex): Mabbott NA et al. BMC Genomics 2013;14:632. PMID 24053356. doi:10.1186/1471-2164-14-632",
  msigdb = "MSigDB C8 cell type signature gene sets (msigdbr); each set cites its source study by PMID. GSEA/MSigDB: Subramanian A et al. PNAS 2005;102:15545-50. PMID 16199517"
)

# 粗粒度谱系，用于比较两条依据是否一致。顺序有意义：先匹配更具体的类别
ANNOT_LINEAGES <- list(
  "Stem/progenitor" = "HSC|PROGENITOR|(^|_)STEM_CELL|TISSUE_STEM|EMBRYONIC_STEM|(^|_)IPS(_|$)|IPS_CELL|(^|_)(CMP|GMP|MEP|MPP|LMPP)(_|$)",
  "NK cell" = "(^|_)NK(_|$)|NK_CELL|NATURAL_KILLER|(^|_)ILC",
  "T cell" = "T_CELL|(^|_)T_CELLS|(^|_)CD4|(^|_)CD8|TREG|T_HELPER|GAMMA_DELTA|MAIT|THYMOCYTE|(^|_)TH(1|2|17)(_|$)",
  "B/plasma cell" = "B_CELL|PLASMA|PLASMABLAST",
  "Granulocyte/mast" = "NEUTROPHIL|EOSINOPHIL|BASOPHIL|(^|_)MAST|MYELOCYTE",
  "Myeloid" = "MONOCYTE|MACROPHAGE|DENDRITIC|(^|_)DCS?(_|$)|(^|_)[CP]DC|MICROGLIA|KUPFFER|MYELOID|PHAGOCYTE",
  "Erythroid/platelet" = "ERYTHRO|PLATELET|MEGAKARYOCYTE",
  "Smooth muscle/pericyte" = "SMOOTH_MUSCLE|PERICYTE|MURAL|(^|_)SMCS?(_|$)",
  "Endothelial" = "ENDOTHEL|LSEC|MVEC|LYMPHATIC|(^|_)VECS?(_|$)",
  "Neural/glial" = "NEURON|ASTROCYTE|OLIGODEND|SCHWANN|GLIA|NEUROEPITHEL|(^|_)OPC|NEURAL",
  "Fibroblast/stromal" = "FIBROBLAST|STROMAL|MESENCHYM|(^|_)MSC|CHONDRO|OSTEO|ODONTOBLAST|STELLATE|ADIPOCYTE",
  "Epithelial" = "EPITHEL|KERATINOCYTE|HEPATOCYTE|ALVEOLAR|PNEUMOCYTE|(^|_)AT[12](_|$)|CLUB|CILIATED|(^|_)BASAL|ENTEROCYTE|GOBLET|TUBUL|ACINAR|DUCTAL|LUMINAL|CHOLANGIO|SECRETORY|PODOCYTE|THYROCYTE",
  "Muscle" = "SKELETAL_MUSCLE|MYOCYTE|CARDIOMYOCYTE|MYOBLAST|MYOTUBE|SATELLITE_CELL",
  "Germ cell" = "GERM|GAMETOCYTE|SPERM|OOCYTE"
)
annot_lineage <- function(label) {
  up <- toupper(gsub("[^A-Za-z0-9]+", "_", label))
  vapply(up, function(u) {
    if (is.na(u) || !nzchar(u)) return(NA_character_)
    for (nm in names(ANNOT_LINEAGES)) if (grepl(ANNOT_LINEAGES[[nm]], u)) return(nm)
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# 参考图谱注释：按聚类做 SingleR，参考为 celldex 的 HPCA（label.main）。
# ln 为对数标准化表达矩阵（基因 x 细胞），cl 为每个细胞的聚类号。失败时返回 NULL 并给出原因。
annotate_singler <- function(ln, cl) {
  ok <- tryCatch({ need_pkgs(c("SingleR", "celldex")); TRUE }, error = function(e) FALSE)
  if (!ok) return(structure(list(), reason = "SingleR 或 celldex 没有装上"))
  ref <- tryCatch(suppressMessages(celldex::HumanPrimaryCellAtlasData()), error = function(e) e)
  if (inherits(ref, "error")) return(structure(list(), reason = paste("参考图谱下载失败：", conditionMessage(ref))))
  res <- tryCatch(suppressWarnings(suppressMessages(
    SingleR::SingleR(test = ln, ref = ref, labels = ref$label.main, clusters = cl))), error = function(e) e)
  if (inherits(res, "error")) return(structure(list(), reason = paste("SingleR 运行失败：", conditionMessage(res))))
  sc <- res$scores
  delta <- apply(sc, 1, function(s) { s <- sort(s, decreasing = TRUE); s[1] - s[2] })
  data.frame(cluster = rownames(res), singler_label = res$labels, singler_pruned = res$pruned.labels,
             singler_delta = round(delta, 3), stringsAsFactors = FALSE)
}

# 标记基因集注释：MSigDB C8 细胞类型基因集，按聚类平均表达的 z 分数打分。
# avg、pct 为基因 x 聚类的平均对数表达和表达比例。
c8_sets <- function() {
  f <- file.path(cache_dir(), "c8_sets.rds")
  if (file.exists(f)) return(readRDS(f))
  need_pkgs("msigdbr")
  d <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "C8"),
                error = function(e) tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = "C8"), error = function(e2) NULL))
  if (is.null(d) || !nrow(d)) return(NULL)
  info <- unique(d[, intersect(c("gs_name", "gs_pmid", "gs_url"), names(d))])
  out <- list(sets = split(d$gene_symbol, d$gs_name), info = as.data.frame(info), version = unique(d$db_version)[1])
  saveRDS(out, f)
  out
}
c8_pretty <- function(nm) {
  au <- sub("_.*$", "", nm)
  rest <- sub("^[^_]+_", "", nm)
  y <- tolower(gsub("_", " ", rest))
  sprintf("%s (%s)", paste0(toupper(substr(y, 1, 1)), substr(y, 2, nchar(y))), paste0(substr(au, 1, 1), tolower(substr(au, 2, nchar(au)))))
}
annotate_c8 <- function(avg, pct) {
  cs <- tryCatch(c8_sets(), error = function(e) NULL)
  if (is.null(cs)) return(structure(list(), reason = "MSigDB C8 基因集获取失败"))
  zavg <- t(scale(t(avg))); zavg[!is.finite(zavg)] <- 0
  w <- pct; w[] <- pmin(1, pct / 0.3)
  sets <- lapply(cs$sets, function(g) intersect(unique(g), rownames(zavg)))
  sets <- sets[lengths(sets) >= 5]
  sets <- lapply(sets, function(g) if (length(g) > 200) g[order(-rowMeans(zavg[g, , drop = FALSE]))][1:200] else g)
  score <- vapply(sets, function(g) colMeans(zavg[g, , drop = FALSE] * w[g, , drop = FALSE]), numeric(ncol(avg)))
  if (is.null(dim(score))) score <- matrix(score, nrow = 1, dimnames = list(colnames(avg), names(sets)))
  rownames(score) <- colnames(avg)
  out <- do.call(rbind, lapply(rownames(score), function(k) {
    s <- score[k, ]; o <- order(s, decreasing = TRUE)
    b <- names(s)[o[1]]; b2 <- names(s)[o[2]]
    pm <- cs$info$gs_pmid[match(b, cs$info$gs_name)]
    data.frame(cluster = k, marker_set = b, marker_label = c8_pretty(b), marker_pmid = ifelse(is.na(pm) | !nzchar(pm), "", pm),
               marker_score = round(s[o[1]], 3), marker_second = c8_pretty(b2), marker_margin = round(s[o[1]] - s[o[2]], 3),
               marker_genes = paste(head(sets[[b]][order(-zavg[sets[[b]], k])], 8), collapse = ","), stringsAsFactors = FALSE)
  }))
  attr(out, "version") <- cs$version
  out
}

# 合并两条依据，给出建议标签与一致性
combine_annotation <- function(lv, sr, mk) {
  d <- data.frame(cluster = lv, stringsAsFactors = FALSE)
  if (length(sr) && is.data.frame(sr)) d <- merge(d, sr, by = "cluster", all.x = TRUE, sort = FALSE)
  if (length(mk) && is.data.frame(mk)) d <- merge(d, mk, by = "cluster", all.x = TRUE, sort = FALSE)
  d <- d[match(lv, d$cluster), , drop = FALSE]
  lin_s <- if ("singler_label" %in% names(d)) annot_lineage(d$singler_label) else rep(NA_character_, nrow(d))
  lin_m <- if ("marker_set" %in% names(d)) annot_lineage(d$marker_set) else rep(NA_character_, nrow(d))
  d$lineage_reference <- lin_s; d$lineage_marker <- lin_m
  d$agreement <- ifelse(is.na(lin_s) | is.na(lin_m), "not comparable", ifelse(lin_s == lin_m, "agree", "disagree"))
  lab <- if ("singler_pruned" %in% names(d)) gsub("_", " ", d$singler_pruned) else rep(NA_character_, nrow(d))
  if ("marker_label" %in% names(d)) {
    fb <- is.na(lab) | !nzchar(lab)
    lab[fb] <- ifelse(is.na(lin_m[fb]), "Unassigned", lin_m[fb])
  }
  lab[is.na(lab) | !nzchar(lab)] <- "Unassigned"
  from_sr <- if ("singler_pruned" %in% names(d)) !is.na(d$singler_pruned) & nzchar(d$singler_pruned) else rep(FALSE, nrow(d))
  d$suggested_label <- lab
  d$label_source <- ifelse(from_sr, "SingleR + HPCA", ifelse(lab == "Unassigned", "none", "MSigDB C8 lineage"))
  d
}
