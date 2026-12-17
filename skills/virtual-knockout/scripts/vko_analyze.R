#!/usr/bin/env Rscript
# vko_analyze.R — 汇总敲除结果：对照校准的逐基因统计、运行层面比较、GO/KEGG、网络图、分组比较、PDF 报告
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_analyze.R --project DIR [--fdr 0.05] [--fdr-explore 0.2] [--p-explore 0.05]
                        [--palette default|npg|lancet|nejm|jco|aaas|\"#hex,#hex,...\"]
                        [--report-lang zh|en] [--no-enrich] [--no-report]
  结果分三档：--fdr 为主结论阈值，--fdr-explore 和 --p-explore 为两个探索档阈值。
  --palette 可给 1 到 6 个颜色，依次用于：突出显示（主结论档）、显著（FDR 探索档）、背景、低值、高值、辅助色（p 值探索档）。"
opt <- parse_args(list(project = "", fdr = "0.05", fdr_explore = "0.2", p_explore = "0.05", palette = "", report_lang = "zh",
                       no_enrich = FALSE, no_report = FALSE), usage)
gate(opt)
need_pkgs(c("Matrix", "data.table", "jsonlite", "ggplot2", "ggrepel", "igraph", "matrixStats"))
quiet_lib(c("Matrix", "ggplot2"))
source_lib("lib_io.R", "lib_knockout.R", "lib_enrich.R", "lib_plot.R", "lib_viz.R", "lib_report.R")
if (!nzchar(opt$project)) die(2, "请用 --project 指定项目目录")
project <- normalizePath(opt$project, winslash = "/")
st <- read_state(project)
plan <- jsonlite::read_json(file.path(project, "plan.json"), simplifyVector = FALSE)
fdr <- as_num(opt$fdr, "fdr")
tiers <- vko_tiers(fdr, as_num(opt$fdr_explore, "fdr-explore"), as_num(opt$p_explore, "p-explore"))
pal <- parse_palette(if (nzchar(opt$palette)) opt$palette else (st$palette %||% ""))
target <- plan$target
seeds <- unlist(plan$seeds)
res_dir <- ensure_dir(file.path(project, "results"))
fig_dir <- ensure_dir(file.path(project, "figures"))
gs <- if (!opt$no_enrich) tryCatch(get_gene_sets(), error = function(e) { say("[富集] 基因集获取失败：%s", conditionMessage(e)); NULL }) else NULL
if (!opt$no_enrich && (is.null(gs) || !length(gs$sets))) say("[富集] 没有拿到 GO/KEGG 基因集，跳过富集分析。网络恢复后可重跑本脚本。")

# 全部细胞的表达和注释，用于表达热图和 UMAP 图
counts_all <- tryCatch(readRDS(file.path(project, "input", "expression.rds")), error = function(e) NULL)
meta_all <- tryCatch(data.table::fread(file.path(project, "input", "meta.tsv"), data.table = FALSE, sep = "\t", quote = ""), error = function(e) NULL)
ct_col <- plan$celltype_col
if (!is.null(counts_all) && !is.null(meta_all) && ct_col %in% names(meta_all)) {
  meta_all <- meta_all[match(colnames(counts_all), meta_all$vko_cell), , drop = FALSE]
} else { counts_all <- NULL; say("[作图] 读不到全部细胞的表达或注释，跳过表达热图和 UMAP 图") }
analysed_cts <- unique(vapply(plan$subsets, function(s) s$celltype, ""))

summary <- list(); spec_store <- list()
for (s in plan$subsets) {
  rdir <- file.path(project, "runs", s$name)
  files <- file.path(rdir, sprintf("seed%d.rds", seeds))
  have <- file.exists(files)
  if (!any(have)) { say("[%s] 还没有运行结果，跳过", s$name); next }
  if (!all(have)) say("[%s] 只有 %d/%d 个种子完成，先用已有种子分析", s$name, sum(have), length(seeds))
  runs <- lapply(files[have], readRDS); names(runs) <- paste0("seed", seeds[have])
  Zl <- lapply(runs, `[[`, "Z")
  hub <- Reduce(`+`, lapply(runs, `[[`, "hub")) / length(runs)
  spec <- vko_specificity(Zl, target, hub = hub)
  rls <- vko_run_levels(spec, tiers)
  multi_seed <- ncol(spec$seed_spec) > 1
  zstore <- Zl
  genes <- names(spec$S)
  # 标准 scTenifoldKnk 检验（未经对照校准），用于对照
  std_counts <- do.call(rbind, lapply(runs, function(r) {
    n <- vapply(rownames(r$P), function(k) sum(r$P[k, setdiff(colnames(r$P), k)] < 0.05, na.rm = TRUE), 1)
    data.frame(seed = r$seed, ko = rownames(r$P), n_sig = n)
  }))
  std_sig_seeds <- Reduce(`+`, lapply(runs, function(r) as.numeric(r$P[target, genes] < 0.05)))
  std_meanZ <- Reduce(`+`, lapply(runs, function(r) r$Z[target, genes])) / length(runs)
  ctrl_medZ <- Reduce(`+`, lapply(runs, function(r) apply(r$Z[-1, genes, drop = FALSE], 2, stats::median, na.rm = TRUE))) / length(runs)
  edge <- Reduce(`+`, lapply(runs, function(r) r$target_out[genes])) / length(runs)
  dirv <- if (file.exists(file.path(rdir, "direction.rds"))) readRDS(file.path(rdir, "direction.rds"))[genes] else stats::setNames(rep(NA_real_, length(genes)), genes)
  seed_cols <- if (multi_seed) paste0("spec_", colnames(spec$seed_spec)) else character(0)
  tab <- data.frame(gene = genes, specificity_score = round(spec$S, 4), z = round(spec$z, 3), p = signif(spec$p, 4), FDR = signif(spec$fdr, 4),
                    tier = vko_assign_tier(spec$p, spec$fdr, tiers),
                    n_seeds_score_gt2 = rowSums(spec$seed_spec > 2, na.rm = TRUE), hub_percentile = round(hub[genes], 1),
                    edge_from_target = signif(edge, 4), predicted_direction = ifelse(is.na(dirv), NA, ifelse(dirv > 0, "up", "down")),
                    direction_score = signif(dirv, 3), std_scTenifoldKnk_meanZ = round(std_meanZ, 3),
                    std_scTenifoldKnk_sig_seeds = std_sig_seeds, controls_median_Z = round(ctrl_medZ, 3),
                    stringsAsFactors = FALSE)
  if (!multi_seed) tab$n_seeds_score_gt2 <- NULL
  for (j in seq_along(seed_cols)) tab[[seed_cols[j]]] <- round(spec$seed_spec[, j], 3)
  tab <- tab[tab$gene != target, ]
  tab <- tab[order(-tab$specificity_score), ]
  tab$rank <- seq_len(nrow(tab))
  tab <- tab[, c("rank", setdiff(names(tab), "rank"))]
  write_csv(tab, file.path(res_dir, sprintf("%s_downstream_genes.csv", s$name)))
  ck <- data.frame(ko = names(rls$main$n_controls), stringsAsFactors = FALSE)
  for (t in rls) ck[[paste0("n_", t$key)]] <- t$n_controls
  write_csv(ck, file.path(res_dir, sprintf("%s_control_knockouts.csv", s$name)))
  write_csv(std_counts, file.path(res_dir, sprintf("%s_standard_test_counts.csv", s$name)))
  # 敲除对网络的改变是否处于数值噪声水平：靶基因出边很弱时，多数基因的距离低于浮点噪声阈值，
  # 这时 Z 只是被标准化的噪声，逐基因结论不可靠
  nf <- function(r, k) if (!is.null(r$noise) && is.finite(r$noise[k])) mean(r$D[k, setdiff(colnames(r$D), k)] <= r$noise[k], na.rm = TRUE) else NA_real_
  nf_t <- stats::median(vapply(runs, nf, 1, k = target), na.rm = TRUE)
  nf_c <- stats::median(unlist(lapply(runs, function(r) vapply(rownames(r$Z)[-1], function(k) nf(r, k), 1))), na.rm = TRUE)
  gated <- is.finite(nf_t) && nf_t > 0.5
  if (gated) tab$tier <- ""
  tier_genes <- lapply(tiers, function(t) tab$gene[tab$tier == t$label])
  hits <- tier_genes$main
  if (gated) say("[%s] 靶基因敲除后 %.0f%% 的基因距离处于数值噪声水平（对照中位数 %.0f%%），靶基因在网络中几乎没有出边，不报告逐基因结果", s$name, 100 * nf_t, 100 * nf_c)
  # 富集
  enr <- list()
  if (!is.null(gs) && length(gs$sets) && !gated) {
    stat <- stats::setNames(tab$specificity_score, tab$gene)
    for (nm in names(gs$sets)) {
      g <- tryCatch(run_gsea(stat, gs$sets[[nm]]), error = function(e) { say("  GSEA %s 失败：%s", nm, conditionMessage(e)); NULL })
      if (!is.null(g)) { write_csv(g, file.path(res_dir, sprintf("%s_GSEA_%s.csv", s$name, nm))); enr[[paste0("GSEA_", nm)]] <- g }
      # ORA 按档累计：主结论档，主结论加 FDR 探索档，三档合计。基因数不足 5 个或与上一档相同时不做
      prev <- -1
      for (k in seq_along(tiers)) {
        set_k <- unlist(tier_genes[seq_len(k)], use.names = FALSE)
        if (length(set_k) < 5 || length(set_k) == prev) next
        prev <- length(set_k)
        o <- run_ora(set_k, tab$gene, gs$sets[[nm]])
        if (!is.null(o)) { write_csv(o, file.path(res_dir, sprintf("%s_ORA_%s_%s.csv", s$name, tiers[[k]]$key, nm))); enr[[sprintf("ORA_%s_%s", tiers[[k]]$key, nm)]] <- o }
      }
    }
  }
  # 作图
  W <- Reduce(`+`, lapply(seeds[have], function(sd) as.matrix(readRDS(file.path(rdir, sprintf("WT_seed%d.rds", sd)))))) / sum(have)
  figs <- list()
  figs$specificity <- p_specificity(tab, target, pal, tiers)
  rlp <- p_runlevel(if (gated) NULL else rls, std_counts, target, pal); figs$runlevel <- rlp[[1]]; figs$standard <- rlp[[2]]
  if (multi_seed) figs$seeds <- p_seed_heatmap(tab, seed_cols, pal)
  dims <- list(specificity = c(5.5, 4.2), runlevel = c(7, 3), standard = c(4, 3.2), seeds = c(3.5, 5.5), network = c(7, 6), lollipop = c(5, 5.6))
  if (!gated) {
    figs$lollipop <- p_lollipop(tab, target, pal, tiers)
    if (!is.null(counts_all)) {
      top_g <- head(tab$gene[is.finite(tab$specificity_score)], 30)
      means <- tryCatch(vko_celltype_means(vko_lognorm(counts_all, st$value_scale, top_g), meta_all[[ct_col]], s$celltype),
                        error = function(e) { say("  表达热图失败：%s", conditionMessage(e)); NULL })
      if (!is.null(means)) {
        means <- means[intersect(top_g, rownames(means)), , drop = FALSE]
        write_csv(data.frame(gene = rownames(means), round(means, 4), check.names = FALSE), file.path(res_dir, sprintf("%s_expression_heatmap.csv", s$name)))
        figs$heatmap <- p_expr_heatmap(means, s$celltype, target, pal)
        dims$heatmap <- c(max(4.5, 2.6 + 0.2 * ncol(means)), 5.8)
      }
    }
  }
  figs$network <- tryCatch(p_network(W, target, tab, pal, n_seeds = sum(have)), error = function(e) { say("  网络图失败：%s", conditionMessage(e)); NULL })
  for (nm in intersect(c("GSEA_GO_BP", "GSEA_KEGG", "GSEA_GO_CC", "GSEA_GO_MF"), names(enr))) {
    figs[[nm]] <- p_gsea(enr[[nm]], sprintf("%s: %s", sub("GSEA_", "GSEA ", nm), s$name), pal)
  }
  ff <- character(0)
  for (nm in names(figs)) {
    if (is.null(figs[[nm]])) next
    d <- dims[[nm]] %||% c(7, 4.5)
    f <- file.path(fig_dir, sprintf("%s_%s.pdf", s$name, nm)); save_pdf(figs[[nm]], f, d[1], d[2]); ff[nm] <- f
  }
  tier_summary <- lapply(rls, function(t) list(key = t$key, label = t$label, main = t$main,
    n_target = if (gated) NA else t$n_target, genes = if (gated) I(character(0)) else I(head(tier_genes[[t$key]], 50)),
    controls_median = stats::median(t$n_controls), controls_max = max(t$n_controls),
    n_controls_ge = if (gated) NA else t$n_controls_ge, empirical_p = if (gated) NA else round(t$empirical_p, 4)))
  spec_store[[s$name]] <- list(spec = spec, tab = tab, Z = zstore, gated = gated, hub = hub)
  summary[[s$name]] <- list(
    name = s$name, celltype = s$celltype, group = s$group, n_cells = s$n_cells, n_genes = s$n_genes,
    target_detection = s$target_detection, seeds_used = sum(have), n_controls = length(rls$main$n_controls),
    n_specific = length(hits), specific_genes = I(head(hits, 50)), top_genes = I(head(tab$gene, 15)),
    noise_fraction_target = round(nf_t, 3), noise_fraction_controls = round(nf_c, 3), gated_noise = gated,
    tiers = unname(tier_summary), run_level = tier_summary$main,
    standard_test = list(target_median = stats::median(std_counts$n_sig[std_counts$ko == target]),
                         controls_median = stats::median(std_counts$n_sig[std_counts$ko != target])),
    null_fit = spec$null_fit,
    gsea_top = lapply(enr[grepl("^GSEA_", names(enr))], function(g) head(g[g$padj < 0.05, c("name", "NES", "padj")], 10)),
    ora_top = lapply(enr[grepl("^ORA_", names(enr))], function(g) head(g[g$padj < 0.05, c("name", "overlap", "padj")], 10)),
    ora_files = as.list(sprintf("results/%s_%s.csv", s$name, names(enr)[grepl("^ORA_", names(enr))])),
    figures = as.list(ff), table = sprintf("results/%s_downstream_genes.csv", s$name))
  if (!gated) for (t in rls) say("[%s] %s%s：靶基因 %d 个；对照当伪靶基因时中位数 %g，最多 %g，%d/%d 个对照不少于靶基因，经验 p = %.3f",
      s$name, t$label, if (t$main) "（主结论）" else "（探索档）", t$n_target, stats::median(t$n_controls), max(t$n_controls),
      t$n_controls_ge, length(t$n_controls), t$empirical_p)
}
if (!length(summary)) die(6, "没有可分析的结果，请先运行 vko_run.R")

# 靶基因表达 UMAP 图：优先用数据自带坐标，其次用注释步骤算出的坐标，都没有时现算
umap_info <- NULL
if (!is.null(counts_all)) {
  rd <- function(f) data.table::fread(f, data.table = FALSE, sep = "\t", quote = "")
  ef <- file.path(project, "input", "embedding.tsv"); af <- file.path(project, "annotation", "umap.tsv")
  cf <- file.path(project, "input", "embedding_computed.tsv")
  emb <- if (file.exists(ef)) rd(ef) else if (file.exists(af)) { a <- rd(af); data.frame(cell = a$cell, dim1 = a$UMAP_1, dim2 = a$UMAP_2, source = "UMAP from vko_annotate.R") }
         else if (file.exists(cf)) rd(cf) else NULL
  if (is.null(emb)) {
    say("[作图] 数据没有自带 UMAP 坐标，现算一个（最多 2 万个细胞，约 1 到 3 分钟）")
    emb <- tryCatch(vko_compute_umap(counts_all, st$value_scale), error = function(e) { say("[作图] UMAP 计算失败：%s", conditionMessage(e)); NULL })
    if (!is.null(emb)) write_tsv(emb, cf)
  }
  if (!is.null(emb)) {
    emb <- emb[emb$cell %in% colnames(counts_all) & is.finite(emb$dim1) & is.finite(emb$dim2), , drop = FALSE]
    if (nrow(emb) > 30000) { set.seed(1); emb <- emb[sort(sample(nrow(emb), 30000)), , drop = FALSE] }
  }
  if (!is.null(emb) && nrow(emb) >= 50) {
    te <- vko_lognorm(counts_all[, emb$cell, drop = FALSE], st$value_scale, target)
    ud <- data.frame(cell = emb$cell, dim1 = round(emb$dim1, 4), dim2 = round(emb$dim2, 4),
                     celltype = as.character(meta_all[[ct_col]][match(emb$cell, meta_all$vko_cell)]),
                     expr = round(as.numeric(te[target, ]), 4), stringsAsFactors = FALSE)
    write_tsv(ud, file.path(res_dir, "target_umap_data.tsv"))
    axis_name <- if (grepl("tsne", emb$source[1], ignore.case = TRUE)) "tSNE" else "UMAP"
    f <- file.path(fig_dir, "target_umap.pdf")
    save_pdf(p_target_umap(ud, target, analysed_cts, pal, axis_name), f, 10, 5.4)
    umap_info <- list(figure = f, data = "results/target_umap_data.tsv", source = emb$source[1], n_cells = nrow(ud), axis = axis_name)
  }
}

# 疾病组与正常组比较：同一细胞类型、同一组对照基因
comparisons <- list()
if (!is.null(plan$condition)) {
  cts <- unique(vapply(plan$subsets, function(s) s$celltype, ""))
  for (ct in cts) {
    nd <- paste0(safe_name(ct), "__disease"); nn <- paste0(safe_name(ct), "__normal")
    if (is.null(spec_store[[nd]]) || is.null(spec_store[[nn]])) next
    if (isTRUE(spec_store[[nd]]$gated) || isTRUE(spec_store[[nn]]$gated)) { say("[%s] 有一组的敲除处于噪声水平，跳过疾病组与正常组比较", ct); next }
    a <- spec_store[[nd]]; b <- spec_store[[nn]]
    k <- min(length(a$Z), length(b$Z))
    kos <- intersect(rownames(a$Z[[1]]), rownames(b$Z[[1]])); kos <- c(target, setdiff(kos, target))
    g <- setdiff(intersect(colnames(a$Z[[1]]), colnames(b$Z[[1]])), target)
    # 每个敲除基因在两组的 Z 差；靶基因的差与对照基因的差逐基因比较，零分布同主统计
    dz <- lapply(seq_len(k), function(i) a$Z[[i]][kos, c(target, g)] - b$Z[[i]][kos, c(target, g)])
    hub2 <- (a$hub[c(target, g)] + b$hub[c(target, g)]) / 2
    sd2 <- vko_specificity(dz, target, hub = hub2)
    zz <- sd2$z[g]
    diff <- a$spec$S[g] - b$spec$S[g]
    sa <- a$spec$seed_spec[g, , drop = FALSE]; sb <- b$spec$seed_spec[g, , drop = FALSE]
    n_sd <- min(ncol(sa), ncol(sb))
    dirn <- ifelse(!is.finite(zz), NA, ifelse(zz > 0, "disease>normal", "normal>disease"))
    if (n_sd > 1) {
      # 多种子时额外要求每个种子的方向都一致
      up_all <- apply(sa, 1, min, na.rm = TRUE) > apply(sb, 1, max, na.rm = TRUE)
      dn_all <- apply(sa, 1, max, na.rm = TRUE) < apply(sb, 1, min, na.rm = TRUE)
      cons <- ifelse(up_all, "disease>normal", ifelse(dn_all, "normal>disease", "no"))
      cand <- is.finite(zz) & abs(zz) > 3 & cons == dirn
    } else {
      cand <- is.finite(zz) & abs(zz) > 3
    }
    up <- cand & dirn == "disease>normal"; dn <- cand & dirn == "normal>disease"
    cmp <- data.frame(gene = g, score_disease = round(a$spec$S[g], 4), score_normal = round(b$spec$S[g], 4), difference = round(diff, 4),
                      z_vs_controls = round(zz, 3), direction = dirn, candidate = cand, stringsAsFactors = FALSE)
    if (n_sd > 1) cmp$seeds_consistent <- cons
    cmp <- cmp[order(-cmp$candidate, -abs(cmp$z_vs_controls)), ]
    tag <- safe_name(ct)
    write_csv(cmp, file.path(res_dir, sprintf("%s_disease_vs_normal.csv", tag)))
    f <- file.path(fig_dir, sprintf("%s_disease_vs_normal.pdf", tag)); save_pdf(p_condition(cmp, target, ct, pal, fdr), f, 5.5, 4.5)
    if (!is.null(gs) && length(gs$sets)) {
      for (nm in intersect(c("GO_BP", "KEGG"), names(gs$sets))) {
        gg <- tryCatch(run_gsea(stats::setNames(cmp$z_vs_controls, cmp$gene), gs$sets[[nm]]), error = function(e) NULL)
        if (!is.null(gg)) write_csv(gg, file.path(res_dir, sprintf("%s_disease_vs_normal_GSEA_%s.csv", tag, nm)))
      }
    }
    comparisons[[tag]] <- list(celltype = ct, n_disease_stronger = sum(up, na.rm = TRUE), n_normal_stronger = sum(dn, na.rm = TRUE),
                               top = head(cmp$gene[cmp$candidate], 20), n_seeds = n_sd, correlation = round(stats::cor(a$spec$S[g], b$spec$S[g], use = "complete.obs", method = "spearman"), 3),
                               figure = f, table = sprintf("results/%s_disease_vs_normal.csv", tag))
    say("[%s] 疾病组与正常组比较（描述性）：疾病组更强的候选 %d 个，正常组更强的候选 %d 个（相对对照 |z| > 3%s）", ct, comparisons[[tag]]$n_disease_stronger,
        comparisons[[tag]]$n_normal_stronger, if (n_sd > 1) " 且各种子方向一致" else "")
  }
}
out <- list(target = target, disease = st$disease, fdr = fdr, tiers = unname(lapply(tiers, function(t) t[c("key", "label", "type", "thr", "main")])),
            n_seeds = length(seeds), seeds = I(seeds), celltype_col = ct_col, umap = umap_info, subsets = unname(summary), comparisons = unname(comparisons),
            gene_set_source = if (!is.null(gs)) gs$source else NULL, palette = as.list(pal),
            value_scale = st$value_scale, noncounts_accepted = st$noncounts_accepted, source = st$source,
            params = plan$params, run = st$run, created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
jsonlite::write_json(out, file.path(res_dir, "summary.json"), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
update_state(project, stage = "analyzed")
if (!opt$no_report) {
  rf <- tryCatch(build_report(project, out, lang = opt$report_lang, pal = pal), error = function(e) { say("[报告] 生成失败：%s", conditionMessage(e)); NULL })
  if (!is.null(rf)) { say("报告: %s", rf); update_state(project, stage = "reported", report = rf) }
}
say("结果表在 %s，图在 %s", res_dir, fig_dir)
cat("AGENT NOTE: 向用户汇报时按三档分别说：主结论档（FDR < ", fdr, "）有多少基因；两个探索档各有多少基因，并且每一档都要同时说出随机对照基因里有多少个得到不少于靶基因的命中数。",
    "经验 p 不低于 0.05 的档，命中数与随机基因相当，不能当作靶基因特有的结果。探索档的基因只能当线索。",
    if (length(seeds) == 1) "本次只用了 1 个种子，换种子后具体基因可能变化，要告诉用户。" else "",
    "解读边界见 references/interpretation.md。\n", sep = "")
