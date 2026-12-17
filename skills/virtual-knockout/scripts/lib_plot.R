# lib_plot.R — 作图。图中只用英文。单图用 pdf() 设备输出，文字保留为可编辑文本（Adobe Illustrator 可直接改字）。

PALETTES <- list(
  default = c("#B2182B", "#EF8A62", "#BDBDBD", "#2166AC", "#B2182B", "#1B7837"),
  npg     = c("#E64B35", "#F39B7F", "#BDBDBD", "#3C5488", "#DC0000", "#00A087"),
  lancet  = c("#AD002A", "#ED0000", "#ADB6B6", "#00468B", "#AD002A", "#42B540"),
  nejm    = c("#BC3C29", "#E18727", "#B0B0B0", "#0072B5", "#BC3C29", "#20854E"),
  jco     = c("#CD534C", "#EFC000", "#B0B0B0", "#0073C2", "#CD534C", "#868686"),
  aaas    = c("#EE0000", "#FF8C00", "#B0B0B0", "#3B4992", "#EE0000", "#008B45"))
PALETTE_ROLES <- c("highlight", "significant", "background", "low", "high", "accent")
# --palette 可写内置名称，或 1 到 6 个十六进制颜色（按 突出、显著、背景、低值、高值、辅助 的顺序覆盖默认值）
parse_palette <- function(x = "") {
  pal <- PALETTES$default
  if (nzchar(x)) {
    if (tolower(x) %in% names(PALETTES)) pal <- PALETTES[[tolower(x)]]
    else {
      cols <- split_list(x, "[,;[:space:]]+")
      ok <- grepl("^#([0-9A-Fa-f]{6}|[0-9A-Fa-f]{8})$", cols) | cols %in% grDevices::colors()
      if (!all(ok)) die(2, "--palette 里有无法识别的颜色：%s。请用 #RRGGBB 格式，或内置名称 %s", paste(cols[!ok], collapse = ", "), paste(names(PALETTES), collapse = "/"))
      pal[seq_along(cols)] <- cols
    }
  }
  stats::setNames(pal[1:6], PALETTE_ROLES)
}
theme_vko <- function(base = 8) {
  ggplot2::theme_classic(base_size = base, base_family = "") +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = base + 1),
                   legend.key.size = ggplot2::unit(3, "mm"), strip.background = ggplot2::element_blank())
}
save_pdf <- function(p, file, w = 5, h = 4) {
  grDevices::pdf(file, width = w, height = h, useDingbats = FALSE, family = "Helvetica")
  on.exit(grDevices::dev.off())
  suppressWarnings(print(p))
  invisible(file)
}

# 图 1：特异性分数对网络中心性，按结果分档着色
# tiers 由 vko_tiers() 给出；也接受旧调用方式里的单个 FDR 数值
p_specificity <- function(tab, target, pal, tiers = vko_tiers(), n_label = 15) {
  if (is.numeric(tiers)) tiers <- vko_tiers(tiers)
  d <- tab[is.finite(tab$specificity_score), ]
  if (is.null(d$tier)) d$tier <- vko_assign_tier(d$p, d$FDR, tiers)
  labs <- vapply(tiers, function(t) if (t$main) t$label else paste0(t$label, " (exploratory)"), "")
  d$cls <- "Other"
  for (k in seq_along(tiers)) d$cls[d$tier == tiers[[k]]$label] <- labs[k]
  d$cls <- factor(d$cls, c(labs, "Other"))
  d <- d[order(d$cls, decreasing = TRUE), ]
  lab <- d[order(d$rank), ][seq_len(min(n_label, nrow(d))), ]
  cols <- stats::setNames(c(pal[["highlight"]], pal[["significant"]], pal[["accent"]], pal[["background"]]), levels(d$cls))
  p <- ggplot2::ggplot(d, ggplot2::aes(hub_percentile, specificity_score, colour = cls)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.8) +
    ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
    ggplot2::labs(x = "Network hub percentile (in-weight)", y = "Specificity score vs control knockouts",
                  title = sprintf("%s knockout: gene-level specificity", target)) + theme_vko()
  if (has_pkg("ggrepel")) p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), size = 2.3, colour = "black",
                                                             max.overlaps = 50, segment.size = 0.2, min.segment.length = 0)
  else p <- p + ggplot2::geom_text(data = lab, ggplot2::aes(label = gene), size = 2.3, colour = "black", vjust = -0.6)
  p
}
# 图 2：运行层面，每一档下靶基因与对照基因的命中数比较（rls 为 vko_run_levels() 的结果，NULL 表示敲除处于噪声水平）
p_runlevel <- function(rls, std_counts, target, pal) {
  if (is.null(rls)) {
    p1 <- ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, size = 3, colour = pal[["highlight"]],
                                                label = sprintf("%s: knockout at noise level, no gene-level results", target)) +
      ggplot2::theme_void()
  } else {
    dl <- function(t) sprintf("%s (%s)\n%s: %d genes\n%d/%d controls >= target, empirical p = %.2f", t$label, if (t$main) "main" else "exploratory",
                              target, t$n_target, t$n_controls_ge, length(t$n_controls), t$empirical_p)
    a <- do.call(rbind, lapply(rls, function(t) data.frame(tier = dl(t), n = t$n_controls)))
    tt <- do.call(rbind, lapply(rls, function(t) data.frame(tier = dl(t), n = t$n_target)))
    lv <- vapply(rls, dl, "")
    a$tier <- factor(a$tier, lv); tt$tier <- factor(tt$tier, lv)
    p1 <- ggplot2::ggplot(a, ggplot2::aes(n)) +
      ggplot2::geom_histogram(bins = 25, fill = pal[["background"]], colour = "white", linewidth = 0.2) +
      ggplot2::geom_vline(data = tt, ggplot2::aes(xintercept = n), colour = pal[["highlight"]], linewidth = 0.6) +
      ggplot2::facet_wrap(~tier, nrow = 1, scales = "free_x") +
      ggplot2::labs(x = "Genes passing the threshold when knocked out", y = "Control genes",
                    title = sprintf("Target vs control knockouts at each threshold (line: %s)", target)) +
      theme_vko() + ggplot2::theme(strip.text = ggplot2::element_text(size = 6.5, lineheight = 0.95))
  }
  b <- std_counts
  b$role <- ifelse(b$ko == target, target, "Controls")
  p2 <- ggplot2::ggplot(b[b$role == "Controls", ], ggplot2::aes(factor(seed), n_sig)) +
    ggplot2::geom_boxplot(outlier.size = 0.4, fill = NA, colour = "grey40", linewidth = 0.3) +
    ggplot2::geom_point(data = b[b$role != "Controls", ], colour = pal[["highlight"]], size = 2) +
    ggplot2::labs(x = "Seed", y = "Genes with p.adj < 0.05\n(standard scTenifoldKnk test)", title = sprintf("Red: %s; box: controls", target)) +
    theme_vko()
  list(p1, p2)
}
# 图 3：各种子的特异性分数
p_seed_heatmap <- function(tab, seed_cols, pal, n = 30) {
  d <- tab[order(tab$rank), ][seq_len(min(n, nrow(tab))), c("gene", seed_cols)]
  long <- do.call(rbind, lapply(seed_cols, function(s) data.frame(gene = d$gene, seed = sub("^spec_", "", s), value = d[[s]])))
  long$gene <- factor(long$gene, rev(d$gene))
  lim <- max(abs(long$value), na.rm = TRUE)
  ggplot2::ggplot(long, ggplot2::aes(seed, gene, fill = value)) + ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient2(low = pal[["low"]], mid = "white", high = pal[["high"]], midpoint = 0, limits = c(-lim, lim), name = "Score") +
    ggplot2::labs(x = NULL, y = NULL, title = sprintf("Seed consistency (top %d genes)", nrow(d))) + theme_vko(7)
}
# 图 4：靶基因邻域网络（多种子时为各种子 WT 网络的平均）
p_network <- function(W, target, tab, pal, n_neighbors = 20, n_specific = 15, max_edges = 120, n_seeds = 1) {
  need_pkgs("igraph")
  w <- abs(W[target, ]); w[target] <- 0
  nb <- names(sort(w, decreasing = TRUE))[seq_len(min(n_neighbors, sum(w > 0)))]
  sp <- tab$gene[order(tab$rank)][seq_len(min(n_specific, nrow(tab)))]
  nodes <- unique(c(target, nb, sp))
  sub <- W[nodes, nodes]; diag(sub) <- 0
  e <- which(sub != 0, arr.ind = TRUE)
  ed <- data.frame(from = nodes[e[, 1]], to = nodes[e[, 2]], w = sub[e])
  ed <- ed[order(-abs(ed$w)), ]
  keep <- ed$from == target
  ed <- rbind(ed[keep, ], head(ed[!keep, ], max(0, max_edges - sum(keep))))
  g <- igraph::graph_from_data_frame(ed, directed = TRUE, vertices = data.frame(name = nodes))
  set.seed(1); lay <- igraph::layout_with_fr(g, weights = abs(ed$w) / max(abs(ed$w)))
  nd <- data.frame(gene = nodes, x = lay[, 1], y = lay[, 2])
  nd$score <- tab$specificity_score[match(nd$gene, tab$gene)]
  nd$hub <- tab$hub_percentile[match(nd$gene, tab$gene)]
  nd$type <- ifelse(nd$gene == target, "Target", ifelse(nd$gene %in% sp, "Top specific", "Top neighbour"))
  ed$x <- nd$x[match(ed$from, nd$gene)]; ed$y <- nd$y[match(ed$from, nd$gene)]
  ed$xend <- nd$x[match(ed$to, nd$gene)]; ed$yend <- nd$y[match(ed$to, nd$gene)]
  ed$from_target <- ed$from == target
  ggplot2::ggplot() +
    ggplot2::geom_segment(data = ed[!ed$from_target, ], ggplot2::aes(x, y, xend = xend, yend = yend, linewidth = abs(w)), colour = "grey80", alpha = 0.6) +
    ggplot2::geom_segment(data = ed[ed$from_target, ], ggplot2::aes(x, y, xend = xend, yend = yend, linewidth = abs(w)), colour = pal[["highlight"]], alpha = 0.7) +
    ggplot2::scale_linewidth(range = c(0.1, 1.2), name = "|Edge weight|") +
    ggplot2::geom_point(data = nd, ggplot2::aes(x, y, fill = score, size = hub, shape = type), colour = "grey20", stroke = 0.3) +
    ggplot2::scale_shape_manual(values = c("Target" = 23, "Top specific" = 21, "Top neighbour" = 22), name = NULL) +
    ggplot2::scale_fill_gradient2(low = pal[["low"]], mid = "white", high = pal[["high"]], midpoint = 0, name = "Specificity") +
    ggplot2::scale_size(range = c(1.5, 4.5), name = "Hub pct") +
    ggplot2::geom_text(data = nd, ggplot2::aes(x, y, label = gene), size = 2.2, vjust = -1.1) +
    ggplot2::labs(title = sprintf("%s neighbourhood in the WT network%s", target, if (n_seeds > 1) sprintf(" (mean of %d seeds)", n_seeds) else ""),
                  subtitle = "Coloured edges: out-edges of the target, removed in the knockout") +
    ggplot2::theme_void(base_size = 8) + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"))
}
# 图 5：GSEA 点图
p_gsea <- function(res, title, pal, n = 15) {
  if (is.null(res) || !nrow(res)) return(NULL)
  d <- res[order(res$pval), ][seq_len(min(n, nrow(res))), ]
  d$name <- ifelse(nchar(d$name) > 60, paste0(substr(d$name, 1, 57), "..."), d$name)
  d$name <- factor(d$name, d$name[order(d$NES)])
  ggplot2::ggplot(d, ggplot2::aes(NES, name, size = size, colour = -log10(pmax(padj, 1e-300)))) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_gradient(low = pal[["background"]], high = pal[["high"]], name = "-log10 FDR") +
    ggplot2::scale_size(range = c(1.2, 4), name = "Set size") +
    ggplot2::labs(x = "Normalized enrichment score", y = NULL, title = title) + theme_vko(7)
}
# 图 6：疾病组与正常组比较
p_condition <- function(cmp, target, celltype, pal, fdr = 0.05, n_label = 12) {
  d <- cmp[is.finite(cmp$score_disease) & is.finite(cmp$score_normal), ]
  d$cls <- ifelse(d$candidate & d$z_vs_controls > 0, "Candidate: stronger in disease", ifelse(d$candidate & d$z_vs_controls < 0, "Candidate: stronger in normal", "Other"))
  lab <- d[order(-abs(d$z_vs_controls)), ][seq_len(min(n_label, nrow(d))), ]
  cols <- c("Candidate: stronger in disease" = pal[["high"]], "Candidate: stronger in normal" = pal[["low"]], "Other" = pal[["background"]])
  p <- ggplot2::ggplot(d, ggplot2::aes(score_normal, score_disease, colour = cls)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey60", linewidth = 0.3) +
    ggplot2::geom_point(size = 0.8, alpha = 0.8) + ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::labs(x = "Specificity score, normal", y = "Specificity score, disease",
                  title = sprintf("%s knockout in %s: disease vs normal (descriptive)", target, celltype)) + theme_vko()
  if (has_pkg("ggrepel")) p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene), size = 2.2, colour = "black", max.overlaps = 50, segment.size = 0.2)
  p
}
