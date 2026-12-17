# lib_viz.R — 下游基因排名棒棒糖图、下游基因表达热图、靶基因表达 UMAP 图。
# 图中只用英文，输出为文字可编辑的 PDF（由 lib_plot.R 的 save_pdf 写出）。

# 两张 ggplot 左右并排，作为一个对象交给 save_pdf 或报告的 rp_plot
vko_pair <- function(a, b) structure(list(a, b), class = "vko_pair")
print.vko_pair <- function(x, vp = NULL, ...) {
  if (is.null(vp)) grid::grid.newpage() else grid::pushViewport(vp)
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 2)))
  for (j in 1:2) print(x[[j]], vp = grid::viewport(layout.pos.row = 1, layout.pos.col = j))
  grid::popViewport()
  if (!is.null(vp)) grid::popViewport()
  invisible(x)
}

# 表达值统一为 log1p(CPM/100)，即每个细胞按 1e4 标准化后取 log1p。非 counts 输入先还原到线性尺度
vko_lognorm <- function(counts, vs = NULL, genes = NULL) {
  if (!is.null(vs) && !identical(vs$type, "counts")) counts <- to_linear_scale(counts, vs)
  lib <- pmax(Matrix::colSums(counts), 1)
  m <- if (is.null(genes)) counts else counts[intersect(genes, rownames(counts)), , drop = FALSE]
  m <- methods::as(m, "CsparseMatrix")
  m@x <- log1p(m@x / rep(lib, diff(m@p)) * 1e4)
  m
}

# 各细胞类型的平均表达。只保留细胞数不少于 min_cells 的类型，最多 max_types 个（被分析的类型一定保留）
vko_celltype_means <- function(lognorm, celltype, analysed = character(0), min_cells = 20, max_types = 40) {
  ct <- as.character(celltype); ok <- !is.na(ct) & nzchar(ct)
  tb <- sort(table(ct[ok]), decreasing = TRUE)
  keep <- names(tb)[tb >= min_cells]
  if (length(keep) > max_types) keep <- unique(c(intersect(analysed, keep), head(keep, max_types)))
  keep <- unique(c(intersect(analysed, names(tb)), keep))
  out <- vapply(keep, function(k) Matrix::rowMeans(lognorm[, which(ct == k), drop = FALSE]), numeric(nrow(lognorm)))
  out <- matrix(out, nrow = nrow(lognorm), dimnames = list(rownames(lognorm), keep))
  attr(out, "n_cells") <- as.integer(tb[keep])
  out
}

# 没有现成二维坐标时，在最多 max_cells 个细胞上计算 UMAP（高变基因、PCA 30 维、uwot）
vko_compute_umap <- function(counts, vs = NULL, max_cells = 20000, n_genes = 2000, npcs = 30, seed = 1) {
  if (!requireNamespace("uwot", quietly = TRUE) || !requireNamespace("irlba", quietly = TRUE)) stop("需要 R 包 uwot 和 irlba")
  cells <- colnames(counts)
  if (length(cells) > max_cells) { set.seed(seed); cells <- sort(sample(cells, max_cells)) }
  X <- counts[, cells, drop = FALSE]
  if (!is.null(vs) && !identical(vs$type, "counts")) X <- to_linear_scale(X, vs)
  hv <- vko_hvg(X, n_genes)
  L <- vko_lognorm(X, NULL, hv)
  M <- as.matrix(Matrix::t(L))
  M <- M[, matrixStats::colSds(M) > 0, drop = FALSE]
  set.seed(seed)
  pc <- irlba::prcomp_irlba(M, n = min(npcs, ncol(M) - 1, nrow(M) - 1), center = TRUE, scale. = TRUE)$x
  set.seed(seed)
  um <- uwot::umap(pc, n_neighbors = min(30, nrow(pc) - 1), min_dist = 0.3, n_threads = 1, verbose = FALSE)
  data.frame(cell = cells, dim1 = um[, 1], dim2 = um[, 2], source = sprintf("computed UMAP on %d cells", length(cells)), stringsAsFactors = FALSE)
}

tier_colours <- function(tiers, pal) {
  labs <- vapply(tiers, function(t) if (t$main) t$label else paste0(t$label, " (exploratory)"), "")
  stats::setNames(c(pal[["highlight"]], pal[["significant"]], pal[["accent"]], pal[["background"]]), c(labs, "Other"))
}

# 图：排名前 n 的下游基因，按特异性分数排序，按档位着色
p_lollipop <- function(tab, target, pal, tiers = vko_tiers(), n = 30) {
  d <- tab[is.finite(tab$specificity_score), ]
  d <- d[order(d$rank), ][seq_len(min(n, nrow(d))), ]
  if (!nrow(d)) return(NULL)
  cols <- tier_colours(tiers, pal)
  d$cls <- "Other"
  for (k in seq_along(tiers)) d$cls[!is.na(d$tier) & d$tier == tiers[[k]]$label] <- names(cols)[k]
  d$cls <- factor(d$cls, names(cols))
  d$gene <- factor(d$gene, rev(d$gene))
  ggplot2::ggplot(d, ggplot2::aes(specificity_score, gene)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey70", linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = specificity_score, yend = gene), colour = "grey65", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = cls), size = 2.2) +
    ggplot2::scale_colour_manual(values = cols, drop = FALSE, name = NULL) +
    ggplot2::labs(x = "Specificity score vs control knockouts", y = NULL,
                  title = sprintf("%s knockout: top %d downstream genes", target, nrow(d))) + theme_vko()
}

# 图：下游基因在各细胞类型中的平均表达（按行 z 分数），被分析的细胞类型标星号
p_expr_heatmap <- function(means, analysed, target, pal, title_suffix = "") {
  if (is.null(means) || nrow(means) < 2 || ncol(means) < 2) return(NULL)
  z <- t(scale(t(means))); z[!is.finite(z)] <- 0; z <- pmax(pmin(z, 2.5), -2.5)
  cn <- colnames(means); lab <- ifelse(cn %in% analysed, paste0(cn, " *"), cn)
  long <- data.frame(gene = rep(rownames(z), times = ncol(z)), celltype = rep(lab, each = nrow(z)), z = as.vector(z))
  long$gene <- factor(long$gene, rev(rownames(z))); long$celltype <- factor(long$celltype, lab)
  ggplot2::ggplot(long, ggplot2::aes(celltype, gene, fill = z)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.2) +
    ggplot2::scale_fill_gradient2(low = pal[["low"]], mid = "white", high = pal[["high"]], midpoint = 0, limits = c(-2.5, 2.5), name = "Row z-score") +
    ggplot2::labs(x = NULL, y = NULL, title = sprintf("Expression of top downstream genes across cell types%s", title_suffix),
                  subtitle = sprintf("Mean log-normalised expression, scaled per gene. * cell type analysed for %s knockout", target)) +
    theme_vko(7) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), axis.line = ggplot2::element_blank(),
                                  axis.ticks = ggplot2::element_blank())
}

# 图：左为细胞类型（被分析的类型着色，其余为灰色），右为靶基因表达
p_target_umap <- function(d, target, analysed, pal, axis_name = "UMAP") {
  if (is.null(d) || !nrow(d)) return(NULL)
  others <- "Other cell types"
  d$group <- ifelse(d$celltype %in% analysed, d$celltype, others)
  lv <- c(intersect(analysed, unique(d$group)), others)
  base_cols <- c(pal[["highlight"]], pal[["low"]], pal[["accent"]], pal[["significant"]], pal[["high"]])
  extra <- setdiff(lv, others)
  cols <- stats::setNames(c(rep_len(c(base_cols, grDevices::hcl.colors(max(1, length(extra)), "Dark 3")), length(extra)), "grey85"), c(extra, others))
  d$group <- factor(d$group, lv)
  d1 <- d[order(d$group != others), ]
  ax <- ggplot2::labs(x = paste(axis_name, "1"), y = paste(axis_name, "2"))
  th <- theme_vko() + ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(), legend.position = "bottom")
  p1 <- ggplot2::ggplot(d1, ggplot2::aes(dim1, dim2, colour = group)) + ggplot2::geom_point(size = 0.25, stroke = 0) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) + ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 2), ncol = 2)) +
    ax + ggplot2::ggtitle("Cell types analysed") + th
  d2 <- d[order(d$expr), ]
  p2 <- ggplot2::ggplot(d2, ggplot2::aes(dim1, dim2, colour = expr)) + ggplot2::geom_point(size = 0.25, stroke = 0) +
    ggplot2::scale_colour_gradient(low = "grey88", high = pal[["high"]], name = "log1p\nnorm. expr") +
    ax + ggplot2::ggtitle(sprintf("%s expression", target)) + th
  vko_pair(p1, p2)
}
