# lib_knockout.R — 虚拟敲除引擎与特异性统计（由 vko_run.R source，不单独运行）
#
# 引擎与 scTenifoldKnk 2.0.0 的单基因敲除路径逐步一致：CPM 标准化、makeNetworks、
# tensorDecomposition、strictDirection、转置、把敲除基因的出边置零、manifoldAlignment、
# dRegulation。区别只有一处：每个种子的 WT 网络只建一次，靶基因和全部对照基因都在
# 这同一个网络上敲除，这样对照与靶基因的差别只来自被敲除的基因本身。

vko_strict_direction <- function(X, lambda = 0) {
  S <- as.matrix(X)
  S[abs(S) < abs(t(S))] <- 0
  ((1 - lambda) * as.matrix(X)) + (lambda * S)
}

# 建一个种子的 WT 网络，返回 genes x genes 稠密矩阵（行为调控者）
vko_build_wt <- function(counts, seed, nNet = 10, nCells = 500, nComp = 3, q = 0.9,
                         td_K = 3, td_maxIter = 1000, td_maxError = 1e-5, td_nDecimal = 3,
                         nCores = 1) {
  Xn <- scTenifoldNet::cpmNormalization(counts)
  set.seed(seed)
  nets <- scTenifoldNet::makeNetworks(X = Xn, q = q, nNet = nNet, nCells = nCells,
                                      scaleScores = TRUE, symmetric = FALSE, nComp = nComp,
                                      nCores = nCores)
  set.seed(seed)
  td <- scTenifoldNet::tensorDecomposition(xList = nets, K = td_K, maxError = td_maxError,
                                           maxIter = td_maxIter, nDecimal = td_nDecimal, seed = seed)
  WT <- vko_strict_direction(td$X, lambda = 0)
  diag(WT) <- 0
  WT <- t(WT)
  WT
}

# 在给定 WT 网络上敲除一个基因，返回 dRegulation 表（按基因名排序前的原表）
vko_knockout_on_wt <- function(WT, gene, seed, ma_nDim = 2, nCores = 1, direction = NULL) {
  KO <- WT
  KO[gene, ] <- 0
  set.seed(seed)
  MA <- scTenifoldNet::manifoldAlignment(WT, KO, d = ma_nDim, nCores = nCores)
  dr <- suppressWarnings(scTenifoldKnk::dRegulation(MA, gKO = gene, direction = direction))
  # 与 dRegulation 内部一致的浮点噪声阈值；距离不超过它的基因在两种网络之间没有移动
  attr(dr, "noise_level") <- sqrt(.Machine$double.eps) * max(abs(MA))
  dr
}

# 网络中心性：入边绝对权重之和的百分位
vko_hub_percentile <- function(WT) {
  ind <- colSums(abs(WT))
  stats::setNames(round(100 * rank(ind, ties.method = "average") / length(ind), 1), colnames(WT))
}

# ---- 特异性统计 -----------------------------------------------------------
# Zlist: 每个种子一个矩阵，行为敲除基因（第一行是靶基因，其余为对照），列为全部基因，
#        值为 dRegulation 的 Z。敲除基因在自己那一行的值置为 NA。
# 逐基因统计：在每个种子里，用对照敲除给这个基因的 Z 的中位数和 MAD 作基准，
# 得到靶基因的稳健标准分；各种子取平均得到 S。
# 零分布：每个对照依次当作伪靶基因，对其余对照算同样的 S，汇总成经验分布。
# 对照自己也有真实的邻居，会落在这个分布的右尾，所以用分布主体（中位数和 MAD）
# 估计零分布的中心和尺度（Efron 经验零分布思路），并按网络中心性分层估计。
col_median <- function(C) if (requireNamespace("matrixStats", quietly = TRUE)) matrixStats::colMedians(C, na.rm = TRUE) else apply(C, 2, stats::median, na.rm = TRUE)
col_mad <- function(C) if (requireNamespace("matrixStats", quietly = TRUE)) matrixStats::colMads(C, na.rm = TRUE) else apply(C, 2, stats::mad, na.rm = TRUE)
vko_robust_spec <- function(x, C) {
  med <- col_median(C)
  mad <- col_mad(C)
  floor <- stats::median(mad[mad > 0], na.rm = TRUE) * 0.1
  mad[!is.finite(mad) | mad < floor] <- floor
  (x - med) / mad
}

vko_specificity <- function(Zlist, target, hub = NULL, strata = c(0, 50, 80, 95, 100)) {
  stopifnot(length(Zlist) >= 1)
  genes <- colnames(Zlist[[1]])
  ctrl <- setdiff(rownames(Zlist[[1]]), target)
  nC <- length(ctrl)
  if (nC < 10) stop("对照数量太少，至少需要 10 个")
  genes_names <- genes
  per_seed <- lapply(Zlist, function(Z) {
    Z <- Z[c(target, ctrl), genes, drop = FALSE]
    for (k in rownames(Z)) if (k %in% genes) Z[k, k] <- NA
    C <- Z[ctrl, , drop = FALSE]
    spec_t <- vko_robust_spec(Z[target, ], C)
    null <- t(vapply(seq_len(nC), function(j) vko_robust_spec(C[j, ], C[-j, , drop = FALSE]),
                     numeric(length(genes))))
    dimnames(null) <- list(ctrl, genes)
    list(spec = spec_t, null = null)
  })
  avg <- function(key) {
    num <- Reduce(`+`, lapply(per_seed, function(p) { x <- p[[key]]; x[!is.finite(x)] <- 0; x }))
    den <- Reduce(`+`, lapply(per_seed, function(p) is.finite(p[[key]])))
    out <- num / den; out[den == 0] <- NA; out
  }
  S <- avg("spec"); Snull <- avg("null")
  # 分层经验零分布
  if (is.null(hub)) hub <- stats::setNames(rep(50, length(genes)), genes)
  st <- cut(hub[genes], strata, include.lowest = TRUE)
  delta <- sigma <- stats::setNames(rep(NA_real_, length(genes)), genes)
  null_fit <- list()
  for (lv in levels(st)) {
    gi <- genes[which(st == lv)]
    v <- as.numeric(Snull[, gi]); v <- v[is.finite(v)]
    if (length(v) < 200) next
    d <- stats::median(v); s <- stats::mad(v)
    delta[gi] <- d; sigma[gi] <- s
    null_fit[[lv]] <- c(n_genes = length(gi), center = d, scale = s)
  }
  z <- (S - delta) / sigma
  p <- stats::pnorm(z, lower.tail = FALSE)
  fdr <- stats::p.adjust(p, "BH")
  seed_mat <- do.call(cbind, lapply(per_seed, `[[`, "spec"))
  colnames(seed_mat) <- names(Zlist) %||% paste0("seed", seq_along(Zlist))
  null_z <- sweep(sweep(Snull, 2, delta[genes], "-"), 2, sigma[genes], "/")
  list(S = S, z = z, p = p, fdr = fdr, seed_spec = seed_mat, null = Snull, null_z = null_z,
       null_fit = do.call(rbind, null_fit), hub = hub)
}

# 结果分三档。主结论 FDR < 0.05；探索档 FDR < 0.2 和原始 p < 0.05。
# 每个基因归入它达到的最严一档。
vko_tiers <- function(fdr = 0.05, fdr_explore = 0.2, p_explore = 0.05) {
  list(main = list(key = "main", label = sprintf("FDR < %g", fdr), type = "fdr", thr = fdr, main = TRUE),
       explore_fdr = list(key = "explore_fdr", label = sprintf("FDR < %g", fdr_explore), type = "fdr", thr = fdr_explore, main = FALSE),
       explore_p = list(key = "explore_p", label = sprintf("p < %g", p_explore), type = "p", thr = p_explore, main = FALSE))
}
vko_tier_pass <- function(p, fdr, tier) if (identical(tier$type, "p")) p < tier$thr else fdr < tier$thr
vko_assign_tier <- function(p, fdr, tiers) {
  out <- rep("", length(p))
  for (t in rev(tiers)) { ok <- vko_tier_pass(p, fdr, t); out[!is.na(ok) & ok] <- t$label }
  out
}

# 运行层面：每一档下靶基因的命中数，与每个对照当伪靶基因时的命中数比较。
# 伪靶基因的 p 值用同一套零分布计算，命中数按同一阈值统计（累计，不分档互斥）。
vko_run_levels <- function(spec, tiers) {
  P0 <- stats::pnorm(spec$null_z, lower.tail = FALSE)
  F0 <- t(apply(P0, 1, stats::p.adjust, method = "BH"))
  dimnames(F0) <- dimnames(P0)
  lapply(tiers, function(t) {
    n_t <- sum(vko_tier_pass(spec$p, spec$fdr, t), na.rm = TRUE)
    n_c <- rowSums(vko_tier_pass(P0, F0, t), na.rm = TRUE)
    list(key = t$key, label = t$label, main = t$main, n_target = n_t, n_controls = n_c,
         n_controls_ge = sum(n_c >= n_t), empirical_p = (1 + sum(n_c >= n_t)) / (1 + length(n_c)))
  })
}

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# ---- 对照基因选择 ---------------------------------------------------------
# 在网络基因中按检出率和平均表达（log1p CPM）的秩距离挑选与靶基因最接近的 n 个基因。
# 排除核糖体、线粒体基因和靶基因本身。返回对照表，含匹配质量。
vko_select_controls <- function(counts, target, n = 100, exclude = character(0), seed = 1) {
  genes <- rownames(counts)
  det <- Matrix::rowMeans(counts > 0)
  lib <- Matrix::colSums(counts)
  cpm <- Matrix::t(Matrix::t(counts) / pmax(lib, 1)) * 1e6
  mu <- log1p(Matrix::rowMeans(cpm))
  rd <- rank(det) / length(det); rm <- rank(mu) / length(mu)
  dist <- sqrt((rd - rd[target])^2 + (rm - rm[target])^2)
  pool <- setdiff(genes, c(target, exclude))
  pool <- pool[order(dist[pool])]
  # 在最近的 2n 个候选中随机抽 n 个，避免总是同一批相邻基因
  set.seed(seed)
  cand <- head(pool, min(length(pool), 2 * n))
  ctrl <- if (length(cand) > n) sort(sample(cand, n)) else cand
  data.frame(gene = c(target, ctrl), role = c("target", rep("control", length(ctrl))),
             detection = round(det[c(target, ctrl)], 4), mean_log1p_cpm = round(mu[c(target, ctrl)], 4),
             rank_distance = round(dist[c(target, ctrl)], 4), stringsAsFactors = FALSE)
}

# ---- 基因面板 -------------------------------------------------------------
# scTenifoldKnk 的运行时间和内存随基因数平方增长，所以只用高变基因加靶基因建网络。
# 按 scTenifoldKnk README 的建议先去掉核糖体和线粒体基因。
RIBO_MITO_RE <- "^(RP[LS][0-9]|RPLP[0-9]|RPSA|MRP[LS][0-9]|MT-|MTND[0-9]|MTCO[0-9]|MTATP[0-9]|MTCYB|MTRNR2L)"
vko_hvg <- function(counts, n_genes = 2000, min_detect = 0.01, force = character(0)) {
  keep <- !grepl(RIBO_MITO_RE, toupper(rownames(counts)))
  m <- counts[keep, , drop = FALSE]
  det <- Matrix::rowMeans(m > 0)
  lib <- pmax(Matrix::colSums(m), 1)
  ln <- m; ln@x <- log1p(ln@x / rep(lib, diff(ln@p)) * 1e4)
  mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2
  disp <- log(pmax(v, 1e-12) / pmax(mu, 1e-12))
  ok <- det >= min_detect & mu > 0
  bins <- cut(mu, unique(stats::quantile(mu[ok], seq(0, 1, 0.05))), include.lowest = TRUE)
  z <- stats::ave(disp, bins, FUN = function(x) if (length(x) > 2 && stats::sd(x) > 0) (x - mean(x)) / stats::sd(x) else 0)
  z[!ok | is.na(bins)] <- -Inf
  top <- names(sort(z, decreasing = TRUE))[seq_len(min(n_genes, sum(is.finite(z))))]
  unique(c(intersect(force, rownames(counts)), top))
}
# 靶基因名解析：完全匹配、忽略大小写、HGNC 别名
resolve_gene <- function(x, genes) {
  if (x %in% genes) return(list(symbol = x, how = "exact"))
  ci <- genes[toupper(genes) == toupper(x)]
  if (length(ci) == 1) return(list(symbol = ci, how = "case_insensitive"))
  if (has_pkg("org.Hs.eg.db")) {
    al <- tryCatch(suppressMessages(AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = toupper(x), keytype = "ALIAS", columns = "SYMBOL")),
                   error = function(e) NULL)
    cand <- unique(al$SYMBOL[!is.na(al$SYMBOL) & al$SYMBOL %in% genes])
    if (length(cand) == 1) return(list(symbol = cand, how = "alias"))
    if (length(cand) > 1) return(list(symbol = NA_character_, how = "ambiguous", candidates = cand))
  }
  list(symbol = NA_character_, how = "not_found")
}
