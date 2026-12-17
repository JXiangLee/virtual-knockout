# lib_io.R — 读取各种单细胞表达矩阵与细胞注释，统一成 基因 x 细胞 的 dgCMatrix 和 meta 表。

# ---- 基因名整理 -----------------------------------------------------------
# 同名基因按行求和（counts 求和有意义；标准化数据求和只是近似，会在报告中注明）
collapse_dup_rows <- function(m) {
  rn <- rownames(m)
  if (!anyDuplicated(rn)) return(m)
  f <- factor(rn, levels = unique(rn))
  agg <- Matrix::sparseMatrix(i = as.integer(f), j = seq_along(rn), x = 1,
                              dims = c(nlevels(f), length(rn)))
  out <- agg %*% m
  rownames(out) <- levels(f); colnames(out) <- colnames(m)
  methods::as(out, "CsparseMatrix")
}
looks_ensembl <- function(x) mean(grepl("^ENS[A-Z]*G[0-9]+", x)) > 0.5
ensembl_to_symbol <- function(ids) {
  need_pkgs(c("AnnotationDbi", "org.Hs.eg.db"))
  key <- sub("\\..*$", "", ids)
  m <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(key),
                                              keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first"))
  s <- unname(m[key])
  ifelse(is.na(s) | !nzchar(s), ids, s)
}
finalize_genes <- function(m, symbols = NULL) {
  if (!is.null(symbols)) {
    ok <- !is.na(symbols) & nzchar(symbols)
    rownames(m)[ok] <- symbols[ok]
  }
  if (looks_ensembl(rownames(m))) rownames(m) <- ensembl_to_symbol(rownames(m))
  m <- collapse_dup_rows(methods::as(m, "CsparseMatrix"))
  if (!methods::is(m, "dgCMatrix")) m <- methods::as(m, "dgCMatrix")
  m
}
species_guess <- function(genes) {
  g <- genes[grepl("^[A-Za-z][A-Za-z0-9]+$", genes)]
  if (!length(g)) return("unknown")
  up <- mean(g == toupper(g)); title <- mean(grepl("^[A-Z][a-z][a-z0-9]*$", g))
  if (title > 0.6) "mouse_like" else if (up > 0.6) "human_like" else "unknown"
}

# ---- 数值类型判断 ---------------------------------------------------------
# counts: 非负整数；log_normalized: 含小数且最大值较小；linear_normalized: 含小数且量级大（TPM/CPM）
value_scale <- function(m, n = 2e5) {
  x <- m@x
  if (!length(x)) return(list(type = "empty"))
  set.seed(1)
  if (length(x) > n) x <- x[sample.int(length(x), n)]
  neg <- mean(x < 0); frac <- mean(abs(x - round(x)) > 1e-6); mx <- max(x)
  type <- if (neg > 0) "scaled_or_centered"
          else if (frac < 0.001) "counts"
          else if (mx < 30) "log_normalized"
          else "linear_normalized"
  list(type = type, frac_non_integer = round(frac, 4), frac_negative = round(neg, 4), max = signif(mx, 4))
}
noncount_message <- function(vs) {
  what <- switch(vs$type,
    log_normalized = "对数标准化后的数据（例如 log1p(CPM) 或 Seurat 的 data 层）",
    linear_normalized = "线性标准化数据（例如 TPM、CPM 或 FPKM）",
    scaled_or_centered = "中心化或缩放后的数据（含负值，例如 Seurat 的 scale.data 层）",
    "非整数数据")
  pts <- c("scTenifoldKnk 按原始 counts 设计，内部会再做一次 CPM 标准化。数据已经标准化过，细胞间测序深度的差异已被处理过一次，网络边权重会偏离方法的设定。")
  if (vs$type == "log_normalized") pts <- c(pts, "对数数据会先用 expm1 还原到线性尺度。还原后仍不等于原始 counts，低表达基因的离散程度与 counts 不同，基因间相关性随之改变。")
  if (vs$type == "linear_normalized") pts <- c(pts, "TPM 这类按基因长度校正的数据，在全长测序（如 Smart-seq2）中常见。它与 UMI counts 的噪声结构不同，结果不能与用 counts 跑出的结果直接比较。")
  if (vs$type == "scaled_or_centered") pts <- c(pts, "含负值的数据无法使用，程序会停止。")
  pts <- c(pts, "选对照基因用到的检出率和平均表达也会受影响，对照匹配质量会下降。")
  c(sprintf("读到的表达值不是原始 counts，看起来是%s。非整数比例 %.1f%%，最大值 %s。", what, 100 * vs$frac_non_integer, vs$max),
    "继续使用会有这些问题：", paste0(seq_along(pts), ". ", pts),
    "最好的做法是找到同一数据集的原始 counts。确实拿不到时，用户同意后可以继续，报告会注明这一点。")
}
to_linear_scale <- function(m, vs) {
  if (vs$type == "log_normalized") { m@x <- expm1(m@x); return(m) }
  m
}

# ---- 10x 目录 / mtx -------------------------------------------------------
find_one <- function(dir, patterns) {
  f <- list.files(dir, recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  for (p in patterns) { h <- f[grepl(p, basename(f), ignore.case = TRUE)]; if (length(h)) return(h[1]) }
  NA_character_
}
read_10x_dir <- function(dir) {
  mtx <- find_one(dir, c("matrix\\.mtx(\\.gz)?$", "\\.mtx(\\.gz)?$"))
  if (is.na(mtx)) stop("目录里没有 matrix.mtx(.gz)：", dir)
  d <- dirname(mtx); pre <- sub("matrix\\.mtx(\\.gz)?$", "", basename(mtx), ignore.case = TRUE)
  feat <- find_one(d, c(paste0("^", pre, "features\\.tsv(\\.gz)?$"), paste0("^", pre, "genes\\.tsv(\\.gz)?$"), "features\\.tsv(\\.gz)?$", "genes\\.tsv(\\.gz)?$"))
  bc <- find_one(d, c(paste0("^", pre, "barcodes\\.tsv(\\.gz)?$"), "barcodes\\.tsv(\\.gz)?$"))
  if (is.na(feat) || is.na(bc)) stop("10x 目录缺少 features/genes.tsv 或 barcodes.tsv：", d)
  m <- Matrix::readMM(if (grepl("\\.gz$", mtx)) gzfile(mtx) else mtx)
  f <- data.table::fread(feat, header = FALSE, sep = "\t", data.table = FALSE)
  b <- data.table::fread(bc, header = FALSE, sep = "\t", data.table = FALSE)[[1]]
  if (nrow(m) != nrow(f) && ncol(m) == nrow(f)) m <- Matrix::t(m)
  if (nrow(m) != nrow(f) || ncol(m) != length(b)) stop("matrix.mtx 的维度与 features/barcodes 不一致：", d)
  m <- methods::as(m, "CsparseMatrix")
  rownames(m) <- f[[1]]; colnames(m) <- make.unique(as.character(b))
  sym <- if (ncol(f) >= 2) as.character(f[[2]]) else NULL
  if (ncol(f) >= 3) {  # 只保留基因表达行（Cell Ranger 多模态输出里还有抗体和 CRISPR 行）
    keep <- is.na(f[[3]]) | f[[3]] %in% c("Gene Expression", "")
    m <- m[keep, , drop = FALSE]; if (!is.null(sym)) sym <- sym[keep]
  }
  finalize_genes(m, sym)
}

# ---- 10x h5 / TISCH2 h5 ----------------------------------------------------
read_10x_h5 <- function(path) {
  need_pkgs("hdf5r")
  h <- hdf5r::H5File$new(path, mode = "r"); on.exit(h$close_all())
  grp_names <- h$ls(recursive = TRUE)$name
  gname <- if ("matrix" %in% h$names) "matrix" else h$names[1]
  g <- h[[gname]]
  sh <- g[["shape"]]$read()
  data <- g[["data"]]$read(); ind <- g[["indices"]]$read(); ptr <- g[["indptr"]]$read()
  bc <- g[["barcodes"]]$read()
  genes <- if (g$exists("features")) g[["features/name"]]$read() else if (g$exists("gene_names")) g[["gene_names"]]$read() else g[["genes"]]$read()
  ids <- if (g$exists("features")) g[["features/id"]]$read() else if (g$exists("genes")) g[["genes"]]$read() else genes
  m <- Matrix::sparseMatrix(i = ind + 1, p = ptr, x = as.numeric(data), dims = sh, index1 = TRUE)
  if (g$exists("features") && g$exists("features/feature_type")) {
    ft <- g[["features/feature_type"]]$read(); keep <- ft == "Gene Expression"
    m <- m[keep, , drop = FALSE]; genes <- genes[keep]; ids <- ids[keep]
  }
  rownames(m) <- ids; colnames(m) <- make.unique(as.character(bc))
  finalize_genes(m, genes)
}

# ---- h5ad ---------------------------------------------------------------
h5_attr <- function(obj, name) tryCatch(hdf5r::h5attr(obj, name), error = function(e) NULL)
h5ad_read_matrix <- function(node) {
  enc <- h5_attr(node, "encoding-type")
  if (inherits(node, "H5Group")) {
    sh <- h5_attr(node, "shape") %||% h5_attr(node, "h5sparse_shape")
    data <- node[["data"]]$read(); ind <- node[["indices"]]$read(); ptr <- node[["indptr"]]$read()
    fmt <- enc %||% h5_attr(node, "h5sparse_format") %||% "csr_matrix"
    if (grepl("csr", fmt)) {
      # 细胞 x 基因 的 CSR 等同于 基因 x 细胞 的 CSC
      Matrix::sparseMatrix(i = ind + 1, p = ptr, x = as.numeric(data), dims = c(sh[2], sh[1]), index1 = TRUE)
    } else {
      Matrix::t(Matrix::sparseMatrix(i = ind + 1, p = ptr, x = as.numeric(data), dims = c(sh[1], sh[2]), index1 = TRUE))
    }
  } else {
    x <- node$read()          # hdf5r 读出的稠密矩阵已是 基因 x 细胞（行列与 HDF5 存储顺序相反）
    methods::as(methods::as(x, "CsparseMatrix"), "generalMatrix")
  }
}
h5ad_read_vec <- function(node, legacy_cats = NULL, name = "") {
  if (inherits(node, "H5Group")) {
    enc <- h5_attr(node, "encoding-type") %||% ""
    if (identical(enc, "categorical")) {
      cats <- as.character(h5ad_read_vec(node[["categories"]])); codes <- node[["codes"]]$read()
      return(ifelse(codes < 0, NA, cats[codes + 1]))
    }
    if (node$exists("values")) {
      v <- h5ad_read_vec(node[["values"]])
      if (node$exists("mask")) { mk <- as.logical(node[["mask"]]$read()); v[mk] <- NA }
      return(v)
    }
    return(NULL)
  }
  x <- node$read()
  if (!is.null(legacy_cats) && nzchar(name) && legacy_cats$exists(name)) {
    cats <- as.character(legacy_cats[[name]]$read()); x <- ifelse(x < 0, NA, cats[x + 1])
  }
  if (is.raw(x)) x <- as.character(x)
  x
}
h5ad_read_df <- function(grp) {
  idx_name <- h5_attr(grp, "_index") %||% "_index"
  idx <- as.character(h5ad_read_vec(grp[[idx_name]]))
  cols <- h5_attr(grp, "column-order")
  if (!is.character(cols) || !length(cols)) cols <- setdiff(grp$names, c(idx_name, "__categories"))
  out <- data.frame(row.names = make.unique(idx))
  legacy_cats <- if (grp$exists("__categories")) grp[["__categories"]] else NULL
  for (cn in cols) {
    if (!grp$exists(cn)) next
    v <- tryCatch(h5ad_read_vec(grp[[cn]], legacy_cats, cn), error = function(e) NULL)
    if (!is.null(v) && length(v) == nrow(out)) out[[cn]] <- v
  }
  out
}
h5_has <- function(h, path) {
  parts <- strsplit(path, "/", fixed = TRUE)[[1]]; node <- h
  for (p in parts) { if (!node$exists(p)) return(FALSE); node <- node[[p]] }
  TRUE
}
read_h5ad <- function(path, layer = "auto") {
  need_pkgs("hdf5r")
  h <- hdf5r::H5File$new(path, mode = "r"); on.exit(h$close_all())
  obs <- h5ad_read_df(h[["obs"]])
  choose <- layer
  if (choose == "auto") {
    choose <- if (h5_has(h, "raw/X")) "raw/X" else if (h5_has(h, "layers/counts")) "layers/counts" else "X"
  }
  if (!h5_has(h, choose)) stop("h5ad 里没有 ", choose)
  m <- h5ad_read_matrix(h[[choose]])
  var <- h5ad_read_df(h[[if (choose == "raw/X") "raw/var" else "var"]])
  sym <- NULL
  for (cn in c("feature_name", "gene_symbols", "gene_symbol", "gene_name", "symbol", "gene_ids")) {
    if (cn %in% colnames(var) && !looks_ensembl(as.character(var[[cn]]))) { sym <- as.character(var[[cn]]); break }
  }
  rownames(m) <- rownames(var); colnames(m) <- rownames(obs)
  m <- finalize_genes(m, sym)
  list(counts = m, meta = obs, layer = choose, embedding = h5ad_embedding(h, rownames(obs)))
}
# obsm 里的 UMAP 或 t-SNE 坐标，没有时返回 NULL
h5ad_embedding <- function(h, cells) {
  if (!h$exists("obsm")) return(NULL)
  nm <- h[["obsm"]]$names
  pick <- c(grep("umap", nm, ignore.case = TRUE, value = TRUE), grep("tsne", nm, ignore.case = TRUE, value = TRUE))
  for (k in pick) {
    x <- tryCatch(h[["obsm"]][[k]]$read(), error = function(e) NULL)
    if (!is.matrix(x)) next
    if (ncol(x) == length(cells) && nrow(x) >= 2) x <- t(x)
    if (nrow(x) != length(cells) || ncol(x) < 2) next
    return(data.frame(cell = cells, dim1 = as.numeric(x[, 1]), dim2 = as.numeric(x[, 2]), source = paste0("obsm/", k), stringsAsFactors = FALSE))
  }
  NULL
}
# Seurat 或 SingleCellExperiment 对象里的 UMAP 或 t-SNE 坐标
object_embedding <- function(obj, cells) {
  e <- NULL; src <- ""
  if (inherits(obj, "Seurat")) {
    reds <- tryCatch(SeuratObject::Reductions(obj), error = function(e) character(0))
    pick <- c(grep("umap", reds, ignore.case = TRUE, value = TRUE), grep("tsne", reds, ignore.case = TRUE, value = TRUE))
    if (length(pick)) { e <- tryCatch(SeuratObject::Embeddings(obj, pick[1]), error = function(err) NULL); src <- paste0("Seurat reduction ", pick[1]) }
  } else if (inherits(obj, "SingleCellExperiment") && requireNamespace("SingleCellExperiment", quietly = TRUE)) {
    reds <- SingleCellExperiment::reducedDimNames(obj)
    pick <- c(grep("umap", reds, ignore.case = TRUE, value = TRUE), grep("tsne", reds, ignore.case = TRUE, value = TRUE))
    if (length(pick)) { e <- tryCatch(SingleCellExperiment::reducedDim(obj, pick[1]), error = function(err) NULL); src <- paste0("reducedDim ", pick[1]) }
  }
  if (is.null(e) || ncol(e) < 2) return(NULL)
  e <- e[match(cells, rownames(e)), , drop = FALSE]
  if (mean(is.finite(e[, 1])) < 0.9) return(NULL)
  data.frame(cell = cells, dim1 = as.numeric(e[, 1]), dim2 = as.numeric(e[, 2]), source = src, stringsAsFactors = FALSE)
}

# ---- Seurat / SingleCellExperiment / 矩阵 rds -----------------------------
read_rds_object <- function(path, assay = "") {
  obj <- suppressMessages(suppressWarnings(suppressPackageStartupMessages(readRDS(path))))
  if (inherits(obj, "Seurat")) {
    need_pkgs("SeuratObject")
    a <- if (nzchar(assay)) assay else SeuratObject::DefaultAssay(obj)
    ao <- obj[[a]]
    lay <- tryCatch(SeuratObject::Layers(ao), error = function(e) character(0))
    get_layer <- function(l) tryCatch(SeuratObject::LayerData(ao, layer = l), error = function(e) NULL)
    used <- "counts"
    cl <- grep("^counts(\\.|$)", lay, value = TRUE)
    m <- NULL
    if (length(cl) > 1) {
      parts <- lapply(cl, get_layer)
      genes <- Reduce(union, lapply(parts, rownames))
      parts <- lapply(parts, function(p) { q <- Matrix::Matrix(0, length(genes), ncol(p), sparse = TRUE, dimnames = list(genes, colnames(p))); q[rownames(p), ] <- p; q })
      m <- do.call(cbind, parts)
    } else if (length(cl) == 1) m <- get_layer(cl)
    if (is.null(m) || !length(m) || nrow(m) == 0) {
      m <- tryCatch(SeuratObject::GetAssayData(obj, assay = a, slot = "counts"), error = function(e) NULL)
    }
    if (is.null(m) || nrow(m) == 0) { m <- get_layer("data") %||% SeuratObject::GetAssayData(obj, assay = a, slot = "data"); used <- "data" }
    meta <- obj@meta.data
    m <- m[, rownames(meta), drop = FALSE]
    return(list(counts = finalize_genes(methods::as(m, "CsparseMatrix")), meta = meta, layer = paste(a, used, sep = "/"),
                embedding = object_embedding(obj, rownames(meta))))
  }
  if (inherits(obj, "SingleCellExperiment") || inherits(obj, "SummarizedExperiment")) {
    need_pkgs("SummarizedExperiment")
    an <- SummarizedExperiment::assayNames(obj)
    use <- if ("counts" %in% an) "counts" else an[1]
    m <- SummarizedExperiment::assay(obj, use)
    meta <- as.data.frame(SummarizedExperiment::colData(obj))
    return(list(counts = finalize_genes(methods::as(m, "CsparseMatrix")), meta = meta, layer = use,
                embedding = object_embedding(obj, colnames(m))))
  }
  if (inherits(obj, "Matrix") || is.matrix(obj) || is.data.frame(obj)) {
    m <- methods::as(as.matrix(obj), "CsparseMatrix")
    return(list(counts = finalize_genes(m), meta = data.frame(row.names = colnames(m)), layer = "matrix"))
  }
  if (is.list(obj) && !is.null(obj$counts)) {
    m <- methods::as(obj$counts, "CsparseMatrix")
    meta <- if (!is.null(obj$meta)) as.data.frame(obj$meta) else data.frame(row.names = colnames(m))
    return(list(counts = finalize_genes(m), meta = meta, layer = "list$counts"))
  }
  stop("无法识别的 rds 内容，类型为 ", paste(class(obj), collapse = "/"))
}

# ---- 文本 counts 表 -------------------------------------------------------
read_count_table <- function(path, transpose = FALSE) {
  dt <- data.table::fread(path, data.table = FALSE, check.names = FALSE, showProgress = FALSE)
  first <- dt[[1]]
  if (!is.numeric(first)) { rn <- as.character(first); dt <- dt[, -1, drop = FALSE] } else rn <- NULL
  num <- vapply(dt, is.numeric, logical(1))
  if (!all(num)) {
    bad <- names(dt)[!num][1:min(3, sum(!num))]
    stop("表格中除第一列外还有非数值列：", paste(bad, collapse = ", "), "。请只保留基因名和数值。")
  }
  m <- methods::as(as.matrix(dt), "CsparseMatrix")
  if (!is.null(rn)) rownames(m) <- rn
  if (transpose) m <- Matrix::t(m)
  if (is.null(rownames(m))) stop("没有找到基因名。第一列应为基因名，后续每列一个细胞。")
  list(counts = finalize_genes(m), meta = data.frame(row.names = colnames(m)), layer = "table")
}

# ---- 统一入口 -------------------------------------------------------------
detect_format <- function(path) {
  if (dir.exists(path)) return("10x_dir")
  p <- tolower(path)
  if (grepl("\\.h5ad$", p)) return("h5ad")
  if (grepl("\\.(h5|hdf5)$", p)) return("10x_h5")
  if (grepl("\\.rds$", p)) return("rds")
  if (grepl("\\.mtx(\\.gz)?$", p)) return("10x_dir")
  if (grepl("\\.(csv|tsv|txt)(\\.gz)?$", p)) return("table")
  "unknown"
}
read_expression <- function(path, format = "auto", layer = "auto", assay = "", transpose = FALSE) {
  fmt <- if (format == "auto") detect_format(path) else format
  if (fmt == "10x_dir" && !dir.exists(path)) path <- dirname(path)
  res <- switch(fmt,
    "10x_dir" = list(counts = read_10x_dir(path), meta = NULL, layer = "10x"),
    "10x_h5"  = list(counts = read_10x_h5(path), meta = NULL, layer = "10x_h5"),
    "h5ad"    = read_h5ad(path, layer),
    "rds"     = suppressMessages(suppressPackageStartupMessages(read_rds_object(path, assay))),
    "table"   = read_count_table(path, transpose),
    stop("无法判断文件格式：", path, "。支持 Seurat .rds、.h5ad、10x 三件套目录或 .h5、counts 的 csv/tsv/txt。"))
  if (is.null(res$meta)) res$meta <- data.frame(row.names = colnames(res$counts))
  res$format <- fmt
  res
}

# ---- 外部注释表与细胞对齐 -------------------------------------------------
norm_barcode <- function(x) {
  y <- sub("[-.][0-9]+$", "", x)
  y <- sub("^.*[@:#|]", "", y)
  y <- sub("^.*_(?=[A-Za-z0-9]{10,}$)", "", y, perl = TRUE)
  y
}
join_meta <- function(cells, meta_df, cell_col = "") {
  cand <- if (nzchar(cell_col)) cell_col else names(meta_df)
  best <- NULL
  for (cn in c("__rownames__", cand)) {
    v <- if (cn == "__rownames__") rownames(meta_df) else as.character(meta_df[[cn]])
    if (is.null(v) || anyDuplicated(v) && cn != "__rownames__") next
    hit <- mean(cells %in% v)
    if (is.null(best) || hit > best$rate) best <- list(col = cn, rate = hit, how = "exact", key = v)
    if (hit < 0.9) {
      nv <- norm_barcode(v); nc <- norm_barcode(cells)
      if (!anyDuplicated(nv) && !anyDuplicated(nc)) {
        hit2 <- mean(nc %in% nv)
        if (hit2 > best$rate) best <- list(col = cn, rate = hit2, how = "normalized", key = nv, cells = nc)
      }
    }
  }
  if (is.null(best) || best$rate < 0.9) {
    stop(sprintf("注释表与表达矩阵的细胞名对不上，最好的一列只匹配 %.1f%% 的细胞。请检查细胞 ID 列，或用 --meta-cell-col 指定。", 100 * (best$rate %||% 0)))
  }
  key_cells <- if (best$how == "normalized") best$cells else cells
  idx <- match(key_cells, best$key)
  out <- meta_df[idx, , drop = FALSE]
  rownames(out) <- cells
  attr(out, "join") <- list(column = best$col, rate = best$rate, method = best$how)
  out
}
read_meta_table <- function(path) {
  sep <- if (grepl("\\.csv(\\.gz)?$", tolower(path))) "," else "\t"
  df <- data.table::fread(path, sep = sep, data.table = FALSE, check.names = FALSE, quote = "\"")
  df
}

# 表达矩阵所在文件夹里的注释表：能按细胞名与矩阵对上 90% 以上的 csv/tsv/txt。
# 返回 list(文件路径 = 与细胞对齐的 data.frame)，每个 data.frame 带 attr "join"。
find_annotation_files <- function(input, cells, exclude = character(0), max_mb = 200) {
  dir <- if (dir.exists(input)) input else dirname(input)
  fs <- list.files(dir, pattern = "\\.(csv|tsv|txt)(\\.gz)?$", ignore.case = TRUE, full.names = TRUE)
  fs <- fs[!grepl("^(barcodes|features|genes|matrix)\\.(tsv|txt|mtx)(\\.gz)?$", basename(fs), ignore.case = TRUE)]
  ex <- normalizePath(c(input, exclude), winslash = "/", mustWork = FALSE)
  fs <- fs[!normalizePath(fs, winslash = "/") %in% ex]
  fs <- fs[is.finite(file.info(fs)$size) & file.info(fs)$size < max_mb * 1e6]
  out <- list()
  for (f in fs) {
    hdr <- tryCatch(names(data.table::fread(f, nrows = 5, data.table = FALSE, check.names = FALSE)), error = function(e) NULL)
    if (is.null(hdr) || length(hdr) > 200) next
    md <- tryCatch(read_meta_table(f), error = function(e) NULL)
    if (is.null(md) || !nrow(md) || ncol(md) < 1) next
    jm <- tryCatch(join_meta(cells, md), error = function(e) NULL)
    if (is.null(jm)) next
    j <- attr(jm, "join")
    keep <- setdiff(names(jm), j$column)
    if (!length(keep)) next
    jm <- jm[, keep, drop = FALSE]; attr(jm, "join") <- j
    out[[normalizePath(f, winslash = "/")]] <- jm
  }
  out
}
