# lib_sources.R — 公共单细胞数据源：CELLxGENE、TISCH2、GEO 的检索与下载。

# ---- CELLxGENE Discover ---------------------------------------------------
CXG_API <- "https://api.cellxgene.cziscience.com/curation/v1/datasets?visibility=PUBLIC"
cxg_index <- function(refresh_days = 7) {
  f <- file.path(cache_dir(), "cellxgene_datasets.json")
  if (!file.exists(f) || difftime(Sys.time(), file.mtime(f), units = "days") > refresh_days) {
    say("正在获取 CELLxGENE 数据集列表（约 10 MB，缓存 7 天）")
    unlink(f); http_download(CXG_API, f)
  }
  d <- jsonlite::read_json(f, simplifyVector = FALSE)
  lab <- function(x) paste(unique(vapply(x %||% list(), function(o) o$label %||% "", "")), collapse = "; ")
  rows <- lapply(d, function(x) {
    h5 <- Filter(function(a) identical(a$filetype, "H5AD"), x$assets %||% list())
    data.frame(dataset_id = x$dataset_id, title = x$title %||% "", collection = x$collection_name %||% "",
               cell_count = as.numeric(x$cell_count %||% NA), organism = lab(x$organism), disease = lab(x$disease),
               tissue = lab(x$tissue), assay = lab(x$assay), n_cell_types = length(x$cell_type %||% list()),
               h5ad_url = if (length(h5)) h5[[1]]$url else NA_character_,
               h5ad_mb = if (length(h5)) round(as.numeric(h5[[1]]$filesize) / 1024^2) else NA_real_,
               doi = x$collection_doi %||% "", stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
cxg_search <- function(terms, tissue = character(0), max_cells = Inf, n = 30) {
  idx <- cxg_index()
  idx <- idx[grepl("Homo sapiens", idx$organism) & !is.na(idx$h5ad_url), ]
  hit_d <- Reduce(`|`, lapply(terms, function(t) grepl(t, idx$disease, ignore.case = TRUE)), FALSE)
  hit_t <- Reduce(`|`, lapply(terms, function(t) grepl(t, paste(idx$title, idx$collection), ignore.case = TRUE)), FALSE)
  keep <- hit_d | hit_t
  if (length(tissue)) keep <- keep & Reduce(`|`, lapply(tissue, function(t) grepl(t, idx$tissue, ignore.case = TRUE)), FALSE)
  keep <- keep & idx$cell_count <= max_cells
  out <- idx[keep, ]
  out$match_in <- ifelse(hit_d[keep], "disease", "title")
  out <- out[order(out$match_in != "disease", -out$cell_count), ]
  head(out, n)
}
cxg_fetch <- function(dataset_id, outdir) {
  idx <- cxg_index()
  r <- idx[idx$dataset_id == dataset_id, ]
  if (!nrow(r)) stop("CELLxGENE 中没有这个 dataset_id：", dataset_id)
  dest <- file.path(outdir, paste0("cellxgene_", dataset_id, ".h5ad"))
  say("下载 CELLxGENE 数据集 %s（%s，约 %s MB）", dataset_id, r$title, r$h5ad_mb)
  http_download(r$h5ad_url, dest)
  list(files = list(expression = dest), info = as.list(r))
}

# ---- TISCH2 ---------------------------------------------------------------
TISCH_BASES <- c("https://tisch.compbio.cn", "http://tisch.comp-genomics.org")
tisch_index <- function(refresh_days = 30) {
  f <- file.path(cache_dir(), "tisch2_gallery_ids.txt")
  if (!file.exists(f) || difftime(Sys.time(), file.mtime(f), units = "days") > refresh_days) {
    html <- NULL
    for (b in TISCH_BASES) { html <- tryCatch(http_text(paste0(b, "/gallery/"), tries = 2), error = function(e) NULL); if (!is.null(html)) break }
    if (is.null(html)) stop("无法访问 TISCH2 网站（tisch.compbio.cn）。可以在浏览器打开 https://tisch.compbio.cn/gallery/ 查看数据集名称。")
    ids <- unique(regmatches(html, gregexpr('value="[^"]+"\\s+name="dataset_checkbox_list"', html))[[1]])
    ids <- sub('^value="([^"]+)".*$', "\\1", ids)
    if (!length(ids)) ids <- unique(sub(".*/static/data/([^/]+)/.*", "\\1", regmatches(html, gregexpr("/static/data/[^/]+/", html))[[1]]))
    if (!length(ids)) stop("TISCH2 页面结构变了，没有解析出数据集名称。请在网页上找到数据集名称后用 --dataset 直接指定。")
    writeLines(ids, f)
  }
  readLines(f)
}
tisch_search <- function(terms) {
  ids <- tisch_index()
  keep <- Reduce(`|`, lapply(terms, function(t) grepl(t, ids, ignore.case = TRUE)), FALSE)
  data.frame(dataset = ids[keep], stringsAsFactors = FALSE)
}
tisch_fetch <- function(id, outdir) {
  files <- c(expression = paste0(id, "_expression.h5"), meta = paste0(id, "_CellMetainfo_table.tsv"))
  got <- list(); errs <- character(0)
  for (k in names(files)) {
    dest <- file.path(outdir, files[[k]])
    for (b in TISCH_BASES) {
      url <- sprintf("%s/static/data/%s/%s", b, id, files[[k]])
      ok <- tryCatch({ http_download(url, dest, tries = 2); TRUE }, error = function(e) { errs <<- c(errs, conditionMessage(e)); FALSE })
      if (ok) break
    }
    if (file.exists(dest)) got[[k]] <- dest
  }
  if (length(got) < 2) {
    stop("TISCH2 下载失败：", paste(unique(errs), collapse = " | "),
         "\n可以在浏览器打开 https://tisch.compbio.cn/dataset/", id,
         " 手动下载 ", files[["expression"]], " 和 ", files[["meta"]], "，再用 vko_data.R load --input 和 --meta 读入。")
  }
  list(files = got, info = list(dataset = id, source = "TISCH2"))
}

# ---- GEO ------------------------------------------------------------------
geo_series_dir <- function(gse) {
  num <- sub("^GSE", "", toupper(gse))
  stub <- if (nchar(num) > 3) paste0("GSE", substr(num, 1, nchar(num) - 3), "nnn") else "GSEnnn"
  sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s", stub, toupper(gse))
}
geo_list_suppl <- function(gse) {
  url <- paste0(geo_series_dir(gse), "/suppl/")
  html <- tryCatch(http_text(url), error = function(e) "")
  if (!nzchar(html)) return(data.frame(file = character(0), url = character(0), size = character(0)))
  rows <- regmatches(html, gregexpr('<a href="[^"/?][^"]*">[^<]+</a>\\s+[0-9-]+ [0-9:]+\\s+[0-9.]+[KMGT]?', html))[[1]]
  f <- sub('^<a href="([^"]+)".*$', "\\1", rows)
  sz <- sub("^.*\\s([0-9.]+[KMGT]?)$", "\\1", rows)
  data.frame(file = f, url = paste0(url, f), size = sz, stringsAsFactors = FALSE)
}
size_mb <- function(s) {
  u <- sub("^[0-9.]+", "", s); v <- as.numeric(sub("[KMGT]$", "", s))
  v * c(K = 1 / 1024, M = 1, G = 1024, T = 1024^2)[ifelse(nzchar(u), u, "K")] / ifelse(nzchar(u), 1, 1024)
}
geo_sample_table <- function(gse) {
  url <- sprintf("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=gsm&form=text&view=brief", toupper(gse))
  txt <- tryCatch(strsplit(http_text(url), "\r?\n")[[1]], error = function(e) character(0))
  if (!length(txt)) return(NULL)
  starts <- grep("^\\^SAMPLE = ", txt)
  rows <- lapply(seq_along(starts), function(i) {
    blk <- txt[starts[i]:(if (i < length(starts)) starts[i + 1] - 1 else length(txt))]
    get <- function(key) sub(paste0("^!Sample_", key, " = "), "", grep(paste0("^!Sample_", key, " = "), blk, value = TRUE))
    ch <- get("characteristics_ch1")
    data.frame(geo_sample = sub("^\\^SAMPLE = ", "", blk[1]), geo_title = paste(get("title"), collapse = " "),
               geo_source = paste(get("source_name_ch1"), collapse = " "),
               geo_characteristics = paste(ch, collapse = " | "), stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}
geo_search <- function(terms, n = 30) {
  q <- sprintf("(%s) AND (single cell[All Fields] OR scRNA-seq[All Fields] OR single-cell[All Fields]) AND \"Homo sapiens\"[Organism] AND gse[ETYP]",
               paste(sprintf("\"%s\"[All Fields]", terms), collapse = " OR "))
  es <- jsonlite::fromJSON(http_text(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&retmode=json&retmax=",
                                            n, "&term=", curl::curl_escape(q))))
  ids <- es$esearchresult$idlist
  if (!length(ids)) return(data.frame())
  sm <- jsonlite::fromJSON(http_text(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&retmode=json&id=",
                                            paste(ids, collapse = ","))), simplifyVector = FALSE)$result
  rows <- lapply(ids, function(i) { r <- sm[[i]]; data.frame(gse = paste0("GSE", r$gse %||% ""), title = r$title %||% "",
    n_samples = as.integer(r$n_samples %||% NA), platform = paste0("GPL", r$gpl %||% ""), year = substr(r$pdat %||% "", 1, 4),
    type = r$gdstype %||% "", stringsAsFactors = FALSE) })
  do.call(rbind, rows)
}

# GEO 补充文件分类：表达矩阵、注释表、需要解包的 RAW.tar
classify_geo_file <- function(f) {
  p <- tolower(f)
  if (grepl("_raw\\.tar$", p)) return("raw_tar")
  if (grepl("\\.h5ad(\\.gz)?$", p)) return("h5ad")
  if (grepl("\\.rds(\\.gz)?$", p)) return("rds")
  if (grepl("\\.h5$", p)) return("10x_h5")
  if (grepl("matrix\\.mtx(\\.gz)?$", p)) return("mtx")
  if (grepl("(features|genes|barcodes)\\.tsv(\\.gz)?$", p)) return("mtx_part")
  if (grepl("(meta|annot|celltype|cell_type|cluster|barcode.*info)", p) && grepl("\\.(csv|tsv|txt)(\\.gz)?$", p)) return("meta_table")
  if (grepl("(count|umi|expr|matrix|raw)", p) && grepl("\\.(csv|tsv|txt)(\\.gz)?$", p)) return("count_table")
  if (grepl("\\.(csv|tsv|txt)(\\.gz)?$", p)) return("table_other")
  "other"
}
gunzip_if_needed <- function(path) {
  if (!grepl("\\.gz$", path) || grepl("\\.(mtx|tsv|csv|txt)\\.gz$", tolower(path))) return(path)
  out <- sub("\\.gz$", "", path)
  if (!file.exists(out)) { need_pkgs("R.utils"); R.utils::gunzip(path, out, remove = FALSE) }
  out
}
# 从解包后的目录按样本拼出表达矩阵；样本前缀取文件名中的 GSM 编号
assemble_geo_dir <- function(dir) {
  f <- list.files(dir, recursive = TRUE, full.names = TRUE)
  gsm <- ifelse(grepl("GSM[0-9]+", basename(f)), sub("^.*?(GSM[0-9]+).*$", "\\1", basename(f)), "S")
  parts <- list(); used <- character(0)
  for (s in unique(gsm)) {
    fs <- f[gsm == s]; cls <- vapply(basename(fs), classify_geo_file, "")
    m <- NULL
    if (any(cls == "mtx")) {
      tmp <- file.path(tempdir(), paste0("tenx_", s)); dir.create(tmp, showWarnings = FALSE)
      for (x in fs[cls %in% c("mtx", "mtx_part")]) {
        nm <- basename(x)
        nm <- sub("^.*(matrix\\.mtx|features\\.tsv|genes\\.tsv|barcodes\\.tsv)", "\\1", nm, ignore.case = TRUE)
        file.copy(x, file.path(tmp, nm), overwrite = TRUE)
      }
      m <- tryCatch(read_10x_dir(tmp), error = function(e) { say("  %s 的 10x 文件读取失败: %s", s, conditionMessage(e)); NULL })
      used <- c(used, fs[cls %in% c("mtx", "mtx_part")])
    } else if (any(cls == "10x_h5")) {
      m <- tryCatch(read_10x_h5(fs[cls == "10x_h5"][1]), error = function(e) NULL); used <- c(used, fs[cls == "10x_h5"][1])
    } else if (any(cls %in% c("count_table", "table_other"))) {
      x <- fs[cls %in% c("count_table", "table_other")][1]
      m <- tryCatch(read_count_table(x)$counts, error = function(e) NULL); used <- c(used, x)
    }
    if (!is.null(m)) { colnames(m) <- paste0(s, "_", colnames(m)); parts[[s]] <- m }
  }
  if (!length(parts)) return(NULL)
  genes <- Reduce(union, lapply(parts, rownames))
  pad <- function(p) { if (identical(rownames(p), genes)) return(p)
    q <- Matrix::sparseMatrix(i = match(rownames(p), genes)[Matrix::summary(p)$i], j = Matrix::summary(p)$j,
                              x = Matrix::summary(p)$x, dims = c(length(genes), ncol(p)), dimnames = list(genes, colnames(p))); q }
  m <- do.call(cbind, lapply(parts, pad))
  meta <- data.frame(row.names = colnames(m), geo_sample = rep(names(parts), vapply(parts, ncol, 1L)))
  list(counts = methods::as(m, "dgCMatrix"), meta = meta, files_used = used, n_samples = length(parts))
}
geo_fetch <- function(gse, outdir, files = character(0), max_total_mb = 5000, confirm = FALSE) {
  lst <- geo_list_suppl(gse)
  if (!nrow(lst)) stop("没有列出 ", gse, " 的补充文件，可能编号有误或 NCBI 暂时不可用。")
  lst$class <- vapply(lst$file, classify_geo_file, "")
  lst$mb <- round(vapply(lst$size, size_mb, 1), 1)
  write_tsv(lst, file.path(outdir, paste0(gse, "_suppl_files.tsv")))
  pick <- if (length(files)) lst[lst$file %in% files, ] else {
    pri <- c("h5ad", "rds", "raw_tar", "10x_h5", "mtx", "count_table")
    hit <- NULL
    for (k in pri) { if (any(lst$class == k)) { hit <- lst[lst$class == k, ]; break } }
    if (!is.null(hit) && hit$class[1] == "mtx") hit <- lst[lst$class %in% c("mtx", "mtx_part"), ]
    rbind(hit, lst[lst$class == "meta_table", ])
  }
  if (is.null(pick) || !nrow(pick)) stop("没有找到可自动识别的表达矩阵文件。文件清单已写入 ", file.path(outdir, paste0(gse, "_suppl_files.tsv")), "，请让用户挑选后用 --files 指定。")
  tot <- sum(pick$mb, na.rm = TRUE)
  if (tot > max_total_mb && !confirm) {
    gate_user("准备下载 %s 的 %d 个文件，共约 %.0f MB：%s。数据较大，确认后加 --confirm-download 重跑。",
              gse, nrow(pick), tot, paste(pick$file, collapse = ", "))
  }
  got <- character(0)
  for (i in seq_len(nrow(pick))) {
    dest <- file.path(outdir, pick$file[i])
    say("下载 %s（%s）", pick$file[i], pick$size[i])
    http_download(pick$url[i], dest)
    got <- c(got, dest)
  }
  samples <- tryCatch(geo_sample_table(gse), error = function(e) NULL)
  if (!is.null(samples)) write_tsv(samples, file.path(outdir, paste0(gse, "_samples.tsv")))
  list(files = got, picked = pick, samples = samples, info = list(dataset = gse, source = "GEO"))
}
geo_load <- function(fetched, outdir) {
  pick <- fetched$picked; files <- fetched$files
  cls <- pick$class[match(basename(files), pick$file)]
  meta_files <- files[cls == "meta_table"]
  main <- files[cls != "meta_table"]
  res <- NULL
  if (any(cls == "raw_tar")) {
    ex <- file.path(outdir, "raw_extracted"); dir.create(ex, showWarnings = FALSE)
    utils::untar(main[cls[cls != "meta_table"] == "raw_tar"][1], exdir = ex)
    res <- assemble_geo_dir(ex)
    if (is.null(res)) stop("RAW.tar 解包后没有识别出表达矩阵文件。")
  } else if (any(cls %in% c("mtx", "mtx_part"))) {
    res <- assemble_geo_dir(outdir)
  } else {
    x <- gunzip_if_needed(main[1])
    r <- read_expression(x)
    res <- list(counts = r$counts, meta = r$meta, files_used = x, n_samples = NA)
  }
  if (!is.null(fetched$samples) && "geo_sample" %in% names(res$meta)) {
    s <- fetched$samples[match(res$meta$geo_sample, fetched$samples$geo_sample), ]
    res$meta <- cbind(res$meta, s[, setdiff(names(s), "geo_sample"), drop = FALSE])
  }
  res$meta_files <- meta_files
  res
}
