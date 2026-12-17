#!/usr/bin/env Rscript
# check_env.R — 检查 R 版本、内存、依赖包和数据源连通性；可选自动安装缺失包
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript check_env.R                     检查 R 版本、内存和依赖包
  Rscript check_env.R --install           安装缺失的包（中国时区默认清华镜像）
  Rscript check_env.R --install --mirror cran   指定 CRAN 官方源
  Rscript check_env.R --net               额外检查 CELLxGENE、TISCH2、NCBI GEO、MSigDB 是否能连上"
opt <- parse_args(list(install = FALSE, mirror = "", net = FALSE), usage)

core <- c("Matrix", "matrixStats", "data.table", "jsonlite", "curl", "openssl", "MASS", "RSpectra", "scTenifoldNet", "scTenifoldKnk",
          "ggplot2", "ggrepel", "igraph", "systemfonts")
io <- c("hdf5r", "SeuratObject", "R.utils")
extra <- c("Seurat", "uwot", "irlba", "msigdbr", "fgsea", "AnnotationDbi", "org.Hs.eg.db", "SingleR", "celldex")
all <- c(core, io, extra)
cat(sprintf("R 版本 %s，平台 %s\n", getRversion(), R.version$platform))
for (x in r_version_note()) cat("  [提示]", x, "\n")
m <- total_mem_gb()
cat(sprintf("内存 %s GB%s\n", ifelse(is.finite(m), m, "未知"), if (is.finite(m) && m < 15.5) "，低于推荐的 16 GB" else ""))
if (opt$install) {
  miss <- all[!vapply(all, has_pkg, logical(1))]
  if (length(miss)) {
    still <- tryCatch(install_pkgs(miss, opt$mirror), error = function(e) { cat("安装出错:", conditionMessage(e), "\n"); miss })
    if (length(still)) cat("仍未装上:", paste(still, collapse = ", "), "\n")
  }
}
cat("依赖包:\n")
for (p in all) cat(sprintf("  %-14s %s\n", p, if (has_pkg(p)) paste("OK", as.character(utils::packageVersion(p))) else "缺失"))
ok_ver <- TRUE
if (has_pkg("scTenifoldKnk") && utils::compareVersion(as.character(utils::packageVersion("scTenifoldKnk")), "1.1.5") < 0) {
  cat("  [警告] scTenifoldKnk 版本低于 1.1.5，缺少种子参数和噪声阈值修正，请升级到 2.0.0\n"); ok_ver <- FALSE }
if (has_pkg("scTenifoldNet") && utils::compareVersion(as.character(utils::packageVersion("scTenifoldNet")), "1.4.3") < 0) {
  cat("  [警告] scTenifoldNet 版本低于 1.4.3，网络构建慢且缺少修正，请升级\n"); ok_ver <- FALSE }
cat("用途: hdf5r 读 h5/h5ad，SeuratObject 读 Seurat rds，Seurat、SingleR、celldex 用于给出细胞注释建议，uwot 和 irlba 在数据没有自带坐标时计算 UMAP，msigdbr 和 fgsea 做 GO/KEGG 和标记基因集。\n")
if (has_pkg("systemfonts")) {
  source(script_path("lib_report.R"), encoding = "UTF-8")
  f <- find_cjk_font()
  cat(sprintf("中文报告字体: %s\n", if (is.na(f)) "未找到，报告会改用英文" else f))
}
if (opt$net) {
  if (!has_pkg("curl")) cat("未安装 curl 包，跳过网络检查\n") else {
    targets <- c("CELLxGENE API" = "https://api.cellxgene.cziscience.com/curation/v1/collections?visibility=PUBLIC",
                 "TISCH2" = "https://tisch.compbio.cn/gallery/",
                 "NCBI GEO" = "https://ftp.ncbi.nlm.nih.gov/geo/",
                 "MSigDB (Zenodo)" = "https://zenodo.org/")
    cat("网络连通性:\n")
    for (n in names(targets)) {
      h <- curl::new_handle(useragent = VKO_UA, connecttimeout = 15, timeout = 30, nobody = TRUE, followlocation = TRUE)
      r <- tryCatch(curl::curl_fetch_memory(targets[[n]], handle = h), error = function(e) e)
      ok <- !inherits(r, "error") && r$status_code < 400
      cat(sprintf("  %-18s %s\n", n, if (ok) "OK" else paste("失败:", if (inherits(r, "error")) conditionMessage(r) else r$status_code)))
    }
  }
}
miss_core <- c(core, io)[!vapply(c(core, io), has_pkg, logical(1))]
if (length(miss_core) || !ok_ver) {
  cat(sprintf("\n仍缺少或版本过旧: %s\n运行 Rscript \"%s\" --install\n", paste(miss_core, collapse = ", "), script_path("check_env.R")))
  quit(save = "no", status = 4)
}
cat("\n环境检查通过。\n")
