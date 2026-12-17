# common.R — 各脚本共用的工具函数：参数解析、依赖安装、环境提示、授权入口、项目状态。
# 由各脚本在开头 source()，不要单独运行。

VKO_VERSION <- "1.0.0"
VKO_PRODUCT <- "virtual-knockout"
VKO_UA <- sprintf("virtual-knockout/%s (R %s)", VKO_VERSION, getRversion())
VKO_MIN_R <- "4.6.0"

# ---- 定位 skill 根目录 ---------------------------------------------------
.vko_main_script <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(f[1], winslash = "/", mustWork = FALSE) else NA_character_
}
SKILL_DIR <- local({
  p <- .vko_main_script()
  if (is.na(p)) normalizePath(getwd(), winslash = "/") else dirname(dirname(p))
})
script_path <- function(name) file.path(SKILL_DIR, "scripts", name)
ref_path <- function(name) file.path(SKILL_DIR, "references", name)
asset_path <- function(name) file.path(SKILL_DIR, "assets", name)

# ---- 退出码 ---------------------------------------------------------------
# 0 成功 / 2 参数错误 / 3 授权无效 / 4 缺依赖 / 5 网络或数据错误 / 6 无结果 / 7 需要用户确认
die <- function(code, fmt, ...) {
  message("[错误] ", sprintf(fmt, ...))
  quit(save = "no", status = code)
}
say <- function(fmt, ...) message(sprintf(fmt, ...))
gate_user <- function(fmt, ...) {
  message("[需要确认] ", sprintf(fmt, ...))
  message("AGENT NOTE: 把上面的内容原样转告用户，等用户明确同意后再按提示的参数重跑。不要替用户做决定。")
  quit(save = "no", status = 7)
}

# ---- 参数解析 -------------------------------------------------------------
# spec: 默认值列表。逻辑型默认值视为开关参数（--flag）。参数名中的 - 等同于 _。
parse_args <- function(spec, usage = "", args = commandArgs(trailingOnly = TRUE)) {
  spec$license <- spec$license %||% ""
  spec$help <- FALSE
  out <- spec
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("-h", "--help")) { out$help <- TRUE; i <- i + 1; next }
    if (!startsWith(a, "--")) die(2, "无法识别的参数: %s\n%s", a, usage)
    kv <- sub("^--", "", a)
    val <- NULL
    if (grepl("=", kv, fixed = TRUE)) {
      val <- sub("^[^=]*=", "", kv)
      kv <- sub("=.*$", "", kv)
    }
    key <- gsub("-", "_", kv)
    if (!key %in% names(spec)) die(2, "未知参数: --%s\n%s", kv, usage)
    if (is.logical(spec[[key]])) {
      out[[key]] <- if (is.null(val)) TRUE else tolower(val) %in% c("true", "1", "yes", "y")
      i <- i + 1
    } else {
      if (is.null(val)) {
        if (i + 1 > length(args)) die(2, "参数 --%s 缺少取值\n%s", kv, usage)
        val <- args[i + 1]
        i <- i + 2
      } else {
        i <- i + 1
      }
      out[[key]] <- val
    }
  }
  if (isTRUE(out$help)) { cat(usage, "\n"); quit(save = "no", status = 0) }
  out
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
split_list <- function(x, sep = "[,;]") {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, sep)))
  v[nzchar(v)]
}
as_int <- function(x, name) {
  v <- suppressWarnings(as.integer(x))
  if (is.na(v)) die(2, "参数 --%s 需要整数，收到 %s", name, x)
  v
}
as_num <- function(x, name) {
  v <- suppressWarnings(as.numeric(x))
  if (is.na(v)) die(2, "参数 --%s 需要数字，收到 %s", name, x)
  v
}

# ---- 依赖：缺什么自动装什么 ----------------------------------------------
BIOC_PKGS <- c("fgsea", "org.Hs.eg.db", "AnnotationDbi", "SingleR", "celldex", "SummarizedExperiment")
has_pkg <- function(p) requireNamespace(p, quietly = TRUE)
set_repos <- function(mirror = Sys.getenv("VKO_MIRROR")) {
  if (!nzchar(mirror)) {
    tz <- tryCatch(Sys.timezone(), error = function(e) NA_character_)
    mirror <- if (isTRUE(tz %in% c("Asia/Shanghai", "Asia/Chongqing", "Asia/Harbin", "Asia/Urumqi", "PRC"))) "cn" else "cran"
  }
  if (identical(mirror, "cn")) {
    options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"),
            BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
  } else {
    r <- getOption("repos")
    if (is.null(r) || is.na(r["CRAN"]) || r["CRAN"] %in% c("@CRAN@", "")) options(repos = c(CRAN = "https://cloud.r-project.org"))
  }
  invisible(mirror)
}
writable_lib <- function() {
  lib <- .libPaths()[1]
  if (file.access(lib, 2) == 0) return(lib)
  lib <- path.expand(Sys.getenv("R_LIBS_USER"))
  if (!nzchar(lib)) lib <- file.path(path.expand("~"), "R", "library")
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
  lib
}
install_pkgs <- function(pkgs, mirror = Sys.getenv("VKO_MIRROR")) {
  m <- set_repos(mirror)
  lib <- writable_lib()
  bioc <- intersect(pkgs, BIOC_PKGS)
  cran <- setdiff(pkgs, BIOC_PKGS)
  if (length(bioc) && !has_pkg("BiocManager")) cran <- c(cran, "BiocManager")
  say("[依赖] 正在安装 R 包: %s（%s，安装到 %s，首次约需 2 到 15 分钟）",
      paste(pkgs, collapse = ", "), if (m == "cn") "清华镜像" else "CRAN 官方源", lib)
  if (length(cran)) utils::install.packages(cran, lib = lib, quiet = TRUE)
  if (length(bioc)) BiocManager::install(bioc, ask = FALSE, update = FALSE, lib = lib, quiet = TRUE)
  invisible(pkgs[!vapply(pkgs, has_pkg, logical(1))])
}
need_pkgs <- function(pkgs) {
  miss <- pkgs[!vapply(pkgs, has_pkg, logical(1))]
  if (!length(miss)) return(invisible(TRUE))
  if (Sys.getenv("VKO_NO_AUTO_INSTALL") %in% c("1", "true", "TRUE")) {
    die(4, "缺少 R 包: %s\n请运行: Rscript \"%s\" --install", paste(miss, collapse = ", "), script_path("check_env.R"))
  }
  still <- tryCatch(install_pkgs(miss), error = function(e) { say("[依赖] 安装出错: %s", conditionMessage(e)); miss })
  if (length(still)) {
    die(4, "这些 R 包没有装上: %s\n请看 references/troubleshooting.md 的「R 包安装」一节，或运行: Rscript \"%s\" --install",
        paste(still, collapse = ", "), script_path("check_env.R"))
  }
  say("[依赖] 安装完成")
  invisible(TRUE)
}
quiet_lib <- function(pkgs) for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))

# ---- 运行环境提示 ---------------------------------------------------------
r_version_note <- function() {
  if (getRversion() >= VKO_MIN_R) return(character(0))
  arm_mac <- identical(Sys.info()[["sysname"]], "Darwin") && grepl("arm64|aarch64", R.version$platform)
  c(sprintf("当前 R 版本 %s，低于推荐的 %s。", getRversion(), VKO_MIN_R),
    if (arm_mac) "Apple 芯片 Mac 上 R 4.5 及更早版本的 CRAN 二进制包停在 scTenifoldKnk 1.1 和 scTenifoldNet 1.4，缺少本 skill 依赖的种子参数和噪声阈值修正，需要升级 R 或自行从源码编译。"
    else "旧版 R 可能拿不到 scTenifoldKnk 2.0.0 的二进制包，届时需要从源码编译。",
    "升级方法：到 https://cloud.r-project.org 下载最新版 R 安装，装好后重新运行 check_env.R。")
}
total_mem_gb <- function() {
  sys <- Sys.info()[["sysname"]]
  v <- tryCatch({
    if (sys == "Darwin") as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3
    else if (sys == "Windows") {
      o <- system("wmic ComputerSystem get TotalPhysicalMemory /value", intern = TRUE, ignore.stderr = TRUE)
      o <- o[grepl("=", o)]
      if (length(o)) as.numeric(sub(".*=", "", o[1])) / 1024^3 else {
        o <- system2("powershell", c("-NoProfile", "-Command", "(Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory"), stdout = TRUE)
        as.numeric(o[1]) / 1024^3
      }
    } else as.numeric(sub("^MemTotal:\\s+(\\d+).*", "\\1", grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE))) / 1024^2
  }, error = function(e) NA_real_, warning = function(w) NA_real_)
  if (length(v) != 1 || !is.finite(v)) NA_real_ else round(v, 1)
}
env_warnings <- function() {
  w <- r_version_note()
  m <- total_mem_gb()
  if (is.finite(m) && m < 15.5) w <- c(w, sprintf("本机内存约 %.0f GB，低于推荐的 16 GB。基因数会自动限制，但大数据集读入时仍可能内存不足。", m))
  w
}
print_env_warnings <- function() {
  w <- env_warnings()
  if (length(w)) for (x in w) say("[环境提示] %s", x)
  invisible(w)
}

# ---- 授权 -----------------------------------------------------------------
source(file.path(SKILL_DIR, "scripts", "license.R"), encoding = "UTF-8")
LICENSE_INFO <- NULL
gate <- function(opt) {
  LICENSE_INFO <<- require_license(opt$license)
  invisible(LICENSE_INFO)
}

# ---- 路径与文件 -----------------------------------------------------------
cache_dir <- function() {
  d <- Sys.getenv("VKO_CACHE_DIR", file.path(path.expand("~"), ".virtual-knockout", "cache"))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  d
}
# 调用同目录下的另一个脚本，返回退出码。log 给出文件路径时把输出写进文件
rscript_bin <- function() file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
run_script <- function(name, args = character(0), log = NULL) {
  q <- function(x) shQuote(x, type = if (.Platform$OS.type == "windows") "cmd" else "sh")
  out <- if (is.null(log)) "" else log
  status <- system2(rscript_bin(), c(q(script_path(name)), vapply(as.character(args), q, "")), stdout = out, stderr = out)
  if (is.null(status) || is.na(status)) 0L else as.integer(status)
}
ensure_dir <- function(d) { dir.create(d, recursive = TRUE, showWarnings = FALSE); normalizePath(d, winslash = "/") }
safe_name <- function(x) { y <- gsub("[^A-Za-z0-9_.-]+", "_", x); y <- gsub("^_+|_+$", "", y); ifelse(nzchar(y), y, "unnamed") }
proj_file <- function(project, ...) file.path(project, ...)
write_tsv <- function(x, path) data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "NA")
write_csv <- function(x, path) data.table::fwrite(x, path, bom = TRUE, na = "NA")

# ---- 项目状态 -------------------------------------------------------------
state_path <- function(project) file.path(project, "vko_state.json")
read_state <- function(project) {
  f <- state_path(project)
  if (!file.exists(f)) die(2, "项目目录 %s 里没有 vko_state.json。先运行 vko_data.R load 建立项目。", project)
  jsonlite::read_json(f, simplifyVector = TRUE)
}
write_state <- function(project, st) {
  st$updated_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  st$tool <- list(name = VKO_PRODUCT, version = VKO_VERSION, r = as.character(getRversion()))
  if (!is.null(LICENSE_INFO)) st$licensed_to <- LICENSE_INFO$id
  jsonlite::write_json(st, state_path(project), auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
  invisible(st)
}
update_state <- function(project, ...) {
  st <- if (file.exists(state_path(project))) read_state(project) else list()
  kv <- list(...)
  for (k in names(kv)) st[[k]] <- kv[[k]]
  write_state(project, st)
}
log_line <- function(project, fmt, ...) {
  d <- ensure_dir(file.path(project, "logs"))
  cat(sprintf("%s  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(fmt, ...)),
      file = file.path(d, "vko.log"), append = TRUE)
}

# ---- 网络 -----------------------------------------------------------------
.vko_handle <- function(timeout = 0) {
  h <- curl::new_handle(useragent = VKO_UA, connecttimeout = 30, followlocation = TRUE,
                        low_speed_time = 180, low_speed_limit = 50)
  if (timeout > 0) curl::handle_setopt(h, timeout = timeout)
  h
}
http_download <- function(url, dest, tries = 4, quiet = TRUE) {
  if (file.exists(dest) && file.size(dest) > 0) return(invisible(dest))
  tmp <- paste0(dest, ".part")
  for (k in seq_len(tries)) {
    ok <- tryCatch({
      curl::curl_download(url, tmp, handle = .vko_handle(), quiet = quiet)
      file.rename(tmp, dest)
      TRUE
    }, error = function(e) {
      say("  下载失败 (%d/%d): %s", k, tries, conditionMessage(e))
      FALSE
    })
    if (ok) return(invisible(dest))
    if (k < tries) Sys.sleep(min(30, 2^k))
  }
  unlink(tmp)
  stop(sprintf("无法下载: %s", url))
}
http_text <- function(url, tries = 4, timeout = 120) {
  for (k in seq_len(tries)) {
    res <- tryCatch(curl::curl_fetch_memory(url, handle = .vko_handle(timeout)), error = function(e) e)
    if (!inherits(res, "error") && res$status_code < 400) return(rawToChar(res$content))
    why <- if (inherits(res, "error")) conditionMessage(res) else paste("HTTP", res$status_code)
    say("  请求失败 (%d/%d): %s", k, tries, why)
    if (!inherits(res, "error") && res$status_code %in% c(400, 404)) break
    if (k < tries) Sys.sleep(min(30, 2^k))
  }
  stop(sprintf("请求失败: %s", url))
}

# ---- 加载其余库 -----------------------------------------------------------
source_lib <- function(...) for (f in c(...)) source(script_path(f), encoding = "UTF-8")
