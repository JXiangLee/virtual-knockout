#!/usr/bin/env Rscript
# vko_start.R — 一键流程第一步：读入表达矩阵、解析靶基因、整理细胞注释方案，然后请用户选一次
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_start.R --input 表达矩阵路径 --target 基因名 [--palette 配色] [--project 结果目录] [--disease 疾病名]
                      [--suggest | --no-suggest] [--resolution 0.8] [--layer auto] [--assay RNA] [--transpose] [--accept-noncounts]
  --input 可以是 Seurat .rds、.h5ad、10x 三件套所在文件夹或 .h5、counts 的 csv/tsv/txt。
  与表达矩阵放在同一文件夹、能按细胞名对上的 csv/tsv/txt 会作为用户自己的注释文件读入。
  结果目录默认建在表达矩阵旁边，名为 VKO_<基因>_<日期>。
  数据里没有细胞类型注释时自动给出注释建议；--suggest 强制给建议，--no-suggest 不给。
  数据不是原始 counts 时不会自动接受，列在待确认事项里，用户同意后由 vko_go.R --accept-noncounts 记录。
  正常结束时以退出码 7 停下，列出注释方案、细胞类型和分组，等用户选一次后运行 vko_go.R。"
opt <- parse_args(list(input = "", target = "", palette = "", project = "", disease = "", suggest = FALSE, no_suggest = FALSE,
                       resolution = "0.8", layer = "auto", assay = "", transpose = FALSE, accept_noncounts = FALSE), usage)
gate(opt)
need_pkgs(c("Matrix", "data.table", "jsonlite"))
quiet_lib("Matrix")
source_lib("lib_io.R")
if (!nzchar(opt$input)) die(2, "请用 --input 给出表达矩阵的路径")
if (!nzchar(opt$target)) die(2, "请用 --target 给出靶基因")
if (!file.exists(opt$input)) die(2, "找不到 %s", opt$input)
input <- normalizePath(opt$input, winslash = "/")
project <- if (nzchar(opt$project)) opt$project else
  file.path(dirname(input), sprintf("VKO_%s_%s", safe_name(opt$target), format(Sys.Date(), "%Y%m%d")))
if (!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)", project)) project <- file.path(getwd(), project)
project <- normalizePath(project, winslash = "/", mustWork = FALSE)
if (nzchar(opt$palette)) {
  need_pkgs("ggplot2"); source_lib("lib_plot.R")
  tryCatch(parse_palette(opt$palette), error = function(e) die(2, "配色无法识别：%s。可用 default、npg、lancet、nejm、jco、aaas，或 1 到 6 个 #RRGGBB 颜色。", conditionMessage(e)))
}
say("结果目录：%s", project)

# ---- 1. 读入 ------------------------------------------------------------------
say("== 1/3 读入表达矩阵 ==")
la <- c("load", "--project", project, "--target", opt$target, "--input", input, "--layer", opt$layer)
if (nzchar(opt$palette)) la <- c(la, "--palette", opt$palette)
if (nzchar(opt$disease)) la <- c(la, "--disease", opt$disease)
if (nzchar(opt$assay)) la <- c(la, "--assay", opt$assay)
if (isTRUE(opt$transpose)) la <- c(la, "--transpose")
if (isTRUE(opt$accept_noncounts)) la <- c(la, "--accept-noncounts")
load_log <- tempfile("vko_load_", fileext = ".log")
rc <- run_script("vko_data.R", la, log = load_log)
st <- if (file.exists(file.path(project, "vko_state.json"))) read_state(project) else NULL
# 非 counts 数据：load 以退出码 7 停下，但数据已经存好。这里继续整理方案，把确认放到用户唯一的一次选择里
pending_noncounts <- rc == 7 && !is.null(st) && identical(st$stage, "loaded") && !identical(st$value_scale$type, "counts") && !isTRUE(st$noncounts_accepted)
if (rc != 0 && !pending_noncounts) { cat(readLines(load_log, warn = FALSE), sep = "\n"); quit(save = "no", status = rc) }
lines <- readLines(load_log, warn = FALSE)
cat(lines[!grepl("^(下一步|AGENT NOTE|用户同意继续时运行)", lines) & !(pending_noncounts & grepl("^\\[需要确认\\]|^继续使用会有|^[0-9]\\. |^最好的做法", lines))], sep = "\n")
invisible(ensure_dir(file.path(project, "logs")))
warn <- if (pending_noncounts) noncount_message(st$value_scale) else character(0)

# ---- 2. 用户自己的注释文件 ------------------------------------------------------
meta_f <- file.path(project, "input", "meta.tsv")
meta <- data.table::fread(meta_f, data.table = FALSE, sep = "\t", quote = "", colClasses = "character")
af <- find_annotation_files(input, meta$vko_cell, exclude = project)
ann_files <- list()
for (f in names(af)) {
  jm <- af[[f]]; j <- attr(jm, "join")
  stem <- safe_name(sub("\\.(csv|tsv|txt)(\\.gz)?$", "", basename(f), ignore.case = TRUE))
  new <- paste0(stem, "__", safe_name(names(jm)))
  for (k in seq_along(new)) meta[[new[k]]] <- as.character(jm[[k]])
  ann_files[[basename(f)]] <- list(path = f, columns = as.list(stats::setNames(names(jm), new)), join_column = j$column, match_rate = round(j$rate, 4))
  say("找到注释文件 %s：按列 %s 对上 %.1f%% 的细胞，读入 %d 列", basename(f), j$column, 100 * j$rate, length(new))
}
if (length(ann_files)) data.table::fwrite(meta, meta_f, sep = "\t", quote = FALSE, na = "NA")
rc <- run_script("vko_data.R", c("inspect", "--project", project), log = file.path(project, "logs", "inspect.log"))

# ---- 3. 注释建议 ----------------------------------------------------------------
sug_ok <- FALSE
mc0_f <- file.path(project, "input", "meta_columns.tsv")
has_ct <- length(ann_files) > 0 || (file.exists(mc0_f) && any(data.table::fread(mc0_f, data.table = FALSE, sep = "\t", quote = "")$kind == "celltype_like"))
do_suggest <- !isTRUE(opt$no_suggest) && (isTRUE(opt$suggest) || !has_ct)
if (!do_suggest && !isTRUE(opt$no_suggest)) say("== 2/3 数据已有细胞类型注释，不另做注释建议（需要时加 --suggest）==")
if (do_suggest) {
  say("== 2/3 生成细胞注释建议（SingleR + Human Primary Cell Atlas，MSigDB C8 标记基因集核对）==")
  rc <- run_script("vko_annotate.R", c("suggest", "--project", project, "--resolution", opt$resolution))
  sug_ok <- rc == 0
  if (!sug_ok) say("[提示] 注释建议没有生成（退出码 %d），只能用数据自带或用户提供的注释，或用全部细胞", rc)
}

# ---- 4. 整理可选方案 -------------------------------------------------------------
say("== 3/3 整理可选的注释、细胞类型和分组 ==")
meta <- data.table::fread(meta_f, data.table = FALSE, sep = "\t", quote = "", colClasses = "character")
counts <- readRDS(file.path(project, "input", "expression.rds"))
pos <- as.numeric(counts[st$target, meta$vko_cell] > 0)
mc_f <- file.path(project, "input", "meta_columns.tsv")
mc <- if (file.exists(mc_f)) data.table::fread(mc_f, data.table = FALSE, sep = "\t", quote = "") else data.frame(column = character(0), kind = character(0))
file_cols <- unlist(lapply(ann_files, function(a) names(a$columns)), use.names = FALSE)
file_orig <- unlist(lapply(ann_files, function(a) unlist(a$columns)), use.names = TRUE)
names(file_orig) <- file_cols
# 用户文件里的列按原列名判断是细胞类型还是疾病分组（与 inspect 的规则一致）
cond_re <- "disease|condition|group|status|diagnos|treat|tissue_type|sample_type|case|control|state|response"
fk <- mc$column %in% file_cols
if (any(fk)) mc$kind[fk] <- ifelse(grepl(cond_re, file_orig[mc$column[fk]], ignore.case = TRUE), "condition_like", "celltype_like")
is_internal <- function(x) grepl("^vko_", x)
ct_cols <- c(if ("vko_suggested" %in% names(meta)) "vko_suggested",
             mc$column[mc$kind == "celltype_like" & !is_internal(mc$column) & !mc$column %in% file_cols],
             intersect(mc$column[mc$kind == "celltype_like"], file_cols))
cond_cols <- mc$column[mc$kind == "condition_like" & !is_internal(mc$column)]
col_kind <- function(cn) if (cn == "vko_suggested") "suggested" else if (cn %in% file_cols) "user_file" else "dataset"
col_desc <- function(cn) {
  k <- col_kind(cn)
  if (k == "suggested") return("本 skill 的注释建议（SingleR + HPCA，MSigDB C8 核对）")
  if (k == "user_file") { fn <- names(ann_files)[vapply(ann_files, function(a) cn %in% names(a$columns), TRUE)][1]
                          return(sprintf("用户文件 %s 的 %s 列", fn, ann_files[[fn]]$columns[[cn]])) }
  sprintf("数据自带的 %s 列", cn)
}
status_of <- function(n, d) ifelse(n < 200 | d < 0.01, "不能运行", ifelse(n < 500 | d < 0.05, "可运行但有提示", "可运行"))
rows <- list()
for (cn in ct_cols) {
  v <- meta[[cn]]; ok <- !is.na(v) & nzchar(v) & v != "NA"
  tb <- sort(table(v[ok]), decreasing = TRUE)
  det <- vapply(names(tb), function(x) mean(pos[ok & v == x]), 1)
  rows[[cn]] <- data.frame(option = col_kind(cn), column = cn, source = col_desc(cn), value = names(tb), n_cells = as.integer(tb),
                           target_detection = round(det, 4), status = status_of(as.integer(tb), det), stringsAsFactors = FALSE)
}
opts <- if (length(rows)) do.call(rbind, rows) else NULL
adir <- ensure_dir(file.path(project, "annotation"))
if (!is.null(opts)) write_tsv(opts, file.path(adir, "options.tsv"))
crows <- list()
for (cn in cond_cols) {
  v <- meta[[cn]]; tb <- sort(table(v[!is.na(v) & nzchar(v)]), decreasing = TRUE)
  crows[[cn]] <- data.frame(column = cn, value = names(tb), n_cells = as.integer(tb), stringsAsFactors = FALSE)
}
conds <- if (length(crows)) do.call(rbind, crows) else NULL
if (!is.null(conds)) write_tsv(conds, file.path(adir, "group_options.tsv"))

cat(sprintf("\n靶基因 %s，%d 个细胞，全部细胞中检出率 %.1f%%。\n", st$target, length(pos), 100 * mean(pos)))
if (pending_noncounts) {
  cat("\n[需要确认] 数据不是原始 counts，用户同意后才能运行：\n")
  for (w in warn) cat("  ", w, "\n", sep = "")
}
if (!length(ann_files)) cat("矩阵所在文件夹里没有找到能对上细胞名的注释文件。\n")
if (is.null(opts)) {
  cat("\n没有可用的细胞类型注释。可以把注释文件放进矩阵所在文件夹后重跑本命令，或者用全部细胞（--annotation ALL）。\n")
} else {
  for (cn in ct_cols) {
    d <- opts[opts$column == cn, ]
    cat(sprintf("\n[注释方案] --annotation %s  （%s）\n", cn, d$source[1]))
    show <- head(d[, c("value", "n_cells", "target_detection", "status")], 25)
    show$target_detection <- sprintf("%.1f%%", 100 * show$target_detection)
    names(show) <- c("细胞类型", "细胞数", "靶基因检出率", "状态")
    print(show, row.names = FALSE, right = FALSE)
    if (nrow(d) > 25) cat(sprintf("  另有 %d 个取值，见 annotation/options.tsv\n", nrow(d) - 25))
  }
  if (sug_ok) cat(sprintf("\n注释建议的逐聚类依据和来源：%s 与 %s\n", file.path(adir, "annotation_suggestions.csv"), file.path(adir, "annotation_sources.txt")))
}
if (!is.null(conds)) {
  cat("\n[可用的分组列] 用于疾病组与正常组分别运行再比较，可以不用\n")
  for (cn in cond_cols) { d <- conds[conds$column == cn, ]; cat(sprintf("  %s: %s\n", cn, paste(sprintf("%s(%d)", head(d$value, 12), head(d$n_cells, 12)), collapse = "; "))) }
}
update_state(project, stage = "awaiting_choice", input_path = input, annotation_files = ann_files,
             palette = if (nzchar(opt$palette)) opt$palette else (st$palette %||% ""), noncount_warning = warn,
             noncounts_pending = pending_noncounts)
log_line(project, "start: %d annotation options, %d condition columns, %d annotation files", length(ct_cols), length(cond_cols), length(ann_files))
go <- sprintf("Rscript \"%s\" --project \"%s\" --annotation 列名 --celltypes \"细胞类型1;细胞类型2\"", script_path("vko_go.R"), project)
cat("\nAGENT NOTE: 在一条消息里请用户一次选定以下几项，不要分多轮问：",
    if (pending_noncounts) "0) 先把上面“需要确认”的非 counts 风险原样转告用户，问是否同意继续，同意时 vko_go.R 加 --accept-noncounts，不同意就停下，帮用户找原始 counts；" else "",
    "1) 用哪套注释，即上面的某个 --annotation 列名",
    if ("vko_suggested" %in% ct_cols) "；注释建议列 vko_suggested 只是建议，要说明它来自 SingleR + Human Primary Cell Atlas 并经 MSigDB C8 核对" else "",
    if (is.null(opts)) "；没有任何注释时可用 ALL 表示全部细胞，但要说明细胞类型混杂时网络主要反映细胞类型差异" else "", "；",
    "2) 选哪个或哪几个细胞类型，多选时每个单独运行，状态为“不能运行”的不要选，选了“可运行但有提示”的要说明细胞偏少或检出率偏低会让网络不稳定，用户同意时 vko_go.R 加 --accept-warnings；",
    "3) 是否按某个分组列把疾病组和正常组分开运行再比较，要的话问清哪些取值算疾病、哪些算正常；",
    if (nzchar(opt$palette)) "" else "4) 配色，可用 default、npg、lancet、nejm、jco、aaas，或给 1 到 6 个 #RRGGBB 颜色；",
    "用户说明自己的注释文件时，提醒他放进表达矩阵所在文件夹后重跑 vko_start.R。",
    sprintf("得到答复后运行：%s [--condition-col 列名 --disease-values \"a;b\" --normal-values \"c\"] [--palette 配色]%s。", go, if (pending_noncounts) " [--accept-noncounts]" else ""),
    "全程预计每个细胞类型每个分组约 6 分钟（2000 个基因、两核）。\n", sep = "")
quit(save = "no", status = 7)
