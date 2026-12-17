#!/usr/bin/env Rscript
# vko_go.R — 一键流程第二步：按用户的选择切子集、跑敲除、出图和报告
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_go.R --project DIR --annotation 列名|ALL --celltypes \"A;B\"
                   [--condition-col 列名 --disease-values \"a;b\" --normal-values \"c\"]
                   [--palette 配色] [--report-lang zh|en] [--max-minutes N] [--ncores N] [--accept-noncounts] [--accept-warnings]
                   [--n-seeds 1] [--n-genes 2000] [--n-controls 100]
  --annotation 取 vko_start.R 列出的列名；ALL 表示不分细胞类型，全部细胞作为一个群体。
  中途因 --max-minutes 停下时，重跑同一条命令会从已完成的部分继续。"
opt <- parse_args(list(project = "", annotation = "", celltypes = "", condition_col = "", disease_values = "", normal_values = "",
                       palette = "", report_lang = "zh", max_minutes = "0", ncores = "", n_seeds = "1", n_genes = "2000",
                       n_controls = "100", accept_noncounts = FALSE, accept_warnings = FALSE), usage)
gate(opt)
need_pkgs(c("data.table", "jsonlite"))
if (!nzchar(opt$project) || !dir.exists(opt$project)) die(2, "请用 --project 给出 vko_start.R 建立的结果目录")
project <- normalizePath(opt$project, winslash = "/")
st <- read_state(project)
if (is.null(st$target)) die(2, "这个目录还没有读入数据，请先运行 vko_start.R")
if (!identical(st$value_scale$type, "counts") && !isTRUE(st$noncounts_accepted)) {
  if (isTRUE(opt$accept_noncounts)) {
    update_state(project, noncounts_accepted = TRUE, noncounts_pending = FALSE)
    say("已记录：用户确认在非 counts 数据上继续（数据类型 %s）。报告会注明这一点。", st$value_scale$type)
    st <- read_state(project)
  } else {
    source_lib("lib_io.R")
    gate_user("%s\n用户同意继续时，在同一条 vko_go.R 命令后加 --accept-noncounts 重跑。", paste(noncount_message(st$value_scale), collapse = "\n"))
  }
}
if (!nzchar(opt$annotation)) die(2, "请用 --annotation 给出注释列名（vko_start.R 列出的方案），或 ALL")
meta_f <- file.path(project, "input", "meta.tsv")
meta <- data.table::fread(meta_f, data.table = FALSE, sep = "\t", quote = "", colClasses = "character")

col <- opt$annotation
cts <- opt$celltypes
if (toupper(col) == "ALL") {
  col <- "vko_all"
  if (!col %in% names(meta)) { meta$vko_all <- "all_cells"; data.table::fwrite(meta, meta_f, sep = "\t", quote = FALSE, na = "NA") }
  cts <- "all_cells"
}
if (!col %in% names(meta)) die(2, "注释列 %s 不在数据里。可选的列见 vko_start.R 的输出或 annotation/options.tsv", col)
if (!nzchar(cts)) die(2, "请用 --celltypes 给出要分析的细胞类型，多个用分号分隔")

# 记录用的是哪套注释，报告里写明来源
af <- st$annotation_files %||% list()
fhit <- names(af)[vapply(af, function(a) col %in% names(a$columns), TRUE)]
choice <- if (col == "vko_suggested") { list(kind = "suggested", column = col)
} else if (col == "vko_all") { list(kind = "all_cells", column = col)
} else if (length(fhit)) { list(kind = "user_file", column = col, file = fhit[1], file_column = af[[fhit[1]]]$columns[[col]])
} else list(kind = "dataset", column = col)
pal <- if (nzchar(opt$palette)) opt$palette else (st$palette %||% "")
update_state(project, annotation_choice = choice, palette = pal)

# ---- 切子集与运行前检查（与上次相同时跳过） ------------------------------------------
pa <- c("--project", project, "--celltype-col", col, "--celltypes", cts, "--n-seeds", opt$n_seeds, "--n-genes", opt$n_genes,
        "--n-controls", opt$n_controls)
if (nzchar(opt$condition_col)) pa <- c(pa, "--condition-col", opt$condition_col, "--disease-values", opt$disease_values, "--normal-values", opt$normal_values)
pf <- file.path(project, "plan.json")
same_plan <- FALSE
if (file.exists(pf)) {
  pl <- jsonlite::read_json(pf, simplifyVector = TRUE)
  same_plan <- identical(pl$celltype_col, col) && setequal(unlist(pl$celltypes), split_list(cts, ";")) &&
    identical(pl$condition$column %||% "", opt$condition_col) &&
    setequal(unlist(pl$condition$disease %||% character(0)), split_list(opt$disease_values, ";")) &&
    setequal(unlist(pl$condition$normal %||% character(0)), split_list(opt$normal_values, ";")) &&
    identical(as.integer(pl$params$n_seeds), as.integer(opt$n_seeds)) && identical(as.integer(pl$params$n_genes), as.integer(opt$n_genes)) &&
    identical(as.integer(pl$params$n_controls), as.integer(opt$n_controls))
}
if (same_plan) say("== 1/3 子集与上次相同，沿用 plan.json ==") else {
  say("== 1/3 切出子集，选基因和对照 ==")
  rc <- run_script("vko_plan.R", pa)
  if (rc != 0) quit(save = "no", status = rc)
}

# 运行前检查有提示（细胞偏少或靶基因检出率偏低）时，先请用户决定
chk_f <- file.path(project, "input", "subset_checks.tsv")
if (file.exists(chk_f) && !isTRUE(opt$accept_warnings)) {
  chk <- data.table::fread(chk_f, data.table = FALSE, sep = "\t", quote = "")
  w <- chk[chk$status == "warn", , drop = FALSE]
  if (nrow(w)) {
    gate_user("运行前检查有提示：\n%s\n这些子集仍可运行，但网络会较不稳定。用户同意继续时，在同一条 vko_go.R 命令后加 --accept-warnings 重跑；不同意时换细胞类型或去掉分组。",
              paste(sprintf("  %s %s：%d 个细胞，靶基因检出率 %.1f%%。%s", w$celltype, w$group, w$n_cells, 100 * w$target_detection, w$note), collapse = "\n"))
  }
}

# ---- 敲除 ---------------------------------------------------------------------
say("== 2/3 虚拟敲除 ==")
ra <- c("--project", project, "--max-minutes", opt$max_minutes)
if (nzchar(opt$ncores)) ra <- c(ra, "--ncores", opt$ncores)
rc <- run_script("vko_run.R", ra)
if (rc != 0) quit(save = "no", status = rc)
st2 <- read_state(project)
if (!identical(st2$stage, "run_complete")) {
  say("敲除还没有全部完成（%s）。重跑同一条 vko_go.R 命令会从已完成的部分继续。", st2$stage %||% "")
  cat("AGENT NOTE: 用完全相同的参数再运行一次 vko_go.R，直到出现报告路径。\n")
  quit(save = "no", status = 0)
}

# ---- 统计、作图、报告 ---------------------------------------------------------------
say("== 3/3 统计、作图和报告 ==")
aa <- c("--project", project, "--report-lang", opt$report_lang)
if (nzchar(pal)) aa <- c(aa, "--palette", pal)
rc <- run_script("vko_analyze.R", aa)
quit(save = "no", status = rc)
