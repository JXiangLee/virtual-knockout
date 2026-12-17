#!/usr/bin/env Rscript
# vko_plan.R — 按用户选定的细胞类型和分组切出子集，选基因面板和对照基因，做运行前检查
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_plan.R --project DIR --celltype-col COL --celltypes \"A;B\"
                     [--condition-col COL --disease-values \"x;y\" --normal-values \"z\"]
                     [--n-controls 100] [--n-seeds 1] [--n-genes 2000] [--nnet 10] [--ncells 500] [--ncomp 3]
                     [--min-cells 200] [--min-detection 0.01]
  每个选中的细胞类型单独建网络；给了分组时，疾病组和正常组各自单独运行，之后再比较。
  多个取值用分号分隔（取值里本身含逗号时也安全）。"
opt <- parse_args(list(project = "", celltype_col = "", celltypes = "", condition_col = "", disease_values = "",
                       normal_values = "", n_controls = "100", n_seeds = "1", n_genes = "2000", nnet = "10",
                       ncells = "500", ncomp = "3", min_cells = "200", min_detection = "0.01", seed_base = "1"), usage)
gate(opt)
need_pkgs(c("Matrix", "data.table", "jsonlite"))
quiet_lib("Matrix")
source_lib("lib_io.R", "lib_knockout.R")
if (!nzchar(opt$project)) die(2, "请用 --project 指定项目目录")
project <- normalizePath(opt$project, winslash = "/")
st <- read_state(project)
if (!isTRUE(st$noncounts_accepted)) {
  gate_user("数据不是原始 counts（%s），用户还没有确认继续。请先把 vko_data.R load 输出的风险说明告诉用户，用户同意后运行 vko_data.R accept-noncounts。",
            st$value_scale$type %||% "未知")
}
meta <- data.table::fread(file.path(project, "input", "meta.tsv"), data.table = FALSE, sep = "\t", quote = "", colClasses = "character")
if (!nzchar(opt$celltype_col) || !opt$celltype_col %in% names(meta)) die(2, "--celltype-col 不在 meta 里。可用列见 input/meta_columns.tsv")
cts <- split_list(opt$celltypes, ";")
if (!length(cts)) die(2, "请用 --celltypes 给出要分析的细胞类型取值，多个用分号分隔")
bad <- setdiff(cts, unique(meta[[opt$celltype_col]]))
if (length(bad)) die(2, "这些取值不在 %s 列里：%s", opt$celltype_col, paste(bad, collapse = ", "))
use_cond <- nzchar(opt$condition_col)
if (use_cond) {
  if (!opt$condition_col %in% names(meta)) die(2, "--condition-col 不在 meta 里")
  dv <- split_list(opt$disease_values, ";"); nv <- split_list(opt$normal_values, ";")
  if (!length(dv) || !length(nv)) die(2, "给了 --condition-col 时需要同时给 --disease-values 和 --normal-values")
  ov <- intersect(dv, nv); if (length(ov)) die(2, "这些取值同时出现在疾病组和正常组：%s", paste(ov, collapse = ", "))
  badc <- setdiff(c(dv, nv), unique(meta[[opt$condition_col]]))
  if (length(badc)) die(2, "这些取值不在 %s 列里：%s", opt$condition_col, paste(badc, collapse = ", "))
}
P <- list(n_controls = as_int(opt$n_controls, "n-controls"), n_seeds = as_int(opt$n_seeds, "n-seeds"),
          n_genes = as_int(opt$n_genes, "n-genes"), nnet = as_int(opt$nnet, "nnet"), ncells = as_int(opt$ncells, "ncells"),
          ncomp = as_int(opt$ncomp, "ncomp"), min_cells = as_int(opt$min_cells, "min-cells"),
          min_detection = as_num(opt$min_detection, "min-detection"), seed_base = as_int(opt$seed_base, "seed-base"))
if (P$n_controls < 20) die(2, "--n-controls 至少 20，推荐 100")
if (P$n_genes > 4000) say("[提示] 基因面板 %d 个，网络构建时间和内存随基因数平方增长；16 GB 内存建议不超过 3000。", P$n_genes)
mem <- total_mem_gb()
if (is.finite(mem) && P$n_genes > 3000 && mem < 31) die(2, "本机内存约 %.0f GB，--n-genes %d 可能导致内存不足，请降到 3000 以下", mem, P$n_genes)

counts <- readRDS(file.path(project, "input", "expression.rds"))
vs <- st$value_scale
if (vs$type != "counts") counts <- to_linear_scale(counts, vs)
target <- st$target
sdir <- ensure_dir(file.path(project, "input", "subsets"))
subsets <- list(); checks <- list()
for (ct in cts) {
  cells_ct <- meta$vko_cell[meta[[opt$celltype_col]] == ct]
  groups <- if (use_cond) {
    cv <- meta[[opt$condition_col]][match(cells_ct, meta$vko_cell)]
    list(disease = cells_ct[cv %in% dv], normal = cells_ct[cv %in% nv])
  } else list(all = cells_ct)
  union_cells <- unique(unlist(groups))
  if (!length(union_cells)) { checks[[ct]] <- data.frame(celltype = ct, group = "-", n_cells = 0, target_detection = NA, status = "fail", note = "没有细胞"); next }
  cu <- counts[, union_cells, drop = FALSE]
  cu <- cu[Matrix::rowSums(cu > 0) > 0, , drop = FALSE]
  if (!target %in% rownames(cu)) { checks[[ct]] <- data.frame(celltype = ct, group = "all", n_cells = length(union_cells), target_detection = 0, status = "fail", note = "靶基因在该细胞类型中完全未检出"); next }
  panel <- vko_hvg(cu, P$n_genes, force = target)
  ctl <- vko_select_controls(cu[panel, , drop = FALSE], target, P$n_controls, seed = P$seed_base)
  cname <- safe_name(ct)
  write_tsv(ctl, file.path(sdir, paste0(cname, "_controls.tsv")))
  for (gname in names(groups)) {
    cells <- groups[[gname]]
    n <- length(cells)
    det <- if (n) mean(counts[target, cells] > 0) else 0
    status <- "pass"; note <- character(0)
    if (n < P$min_cells) { status <- "fail"; note <- c(note, sprintf("细胞数 %d 少于 %d", n, P$min_cells)) }
    else if (n < 500) { status <- "warn"; note <- c(note, sprintf("细胞数 %d 少于 500，网络较不稳定", n)) }
    if (det < P$min_detection) { status <- "fail"; note <- c(note, sprintf("靶基因检出率 %.1f%% 低于 %.1f%%", 100 * det, 100 * P$min_detection)) }
    else if (det < 0.05) { if (status == "pass") status <- "warn"; note <- c(note, sprintf("靶基因检出率 %.1f%% 偏低，每个子网络中表达靶基因的细胞约 %.0f 个", 100 * det, det * P$ncells)) }
    if (n > 0 && n < P$ncells) note <- c(note, sprintf("细胞数少于每个子网络的抽样数 %d，抽样会重复使用细胞", P$ncells))
    sub_name <- paste0(cname, "__", gname)
    checks[[sub_name]] <- data.frame(celltype = ct, group = gname, n_cells = n, target_detection = round(det, 4),
                                     status = status, note = paste(note, collapse = "；"))
    if (status == "fail") next
    m <- counts[panel, cells, drop = FALSE]
    keep_cells <- Matrix::colSums(m) > 0
    m <- methods::as(m[, keep_cells, drop = FALSE], "dgCMatrix")
    saveRDS(m, file.path(sdir, paste0(sub_name, ".rds")))
    subsets[[sub_name]] <- list(name = sub_name, celltype = ct, group = gname, n_cells = ncol(m), n_genes = nrow(m),
                                target_detection = round(det, 4), status = status,
                                counts_file = file.path("input", "subsets", paste0(sub_name, ".rds")),
                                controls_file = file.path("input", "subsets", paste0(cname, "_controls.tsv")))
  }
}
chk <- do.call(rbind, checks)
write_tsv(chk, file.path(project, "input", "subset_checks.tsv"))
print(chk, row.names = FALSE, right = FALSE)
if (!length(subsets)) die(6, "没有一个子集通过检查，原因见上表。可以换细胞类型、合并相近的细胞类型，或换一个靶基因检出率更高的数据集。")

# 运行时间粗估（以云端两核测试机实测为基准；Apple 芯片 Mac 通常更快）
t_seed <- function(ng) { g <- ng / 2000; P$nnet * 5 * g^2 * (P$ncells / 500) + 40 * g^2 + (1 + P$n_controls) * 4 * g^2.5 }
total_min <- sum(vapply(subsets, function(x) t_seed(x$n_genes), 1)) * P$n_seeds / 60
plan <- list(created_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), target = target, params = P,
             celltype_col = opt$celltype_col, celltypes = cts,
             condition = if (use_cond) list(column = opt$condition_col, disease = dv, normal = nv) else NULL,
             seeds = P$seed_base + seq_len(P$n_seeds) - 1L, subsets = unname(subsets),
             estimated_minutes = round(total_min))
jsonlite::write_json(plan, file.path(project, "plan.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
update_state(project, stage = "planned", plan_file = "plan.json")
log_line(project, "plan: %d subsets, %d seeds, %d controls, est %.0f min", length(subsets), P$n_seeds, P$n_controls, total_min)
say("\n共 %d 个子集，每个子集 %d 个种子，每个种子 1 个靶基因加 %d 个对照基因的敲除。", length(subsets), P$n_seeds, P$n_controls)
say("预计耗时约 %.0f 分钟（按两核测试机估算，配置更好的电脑会更快）。中途中断后重跑 vko_run.R 会从已完成的种子继续。", total_min)
if (P$n_seeds == 1) say("使用 1 个种子，与 scTenifoldKnk 默认一致。换种子后具体基因可能变化；需要更稳定的排序时可用 --n-seeds 增加种子数，耗时按种子数成倍增加。")
say("下一步: Rscript \"%s\" --project \"%s\"", script_path("vko_run.R"), project)
if (any(chk$status == "warn")) cat("AGENT NOTE: 有子集处于 warn 状态，把 note 一栏的原因转告用户，由用户决定是否继续。\n")
