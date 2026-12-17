#!/usr/bin/env Rscript
# vko_run.R — 执行虚拟敲除：每个子集、每个种子建一次 WT 网络，在同一网络上敲除靶基因和全部对照
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript vko_run.R --project DIR [--subset NAME] [--ncores 2] [--max-minutes 0]
  --subset       只跑某个子集（名称见 plan.json），默认全部
  --ncores       线程数，默认为 CPU 核数减 1（最多 8）
  --max-minutes  到时间后在完成当前种子时停下，便于分段运行；0 表示不限
  已完成的种子会自动跳过，中断后重跑同一命令即可继续。"
opt <- parse_args(list(project = "", subset = "", ncores = "", max_minutes = "0"), usage)
gate(opt)
need_pkgs(c("Matrix", "data.table", "jsonlite", "scTenifoldNet", "scTenifoldKnk", "matrixStats"))
quiet_lib(c("Matrix"))
source_lib("lib_knockout.R")
if (!nzchar(opt$project)) die(2, "请用 --project 指定项目目录")
project <- normalizePath(opt$project, winslash = "/")
st <- read_state(project)
pf <- file.path(project, "plan.json")
if (!file.exists(pf)) die(2, "没有 plan.json，请先运行 vko_plan.R")
plan <- jsonlite::read_json(pf, simplifyVector = FALSE)
P <- plan$params
v_knk <- as.character(utils::packageVersion("scTenifoldKnk")); v_net <- as.character(utils::packageVersion("scTenifoldNet"))
if (utils::compareVersion(v_knk, "1.1.5") < 0 || utils::compareVersion(v_net, "1.4.3") < 0) {
  die(4, "scTenifoldKnk %s / scTenifoldNet %s 版本过旧。需要 scTenifoldKnk >= 1.1.5（推荐 2.0.0）和 scTenifoldNet >= 1.4.3，旧版缺少种子参数和噪声阈值修正。%s",
      v_knk, v_net, paste(r_version_note(), collapse = ""))
}
ncores <- if (nzchar(opt$ncores)) as_int(opt$ncores, "ncores") else max(1L, min(8L, parallel::detectCores() - 1L))
Sys.setenv(OMP_NUM_THREADS = ncores, OPENBLAS_NUM_THREADS = ncores, VECLIB_MAXIMUM_THREADS = ncores, MKL_NUM_THREADS = ncores)
max_min <- as_num(opt$max_minutes, "max-minutes")
t_start <- Sys.time()
subs <- plan$subsets
if (nzchar(opt$subset)) subs <- Filter(function(s) s$name == opt$subset, subs)
if (!length(subs)) die(2, "plan.json 里没有子集 %s", opt$subset)
target <- plan$target
seeds <- unlist(plan$seeds)
say("scTenifoldKnk %s，scTenifoldNet %s，线程 %d。%d 个子集，种子 %s。", v_knk, v_net, ncores, length(subs), paste(seeds, collapse = ","))
update_state(project, stage = "running", run = list(scTenifoldKnk = v_knk, scTenifoldNet = v_net, ncores = ncores))

# 已有的种子结果只在与当前计划一致时复用（同一批敲除基因、同一组网络基因、同样的网络参数）
seed_ok <- function(f, kos, genes) {
  r <- tryCatch(readRDS(f), error = function(e) NULL)
  if (is.null(r) || is.null(r$Z)) return(FALSE)
  same_p <- all(vapply(c("nnet", "ncells", "ncomp"), function(k) isTRUE(all.equal(as.numeric(r$params[[k]]), as.numeric(P[[k]]))), TRUE))
  same_p && setequal(rownames(r$Z), kos) && setequal(colnames(r$Z), genes)
}

for (s in subs) {
  rdir <- ensure_dir(file.path(project, "runs", s$name))
  counts <- readRDS(file.path(project, s$counts_file))
  ctl <- data.table::fread(file.path(project, s$controls_file), data.table = FALSE)
  kos <- intersect(ctl$gene, rownames(counts))
  kos <- c(target, setdiff(kos, target))
  dfile <- file.path(rdir, "direction.rds")
  if (file.exists(dfile) && !setequal(names(readRDS(dfile)), rownames(counts))) unlink(dfile)
  if (!file.exists(dfile)) {
    dd <- tryCatch(suppressWarnings(scTenifoldKnk::knockoutDirection(counts, gKO = list(target), genes = rownames(counts), t = 5)),
                   error = function(e) { say("  方向预测失败：%s", conditionMessage(e)); NULL })
    if (!is.null(dd)) saveRDS(stats::setNames(as.numeric(dd[1, ]), colnames(dd)), dfile)
  }
  for (sd in seeds) {
    f <- file.path(rdir, sprintf("seed%d.rds", sd))
    if (file.exists(f)) {
      if (seed_ok(f, kos, rownames(counts))) { say("[%s] 种子 %d 已完成，跳过", s$name, sd); next }
      say("[%s] 种子 %d 的已有结果与当前计划不一致（基因、对照或网络参数不同），重新计算", s$name, sd)
    }
    if (max_min > 0 && as.numeric(difftime(Sys.time(), t_start, units = "mins")) > max_min) {
      say("已运行 %.0f 分钟，按 --max-minutes 停下。重跑同一命令继续。", max_min)
      update_state(project, stage = "running_paused")
      quit(save = "no", status = 0)
    }
    t0 <- Sys.time()
    say("[%s] 种子 %d：建 WT 网络（%d 个基因，%d 个细胞，%d 个子网络）", s$name, sd, nrow(counts), ncol(counts), P$nnet)
    WT <- suppressMessages(vko_build_wt(counts, seed = sd, nNet = P$nnet, nCells = P$ncells, nComp = P$ncomp, nCores = ncores))
    tw <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    genes <- rownames(WT)
    Z <- matrix(NA_real_, length(kos), length(genes), dimnames = list(kos, genes))
    D <- Z; Q <- Z; NL <- stats::setNames(rep(NA_real_, length(kos)), kos)
    t1 <- Sys.time()
    for (i in seq_along(kos)) {
      g <- kos[i]
      dr <- tryCatch(suppressMessages(vko_knockout_on_wt(WT, g, seed = sd, nCores = ncores)), error = function(e) NULL)
      if (!is.null(dr)) { Z[g, dr$gene] <- dr$Z; D[g, dr$gene] <- dr$distance; Q[g, dr$gene] <- dr$p.adj; NL[g] <- attr(dr, "noise_level") }
      if (i == 1 || i %% 20 == 0 || i == length(kos)) {
        per <- as.numeric(difftime(Sys.time(), t1, units = "secs")) / i
        say("  敲除 %d/%d，预计本种子还需 %.1f 分钟", i, length(kos), per * (length(kos) - i) / 60)
      }
    }
    WTs <- WT; storage.mode(WTs) <- "double"; WTs <- round(WTs, 5)
    saveRDS(list(Z = Z, D = D, P = Q, noise = NL, target = target, seed = sd, wt_seconds = tw,
                 ko_seconds = as.numeric(difftime(Sys.time(), t1, units = "secs")),
                 hub = vko_hub_percentile(WT), target_out = WT[target, ], params = P),
            f)
    saveRDS(methods::as(WTs, "CsparseMatrix"), file.path(rdir, sprintf("WT_seed%d.rds", sd)))
    log_line(project, "run %s seed %d: WT %.0fs, %d KOs %.0fs", s$name, sd, tw, length(kos), as.numeric(difftime(Sys.time(), t1, units = "secs")))
    say("[%s] 种子 %d 完成，用时 %.1f 分钟", s$name, sd, as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }
}
done <- all(vapply(plan$subsets, function(s) all(file.exists(file.path(project, "runs", s$name, sprintf("seed%d.rds", seeds)))), logical(1)))
update_state(project, stage = if (done) "run_complete" else "running_partial")
if (done) say("全部敲除完成。下一步: Rscript \"%s\" --project \"%s\"", script_path("vko_analyze.R"), project) else
  say("所选子集已完成，其余子集尚未运行。")
