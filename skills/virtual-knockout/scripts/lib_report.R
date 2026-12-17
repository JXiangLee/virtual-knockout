# lib_report.R — 生成 PDF 结果报告（A4，cairo_pdf，中文报告使用系统中文字体）

CJK_FONTS <- c("PingFang SC", "Hiragino Sans GB", "Heiti SC", "STHeiti", "Songti SC", "Microsoft YaHei", "SimHei",
               "DengXian", "SimSun", "Noto Sans CJK SC", "Noto Sans SC", "Source Han Sans SC", "Source Han Sans CN",
               "WenQuanYi Micro Hei", "WenQuanYi Zen Hei", "Arial Unicode MS")
find_cjk_font <- function() {
  fams <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) character(0))
  hit <- CJK_FONTS[CJK_FONTS %in% fams]
  if (length(hit)) hit[1] else NA_character_
}

# ---- 版面工具 -------------------------------------------------------------
.rp <- new.env()
rp_init <- function(file, family) {
  .rp$W <- 8.27; .rp$H <- 11.69; .rp$mx <- 0.8; .rp$top <- 0.8; .rp$bottom <- 0.8
  .rp$family <- family; .rp$page <- 0
  grDevices::cairo_pdf(file, width = .rp$W, height = .rp$H, family = family, onefile = TRUE)
  rp_new_page()
}
rp_new_page <- function() {
  grid::grid.newpage(); .rp$page <- .rp$page + 1; .rp$y <- .rp$H - .rp$top
  grid::grid.text(as.character(.rp$page), x = grid::unit(.rp$W / 2, "inches"), y = grid::unit(0.45, "inches"),
                  gp = grid::gpar(fontsize = 8, col = "grey50", fontfamily = .rp$family))
}
rp_need <- function(h) if (.rp$y - h < .rp$bottom) rp_new_page()
str_w <- function(s, size) grid::convertWidth(grid::stringWidth(s), "inches", valueOnly = TRUE) * size / grid::get.gpar("fontsize")$fontsize
wrap_line <- function(txt, width, size, family) {
  grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = size, fontfamily = family))); on.exit(grid::popViewport())
  tok <- regmatches(txt, gregexpr("[A-Za-z0-9_.,;:%()/+\\-<>=']+\\s*|\\s+|.", txt, perl = TRUE))[[1]]
  lines <- character(0); cur <- ""
  for (t in tok) {
    cand <- paste0(cur, t)
    punct <- grepl("^[，。、；：！？）」』%]", t)
    if (nzchar(cur) && !punct && grid::convertWidth(grid::stringWidth(cand), "inches", valueOnly = TRUE) > width) {
      lines <- c(lines, sub("\\s+$", "", cur)); cur <- sub("^\\s+", "", t)
    } else cur <- cand
  }
  c(lines, cur)
}
rp_text <- function(txt, size = 10, bold = FALSE, col = "black", gap = 0.08, indent = 0) {
  lh <- size / 72 * 1.55
  for (para in txt) {
    lines <- wrap_line(para, .rp$W - 2 * .rp$mx - indent, size, .rp$family)
    for (ln in lines) {
      rp_need(lh)
      grid::grid.text(ln, x = grid::unit(.rp$mx + indent, "inches"), y = grid::unit(.rp$y, "inches"), just = c("left", "top"),
                      gp = grid::gpar(fontsize = size, fontface = if (bold) "bold" else "plain", col = col, fontfamily = .rp$family))
      .rp$y <- .rp$y - lh
    }
    .rp$y <- .rp$y - gap
  }
}
rp_heading <- function(txt, size = 13) { rp_need(0.6); .rp$y <- .rp$y - 0.1; rp_text(txt, size, bold = TRUE, gap = 0.1) }
rp_table <- function(df, size = 8, col_w = NULL) {
  df <- as.data.frame(lapply(df, as.character), stringsAsFactors = FALSE, check.names = FALSE)
  avail <- .rp$W - 2 * .rp$mx
  if (is.null(col_w)) {
    grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = size, fontfamily = .rp$family)))
    nat <- vapply(seq_along(df), function(j) max(grid::convertWidth(grid::stringWidth(c(names(df)[j], df[[j]])), "inches", valueOnly = TRUE)) + 0.15, 1)
    grid::popViewport()
    col_w <- nat * min(1, avail / sum(nat))
  }
  lh <- size / 72 * 1.5
  rp_need(lh * min(nrow(df) + 1, 4))
  draw_row <- function(vals, bold) {
    rp_need(lh)
    x <- .rp$mx
    for (j in seq_along(vals)) {
      v <- vals[j]
      grid::grid.text(v, x = grid::unit(x, "inches"), y = grid::unit(.rp$y, "inches"), just = c("left", "top"),
                      gp = grid::gpar(fontsize = size, fontface = if (bold) "bold" else "plain", fontfamily = .rp$family))
      x <- x + col_w[j]
    }
    .rp$y <- .rp$y - lh
  }
  draw_row(names(df), TRUE)
  grid::grid.lines(x = grid::unit(c(.rp$mx, .rp$W - .rp$mx), "inches"), y = grid::unit(.rp$y + lh * 0.15, "inches"), gp = grid::gpar(col = "grey60", lwd = 0.5))
  for (i in seq_len(nrow(df))) draw_row(unlist(df[i, ]), FALSE)
  .rp$y <- .rp$y - 0.1
}
rp_plot <- function(p, h = 4, w = NULL, caption = NULL) {
  if (is.null(p)) return(invisible())
  w <- w %||% (.rp$W - 2 * .rp$mx)
  rp_need(h + 0.5)
  vp <- grid::viewport(x = grid::unit(.rp$W / 2, "inches"), y = grid::unit(.rp$y - h / 2, "inches"),
                       width = grid::unit(w, "inches"), height = grid::unit(h, "inches"))
  suppressWarnings(print(p, vp = vp))
  .rp$y <- .rp$y - h - 0.05
  if (!is.null(caption)) rp_text(caption, size = 8.5, col = "grey25", gap = 0.15)
}

# ---- 文本模板 -------------------------------------------------------------
fmt_p <- function(p) if (is.na(p)) "NA" else if (p < 0.001) format(p, digits = 2, scientific = TRUE) else sprintf("%.3f", p)
group_zh <- function(g) switch(g, disease = "疾病组", normal = "正常组", "")
group_en <- function(g) switch(g, disease = " (disease group)", normal = " (normal group)", "")
gsea_sentence <- function(s, lang) {
  out <- character(0)
  for (nm in c("GSEA_GO_BP", "GSEA_KEGG")) {
    g <- s$gsea_top[[nm]]
    lab <- if (nm == "GSEA_GO_BP") (if (lang == "zh") "GO 生物过程" else "GO biological process") else "KEGG"
    if (is.null(g) || !length(g) || !NROW(g)) {
      out <- c(out, if (lang == "zh") sprintf("%s中没有 FDR 低于 0.05 的条目。", lab) else sprintf("No %s term reached FDR < 0.05.", lab))
    } else {
      g <- as.data.frame(g)
      up <- g[g$NES > 0, ]; nm3 <- head(up$name, 3)
      out <- c(out, if (lang == "zh") sprintf("%s中有 %d 个条目 FDR 低于 0.05%s", lab, nrow(g), if (length(nm3)) paste0("，正向富集排在前面的是 ", paste(nm3, collapse = "、"), "。") else "，均为负向富集。")
               else sprintf("%d %s terms reached FDR < 0.05%s", nrow(g), lab, if (length(nm3)) paste0("; top positive: ", paste(nm3, collapse = ", "), ".") else ", all negative."))
    }
  }
  paste(out, collapse = if (lang == "zh") "" else " ")
}
tier_name_zh <- function(t) if (isTRUE(t$main)) sprintf("主结论档 %s", t$label) else sprintf("探索档 %s", t$label)
tier_name_en <- function(t) if (isTRUE(t$main)) sprintf("main tier (%s)", t$label) else sprintf("exploratory tier (%s)", t$label)
# 某一档的运行层面比较
tier_runlevel_sentence <- function(t, n_controls, lang) {
  if (is.null(t$n_target) || is.na(t$n_target) || t$n_target == 0) return("")
  if (lang == "zh") {
    v <- if (!is.na(t$empirical_p) && t$empirical_p < 0.05) "命中数多于绝大多数随机对照。" else "命中数与随机对照相当，不能看作靶基因特有的扰动。"
    sprintf("%d 个对照基因当作伪靶基因时，有 %d 个得到的基因数不少于靶基因，经验 p 为 %s，%s", n_controls, t$n_controls_ge, fmt_p(t$empirical_p), v)
  } else {
    v <- if (!is.na(t$empirical_p) && t$empirical_p < 0.05) "more than almost all random controls." else "comparable to random controls, so not target-specific."
    sprintf("As pseudo-targets, %d of %d controls reached at least this count (empirical p = %s), %s", t$n_controls_ge, n_controls, fmt_p(t$empirical_p), v)
  }
}
subset_paragraph <- function(s, sm, lang) {
  st <- s$standard_test
  tiers <- s$tiers %||% list()
  one <- (s$seeds_used %||% 1) == 1
  if (lang == "zh") {
    a <- sprintf("%s %s共有 %d 个细胞，靶基因检出率 %.1f%%，网络使用 %d 个基因和 %d 个种子。以 %d 个表达水平相近的对照基因为参照。",
                 s$celltype, group_zh(s$group), s$n_cells, 100 * s$target_detection, s$n_genes, s$seeds_used, s$n_controls)
    b <- character(0)
    for (t in tiers) {
      n <- t$n_target %||% NA
      if (is.na(n)) next
      g <- head(unlist(t$genes), 10)
      if (isTRUE(t$main)) {
        b <- c(b, if (n > 0) sprintf("主结论档 %s 有 %d 个基因受靶基因敲除的扰动超过对照，排在前面的是 %s。", t$label, n, paste(g, collapse = "、"))
                  else sprintf("主结论档 %s 没有基因。", t$label))
      } else {
        if (n > 0 && !length(g)) { b <- c(b, sprintf("探索档 %s 没有新增基因。", t$label)); next }
        b <- c(b, if (n > 0) sprintf("探索档 %s，满足这一阈值的基因共有 %d 个，未进入更严档位而排在前面的是 %s。", t$label, n, paste(g, collapse = "、"))
                  else sprintf("探索档 %s 没有基因。", t$label))
      }
      b <- c(b, tier_runlevel_sentence(t, s$n_controls, lang))
    }
    if (all(vapply(tiers, function(t) is.na(t$n_target %||% NA) || t$n_target == 0, TRUE)))
      b <- c(b, sprintf("按特异性分数排在前面的 %s 只能作为探索线索。", paste(head(unlist(s$top_genes), 8), collapse = "、")))
    d <- if (one) sprintf("未经对照校准的 scTenifoldKnk 标准检验中，靶基因的显著基因数为 %g，对照基因的中位数为 %g。", st$target_median, st$controls_median)
         else sprintf("未经对照校准的 scTenifoldKnk 标准检验中，靶基因各种子显著基因数的中位数为 %g，对照基因为 %g。", st$target_median, st$controls_median)
    if (is.finite(s$noise_fraction_target %||% NA)) d <- paste0(d, sprintf("靶基因敲除后有 %.0f%% 的基因位移处于数值噪声水平，对照基因的中位数为 %.0f%%。", 100 * s$noise_fraction_target, 100 * s$noise_fraction_controls))
    if (isTRUE(s$gated_noise)) b <- "靶基因在网络中几乎没有出边，敲除后多数基因的位移处于数值噪声水平。此时逐基因统计只是噪声经过标准化的结果，本报告三档都不列出基因，这个子集的虚拟敲除没有给出可用的下游预测。"
    paste0(a, paste(b, collapse = ""), d, if (isTRUE(s$gated_noise)) "" else gsea_sentence(s, lang))
  } else {
    a <- sprintf("%s%s: %d cells, target detected in %.1f%% of cells, %d network genes, %d seed%s, %d expression-matched control genes.",
                 s$celltype, group_en(s$group), s$n_cells, 100 * s$target_detection, s$n_genes, s$seeds_used, if (one) "" else "s", s$n_controls)
    b <- character(0)
    for (t in tiers) {
      n <- t$n_target %||% NA
      if (is.na(n)) next
      g <- head(unlist(t$genes), 10)
      if (isTRUE(t$main)) {
        b <- c(b, if (n > 0) sprintf("Main tier (%s): %d gene%s perturbed more than by control knockouts. Top: %s.", t$label, n, if (n == 1) " was" else "s were", paste(g, collapse = ", "))
                  else sprintf("Main tier (%s): no genes.", t$label))
      } else {
        if (n > 0 && !length(g)) { b <- c(b, sprintf("Exploratory tier (%s): no genes beyond stricter tiers.", t$label)); next }
        b <- c(b, if (n > 0) sprintf("Exploratory tier (%s): %d gene%s this threshold; top genes not in a stricter tier: %s.", t$label, n, if (n == 1) " passes" else "s pass", paste(g, collapse = ", "))
                  else sprintf("Exploratory tier (%s): no genes.", t$label))
      }
      b <- c(b, tier_runlevel_sentence(t, s$n_controls, lang))
    }
    if (all(vapply(tiers, function(t) is.na(t$n_target %||% NA) || t$n_target == 0, TRUE)))
      b <- c(b, sprintf("Top-ranked genes (%s) are exploratory only.", paste(head(unlist(s$top_genes), 8), collapse = ", ")))
    d <- if (one) sprintf("In the uncalibrated standard scTenifoldKnk test, the target had %g significant genes and controls had a median of %g.", st$target_median, st$controls_median)
         else sprintf("In the uncalibrated standard scTenifoldKnk test, the median number of significant genes per seed was %g for the target and %g for controls.", st$target_median, st$controls_median)
    if (is.finite(s$noise_fraction_target %||% NA)) d <- paste(d, sprintf("After the target knockout %.0f%% of genes moved by no more than floating-point noise (controls median %.0f%%).", 100 * s$noise_fraction_target, 100 * s$noise_fraction_controls))
    if (isTRUE(s$gated_noise)) b <- "The target has almost no out-edges in the network; most genes moved only at noise level, so gene-level statistics would be standardised noise. No genes are reported in any tier for this subset."
    paste(a, paste(b[nzchar(b)], collapse = " "), d, if (isTRUE(s$gated_noise)) "" else gsea_sentence(s, lang))
  }
}

build_report <- function(project, sm, lang = "zh", pal = parse_palette("")) {
  need_pkgs(c("systemfonts"))
  fam <- if (lang == "zh") find_cjk_font() else "Helvetica"
  if (lang == "zh" && is.na(fam)) { say("[报告] 没有找到中文字体，改为英文报告"); lang <- "en"; fam <- "Helvetica" }
  if (lang == "en") fam <- if ("Arial" %in% tryCatch(systemfonts::system_fonts()$family, error = function(e) "")) "Arial" else "Helvetica"
  st <- read_state(project)
  file <- file.path(project, sprintf("VKO_report_%s_%s.pdf", sm$target, format(Sys.Date(), "%Y%m%d")))
  rp_init(file, fam); on.exit(grDevices::dev.off(), add = TRUE)
  zh <- lang == "zh"
  tiers_obj <- if (length(sm$tiers)) lapply(sm$tiers, function(t) list(key = t$key, label = t$label, type = t$type, thr = t$thr, main = isTRUE(t$main))) else vko_tiers(sm$fdr %||% 0.05)
  tl_all <- vapply(tiers_obj, function(t) t$label, "")
  src <- st$source
  src_txt <- switch(src$source %||% "",
    user_file = if (zh) sprintf("用户提供的文件 %s", basename(src$path %||% "")) else sprintf("user file %s", basename(src$path %||% "")),
    CELLxGENE = sprintf("CELLxGENE %s", src$dataset %||% ""), TISCH2 = sprintf("TISCH2 %s", src$dataset %||% ""), GEO = sprintf("GEO %s", src$dataset %||% ""),
    src$source %||% "")
  rp_text(if (zh) sprintf("%s 单细胞虚拟敲除报告", sm$target) else sprintf("Single-cell virtual knockout report: %s", sm$target), size = 18, bold = TRUE, gap = 0.15)
  dis <- sm$disease %||% ""
  rp_text(if (zh) sprintf("%s数据来源 %s。生成时间 %s。%s", if (nzchar(dis)) sprintf("疾病 %s。", dis) else "", src_txt, sm$created_at, if (!is.null(st$licensed_to)) paste0("授权编号 ", st$licensed_to, "。") else "")
          else sprintf("%sData: %s. Generated: %s.%s", if (nzchar(dis)) sprintf("Disease: %s. ", dis) else "", src_txt, sm$created_at, if (!is.null(st$licensed_to)) paste0(" License ID: ", st$licensed_to, ".") else ""),
          size = 9, col = "grey30", gap = 0.2)
  if (!identical(sm$value_scale$type, "counts")) {
    rp_text(if (zh) sprintf("注意 输入数据不是原始 counts，判断为 %s。用户确认后继续运行，数值先还原为线性尺度，结果与用原始 counts 得到的结果不可直接比较。", sm$value_scale$type)
            else sprintf("Note: the input was not raw counts (detected: %s). The user chose to continue; values were converted back to a linear scale, and results are not directly comparable with a raw-count analysis.", sm$value_scale$type),
            size = 9.5, col = pal[["highlight"]])
  }
  ac <- st$annotation_choice
  if (!is.null(ac)) {
    ann_zh <- switch(ac$kind %||% "",
      suggested = "细胞类型注释采用本 skill 给出的建议。建议标签来自 SingleR 以 Human Primary Cell Atlas 为参考的聚类级注释，并用 MSigDB C8 细胞类型基因集核对，来源见方法部分。",
      user_file = sprintf("细胞类型注释来自用户提供的文件 %s 中的 %s 列。", ac$file %||% "", ac$file_column %||% ac$column),
      all_cells = "没有按细胞类型拆分，全部细胞作为一个群体建网络。细胞类型混杂时，网络主要反映细胞类型之间的差异。",
      sprintf("细胞类型注释来自数据自带的 %s 列。", ac$column))
    ann_en <- switch(ac$kind %||% "",
      suggested = "Cell type labels are the suggestions made by this skill: cluster-level SingleR annotation against the Human Primary Cell Atlas, cross-checked with MSigDB C8 cell type gene sets (sources in Methods).",
      user_file = sprintf("Cell type labels come from column %s of the user-supplied file %s.", ac$file_column %||% ac$column, ac$file %||% ""),
      all_cells = "Cells were not split by type; all cells formed one network. With mixed cell types the network mainly reflects differences between cell types.",
      sprintf("Cell type labels come from the dataset's own column %s.", ac$column))
    rp_text(if (zh) ann_zh else ann_en, size = 9, col = "grey30")
  }
  chk_f <- file.path(project, "input", "subset_checks.tsv")
  if (file.exists(chk_f)) {
    chk <- data.table::fread(chk_f, data.table = FALSE, sep = "\t", quote = "")
    w <- chk[chk$status == "warn", , drop = FALSE]
    if (nrow(w)) rp_text(if (zh) paste0("运行前检查的提示 ", paste(sprintf("%s %s，%s。", w$celltype, ifelse(w$group == "all", "", group_zh(w$group)), w$note), collapse = ""))
                         else paste0("Pre-run check warnings: ", paste(sprintf("%s%s: %s.", w$celltype, ifelse(w$group == "all", "", group_en(w$group)), w$note), collapse = " ")),
                         size = 9, col = pal[["highlight"]])
  }
  rp_heading(if (zh) "结果概要" else "Summary")
  for (s in sm$subsets) rp_text(subset_paragraph(s, sm, lang), size = 10)
  for (c in sm$comparisons) {
    crit_zh <- if ((c$n_seeds %||% 1) > 1) sprintf("相对对照基因的组间差异 |z| 大于 3、且 %d 个种子方向一致", c$n_seeds) else "相对对照基因的组间差异 |z| 大于 3 "
    crit_en <- if ((c$n_seeds %||% 1) > 1) sprintf("|z| > 3 against controls and consistent across %d seeds", c$n_seeds) else "|z| > 3 against controls"
    rp_text(if (zh) sprintf("%s 的疾病组与正常组比较只作描述。%s的候选基因，疾病组更强的有 %d 个，正常组更强的有 %d 个。两组特异性分数的 Spearman 相关为 %.2f。两组网络来自不同的细胞，开发时用随机拆分的同一群细胞做测试，这一比较会给出假的差异，所以这里不给出显著性结论。",
                            c$celltype, crit_zh, c$n_disease_stronger, c$n_normal_stronger, c$correlation)
            else sprintf("%s, disease vs normal (descriptive only): %d candidates stronger in disease and %d in normal (%s); Spearman correlation of scores %.2f. A random split of one cell population produced spurious differences during development, so no significance is claimed.",
                         c$celltype, c$n_disease_stronger, c$n_normal_stronger, crit_en, c$correlation), size = 10)
  }
  tier_cell <- function(t) if (is.null(t) || is.na(t$n_target %||% NA)) "NA" else if (t$n_target == 0) "0" else sprintf("%d / %s", t$n_target, fmt_p(t$empirical_p))
  tl <- vapply(sm$tiers %||% list(), function(t) t$label, "")
  tab <- do.call(rbind, lapply(sm$subsets, function(s) {
    d <- data.frame(subset = s$name, cells = s$n_cells, detection = sprintf("%.1f%%", 100 * s$target_detection), seeds = s$seeds_used, stringsAsFactors = FALSE)
    for (k in seq_along(s$tiers)) d[[paste0("t", k)]] <- tier_cell(s$tiers[[k]])
    d$std <- sprintf("%g / %g", s$standard_test$target_median, s$standard_test$controls_median)
    d }))
  names(tab) <- if (zh) c("子集", "细胞数", "检出率", "种子", tl, "标准检验 靶/对照") else c("Subset", "Cells", "Detection", "Seeds", tl, "Std test target/controls")
  rp_table(tab, size = 8)
  rp_text(if (zh) "表中三档阈值列给出靶基因的基因数和运行层面经验 p，经验 p 是随机对照基因得到不少于靶基因的基因数的比例。后两档为探索档。"
          else "Tier columns give the target's gene count and the run-level empirical p, the fraction of random control genes reaching at least the target's count. The last two tiers are exploratory.",
          size = 8.5, col = "grey25")

  rp_heading(if (zh) "方法" else "Methods")
  P <- sm$params
  rp_text(if (zh) c(
    sprintf("每个细胞类型和分组单独分析。先去掉核糖体和线粒体基因，再取最多 %d 个高变基因并加入靶基因作为网络基因。网络由 scTenifoldKnk %s 和 scTenifoldNet %s 构建，参数为每个种子 %d 个子网络、每个子网络抽样 %d 个细胞、主成分 %d 个，其余用软件默认值。",
            P$n_genes, sm$run$scTenifoldKnk %||% "", sm$run$scTenifoldNet %||% "", P$nnet, P$ncells, P$ncomp),
    if (P$n_seeds == 1) sprintf("只建一次野生型网络，使用 1 个种子，与 scTenifoldKnk 的默认设置一致。在同一网络上分别敲除靶基因和 %d 个对照基因。对照基因按检出率和平均表达与靶基因匹配。", P$n_controls)
    else sprintf("每个种子只建一次野生型网络，在同一网络上分别敲除靶基因和 %d 个对照基因。对照基因按检出率和平均表达与靶基因匹配。共 %d 个种子。", P$n_controls, P$n_seeds),
    sprintf("对每个基因，以对照敲除给出的 Z 值的中位数和 MAD 为基准，计算靶基因敲除的稳健标准分%s，得到特异性分数。零分布由每个对照依次充当伪靶基因得到，按网络中心性分层后用分布主体估计中心和尺度，据此计算 p 值并做 BH 校正。",
            if (P$n_seeds > 1) "，再在种子间取平均" else ""),
    sprintf("结果分三档。%s为主结论档，%s和%s为探索档，每个基因归入它达到的最严一档。每一档都把对照基因依次当作伪靶基因，在同一阈值下统计基因数，与靶基因比较得到运行层面经验 p。",
            tl_all[1], tl_all[2], tl_all[3]),
    "GO 和 KEGG 富集以特异性分数为排序统计量做 GSEA。超几何检验按档累计取基因，基因数不少于 5 个时才做，背景为全部网络基因。方向预测来自 scTenifoldKnk 的 knockoutDirection，软件文档说明它主要反映多数扰动共有的反应。")
    else c(
    sprintf("Each cell type and group was analysed separately. Ribosomal and mitochondrial genes were removed; up to %d highly variable genes plus the target formed the network genes. Networks were built with scTenifoldKnk %s and scTenifoldNet %s (%d subnetworks per seed, %d cells per subnetwork, %d principal components; other settings default).",
            P$n_genes, sm$run$scTenifoldKnk %||% "", sm$run$scTenifoldNet %||% "", P$nnet, P$ncells, P$ncomp),
    if (P$n_seeds == 1) sprintf("One wild-type network was built with a single seed (the scTenifoldKnk default), and the target and %d expression-matched control genes were each knocked out on that same network.", P$n_controls)
    else sprintf("For each of %d seeds one wild-type network was built, and the target and %d expression-matched control genes were each knocked out on that same network.", P$n_seeds, P$n_controls),
    sprintf("For each gene, the target knockout Z was standardised against the median and MAD of control knockouts%s (specificity score). The null came from treating each control as a pseudo-target, stratified by network hub percentile, with centre and scale estimated from the bulk; p-values were BH-adjusted.",
            if (P$n_seeds > 1) ", averaged over seeds" else ""),
    sprintf("Results are reported in three tiers: %s (main), %s and %s (exploratory); each gene is assigned to the strictest tier it reaches. For every tier the count of genes passing the threshold was compared with the counts obtained when each control was treated as a pseudo-target (run-level empirical p).",
            tl_all[1], tl_all[2], tl_all[3]),
    "GO and KEGG enrichment used GSEA on the specificity score; over-representation used cumulative tier gene sets with at least 5 genes, with all network genes as background. Predicted direction comes from scTenifoldKnk::knockoutDirection, which the authors note mainly reflects responses shared by most perturbations."), size = 9.5)
  if (identical(ac$kind, "suggested")) {
    an <- st$annotation %||% list()
    rp_text(if (zh) sprintf("细胞注释建议的做法。细胞先按 Seurat 标准流程聚类，分辨率 %s。每个聚类用 SingleR 以 Human Primary Cell Atlas 的 label.main 为参考注释，同时用 MSigDB C8 细胞类型基因集打分。两条依据的粗粒度谱系是否一致列在 annotation/annotation_suggestions.csv，每个聚类得分最高的基因集及其来源 PMID 列在 annotation/annotation_sources.txt。%s",
                            an$resolution %||% "0.8", if (isFALSE(an$singler)) "本次参考图谱注释不可用，建议标签只依据 C8 基因集的谱系。" else "")
            else sprintf("Annotation suggestions: cells were clustered with the standard Seurat workflow (resolution %s). Each cluster was annotated with SingleR against Human Primary Cell Atlas label.main and scored against MSigDB C8 cell type gene sets. Agreement of the two at the lineage level is listed in annotation/annotation_suggestions.csv; the best C8 set per cluster and its source PMID are in annotation/annotation_sources.txt.%s",
                         an$resolution %||% "0.8", if (isFALSE(an$singler)) " The reference-based step was unavailable in this run; labels follow the C8 lineage only." else ""),
            size = 9.5)
  }

  rp_heading(if (zh) "解读边界" else "Interpretation limits")
  rp_text(if (zh) c(
    "虚拟敲除在共表达网络上删除靶基因的出边，再比较网络形态的变化。它给出的是计算预测，不等于实验敲除，也不说明转录调控关系的方向。",
    "特异性分数衡量的是靶基因敲除相对随机对照敲除多出的扰动。网络中心性高的基因在任何敲除中都容易排在前面，报告已按中心性分层校准，但仍应结合中心性一栏阅读。",
    "探索档的阈值较宽，随机基因的敲除也常常在这两档得到不少基因。探索档的基因只能当作线索，要先看同一档的经验 p，经验 p 不低于 0.05 时，这一档的命中数与随机基因相当。",
    if (sm$n_seeds %||% P$n_seeds == 1) "本次只用了 1 个种子。开发测试中，同一数据换一个种子重跑，p 低于 0.05 的基因没有重合，两次特异性分数排序的 Spearman 相关约为 0.5，模拟数据上主结论档的误报也比多种子平均时多。单种子结果中的具体基因需要换种子重复后再下结论。"
    else "开发验证显示，多种子平均时这一校准把主结论档的假阳性控制在较低水平。",
    "在模拟数据上，这一方法检出真实下游基因的能力有限。没有检出特异基因时，不能据此认为靶基因没有功能。",
    "任何结论都需要实验验证，例如 siRNA 或 CRISPR 敲低后的转录组测定。")
    else c(
    "Virtual knockout removes the target's out-edges in a co-expression network and compares network geometry. It is a computational prediction, not an experimental knockout, and does not establish regulatory direction.",
    "The specificity score measures perturbation beyond that of random control knockouts. Hub genes rank high in any knockout; calibration is stratified by hub percentile, but the hub column should be read alongside the score.",
    "The exploratory thresholds are loose and random gene knockouts often yield genes in these tiers. Exploratory genes are leads only; check the tier's empirical p first, and treat an empirical p of 0.05 or more as a count comparable to random genes.",
    if (sm$n_seeds %||% P$n_seeds == 1) "Only one seed was used. In development tests, rerunning the same data with another seed gave non-overlapping p < 0.05 genes, the Spearman correlation of scores between the two runs was about 0.5, and the main tier had more false positives in simulations than with several seeds averaged. Genes from a single-seed run should be confirmed with another seed."
    else "Validation during development showed low false-positive rates in the main tier when several seeds were averaged.",
    "Sensitivity for true downstream genes was limited in simulations. Absence of specific genes does not imply the target has no function.",
    "All findings require experimental validation, for example transcriptomics after siRNA or CRISPR knockdown."), size = 9.5)

  if (!is.null(sm$umap) && file.exists(file.path(project, sm$umap$data))) {
    rp_new_page()
    rp_heading(if (zh) "靶基因表达分布" else "Target expression", 13)
    ud <- data.table::fread(file.path(project, sm$umap$data), data.table = FALSE, sep = "\t", quote = "")
    an <- unique(vapply(sm$subsets, function(s) s$celltype, ""))
    rp_plot(p_target_umap(ud, sm$target, an, pal, sm$umap$axis %||% "UMAP"), h = 4.3,
            caption = if (zh) sprintf("图 左为本次分析的细胞类型在全部细胞中的位置，其余细胞为灰色；右为 %s 的表达，按每个细胞文库大小标准化后取 log1p。坐标来源 %s，共画出 %d 个细胞。", sm$target, sm$umap$source, sm$umap$n_cells)
                      else sprintf("Left: cell types analysed, other cells in grey. Right: %s expression (library-size normalised, log1p). Coordinates: %s; %d cells shown.", sm$target, sm$umap$source, sm$umap$n_cells))
  }
  for (s in sm$subsets) {
    rp_new_page()
    rp_heading(sprintf("%s", s$name), 13)
    f <- s$figures
    tabf <- file.path(project, s$table)
    figs <- list(
      specificity = list(h = 4.6, zh = "图 特异性分数与网络中心性。纵轴为靶基因敲除相对对照敲除的特异性分数，横轴为基因入边权重的百分位。", en = "Specificity score versus hub percentile."),
      lollipop = list(h = 5.2, w = 4.8, zh = "图 按特异性分数排序的前 30 个基因，颜色表示档位，灰色为未进入任何一档。", en = "Top 30 genes by specificity score, coloured by tier."),
      runlevel = list(h = 3, zh = "图 运行层面比较。三幅小图对应三档阈值，灰色直方图为对照基因当作伪靶基因时通过该阈值的基因数，竖线为靶基因。", en = "Run-level comparison of the target with control knockouts at each tier threshold."),
      standard = list(h = 3.0, zh = "图 未经对照校准的标准检验。红点为靶基因，箱线为对照基因。", en = "Standard (uncalibrated) scTenifoldKnk test: target (red) vs controls (boxes)."),
      network = list(h = 5.6, zh = "图 靶基因在野生型网络中的邻域。彩色边为靶基因的出边，即敲除时被删除的边。", en = "Target neighbourhood in the wild-type network."),
      heatmap = list(h = 5.2, zh = "图 排名前 30 的基因在各细胞类型中的平均表达，按基因做 z 分数，星号为本次分析的细胞类型。颜色只反映基因在哪类细胞中表达较高，不代表敲除后的变化方向。",
                     en = "Mean expression of the top 30 genes across cell types (row z-score; * analysed cell type). Colour shows where genes are expressed, not the direction of change after knockout."),
      seeds = list(h = 5.0, w = 3.6, zh = "图 排名前 30 的基因在各种子中的特异性分数。", en = "Seed consistency of the top 30 genes."),
      GSEA_GO_BP = list(h = 4.2, zh = "图 GO 生物过程 GSEA，按 p 值取前 15 个条目。", en = "GSEA, GO biological process (top 15 by p)."),
      GSEA_KEGG = list(h = 4.2, zh = "图 KEGG 通路 GSEA，按 p 值取前 15 个条目。", en = "GSEA, KEGG (top 15 by p)."))
    tabd <- data.table::fread(tabf, data.table = FALSE)
    for (nm in names(figs)) {
      if (is.null(f[[nm]])) next
      p <- switch(nm,
        specificity = p_specificity(tabd, sm$target, pal, tiers_obj),
        runlevel = { rlc <- data.table::fread(file.path(project, "results", sprintf("%s_control_knockouts.csv", s$name)), data.table = FALSE)
                     rls <- if (isTRUE(s$gated_noise)) NULL else lapply(s$tiers, function(t) c(t[c("key", "label", "main", "n_target", "n_controls_ge", "empirical_p")],
                                                                                           list(n_controls = rlc[[paste0("n_", t$key)]])))
                     p_runlevel(rls, data.table::fread(file.path(project, "results", sprintf("%s_standard_test_counts.csv", s$name)), data.table = FALSE), sm$target, pal)[[1]] },
        standard = p_runlevel(NULL,
                              data.table::fread(file.path(project, "results", sprintf("%s_standard_test_counts.csv", s$name)), data.table = FALSE), sm$target, pal)[[2]],
        network = { rdir <- file.path(project, "runs", s$name)
                    wf <- if (length(sm$seeds)) file.path(rdir, sprintf("WT_seed%d.rds", unlist(sm$seeds))) else list.files(rdir, "^WT_seed[0-9]+\\.rds$", full.names = TRUE)
                    wf <- wf[file.exists(wf)]
                    W <- Reduce(`+`, lapply(wf, function(x) as.matrix(readRDS(x)))) / length(wf)
                    p_network(W, sm$target, tabd, pal, n_seeds = length(wf)) },
        seeds = p_seed_heatmap(tabd, grep("^spec_", names(tabd), value = TRUE), pal),
        lollipop = p_lollipop(tabd, sm$target, pal, tiers_obj),
        heatmap = { hm <- data.table::fread(file.path(project, "results", sprintf("%s_expression_heatmap.csv", s$name)), data.table = FALSE)
                    mm <- as.matrix(hm[, -1, drop = FALSE]); rownames(mm) <- hm$gene
                    p_expr_heatmap(mm, s$celltype, sm$target, pal) },
        GSEA_GO_BP = p_gsea(data.table::fread(file.path(project, "results", sprintf("%s_GSEA_GO_BP.csv", s$name)), data.table = FALSE), "GSEA GO:BP", pal),
        GSEA_KEGG = p_gsea(data.table::fread(file.path(project, "results", sprintf("%s_GSEA_KEGG.csv", s$name)), data.table = FALSE), "GSEA KEGG", pal))
      rp_plot(p, h = figs[[nm]]$h, w = figs[[nm]]$w, caption = if (zh) figs[[nm]]$zh else figs[[nm]]$en)
    }
    tabd$tier[is.na(tabd$tier)] <- ""
    cols <- c("rank", "gene", "specificity_score", "p", "FDR", "tier", "hub_percentile", if ("n_seeds_score_gt2" %in% names(tabd)) "n_seeds_score_gt2", "predicted_direction")
    hdr_zh <- c(rank = "排名", gene = "基因", specificity_score = "特异性分数", p = "p", FDR = "FDR", tier = "档位", hub_percentile = "中心性百分位",
                n_seeds_score_gt2 = "分数>2 的种子数", predicted_direction = "预测方向")
    hdr_en <- c(rank = "Rank", gene = "Gene", specificity_score = "Score", p = "p", FDR = "FDR", tier = "Tier", hub_percentile = "Hub pct",
                n_seeds_score_gt2 = "Seeds >2", predicted_direction = "Direction")
    top <- tabd[seq_len(min(20, nrow(tabd))), cols]
    names(top) <- if (zh) hdr_zh[cols] else hdr_en[cols]
    rp_need(1.2); rp_heading(if (zh) "排名前 20 的基因" else "Top 20 genes", 11)
    rp_table(top, size = 8)
    tg <- tabd[nzchar(tabd$tier), , drop = FALSE]
    if (nrow(tg)) {
      tg <- tg[order(match(tg$tier, vapply(tiers_obj, function(t) t$label, "")), tg$p), ]
      tg <- tg[seq_len(min(30, nrow(tg))), cols]
      names(tg) <- if (zh) hdr_zh[cols] else hdr_en[cols]
      rp_need(1.2); rp_heading(if (zh) "三档中的基因，按档位和 p 值排序，最多列 30 个" else "Genes in the three tiers, by tier and p (up to 30)", 11)
      rp_table(tg, size = 8)
    }
  }
  for (c in sm$comparisons) {
    rp_new_page(); rp_heading(if (zh) sprintf("%s 疾病组与正常组比较", c$celltype) else sprintf("%s: disease vs normal", c$celltype), 13)
    cmp <- data.table::fread(file.path(project, c$table), data.table = FALSE)
    rp_plot(p_condition(cmp, sm$target, c$celltype, pal, sm$fdr), h = 4.6,
            caption = if (zh) sprintf("图 两组特异性分数比较，只作描述。虚线为两组相等，着色的是相对对照 |z| 大于 3%s的候选基因。", if ((c$n_seeds %||% 1) > 1) " 且各种子方向一致" else " ")
                      else sprintf("Specificity scores in disease vs normal (descriptive). Coloured: |z| > 3 against controls%s.", if ((c$n_seeds %||% 1) > 1) " and consistent across seeds" else ""))
    top <- cmp[seq_len(min(20, nrow(cmp))), intersect(c("gene", "score_disease", "score_normal", "z_vs_controls", "direction", "seeds_consistent", "candidate"), names(cmp))]
    rp_table(top, size = 8)
  }
  rp_new_page()
  rp_heading(if (zh) "文件清单" else "Files")
  fl <- data.frame(file = c("results/<subset>_downstream_genes.csv", "results/<subset>_expression_heatmap.csv", "results/target_umap_data.tsv",
                            "results/<subset>_GSEA_<collection>.csv", "results/<subset>_ORA_<tier>_<collection>.csv",
                            "results/<subset>_control_knockouts.csv", "results/<celltype>_disease_vs_normal.csv", "figures/*.pdf", "runs/<subset>/seed*.rds", "results/summary.json"),
                   desc = if (zh) c("逐基因结果表，按特异性分数排序，tier 列为档位", "热图所用的各细胞类型平均表达", "UMAP 图所用的坐标、细胞类型和靶基因表达", "GSEA 结果", "超几何检验结果，tier 为 main、explore_fdr、explore_p，按档累计取基因，不少于 5 个时才有", "对照基因当作伪靶基因时各档的基因数",
                                     "疾病组与正常组比较", "单张图，可在 Illustrator 中编辑文字", "原始 Z、距离和 p 值矩阵，每个种子一个文件", "全部汇总数字")
                          else c("Gene-level results ranked by specificity; tier column gives the tier", "Cell-type mean expression used in the heatmap", "Coordinates, cell types and target expression used in the UMAP figure", "GSEA results", "Over-representation on cumulative tier sets (main, explore_fdr, explore_p; >= 5 genes)", "Per-tier pseudo-target counts for controls",
                                 "Disease vs normal comparison", "Individual figures, editable text", "Raw Z, distance and p matrices per seed", "All summary numbers"))
  rp_table(fl, size = 8.5)
  rp_heading(if (zh) "引用" else "References")
  refs <- c("Osorio D, et al. scTenifoldKnk: An efficient virtual knockout tool for gene function predictions via single-cell gene regulatory network perturbation. Patterns 3(3):100434 (2022).",
            "Korotkevich G, et al. Fast gene set enrichment analysis. bioRxiv 060012 (2021). fgsea.",
            "Liberzon A, et al. The Molecular Signatures Database hallmark gene set collection. Cell Systems 1(6):417-425 (2015). MSigDB.")
  if (identical(ac$kind, "suggested")) refs <- c(refs,
    "Aran D, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. Nature Immunology 20(2):163-172 (2019). SingleR.",
    "Mabbott NA, et al. An expression atlas of human primary cells: inference of gene function from coexpression networks. BMC Genomics 14:632 (2013). Human Primary Cell Atlas.",
    "Subramanian A, et al. Gene set enrichment analysis: a knowledge-based approach for interpreting genome-wide expression profiles. PNAS 102(43):15545-15550 (2005). MSigDB C8 sets cite their own source studies.")
  if (identical(src$source, "CELLxGENE")) refs <- c(refs, "CZI Cell Science Program, et al. CZ CELLxGENE Discover. Nucleic Acids Research 53(D1):D886-D900 (2025).")
  if (identical(src$source, "TISCH2")) refs <- c(refs, "Han Y, et al. TISCH2: expanded datasets and new tools for single-cell transcriptome analyses of the tumor microenvironment. Nucleic Acids Research 51(D1):D1425-D1431 (2023).")
  if (identical(src$source, "GEO")) refs <- c(refs, sprintf("NCBI GEO %s. Cite the original study of this series.", src$dataset %||% ""))
  rp_text(refs, size = 8.5)
  invisible(file)
}
