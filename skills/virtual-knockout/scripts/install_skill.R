#!/usr/bin/env Rscript
# install_skill.R — 把本 skill 复制到各 AI agent 的 skills 目录（Windows / macOS / Linux 通用）
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break

usage <- "用法:
  Rscript install_skill.R --auto                     自动检测本机已装的 agent 并安装到全局目录
  Rscript install_skill.R --agent claude,codex       安装到指定 agent 的全局目录
  Rscript install_skill.R --agent all --scope project --project-dir ~/myproj   安装到某个项目目录
  Rscript install_skill.R --list                     列出支持的 agent 和路径
  加 --dry-run 只显示将要复制到哪里"

agents <- data.frame(stringsAsFactors = FALSE, rbind(
  c("claude",      "Claude Code",        "~/.claude/skills",           ".claude/skills",    "~/.claude"),
  c("codex",       "OpenAI Codex",       "~/.agents/skills",           ".agents/skills",    "~/.codex"),
  c("antigravity", "Google Antigravity", "~/.gemini/config/skills",    ".agents/skills",    "~/.gemini/antigravity"),
  c("gemini",      "Gemini CLI",         "~/.gemini/skills",           ".agents/skills",    "~/.gemini"),
  c("cursor",      "Cursor",             "~/.cursor/skills",           ".agents/skills",    "~/.cursor"),
  c("copilot",     "GitHub Copilot",     "~/.copilot/skills",          ".agents/skills",    "~/.copilot"),
  c("opencode",    "OpenCode",           "~/.config/opencode/skills",  ".agents/skills",    "~/.config/opencode"),
  c("cline",       "Cline / Kimi Code",  "~/.agents/skills",           ".agents/skills",    "~/.cline"),
  c("trae",        "Trae",               "~/.trae/skills",             ".trae/skills",      "~/.trae"),
  c("trae-cn",     "Trae 国内版",        "~/.trae-cn/skills",          ".trae/skills",      "~/.trae-cn"),
  c("qoder",       "Qoder",              "~/.qoder/skills",            ".qoder/skills",     "~/.qoder"),
  c("codebuddy",   "CodeBuddy",          "~/.codebuddy/skills",        ".codebuddy/skills", "~/.codebuddy"),
  c("windsurf",    "Windsurf",           "~/.codeium/windsurf/skills", ".windsurf/skills",  "~/.codeium/windsurf"),
  c("kiro",        "Kiro",               "~/.kiro/skills",             ".kiro/skills",      "~/.kiro"),
  c("qwen",        "Qwen Code",          "~/.qwen/skills",             ".qwen/skills",      "~/.qwen")))
names(agents) <- c("id", "name", "global", "project", "detect")

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(n, d = "") { i <- match(n, args); if (is.na(i) || i == length(args)) d else args[i + 1] }
if (!length(args) || "--help" %in% args || "-h" %in% args) { cat(usage, "\n"); quit(save = "no") }
if ("--list" %in% args) {
  cat(sprintf("%-12s %-20s %-30s %s\n", "agent", "名称", "全局目录", "项目目录"))
  for (i in seq_len(nrow(agents))) cat(sprintf("%-12s %-20s %-30s %s\n", agents$id[i], agents$name[i], agents$global[i], agents$project[i]))
  cat("\n多数 agent（Codex、Antigravity、Gemini CLI、Cursor、Copilot、OpenCode）都读取项目内的 .agents/skills/。\n")
  quit(save = "no")
}

self <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
src <- dirname(dirname(self))
skill_name <- basename(src)
scope <- get_arg("--scope", "global")
dry <- "--dry-run" %in% args
sel <- if ("--auto" %in% args) {
  agents$id[file.exists(path.expand(agents$detect))]
} else {
  a <- tolower(trimws(strsplit(get_arg("--agent"), ",")[[1]]))
  if (identical(a, "all")) agents$id else a
}
bad <- setdiff(sel, agents$id)
if (length(bad)) stop("不支持的 agent: ", paste(bad, collapse = ", "), "。运行 --list 查看")
if (!length(sel)) stop("没有检测到已安装的 agent，请用 --agent 指定")

bases <- if (scope == "project") {
  pd <- path.expand(get_arg("--project-dir", getwd()))
  file.path(pd, agents$project[match(sel, agents$id)])
} else {
  path.expand(agents$global[match(sel, agents$id)])
}
targets <- unique(normalizePath(bases, winslash = "/", mustWork = FALSE))
for (b in targets) {
  dest <- file.path(b, skill_name)
  if (normalizePath(dest, winslash = "/", mustWork = FALSE) == normalizePath(src, winslash = "/")) { cat("跳过（就是当前目录）:", dest, "\n"); next }
  if (dry) { cat("[dry-run] 复制到", dest, "\n"); next }
  dir.create(b, recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(src, b, recursive = TRUE, overwrite = TRUE)
  cat(if (ok) "已安装:" else "失败:", dest, "\n")
}
cat("\n完成。重启对应的 agent 后即可使用；首次使用前运行 activate.R --key <授权码> 激活，再运行 check_env.R --install 安装依赖。\n")
