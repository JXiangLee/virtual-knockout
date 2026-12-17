#!/usr/bin/env Rscript
# activate.R — 保存或查看授权码
if (!isTRUE(l10n_info()[["UTF-8"]])) for (.l in c("C.UTF-8", "en_US.UTF-8", "zh_CN.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", .l)))) break
local({ a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)][1])
        source(file.path(dirname(f), "common.R"), encoding = "UTF-8") })

usage <- "用法:
  Rscript activate.R --key <授权码>     保存授权码（写入 ~/.virtual-knockout/license.key）
  Rscript activate.R --status           查看当前授权状态（有效时退出码 0，无效时 3）
  Rscript activate.R --remove           删除本机保存的授权码"
opt <- parse_args(list(key = "", status = FALSE, remove = FALSE), usage)
need_pkgs(c("openssl", "jsonlite"))

if (opt$remove) {
  f <- license_file_default()
  if (file.exists(f)) { file.remove(f); cat("已删除", f, "\n") } else cat("本机没有保存的授权码\n")
  quit(save = "no", status = 0)
}

if (nzchar(opt$key)) {
  v <- verify_license(opt$key)
  if (!isTRUE(v$ok)) { message(license_help_text(v$reason)); quit(save = "no", status = 3) }
  f <- license_file_default()
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  writeLines(gsub("\\s+", "", opt$key), f)
  Sys.chmod(f, "600")
  cat(sprintf("授权成功。用户编号 %s%s\n授权码已保存到 %s\n", v$id,
              if (nzchar(v$exp)) paste0("，有效期至 ", v$exp) else "（永久）", f))
  quit(save = "no", status = 0)
}

found <- find_license_token(opt$license)
if (is.null(found)) { message(license_help_text("没有找到授权码")); quit(save = "no", status = 3) }
v <- verify_license(found$token)
if (!isTRUE(v$ok)) { message(license_help_text(v$reason)); quit(save = "no", status = 3) }
cat(sprintf("授权有效。用户编号 %s，签发日期 %s，%s\n来源: %s\n", v$id, v$issued,
            if (nzchar(v$exp)) paste0("有效期至 ", v$exp) else "永久", found$from))
