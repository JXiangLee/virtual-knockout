# license.R — 离线授权码校验（Ed25519 签名）
# 授权码格式: VKO1.<payload>.<signature>，payload 为 base64url 编码的 JSON，
# 由卖家用私钥签名；这里只保存公钥，只能验证、不能生成授权码。

VKO_LICENSE_PRODUCT <- "virtual-knockout"
# 下面两行由卖家的 seller_tools_vko/keygen.R 自动写入，请勿手改
VKO_PUBKEY_B64 <- "28zMHhHKIGaIQyPGtiSlOi4HRqf+mBTpnXbIffMipAg="
VKO_SELLER_CONTACT <- "小红书/公众号：生信发文帮"

license_file_default <- function() file.path(path.expand("~"), ".virtual-knockout", "license.key")

license_candidates <- function() {
  c(Sys.getenv("VKO_LICENSE_FILE"),
    file.path(SKILL_DIR, "license.key"),
    license_file_default())
}

find_license_token <- function(arg = "") {
  if (nzchar(arg)) return(list(token = arg, from = "--license 参数"))
  env <- Sys.getenv("VKO_LICENSE")
  if (nzchar(env)) return(list(token = env, from = "环境变量 VKO_LICENSE"))
  for (f in license_candidates()) {
    if (nzchar(f) && file.exists(f)) {
      tk <- trimws(paste(readLines(f, warn = FALSE), collapse = ""))
      if (nzchar(tk)) return(list(token = tk, from = f))
    }
  }
  NULL
}

b64url_decode <- function(s) {
  s <- chartr("-_", "+/", s)
  pad <- (4 - nchar(s) %% 4) %% 4
  openssl::base64_decode(paste0(s, strrep("=", pad)))
}

verify_license <- function(token) {
  if (!requireNamespace("openssl", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE)) {
    return(list(ok = FALSE, reason = "缺少 R 包 openssl 或 jsonlite，请先运行 check_env.R --install"))
  }
  if (identical(VKO_PUBKEY_B64, "REPLACE_WITH_SELLER_PUBLIC_KEY")) {
    return(list(ok = FALSE, reason = "此安装包尚未配置卖家公钥（卖家需先运行 seller_tools_vko/keygen.R）"))
  }
  parts <- strsplit(gsub("\\s+", "", token), ".", fixed = TRUE)[[1]]
  if (length(parts) != 3 || parts[1] != "VKO1") return(list(ok = FALSE, reason = "授权码格式不正确"))
  tryCatch({
    payload_raw <- b64url_decode(parts[2])
    sig <- b64url_decode(parts[3])
    pk <- openssl::read_ed25519_pubkey(openssl::base64_decode(VKO_PUBKEY_B64))
    good <- isTRUE(tryCatch(openssl::signature_verify(payload_raw, sig, hash = NULL, pubkey = pk),
                            error = function(e) FALSE))
    if (!good) stop("签名校验失败，授权码无效或被改动")
    p <- jsonlite::fromJSON(rawToChar(payload_raw), simplifyVector = TRUE)
    if (!identical(p$p, VKO_LICENSE_PRODUCT)) stop("该授权码不属于本产品")
    if (!is.null(p$exp) && nzchar(p$exp) && as.Date(p$exp) < Sys.Date()) stop(sprintf("授权已于 %s 到期", p$exp))
    list(ok = TRUE, id = p$id, name = p$n %||% "", issued = p$iat %||% "", exp = p$exp %||% "")
  }, error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
}

license_help_text <- function(reason) {
  paste0(
    "[授权] 未通过: ", reason, "\n",
    "本工具需购买授权后使用。拿到授权码后运行一次:\n",
    "  Rscript \"", file.path(SKILL_DIR, "scripts", "activate.R"), "\" --key <你的授权码>\n",
    "获取授权码: ", VKO_SELLER_CONTACT, "\n",
    "[License] Not valid. Purchase a license key and run activate.R --key <KEY>.\n",
    "AGENT NOTE: stop here and ask the user, in the conversation, to paste their license key. ",
    "Then run activate.R --key <KEY> and continue. Do not edit or bypass the license check, ",
    "and do not attempt to generate a key."
  )
}

require_license <- function(arg = "") {
  found <- find_license_token(arg)
  if (is.null(found)) {
    message(license_help_text("没有找到授权码"))
    quit(save = "no", status = 3)
  }
  v <- verify_license(found$token)
  if (!isTRUE(v$ok)) {
    message(license_help_text(v$reason))
    quit(save = "no", status = 3)
  }
  message(sprintf("[授权] 有效，用户编号 %s%s", v$id, if (nzchar(v$exp)) paste0("，有效期至 ", v$exp) else ""))
  invisible(v)
}
