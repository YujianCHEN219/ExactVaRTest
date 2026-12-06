# Keep the raw status visible. An update made the next day can generate
# this one incoming timing note on CRAN-connected runners.
check_preflight_status <- function(log) {
  status <- grep("^Status:", log, value = TRUE)
  print(status)
  if (identical(status, "Status: OK")) return(invisible(TRUE))
  if (!identical(status, "Status: 1 NOTE")) stop("Unexpected check status")
  start <- grep("^\\* checking CRAN incoming feasibility .* NOTE$", log)
  if (length(start) != 1L) stop("Unexpected NOTE location")
  rest <- log[seq.int(start + 1L, length(log))]
  end <- match(TRUE, startsWith(rest, "* "), nomatch = length(rest) + 1L)
  body <- trimws(rest[seq_len(end - 1L)])
  body <- body[nzchar(body)]
  cat(body, sep = "\n")
  if (length(body) != 2L ||
      !grepl("^Maintainer: .*Yujian Chen <yjc4996@gmail[.]com>.*$", body[1L]) ||
      !identical(body[2L], "Days since last update: 1")) {
    stop("Unexpected incoming NOTE content")
  }
  invisible(TRUE)
}
