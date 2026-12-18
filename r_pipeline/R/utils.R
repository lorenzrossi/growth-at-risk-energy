# utils.R -- shared utilities for the GaR project (R port)
# Replaces: netIncrease.m, blockBootIdx.m, printpdf.m

#' Hamilton net price increase on the 100*log scale:
#' NI[t] = max(0, p[t] - max(p[t-n_months], ..., p[t-1])), p = 100*log(P),
#' i.e. the percentage by which the current price exceeds its maximum over
#' the previous n_months months (12 as in Hamilton, 1996; Hamilton, 2003,
#' uses 36). Single canonical construction for both NGPI and NOPI, identical
#' to netIncrease.m in the MATLAB code.
#'
#' @param P numeric vector of PRICE LEVELS (not logs, not differences)
#' @param n_months look-back window (default 12)
#' @return numeric vector, NA for the first n_months observations (no
#'   complete look-back window), so they drop out of estimation instead of
#'   entering as artificial zeros
net_increase <- function(P, n_months = 12L) {
  if (any(P <= 0, na.rm = TRUE)) stop("P must contain strictly positive price levels.")
  logP <- 100 * log(P)
  n <- length(logP)
  # first n_months values have no complete look-back window: NA, not 0
  NI <- rep(NA_real_, n)
  for (t in (n_months + 1L):n) {
    NI[t] <- max(0, logP[t] - max(logP[(t - n_months):(t - 1L)], na.rm = TRUE))
  }
  NI
}

#' Moving-block bootstrap indices (Kunsch, 1989).
#' Use instead of iid resampling whenever residuals are serially dependent
#' (direct multi-horizon projections in particular).
#'
#' @param n sample size
#' @param block_length block size; recommended max(12, h) for monthly data
block_boot_idx <- function(n, block_length = 12L) {
  block_length <- min(max(1L, as.integer(round(block_length))), n)
  n_blocks <- ceiling(n / block_length)
  starts <- sample.int(n - block_length + 1L, n_blocks, replace = TRUE)
  idx <- unlist(lapply(starts, function(s) s:(s + block_length - 1L)))
  idx[seq_len(n)]
}

#' 100*log first difference (monthly log growth in percent)
log_diff <- function(x) c(NA_real_, 100 * diff(log(x)))

#' Trailing h-month mean, aligned like MATLAB filter(ones(1,h)/h, 1, y):
#' out[t] = mean(y[(t-h+1):t]), NA for t < h.
trailing_mean <- function(y, h) {
  n <- length(y)
  out <- rep(NA_real_, n)
  if (h == 1) return(y)
  cs <- cumsum(y)
  out[h:n] <- (cs[h:n] - c(0, cs[seq_len(n - h)])) / h
  out
}

#' Save a ggplot as PDF (replaces printpdf.m)
save_pdf <- function(plot, filename, width = 8, height = 5.5) {
  dir.create(dirname(filename), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(filename, plot = plot, width = width, height = height, device = "pdf")
  invisible(filename)
}

#' Restrict a data.frame with a Time column to Jan 2004 -- Dec 2023
subsample_window <- function(df, from = "2004-01-01", to = "2023-12-31") {
  df[df$Time >= as.Date(from) & df$Time <= as.Date(to), , drop = FALSE]
}

#' Indicator of the COVID months (default Mar-Jun 2020); same as covidDummy.m.
#' Pass it to qr_direct(..., target_dummy = ).
covid_dummy <- function(time, first = "2020-03", last = "2020-06") {
  ym <- format(as.Date(time), "%Y-%m")
  ym >= first & ym <= last
}

#' ECB CISS (monthly average of CISS.D.<area>.Z0Z.4F.EC.SS_CIN.IDX) from
#' DataCISS.csv aligned to `time` by year-month; same as loadCISS.m.
load_ciss <- function(time, path, area = "EA") {
  c <- utils::read.csv(path)
  key <- c$year * 12 + c$month
  t <- as.POSIXlt(as.Date(time))
  want <- (t$year + 1900) * 12 + (t$mon + 1)
  out <- c[[area]][match(want, key)]
  if (anyNA(out)) stop(sprintf("no CISS value for %d month(s)", sum(is.na(out))))
  out
}

#' Suffix for output/cache folders of the current specification.
spec_tag <- function(cfg) {
  paste0(if (isFALSE(cfg$use_covid_dummy)) "_noDUM" else "",
         if (isTRUE(cfg$use_ciss)) "_CISS" else "")
}

#' Regression inputs of one spec: y, the energy variable x, the regressor
#' matrix X (x plus CISS in the robustness spec), the COVID target dummy and
#' the dates. Main spec: IP lag + x + COVID dummy; robustness adds CISS.
spec_inputs <- function(d, var, cfg, area = "EA") {
  ok <- stats::complete.cases(d$Diff_IP, d[[var]])
  y <- d$Diff_IP[ok]; x <- d[[var]][ok]; tm <- d$Time[ok]
  X <- matrix(x, dimnames = list(NULL, var))
  if (isTRUE(cfg$use_ciss)) {
    X <- cbind(X, CISS = load_ciss(tm, file.path(cfg$root, cfg$files$ciss), area))
  }
  dmy <- if (isFALSE(cfg$use_covid_dummy)) NULL else covid_dummy(tm)
  list(y = y, x = x, X = X, names = colnames(X), dummy = dmy, time = tm)
}
