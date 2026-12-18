# run_all.R -- master script for the GaR project (R port).
# Runs the full pipeline from raw CSVs to figures with a fixed seed, for the
# main specification and the CISS robustness specification in one go.
#
# Usage:  Rscript run_all.R                  (from the r_pipeline folder)
#         Rscript run_all.R main             (main spec only)
#         Rscript run_all.R main ciss nodum  (any subset of the specs)
#    or:  source("run_all.R")                (from an R session: both specs)
#
# Specs:  main  = IP lag + energy variable + COVID dummy        -> output/
#         ciss  = IP lag + energy variable + CISS + COVID dummy -> output_CISS/
#         nodum = IP lag + energy variable, no dummy            -> output_noDUM/
# Stages 00 (data) and 01 (exceedance correlations) do not depend on the spec
# and run once. A failing stage is reported and skipped; the summary at the
# end lists every stage, and Rscript exits with status 1 if any failed.

## ---- configuration ---------------------------------------------------------
cfg <- list(
  root = normalizePath("."),

  # --- input files: EDIT THESE PATHS -----------------------------------------
  files = list(
    aggregate = "input/DataIP_GaR.csv",      # EU27: Time, IP, GAS_PRICE, ...
    brent     = "input/DataOIL.csv",         # Time, BRENT_PRICE, ...
    panel     = "input/country_sector.csv",  # Time, nace_r2, geo, IP, GAS_PRICE, BRENT_PRICE
    eu_sectors = list(                       # optional EU27 sector CSVs
      energy = "input/EU27_MIG_energy.csv"   # Time, IP, GAS_PRICE
    ),
    ciss = "input/DataCISS.csv"              # ECB CISS, monthly averages
  ),

  # --- specification (Dec 2026) ----------------------------------------------
  # main: IP lag + energy variable + COVID dummy (Mar-Jun 2020, target date)
  # robustness: use_ciss = TRUE adds the ECB CISS (euro area for EU27 data,
  # own country for DE/FR/IT). Outputs go to output<tag>/, data/cache<tag>/.
  use_covid_dummy = TRUE,
  use_ciss = FALSE,

  # --- estimation settings ---------------------------------------------------
  horizons = 1:12,          # coefficient figures
  horizons_density = c(1, 3, 6, 12),  # skew-t fitting (slow) -- extend to 1:12 for final run
  taus = seq(0.05, 0.95, by = 0.05),
  n_boot = 1000,            # block-bootstrap replications
  use_cache = TRUE,         # cache skew-t fits (spec-specific names, no collisions)
  seed = 123
)

## ---- dependencies ----------------------------------------------------------
required <- c("quantreg", "sn", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0)
  stop("Install missing packages first: install.packages(c(",
       paste0('"', missing, '"', collapse = ", "), "))")

## ---- specifications to run ----------------------------------------------
.spec_sets <- list(main  = c(use_covid_dummy = TRUE,  use_ciss = FALSE),
                   ciss  = c(use_covid_dummy = TRUE,  use_ciss = TRUE),
                   nodum = c(use_covid_dummy = FALSE, use_ciss = FALSE))
.run_specs <- c("main", "ciss")
.args <- commandArgs(trailingOnly = TRUE)
if (length(.args) > 0) .run_specs <- .args
.bad <- setdiff(.run_specs, names(.spec_sets))
if (length(.bad) > 0) stop("unknown spec(s): ", paste(.bad, collapse = ", "),
                           "; use main, ciss or nodum")

## ---- pipeline --------------------------------------------------------------
# Stage scripts are sourced into the global environment and define their own
# variables (specs, sp, ds, ...), so this loop only uses dot-prefixed names.
.summary <- data.frame(spec = character(), stage = character(),
                       status = character(), minutes = numeric(),
                       message = character(), stringsAsFactors = FALSE)
.run_stage <- function(stage, title, spec) {
  message(sprintf("=== %s: %s [spec %s] ===", sub("_.*", "", stage), title, spec))
  set.seed(cfg$seed)
  t0 <- Sys.time()
  msg <- tryCatch({
    source(file.path(cfg$root, "scripts", stage), local = FALSE)
    ""
  }, error = function(e) {
    message("FAILED: ", conditionMessage(e))
    paste("ERROR:", conditionMessage(e))
  })
  .summary[nrow(.summary) + 1, ] <<- list(
    spec, sub("_.*", "", stage), if (nzchar(msg)) "FAIL" else "OK",
    as.numeric(difftime(Sys.time(), t0, units = "mins")), msg)
  invisible(NULL)
}

.t_all <- Sys.time()
set.seed(cfg$seed)
message("=== 00: data construction ===")
source(file.path(cfg$root, "scripts", "00_read_data.R"), local = FALSE)
.run_stage("01_exceedance.R", "exceedance correlations (motivation)", "-")

for (.spec in .run_specs) {
  cfg$use_covid_dummy <- .spec_sets[[.spec]][["use_covid_dummy"]]
  cfg$use_ciss        <- .spec_sets[[.spec]][["use_ciss"]]
  .run_stage("02_exploratory_qr.R", "exploratory quantile regressions", .spec)
  .run_stage("03_density_gar.R", "skew-t densities / GaR", .spec)
  .run_stage("04_subsample.R", "subsample comparison", .spec)
  .run_stage("05_countries.R", "country analysis", .spec)
}

message(sprintf("\n=== Summary (%.1f minutes) ===",
                as.numeric(difftime(Sys.time(), .t_all, units = "mins"))))
for (.i in seq_len(nrow(.summary))) {
  message(sprintf("%-4s  %-6s %s  %6.1f min  %s", .summary$status[.i],
                  .summary$spec[.i], .summary$stage[.i], .summary$minutes[.i],
                  .summary$message[.i]))
}
.n_fail <- sum(.summary$status == "FAIL")
message(sprintf("%d of %d stage runs failed. Outputs: output/ (main), output_CISS/, output_noDUM/",
                .n_fail, nrow(.summary)))
if (.n_fail > 0 && !interactive()) quit(status = 1)
