# 04_subsample.R -- subsample comparison: pre-2020 vs full vs ex-2020.
# Replaces: SUB_analysis.m, SUB_NGPI.m, SUB_BP.m (and adds the ex-2020
# robustness recommended in the review: full sample minus calendar 2020).

source(file.path(cfg$root, "R", "utils.R"))
source(file.path(cfg$root, "R", "quantile_reg.R"))
source(file.path(cfg$root, "R", "plots.R"))

dl <- readRDS(file.path(cfg$root, "data", "prepared.rds"))
out_dir <- file.path(cfg$root, paste0("output", spec_tag(cfg)))
fig_dir <- file.path(out_dir, "fig_subsample")
tab_dir <- file.path(out_dir, "tab_subsample")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

specs <- list(
  list(var = "Diff_GP", label = "Nat. Gas Price Change", tau = 0.05),
  list(var = "NGPI",    label = "NGPI",                  tau = 0.05),
  list(var = "Diff_BP", label = "Brent Price Change",    tau = 0.05)
)
datasets <- c(aggregate = "aggregate")
if ("EU27.energy" %in% names(dl)) datasets <- c(datasets, energy = "EU27.energy")

# mask: rows kept (a contiguous sample); excl: dates whose (t, t+h) pairs are
# dropped while the calendar stays intact (ex-2020). Deleting the 2020 rows
# instead would splice Dec-2019 regressors onto 2021 outcomes.
# Regressors follow the spec (CISS in the robustness spec). The COVID dummy
# only enters the full sample: pre-2020 has no flagged month and ex-2020
# already drops the pairs that touch 2020.
fit_sample <- function(d, var, mask, excl = NULL, use_dummy = FALSE) {
  dd <- d[mask, , drop = FALSE]
  ok <- stats::complete.cases(dd$Diff_IP, dd[[var]])
  si <- spec_inputs(dd, var, cfg)
  qr_direct(si$y, si$X,
            horizons = cfg$horizons, taus = cfg$taus,
            include_lag_y = TRUE, target = "point", n_boot = cfg$n_boot,
            var_names = c("Intercept", si$names, "Diff_IP_lag"),
            exclude = if (is.null(excl)) NULL else excl[mask][ok],
            target_dummy = if (use_dummy) si$dummy else NULL)
}

for (ds in names(datasets)) {
  d <- dl[[datasets[ds]]]
  yr <- as.integer(format(d$Time, "%Y"))
  all_rows <- rep(TRUE, nrow(d))
  masks <- list(full    = list(rows = all_rows, excl = NULL),
                pre2020 = list(rows = yr <= 2019, excl = NULL),
                ex2020  = list(rows = all_rows, excl = yr == 2020))
  # for the energy sector the paper focuses on the upper tail
  taus_show <- if (ds == "energy") c(0.95) else c(0.05)

  for (sp in specs) {
    if (!sp$var %in% names(d)) next
    tabs <- list()
    for (mn in names(masks)) {
      res <- fit_sample(d, sp$var, masks[[mn]]$rows, masks[[mn]]$excl,
                        use_dummy = (mn == "full"))
      tt <- coef_table(res, sp$var); tt$sample <- mn
      tabs[[mn]] <- tt
    }
    tab <- do.call(rbind, tabs)
    utils::write.csv(tab, file.path(tab_dir,
                     sprintf("%s_%s_subsamples.csv", ds, sp$var)), row.names = FALSE)

    for (tau in taus_show) {
      df <- tab[abs(tab$tau - tau) < 1e-9, ]
      p <- ggplot(df, aes(h, coef, colour = sample)) +
        geom_ribbon(aes(ymin = coef - 1.96 * se, ymax = coef + 1.96 * se,
                        fill = sample), alpha = .15, colour = NA) +
        geom_line(linewidth = 1) +
        geom_hline(yintercept = 0, linetype = 2) +
        scale_x_continuous(breaks = unique(df$h)) +
        labs(x = "Horizon (months)", y = paste(sp$label, "coefficient"),
             title = sprintf("%s, Q %.2f: full vs pre-2020 vs ex-2020 (%s)",
                             sp$label, tau, ds)) +
        gar_theme()
      save_pdf(p, file.path(fig_dir, sprintf("%s_%s_Q%02d_subsamples.pdf",
                                             ds, sp$var, round(100 * tau))))
    }
    message(sprintf("04: %s / %s done", ds, sp$var))
  }
}

message("04_subsample complete.")
