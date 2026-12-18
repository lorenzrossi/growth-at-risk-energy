#!/usr/bin/env python3
"""Master script for the GaR project (Python port).

Runs the full pipeline from raw CSVs to figures with a fixed seed, for the
main specification and the CISS robustness specification in one go.

Usage (from the python_pipeline folder):
    python run_all.py                    # both specs: main and ciss
    python run_all.py --specs main       # main spec only
    python run_all.py --specs main ciss nodum
    python run_all.py --stages 02 03     # only some stages (00 always runs)

Specs:  main  = IP lag + energy variable + COVID dummy        -> output/
        ciss  = IP lag + energy variable + CISS + COVID dummy -> output_CISS/
        nodum = IP lag + energy variable, no dummy            -> output_noDUM/
Stage 01 (exceedance correlations) does not depend on the spec and runs once,
into output/. A failing stage is reported and skipped; the summary at the end
lists every stage, and the exit code is 1 if any failed.
"""

from __future__ import annotations

import argparse
import pickle
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

from gar import (build_datasets, qr_direct, coef_table, step2_match,
                 exceedance_correl, trailing_mean, covid_dummy, load_ciss)
from gar.plots import (plot_coef_by_horizon, plot_coef_by_quantile,
                       plot_qr_scatter, plot_fan, plot_es_longrise,
                       plot_inverse_cdf, plot_exceedance)

# ---------------- configuration (EDIT PATHS HERE) ----------------
ROOT = Path(__file__).resolve().parent
CFG = {
    "files": {
        "aggregate": ROOT / "input" / "DataIP_GaR.csv",
        "brent": ROOT / "input" / "DataOIL.csv",
        "panel": ROOT / "input" / "country_sector.csv",
        "eu_sectors": {"energy": ROOT / "input" / "EU27_MIG_energy.csv"},
        "ciss": ROOT / "input" / "DataCISS.csv",   # ECB CISS, monthly averages
    },
    # Specification (Dec 2026). Main: IP lag + energy variable + COVID dummy
    # (Mar-Jun 2020, on the target date). Robustness: use_ciss = True adds
    # the ECB CISS (euro area for EU27 data, own country for DE/FR/IT).
    "use_covid_dummy": True,
    "use_ciss": False,
    "horizons": list(range(1, 13)),
    "horizons_density": [1, 3, 6, 12],   # extend to 1..12 for the final run
    "taus": np.round(np.arange(0.05, 0.951, 0.05), 4),
    "n_boot": 1000,
    "use_cache": True,
    "seed": 123,
}
# named specifications: (use_covid_dummy, use_ciss)
SPEC_SETS = {"main": (True, False), "ciss": (True, True), "nodum": (False, False)}


def set_spec(use_covid_dummy: bool, use_ciss: bool) -> None:
    """Switch the specification; output and cache folders follow its tag."""
    global TAG, OUT, CACHE
    CFG["use_covid_dummy"], CFG["use_ciss"] = use_covid_dummy, use_ciss
    TAG = ("" if use_covid_dummy else "_noDUM") + ("_CISS" if use_ciss else "")
    OUT = ROOT / ("output" + TAG)
    CACHE = ROOT / "data" / ("cache" + TAG)


set_spec(CFG["use_covid_dummy"], CFG["use_ciss"])
SPECS = [("Diff_GP", "Nat. Gas Price Change"), ("NGPI", "NGPI"),
         ("Diff_BP", "Brent Price Change"), ("NOPI", "NOPI")]


def clean_xy(d: pd.DataFrame, var: str):
    ok = d["Diff_IP"].notna() & d[var].notna()
    return (d.loc[ok, "Diff_IP"].to_numpy(), d.loc[ok, var].to_numpy(),
            d.loc[ok, "Time"].to_numpy())


def spec_inputs(d, var, area="EA"):
    """y, the energy variable x, the regressor matrix X (x plus CISS in the
    robustness spec), its names, the COVID target dummy and the dates."""
    ok = d["Diff_IP"].notna() & d[var].notna()
    y = d.loc[ok, "Diff_IP"].to_numpy()
    x = d.loc[ok, var].to_numpy()
    tm = d.loc[ok, "Time"].to_numpy()
    X, names = x[:, None], [var]
    if CFG["use_ciss"]:
        X = np.column_stack([x, load_ciss(tm, CFG["files"]["ciss"], area)])
        names = [var, "CISS"]
    dmy = covid_dummy(tm) if CFG["use_covid_dummy"] else None
    return y, x, X, names, dmy, tm


def stage_01_exceedance(dl):
    # spec-independent: always written to output/
    fig = ROOT / "output" / "fig_exceedance"; tab = ROOT / "output" / "tab_exceedance"
    tab.mkdir(parents=True, exist_ok=True)
    pairs = [("aggregate", "Diff_GP", "EU27_IP_vs_Gas"),
             ("aggregate", "Diff_BP", "EU27_IP_vs_Oil")]
    for geo in ("Germany", "France", "Italy"):
        key = f"{geo}.Manufacturing"
        if key in dl:
            pairs += [(key, "Diff_GP", f"{geo}_IP_vs_Gas"),
                      (key, "Diff_BP", f"{geo}_IP_vs_Oil")]
    for ds, var, name in pairs:
        d = dl[ds]
        y, x, tm = clean_xy(d, var)
        ex = pd.DatetimeIndex(tm).year != 2020
        full = exceedance_correl(y, x)
        ex20 = exceedance_correl(y[ex], x[ex])
        full["table"].to_csv(tab / f"{name}_full.csv", index=False)
        ex20["table"].to_csv(tab / f"{name}_ex2020.csv", index=False)
        plot_exceedance(full["table"], ex20["table"],
                        title=f"{name}  (HTZ p = {full['pval']:.3f})",
                        filename=fig / f"{name}.pdf")
        j90 = (full["table"]["threshold"] - 0.90).abs().idxmin()
        print(f"01: {name:24s} HTZ p={full['pval']:.3f} | "
              f"n@0.9 lower={full['table'].loc[j90, 'n_lower']} "
              f"upper={full['table'].loc[j90, 'n_upper']}")


def stage_02_exploratory(dl):
    fig = OUT / "fig_exploratory"; tab = OUT / "tab_exploratory"
    tab.mkdir(parents=True, exist_ok=True)
    datasets = {"aggregate": "aggregate"}
    if "EU27.energy" in dl:
        datasets["energy"] = "EU27.energy"
    for ds, key in datasets.items():
        d = dl[key]
        for var, label in SPECS:
            if var not in d.columns:
                continue
            y, x, X, xn, dmy, _ = spec_inputs(d, var)
            res = qr_direct(y, X, horizons=CFG["horizons"], taus=CFG["taus"],
                            include_lag_y=True, target="point",
                            n_boot=CFG["n_boot"], seed=CFG["seed"],
                            var_names=["Intercept", *xn, "Diff_IP_lag"],
                            target_dummy=dmy)
            coef_table(res, var).to_csv(tab / f"{ds}_{var}_coefs.csv",
                                        index=False)
            for tau in (0.05, 0.95):
                plot_coef_by_horizon(res, var, tau, label,
                    filename=fig / f"{ds}_{var}_Q{round(100*tau):02d}_vs_horizon.pdf")
            for h in [hh for hh in (1, 3, 6, 12) if hh in res]:
                plot_coef_by_quantile(res, var, h, label,
                    filename=fig / f"{ds}_{var}_coef_by_quantile_H{h}.pdf")
                plot_qr_scatter(res, y, x, h, x_label=label,
                    filename=fig / f"{ds}_{var}_scatter_H{h}.pdf")
            print(f"02: {ds} / {var:8s} done (n={res[1]['n']})")


def stage_03_density(dl):
    fig = OUT / "fig_density"
    CACHE.mkdir(parents=True, exist_ok=True)
    focus_dates = [np.datetime64("2020-04-01"), np.datetime64("2022-03-01")]
    datasets = {"AGG": "aggregate"}
    if "EU27.energy" in dl:
        datasets["ENERGY"] = "EU27.energy"
    for ds, key in datasets.items():
        d = dl[key]
        for var, label in SPECS:
            if var not in d.columns:
                continue
            y, x, X, xn, dmy, tm = spec_inputs(d, var)
            res_m = qr_direct(y, X, horizons=CFG["horizons_density"],
                              taus=CFG["taus"], include_lag_y=True,
                              target="average", target_dummy=dmy,
                              var_names=["Intercept", *xn, "Diff_IP_lag"])
            # benchmark without the energy variable (keeps CISS if used)
            Xi = X[:, 1:] if X.shape[1] > 1 else None
            res_i = qr_direct(y, Xi, horizons=CFG["horizons_density"],
                              taus=CFG["taus"], include_lag_y=True,
                              target="average", target_dummy=dmy)
            for h in CFG["horizons_density"]:
                cache = CACHE / f"match_{var}_{ds}_H{h}.pkl"
                m = None
                if cache.exists() and CFG["use_cache"]:
                    m = pickle.loads(cache.read_bytes())
                    if "kelley" not in m["full"]:   # cache predates the
                        m = None                    # quantile-based measures
                if m is None:
                    yq_unc = np.nanquantile(trailing_mean(y, h), CFG["taus"])
                    m = {"full": step2_match(res_m[h]["yq"], yq_unc, CFG["taus"]),
                         "iponly": step2_match(res_i[h]["yq"], yq_unc, CFG["taus"])}
                    cache.write_bytes(pickle.dumps(m))
                r = res_m[h]
                plot_es_longrise(m["full"], tm,
                    title=f"ES and Longrise, {var} ({ds}, h = {h})",
                    filename=fig / f"ES_{var}_{ds}_H{h}.pdf")
                plot_fan(r, tm, trailing_mean(y, h),
                    title=f"Predicted distribution, {var} ({ds}, h = {h})",
                    filename=fig / f"Fan_{var}_{ds}_H{h}.pdf")
                for fd in focus_dates:
                    jt = np.flatnonzero(tm == fd)
                    if len(jt) == 1 and jt[0] + h < len(tm):
                        plot_inverse_cdf(m["full"], m["iponly"], r, int(jt[0]), h,
                            labels=(f"IP and {label}", "IP only", "Raw QR"),
                            filename=fig / f"InvCDF_{var}_{ds}_H{h}_"
                                     f"{pd.Timestamp(fd):%Y_%m}.pdf")
                pd.DataFrame({"Time": tm, "GaR05": m["full"]["gar"],
                              "ES": m["full"]["shortfall"],
                              "Longrise": m["full"]["longrise"],
                              "Median": m["full"]["median"],
                              "Range_Q95_Q05": m["full"]["range"],
                              "KelleySkewness": m["full"]["kelley"],
                              "TailWeight": m["full"]["tail_weight"],
                              "nu": m["full"]["par"][:, 3]}
                             ).to_csv(fig / f"GaR_{var}_{ds}_H{h}.csv",
                                      index=False)
                print(f"03: {ds} / {var} h={h} done "
                      f"(crossed: {m['full']['n_crossed']})")


def stage_04_subsample(dl):
    fig = OUT / "fig_subsample"; tab = OUT / "tab_subsample"
    tab.mkdir(parents=True, exist_ok=True)
    import matplotlib.pyplot as plt
    datasets = {"aggregate": ("aggregate", 0.05)}
    if "EU27.energy" in dl:
        datasets["energy"] = ("EU27.energy", 0.95)
    for ds, (key, tau_show) in datasets.items():
        d = dl[key]
        yr = np.asarray(pd.DatetimeIndex(d["Time"]).year)
        # each sample = (rows kept, dates excluded from (t, t+h) pairs)
        masks = {"full": (np.ones(len(d), bool), None),
                 "pre2020": (yr <= 2019, None),
                 "ex2020": (np.ones(len(d), bool), yr == 2020)}
        for var, label in SPECS[:3]:
            if var not in d.columns:
                continue
            tabs = []
            for mn, (mask, excl) in masks.items():
                dd = d.loc[mask].reset_index(drop=True)
                ok = (dd["Diff_IP"].notna() & dd[var].notna()).to_numpy()
                # same regressors as the spec (CISS in the robustness spec)
                y, x, X, xn, dmy, _ = spec_inputs(dd, var)
                # ex-2020: keep the calendar intact and drop the (t, t+h)
                # pairs that touch 2020, so no pair spans the gap
                ex = None if excl is None else np.asarray(excl)[mask][ok]
                # the COVID dummy only enters the full sample: pre-2020 has no
                # flagged month and ex-2020 already drops those pairs
                if mn != "full":
                    dmy = None
                res = qr_direct(y, X, horizons=CFG["horizons"],
                                taus=CFG["taus"], include_lag_y=True,
                                target="point", n_boot=CFG["n_boot"],
                                seed=CFG["seed"], exclude=ex, target_dummy=dmy,
                                var_names=["Intercept", *xn, "Diff_IP_lag"])
                t = coef_table(res, var); t["sample"] = mn
                tabs.append(t)
            tab_all = pd.concat(tabs, ignore_index=True)
            tab_all.to_csv(tab / f"{ds}_{var}_subsamples.csv", index=False)

            df = tab_all[np.isclose(tab_all["tau"], tau_show)]
            fig_, ax = plt.subplots(figsize=(7.5, 4.5))
            for mn, g in df.groupby("sample"):
                ax.plot(g["h"], g["coef"], lw=2, label=mn)
                ax.fill_between(g["h"], g["coef"] - 1.96 * g["se"],
                                g["coef"] + 1.96 * g["se"], alpha=.12)
            ax.axhline(0, ls="--", c="k", lw=1)
            ax.set(xlabel="Horizon (months)", ylabel=f"{label} coefficient",
                   title=f"{label}, Q {tau_show:.2f}: subsample comparison ({ds})")
            ax.legend()
            (fig / f"{ds}_{var}_Q{round(100*tau_show):02d}_subsamples.pdf"
             ).parent.mkdir(parents=True, exist_ok=True)
            fig_.savefig(fig / f"{ds}_{var}_Q{round(100*tau_show):02d}_subsamples.pdf",
                         bbox_inches="tight")
            plt.close(fig_)
            print(f"04: {ds} / {var} done")


def stage_05_countries(dl):
    fig = OUT / "fig_countries"; tab = OUT / "tab_countries"
    tab.mkdir(parents=True, exist_ok=True)
    for geo in ("Germany", "Italy", "France"):
        keys = [k for k in dl if k.startswith(f"{geo}.")]
        for sec_label, pat in (("Manufacturing", "Manufacturing"),
                               ("Energy", "energy")):
            key = next((k for k in keys if pat.lower() in k.lower()), None)
            if key is None:
                continue
            d = dl[key]
            for var, label in SPECS:
                if var not in d.columns:
                    continue
                area = {"Germany": "DE", "France": "FR", "Italy": "IT"}[geo]
                y, x, X, xn, dmy, _ = spec_inputs(d, var, area)
                res = qr_direct(y, X, horizons=CFG["horizons"],
                                taus=CFG["taus"], include_lag_y=True,
                                target="point", n_boot=CFG["n_boot"],
                                seed=CFG["seed"], target_dummy=dmy,
                                var_names=["Intercept", *xn, "Diff_IP_lag"])
                coef_table(res, var).to_csv(
                    tab / f"{geo}_{sec_label}_{var}_coefs.csv", index=False)
                for tau in (0.05, 0.95):
                    plot_coef_by_horizon(res, var, tau,
                        f"{geo} {sec_label} - {label}",
                        filename=fig / f"{geo}_{sec_label}_{var}_"
                                       f"Q{round(100*tau):02d}.pdf")
                print(f"05: {geo} / {sec_label} / {var} done")


STAGES = {"01": "exceedance correlations",
          "02": "exploratory quantile regressions",
          "03": "skew-t densities / GaR",
          "04": "subsample comparison",
          "05": "country analysis"}


def run_stage(code, dl, summary, spec):
    fn = {"01": stage_01_exceedance, "02": stage_02_exploratory,
          "03": stage_03_density, "04": stage_04_subsample,
          "05": stage_05_countries}[code]
    print(f"=== {code}: {STAGES[code]} [spec {spec}] ===")
    np.random.seed(CFG["seed"])
    t0 = time.time()
    try:
        fn(dl)
        summary.append((spec, code, "OK", time.time() - t0, ""))
    except Exception as err:   # log, skip, carry on with the next stage
        traceback.print_exc()
        summary.append((spec, code, "FAIL", time.time() - t0, str(err)))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--specs", nargs="+", default=["main", "ciss"],
                    choices=sorted(SPEC_SETS))
    ap.add_argument("--stages", nargs="+", default=sorted(STAGES),
                    choices=sorted(STAGES))
    args = ap.parse_args(argv)

    np.random.seed(CFG["seed"])
    print("=== 00: data construction ===")
    dl = build_datasets(CFG["files"])
    (ROOT / "data").mkdir(exist_ok=True)
    print(f"    {len(dl)} datasets: {', '.join(sorted(dl))}")

    summary = []
    t_all = time.time()
    if "01" in args.stages:
        run_stage("01", dl, summary, "-")
    for spec in args.specs:
        set_spec(*SPEC_SETS[spec])
        for code in [c for c in sorted(STAGES) if c != "01" and c in args.stages]:
            run_stage(code, dl, summary, spec)

    print(f"\n=== Summary ({(time.time() - t_all) / 60:.1f} minutes) ===")
    for spec, code, status, sec, msg in summary:
        print(f"{status:4s}  {spec:6s} {code}  {sec / 60:6.1f} min  {msg}")
    n_fail = sum(st == "FAIL" for _, _, st, _, _ in summary)
    print(f"{n_fail} of {len(summary)} stage runs failed. "
          f"Outputs: output/ (main), output_CISS/, output_noDUM/")
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
