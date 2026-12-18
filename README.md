# growth-at-risk-energy

Replication code for **"The effects of gas and oil prices on European
industrial production: a Growth-at-Risk approach"** (Lorenzo Rossi,
University of Milan).

The paper applies the Growth-at-Risk framework of Adrian, Boyarchenko &
Giannone (2019, *AER*) to European industrial production, conditioning on
gas and oil price dynamics (price changes and Hamilton-style net price
increases, NGPI/NOPI), at the EU27 aggregate, sector (MIG energy), and
country level (Germany, Italy, France), over 2004–2023 monthly data.

## Repository layout

```
r_pipeline/        R implementation      (quantreg + sn + ggplot2)
python_pipeline/   Python implementation (statsmodels + scipy + matplotlib)
matlab/            original MATLAB code (codice_ipgas); see matlab/README.md
```

Each implementation has one entry point that runs everything for the main
and the CISS robustness specification: `Rscript run_all.R`,
`python run_all.py`, and `RunAllSpecs.m` in MATLAB.

The two pipelines are functionally equivalent and share the same input CSVs
(bundled in each `input/` folder) and the same conventions:

- one canonical NGPI/NOPI construction, identical to `netIncrease.m` in the
  MATLAB code: p = 100·log(P) of the price level, then Hamilton's net
  increase NI_t = max(0, p_t − max(p_{t−1}, …, p_{t−12})). The first 12
  months have no complete look-back window and are missing (not 0), so
  2004 drops out of every NGPI/NOPI regression;
- specification: the main model is IP lag + energy variable + a COVID
  dummy for Mar–Jun 2020; the robustness model adds the ECB CISS (euro area
  for EU27 data, own country for DE/FR/IT; `input/DataCISS.csv`, monthly
  averages of `CISS.D.<area>.Z0Z.4F.EC.SS_CIN.IDX`). Switch with
  `use_covid_dummy` / `use_ciss` in the config; outputs go to
  `output<tag>/`. The dummy enters each (t, t+h) pair on the target window
  (1 if the target uses a flagged month) and fitted quantiles set it to 0,
  identical to `covidDummy.m` / `targetDummy.m` in the MATLAB code;
- ex-2020 robustness keeps the calendar intact and drops every (t, t+h)
  pair that touches 2020 (`exclude =` in `qr_direct`), instead of deleting
  the 2020 rows and splicing Dec-2019 regressors onto 2021 outcomes;
- the skew-t is matched to all 19 estimated quantiles (5…95) by least
  squares, with ν on the integer grid 2…20 (a floor is available only as a
  robustness check);
- the distribution is described by quantile-based measures that exist for
  any ν: GaR, ES and Longrise (midpoint rule, step 0.001), the Q95 − Q05
  range, Kelley skewness (Q95 + Q05 − 2·Q50)/(Q95 − Q05), tail weight
  (Q95 − Q05)/(Q75 − Q25) and the ABG relative entropy. Moments come from the
  analytical cumulants and are kept for reference only (missing when ν ≤ k);
- direct-projection quantile regressions at horizons 1–12, τ = 0.05…0.95,
  with either the single-month target (coefficient figures) or the
  Adrian-et-al. h-month-average target (density/GaR results);
- moving-block bootstrap inference (Künsch 1989), block length max(12, h);
- skew-t (Azzalini–Capitanio) quantile matching profiling over integer ν,
  with quantile-crossing rearrangement;
- exceedance correlations (Ang & Chen 2002) with the Hong–Tu–Zhou test,
  tail sample sizes, and ex-2020 robustness;
- fixed seed (123) end to end.

## Quick start

Python (validated end-to-end):

```sh
cd python_pipeline
pip install -r requirements.txt
python validate_core.py     # must print 14/14 PASS
python run_all.py
```

R:

```sh
cd r_pipeline
Rscript -e 'install.packages(c("quantreg","sn","ggplot2"))'
Rscript validate_core.R
Rscript run_all.R
```

Each pipeline README documents inputs, configuration, and the one missing
optional input (`EU27_MIG_energy.csv`, the EU-level MIG-energy sector series)
needed for the EU energy-sector results.

## Data

Input CSVs are derived from Eurostat (industrial production, sts_inpr_m),
TTF natural gas and Brent oil price series. If you make this repository
public, check the redistribution terms of the underlying data providers.
