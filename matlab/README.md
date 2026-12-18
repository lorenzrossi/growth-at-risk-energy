# MATLAB code (codice_ipgas)

The original MATLAB implementation of the paper. The R and Python pipelines in
this repository are ports of it and follow the same conventions (NGPI/NOPI via
`netIncrease.m`, COVID dummy via `covidDummy.m` / `targetDummy.m`, CISS via
`loadCISS.m`, block bootstrap via `blockBootIdx.m`).

## Run everything

```matlab
RunAllSpecs   % from this folder
```

`RunAllSpecs.m` runs the 14 scripts below for the main spec (IP lag + price +
COVID dummy) and the robustness spec (+ CISS: euro area for EU27 data, own
country for Germany/Italy/France). Edit the `specs` and `scripts` lists at its
top to run a subset. Failing scripts are logged and skipped; the summary and
the full output go to `RunAllSpecs_log.txt`. Output folders and density caches
carry the spec tag (`''`, `_CISS`, `_noDUM`).

| Group | Scripts |
|---|---|
| Main density / GaR results | `MainIPNGPI`, `MainIPGas`, `MainIPBrent`, `MainIPNOPI` |
| Exploratory quantile regressions | `ExploratoryAndFit_NGPI`, `ExploratoryAndFit` (gas), `ExploratoryAndFitBP`, `ExploratoryAndFitNOPI` |
| Pre-2020 subsample | `SUB_NGPI`, `SUB_analysis`, `SUB_BP` |
| Countries | `Germany`, `Italy`, `France` |

Each script can also be run on its own; the `useCovidDummy` / `useCISS`
switches at its top set the spec.

## Data

Only code and `DataCISS.csv` (ECB CISS, monthly averages) are tracked. The
scripts also need the `.mat` data files, which are not in the repository:
`DataIP_GaR.mat`, `DataOIL.mat`,
`DataIP_GaR_MIG_-_energy_(except_section_E).mat`, `datasets_mat/`,
`sector_datasets/` and the per-country folders `Germany/`, `Italy/`, `France/`.
Put them in this folder before running. Figures, tables, `.mat` caches and the
run log are ignored by git.

Third-party code: `azzalini/` (skew-t distribution functions), `cgm/` and
`nonpar/` (conditional-density benchmarks).
