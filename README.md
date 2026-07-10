# Antibody-kinetics NLME modeling: robustness and prediction experiments

R code for fitting a phenomenological piecewise-exponential model of SARS-CoV-2
anti-spike binding antibody (SAb) kinetics to longitudinal data from a
mixed-regimen (ChAd-BNT / BNT-BNT), multi-event (primary series, booster,
breakthrough infection) cohort, using nonlinear mixed-effects (NLME) modeling.

Each script (`E1.R`–`E5.R`) is standalone and reproduces one experiment.

## Model

Antibody level `A(t)` is a continuous piecewise-exponential trajectory whose
growth/decay rate switches at immune-event times and at the corresponding
peak-response times. Up to 7 rate parameters (`k1`–`k7`), 3 peak-time parameters
(`tau2`, `tau3`, `taub`) and an initial level (`A0`) are estimated as fixed
effects, with independent random effects per parameter (NLME). Fitting uses the
SAEM algorithm. Subjects without breakthrough infection follow a 5-segment form;
those with breakthrough infection follow the full 7-segment form.

## Experiments

| Script | Purpose |
|--------|---------|
| `E1.R` | Compare fitting strategies: separate per regimen (M1), pooled without covariate (M2), pooled with a regimen covariate (M3). 5-fold CV, population prediction. |
| `E2.R` | Borrowing: keep the reference regimen (AZ) full and add the new regimen (PF) incrementally; assess whether the established fit is preserved and the new regimen is well estimated. |
| `E3.R` | Measurement thinning (non-breakthrough cohort): vary the number and timing of retained measurements to assess robustness of kinetics recovery and identify informative timepoints. |
| `E4.R` | Sparse forward prediction, post-2nd-dose to pre-booster: predict the target window from early anchor measurements using individual empirical-Bayes estimates. |
| `E5.R` | Sparse forward prediction, post-booster onward (non-breakthrough cohort). |

## Requirements

- R (>= 4.5)
- Packages: `nlmixr2`, `rxode2`, `dplyr`, `tidyr`, `readr`
  (`nlmixr2`/`rxode2` require a working C/C++ toolchain, e.g. Rtools on Windows.)

```r
install.packages(c("nlmixr2", "rxode2", "dplyr", "tidyr", "readr"))
```

## Input data format

A single wide-format CSV, one row per subject. The scripts expect these columns:

| Column | Description |
|--------|-------------|
| `Vaccine` | Regimen label; `"AZ"` = ChAd-BNT, `"PF"` = BNT-BNT |
| `1stVaccine`, `2ndVaccine`, `3rdVaccine` | Dose dates (parseable by `as.Date`) |
| `BI` | Breakthrough-infection date, or `NA` if none |
| `Sab1Val` … `Sab9Val` | Antibody measurements (missing values allowed) |
| `Sab1Date` … `Sab9Date` | Corresponding measurement dates |

Measurement and event times are converted internally to days since the first
dose. Set the input path via `CONFIG$input_csv` at the top of each script.

## Usage

```bash
Rscript E1.R
```

Each script writes CSV outputs (fold assignments, parameter estimates with RSE,
per-subject sRMSE/MAPE metrics, and predictions) to its own `results*` directory.
Fitting is time-consuming; SAEM iteration counts are set in `CONFIG$saem_niter`.

## Metrics

Predictions are compared with observations on the log10 scale.
`sRMSE` is the per-subject RMSE normalized by the subject's mean log10
observation; `MAPE` is the mean absolute percentage error on the log10 scale.
E1–E3 use population predictions (random effects set to zero); E4–E5 use
individual empirical-Bayes predictions.
