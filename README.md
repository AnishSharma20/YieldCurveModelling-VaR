# Forecasting Value-at-Risk for US Treasury Yields Using Principal Components and Quantile Regression

*The Role of Factor Volatilities, Conditional Correlations and Forecast Combination*

Code for the project thesis TIØ4550, Department of Industrial Economics and Technology Management, NTNU.

**Authors**

- Anish Deep Sharma (anishds@stud.ntnu.no)
- Philip Thomas Jenkins (philiptj@stud.ntnu.no)
- Andrea Engelstad (andengel@stud.ntnu.no)

**Supervisor:** Morten Risstad (morten.risstad@ntnu.no)

Have a good read :)

The forecasts of each model were estimated once and
are stored in `data/`. The scripts here compute every table of the thesis from them and check each table
against the thesis, cell by cell. A second script re-estimates the models from the yields and checks that
the code reproduces the stored forecasts.

## How to read it

Read [`paper.ipynb`](paper.ipynb). It shows the model, the evaluation and, for each part of the thesis,
its code and the resulting tables. Or run the code yourself, from the repository root:

```bash
Rscript run_all.R
```

This takes about two minutes. It writes every table to `output/tables/` and compares it with the thesis
(`check/comparison.csv`). All 33 tables match the thesis cell by cell.

```bash
Rscript check/verify_forecasting.R
```

This takes about 20 minutes. It re-estimates every model from the yields on three forecast days and checks that the results match the stored forecasts (53 of 53 checks pass).

## Structure

| Folder / file | Contents |
|---|---|
| `R/forecasting.R` | The model: data treatment, rolling PCA, EWMA and GARCH factor volatility, quantile regression, the direct portfolio route, CAViaR |
| `R/evaluation.R` | Tick loss, Diebold–Mariano, Holm, Kupiec/Christoffersen, dynamic quantile test, model confidence set, crossing |
| `R/portfolio.R` | Equal-weighted bond portfolio, bottom-up and direct VaR, historical simulation, Basel capital charge |
| `R/settings.R` | Reads the stored forecasts; levels, periods, COMB-ALL |
| `R/tables.R` | Writes the LaTeX tables |
| `analysis/` | One script per part of the thesis (see below) |
| `data/yields.rds` | Daily zero-coupon yields of Liu and Wu (2021), 1985–2025, 360 monthly maturities |
| `data/forecasts_log/`, `data/forecasts_bp/` | Stored forecasts, one file per model, on log-yield changes and on simple differences |
| `data/` (other files) | The portfolio series and direct-route forecasts, correlation coefficients, factor correlations, the published values of Pimentel et al. (2022) |
| `check/compare.R` | Compares every generated table with the thesis (`check/paper_tables/`) |
| `check/verify_forecasting.R` | Re-estimates the models from the yields and compares with the stored forecasts |
| `check/loading_stability.R` | Checks that the PCA loadings are stable between consecutive forecast days (Section 4.1.1) |
| `data-raw/build_data.R` | Documents how `data/` was extracted from the full forecast run (needs the project's working repository; not meant to be run here) |
| `tools/build_notebook.py` | Builds `paper.ipynb` from the code and the generated tables (Python 3.10 or newer) |

## Tables

| Script | Tables |
|---|---|
| `analysis/s5_1_replication.R` | Table 1, A1–A5 |
| `analysis/s5_2_volatility_models.R` | Table 2, B1, B2 |
| `analysis/s5_3_correlations.R` | Table 3, C1–C4 |
| `analysis/s5_4_combination.R` | Tables 4, 5, 6, D1-D4 |
| `analysis/s5_5_components.R` | Table 7, E1 |
| `analysis/s5_6_caviar.R` | Table 8, F1–F3 |
| `analysis/s5_7_portfolio.R` | Tables 9, 10, G1 |
| `analysis/app_h_i.R` | H1, I1, I2 |

## Data

The yields are from Liu, Y. and Wu, J. C. (2021), "Reconstructing the yield curve", *Journal of Financial
Economics* 142(3), 1395–1425, as published by the authors (daily file, full precision).

## Environment

R 4.4 with `data.table`, `quantreg` and `sandwich` for the tables, and in addition `rugarch`, `rmgarch` and
`BEKKs` for `check/verify_forecasting.R`. The forecasts in `data/` were estimated with R 4.4.2 on IDUN; the
checks above were run with R 4.4.3 (data.table 1.18.2.1, quantreg 6.1, sandwich 3.1.1, rugarch 1.5.5,
rmgarch 1.4.2, BEKKs 1.4.6).
