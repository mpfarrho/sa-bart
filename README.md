# Scenario Analysis with Multivariate Bayesian Machine Learning Models

> These codes come without technical support of any kind. The code is free to use, provided that the paper is cited properly.

Replication files for *"Scenario Analysis with Multivariate Bayesian Machine Learning Models"* by Michael Pfarrhofer and Anna Stelzer ([arXiv:2502.08440](https://arxiv.org/abs/2502.08440)).

## Contents

| Category | Files |
|---|---|
| Core methods & estimation | `func_nsst-core.R`, `func_nsst-fx.R`, `func_nsst-est.R`, `func_nsst-diag.R`, `func_nsst-girf.R`, `func_girf-app.R`, `func_nsst-aux.R` |
| Application drivers | `est_cf.R` (Sections 5.2–5.3), `est_girf.R` (Section 5.4) |
| Extraction & outputs | `extract_nfci.R`, `extract_dfa.R`, `extract_girf.R`, `outputs_data.R`, `outputs.R`, `theme_paper.R` |
| Appendix illustrations | `fig_example.R` (Figure A.1), `fig_linear_check.R` (Figure A.2) |
| Data & source files | `func_data.R`, `data/data.csv`, `data/variables.csv`, `outputs/source/*.csv` |
| Tests | `tests/test_*.R` |

Run all scripts from the repository root.

## Workflow

**Figures, tables, and text numbers from precomputed source files:**

```bash
Rscript outputs.R
```

This writes all figures (`outputs/figures/`, `outputs/figures/z_app/`), tables (`outputs/tables/`), and quoted numbers (`outputs/numbers.txt`) from `outputs/source/*.csv` and `data/variables.csv`. Requires `ggplot2`, `scales`, and `patchwork`.

**Full replication from scratch:**

1. **Estimate models and scenarios:** run the rows of `est_cf.R` and `est_girf.R` (`Rscript est_cf.R` / `Rscript est_girf.R` prints the grid; pass a row index to run a row). Outputs are saved to `results_cf/` and `results_irf/`.
2. **Build caches:** run `extract_nfci.R`, `extract_dfa.R`, and `extract_girf.R` to populate `cache/`.
3. **Build source CSVs:** run `outputs_data.R`, `fig_example.R`, and `fig_linear_check.R` to populate `outputs/source/`.
4. **Render outputs:** run `Rscript outputs.R`.

Full replication and `tests/test_*.R` additionally require `parallel`, `posterior`, and `dbarts` 1.0-0 (not on CRAN at the time of writing; install from [commit `f6e299f`](https://github.com/vdorie/dbarts/commit/f6e299ff652e40f5ac55730bf0fdaad117a999d5) via `R CMD INSTALL` with R >= 4.2 and a C++20 compiler).

## Data

`data/data.csv` contains all transformed quarterly series (1976Q1–2025Q4) together with the 2026 Federal Reserve supervisory stress test paths (2026Q1–2029Q1), read via `func_data.R`. `data/variables.csv` lists codes, transformations, sources, recursive blocks, and application memberships.

## Contact

- Michael Pfarrhofer (`michael.pfarrhofer@wu.ac.at`)
