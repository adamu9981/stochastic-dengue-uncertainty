# From noisy data to robust decisions: likelihood-based estimation and
risk-averse optimal control of a stochastic dengue model

Code and data that reproduce every table, figure and number in the paper by
Adamu Yusha'u, Usa Wannasingha Humphries and Angkool Wangwongchai
(King Mongkut's University of Technology Thonburi, Bangkok).

- **MATLAB** handles the model, its estimation, the profile likelihoods, the
  forecasts of the stochastic model, the sensitivity analysis and the control
  analysis.
- **R** handles the forecast benchmarks and the forecast scoring. It also
  provides an independent replication of the unpenalised estimation with the
  package `pomp`.

---

## Contents

| Location | Contents |
|---|---|
| `*.m`, `*.R` | The programs (see the table of steps below) |
| `thailand_monthly_dengue_2010_2025.csv` | The data |
| `*.csv` (all other), `Fig_*.pdf` | The output files and figures exactly as used in the paper |

The programs read and write files in the folder they are run from. The output
files in this repository are the versions used in the paper. Running the steps
below regenerates them in place, with the same contents, because every random
number generator is seeded. The original versions remain in the history of this
repository and in its Zenodo archive.

---

## Requirements

**MATLAB** R2020a or later (R2016b or later if `exportgraphics` is replaced by
`print`). No toolboxes are required. If the Parallel Computing Toolbox is
installed, the `parfor` loops run in parallel; otherwise they run serially and
give the same results.

**R** 4.2 or later, with these packages:

```r
install.packages(c("tidyverse", "forecast", "ranger"))          # benchmarks and scoring
install.packages(c("pomp", "foreach", "doParallel", "doRNG"))   # optional replication
```

On Windows, `pomp` also needs **Rtools** matching the R version
(<https://cran.r-project.org/bin/windows/Rtools/>).

---

## Data

`thailand_monthly_dengue_2010_2025.csv` holds the monthly notified dengue cases
in Thailand, January 2010 to March 2025 (183 months). Its columns are
`month_start` (the first day of the month) and `cases`.

The series was extracted from the OpenDengue database: national extract, case
definition "Total", release `WHO-ALL-2025-Y01-00`.

> Clarke, J., Lim, A., Gupte, P., Pigott, D. M., van Panhuis, W. G., and Brady, O. J.
> A global dataset of publicly available dengue case count data. *Scientific Data* 11, 296 (2024).
> <https://opendengue.org>

The model is fitted to January 2010 – December 2023. Later months are used only
for forecast validation. The data are redistributed under the terms of the
OpenDengue database; please cite the source above if you use them.

---

## How to reproduce the results

Make this folder the working directory in MATLAB and in R, and run the programs
**in the order below**. Each step reads the files written by the earlier steps.
Every random number generator is seeded, so repeated runs give the same results,
up to last-digit differences between software versions.

| Step | Program | Main output | In the paper | Time* |
|---|---|---|---|---|
| 1 | `dengue_if2.m` | `if2_sero_results_1.csv`, `if2_sero_results_2.csv`, `if2_sero_global_results.csv`; deterministic fit printed | Sections 4.3, 4.5 | 1 h |
| 2 | `dengue_profile.m` | `profile_*.csv` (first round) | Section 4.4 | 1.5 h |
| 3 | `dengue_profile2.m` with `ROUND = 2`, then `3`, then `4` | `profile2_*.csv`, `profile3_*.csv`, `profile4_*.csv` | Section 4.4 | 3 h |
| 4 | `dengue_final_eval.m` | `final_estimates.csv` | Section 4.3 | 15 min |
| 5 | `dengue_reestimate.m` | `profile_precise.csv`, `final_estimates_v2.csv`, `table3_v2.csv`, `Fig_profiles_v2.pdf`; half-day-step likelihood printed | Table 3, Figure 3, Section 4.4; Supplementary S4 | 2 h |
| 6 | `dengue_figures.m` | `Fig_data_Thailand.pdf`, `Fig_fit.pdf`, `Fig_sensitivity_R0.pdf`; fit statistics and PRCC values printed | Figures 2, 4, 6; Sections 4.6, 6.1 | 5 min |
| 7 | `dengue_thresholds.m` | thresholds, crossings and Lyapunov exponents printed | Section 4.6 | 5 min |
| 8 | `dengue_forecast.m` | `forecasts_mechanistic.csv`, `refits.csv` | Section 5 | 1 h |
| 9 | `benchmarks_forecast.R` | `forecasts_benchmarks.csv` | Section 5 | 5 min |
| 10 | `score_forecasts.R` | `scores_*.csv`, `Fig_forecasts.pdf`; bootstrap, ensemble and horizon statistics printed | Tables 4–5, Figure 5; Supplementary S6 | 2 min |
| 11 | `dengue_sensitivity.m` | `sensitivity_results.csv` | Table 6 | 1.5 h |
| 12 | `dengue_control.m` | `control_evaluation.csv`, `control_strategies.csv`, `Fig_control_main.pdf`, `Fig_control_x*.pdf` | Table 7, Figure 7; Supplementary Figures S1–S2 | 1.5 h |
| 13 | `dengue_fbs.m` | `fbs_summary.csv`, `fbs_controls.csv`, `Fig_fbs.pdf`; gradient check printed | Table 8, Figure 8, Section 7.4 | 10 min |
| 14 | `dengue_cost_sweep.m` | `cost_sweep_results.csv`, `Fig_cost_sweep.pdf` | Table 9, Figure 9, Section 7.5 | 1 h |
| 15 | `dengue_checks.m` | accuracy of the integration scheme printed | Supplementary S4, Table S2 | 5 min |
| — | `dengue_pomp.R` (optional) | `if2_global_results.csv` | Section 4.3, independent replication | 4 h |

\*Approximate times on a desktop computer without parallel computing.

Figure 1 (the schematic diagram) and Tables 1, 2 and 10 are part of the LaTeX
source of the paper.

### Notes on individual steps

- **Step 1.** `dengue_if2.m` first runs a short smoke test (log-likelihood at the
  starting values about −1621) and a 15-iteration test of iterated filtering.
  The global search (`RUN_SEARCH`) and the deterministic fit (`RUN_DET`) follow.
  The serological penalty is controlled by `sero.use`.
- **Steps 2–3.** The profiles were computed in four rounds, each improving on the
  last. Round 1 is `dengue_profile.m`. Rounds 2–4 are `dengue_profile2.m`, with
  the switch `ROUND` near the top set to 2, 3 and 4 in turn. Each round is
  seeded with the fits of all earlier rounds, so the rounds must be run in order.
- **Step 4** collects every penalised fit from steps 1–3 and re-evaluates the
  best with 20 particle filters of 10,000 particles each.
- **Step 5** re-evaluates every profile point with the same precision as the
  estimate, so that the profiles and the maximum are on one scale. It then
  evaluates the five best candidates a second time, independently, refines the
  best three, and writes the estimate and Table 3. The program can resume: if
  it is restarted, points already in `profile_precise.csv` are skipped.
  - In the paper, step 5 confirmed the estimate of step 4, so
    `final_estimates.csv` was used unchanged by the later steps.
  - If step 5 finds a better estimate in your run, copy
    `final_estimates_v2.csv` to `final_estimates.csv` before step 6.
- **Step 6** also writes `Fig_profiles.pdf`, the profiles before the
  re-evaluation of step 5. The paper uses `Fig_profiles_v2.pdf` from step 5.
  The profile intervals and the number of near-optimal fits that step 6 prints
  use the earlier rule, applied to `final_estimates.csv`. The intervals reported
  in the paper are those of step 5 (`table3_v2.csv`).
- **Steps 8–10.** The rolling-origin forecasts use origins at the end of
  2018–2024; the origin at the end of 2024 gives the January–March 2025 check.
  The exploratory ensemble of Section 5.4 is computed in `score_forecasts.R`.
- **Steps 12–14** use common random numbers, so all strategies are evaluated on
  the same 2000 simulated epidemics. Steps 13 and 14 read `control_strategies.csv`
  from step 12.
  - In `dengue_cost_sweep.m`, add `'habitat'` to `SWEEP` to also vary the cost
    of habitat reduction.
  - Set `DO_CVAR = true` to re-optimise the CVaR strategy as well.

---

## Programs

| File | Contents |
|---|---|
| `dengue_if2.m` | Model, particle filter, iterated filtering (IF2), global search, deterministic fit |
| `dengue_profile.m` | Profile likelihoods, first round |
| `dengue_profile2.m` | Profile likelihoods with warm-start sweeps and seeding, rounds 2–4 |
| `dengue_final_eval.m` | Precise re-evaluation of the best candidates |
| `dengue_reestimate.m` | Precise re-evaluation of the profiles; final estimate, Table 3, Figure 3 |
| `dengue_figures.m` | Figures 2, 4 and 6, and the statistics quoted with them |
| `dengue_thresholds.m` | Stochastic thresholds, their crossings, and top Lyapunov exponents |
| `dengue_forecast.m` | Rolling-origin forecasts of the stochastic model |
| `benchmarks_forecast.R` | Seasonal naive, SARIMA and quantile random forest forecasts |
| `score_forecasts.R` | Weighted interval scores, coverage, bootstrap, ensemble, Figure 5 |
| `dengue_sensitivity.m` | Refits under fifteen alternative assumptions |
| `dengue_control.m` | Deterministic, expected-cost and CVaR strategies |
| `dengue_fbs.m` | Unrestricted deterministic optimum by the forward–backward sweep |
| `dengue_cost_sweep.m` | Strategies when the controls have unequal costs |
| `dengue_checks.m` | Numerical accuracy of the integration scheme |
| `dengue_pomp.R` | Independent R/`pomp` implementation of the unpenalised estimation |

Each MATLAB program is a self-contained function file: the model functions are
repeated in every file, so any program runs on its own once its input files exist.

---

## Model in brief

The model has twelve epidemiological states (eight human classes, the aquatic
stage and three adult mosquito classes). An Ornstein–Uhlenbeck process *X*
represents environmental noise; it multiplies the seasonal biting rate by
exp(*X* − σ²/(4θ)).

- **Time step.** The model runs on a daily step (1/7 week) with a
  semi-implicit, positivity-preserving scheme and an exact update of *X*.
- **Observation model.** Model output is aggregated to calendar months and
  compared with the notified cases through a negative-binomial observation
  model.

See Sections 2 and 4.3 of the paper.

---

## Licence and citation

The code is released under the MIT licence (`LICENSE`). The data remain subject
to the terms of the OpenDengue database. If you use this material, please cite
the paper and this archive (`CITATION.cff`).
