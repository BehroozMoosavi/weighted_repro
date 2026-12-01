# Experiment 3: resolution status of every replication

These files are produced by `codes/aggregate_exp3_status.R` from the per-replication
output of `codes/eff.R` (folders `n_<n>_eps_<eps>_eff/logistic/rep_XXXX.csv`), for the
16 cells n in {100, 200, 500, 1000} and epsilon in {0.1, 0.3, 1, 3}, with 1000
replications per cell.

| File | Content |
|---|---|
| `exp3_status_by_cell.csv` | One row per cell: numbers of resolved, unresolved, empty (no accepted value) and missing replications; coverage among resolved replications with an exact 95% interval; coverage over all 1000 replications with every failure counted as a miss (`coverage_lower_all`) or as a cover (`coverage_upper_all`); mean width; number of intervals of width at least 19; and a check against `summary/Repro_logistic.csv`. |
| `exp3_failed_reps.csv` | Every replication that is not resolved, with its cell, replication number and status. |
| `exp3_status_table.tex` | LaTeX version of the per-cell counts and coverage. |

Summary: all 16,000 replication files are present; none is unresolved; six replications
(at most two per cell) accepted no value of beta1. Counting those six as misses, coverage
over all 1000 replications is at least 0.937 in every cell, above the finite-R bound 0.90050.
The recomputed counts agree with `Repro_logistic.csv` in all 16 cells.

To reproduce: set `ROOT_DIR` at the top of `codes/aggregate_exp3_status.R` to the
folder containing the 16 `n_<n>_eps_<eps>_eff` folders and run
`source("codes/aggregate_exp3_status.R")` in R.
