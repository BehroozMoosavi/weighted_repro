# weighted_repro

Code and archived results for the paper

> B. Moosavi Ramezanzadeh and J. Awan, *Finite-Sample Valid and Asymptotically Efficient Simulation-Based Inference*.

The paper studies test statistics for the simulation-based repro method of Awan and Wang (2025) applied to privatized data: a projected Mahalanobis statistic for joint confidence regions, and a Penalized Wald statistic for a target parameter in the presence of nuisance parameters. This repository contains the R code for the three experiments and the supplementary studies, the archived results reported in the paper, and the scripts that build the tables and figures.

The results reported in the paper correspond to release `aos-revision-v1`.

## Repository layout

| Folder | Content |
|---|---|
| `codes/` | Simulation scripts, one per experiment or study |
| `results/` | Archived output of those scripts, as reported in the paper |
| `tabulation/` | Scripts that build the tables and figures from `results/`; they rerun no simulation |

Software versions are recorded in `SESSION_INFO.md`.

## Scripts and the results they produce

| Script | Result in the paper |
|---|---|
| `exp1_coverage.R` | Experiment 1 (location-scale normal with clamping): main coverage and width table |
| `exp1_lambda_grid_optimal.R` | Experiment 1: sensitivity to the penalty weight (Supplement) |
| `exp1_R_point_cloud_sensitivity.R` | Experiment 1: size of the inference cloud (Supplement) |
| `exp1_R_aux_sensitivity.R` | Experiment 1: size of the auxiliary cloud (Supplement) |
| `exp2_linearreg_eff.R` | Experiment 2 (private linear regression): slope test, Penalized Wald results |
| `two_target_dim_mh_pw_pbadi.R` | Experiment 2: joint target for slope and intercept |
| `clamp_sensitivity.R` | Experiment 2: sensitivity to clamping (Supplement) |
| `exp2_sigma_penalized_efficient.R` | Experiment 2: scale target (Supplement) |
| `eff.R` | Experiment 3 (objective-perturbed logistic regression): Penalized Wald intervals |
| `aggregate_exp3_status.R` | Experiment 3: resolution status and coverage over all replications (Supplement table) |
| `failure_v1.R` | Boundary study, hard clamp (Supplement) |
| `failure_v2.R` | Boundary study, hard and soft clamp at mu* = 3 (Supplement) |
| `tabulate_all_aligned.R` | All LaTeX tables and the comparison figures, from `results/` and the published comparator values |

## Reproducing the results

**Tables and figures only.** Run `tabulation/tabulate_all_aligned.R` in R. It reads the archived results in `results/` and reruns no simulation.

**Simulations.** Run the scripts in `codes/`. Each replication has a fixed seed, as stated in the Supplement, and within a replication the observed release, the inference cloud and the auxiliary cloud are drawn in a fixed order, so the results do not depend on the number of parallel workers. Parallel execution uses PSOCK clusters through `foreach` and `doSNOW`. Some scripts write their output to a folder under `~/R_Simuls/`; change the output path at the top of a script to write elsewhere.

The simulations are computationally heavy. Experiment 3, for example, needs up to about 35 CPU-minutes per replication at n = 1000; we ran it on a computing cluster with 125 workers per cell.

## Comparator values

The archived comparator values for the scalar-slope study of Experiment 2 and for Experiment 3 come from the public repository [`JordanAwan/debiased_dp_parametric_bootstrap`](https://github.com/JordanAwan/debiased_dp_parametric_bootstrap) at commit `232ec0b` (files `Figure5/results/*.csv` and `Figure6/plot_objpert.py`). All other comparators are recomputed with the code in this repository.

## Scratch archive

Exploratory and intermediate code, run logs, raw results and draft figures are archived on the [`scratch-archive`](https://github.com/BehroozMoosavi/weighted_repro/tree/scratch-archive) branch. They are kept for documentation only and are not needed to reproduce the paper.

## Citation

If you use this code, please cite the paper; citation metadata are in `CITATION.cff`.

## License

GPL-3.0; see `LICENSE`.
