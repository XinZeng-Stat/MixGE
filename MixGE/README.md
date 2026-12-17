# MixGE

authors: Xin Zeng, Mengqin Zhang, Hongmin Liang, Qingzhao Zhang, Shuangge Ma

article: Gene-environment interactions for high-Dimensional heterogeneous data

MixGE fits sparse finite mixture regressions to identify subgroup-specific genetic effects and gene-environment interactions. It includes simulations, convergence diagnostics, and a workflow for analyzing survival data.

Run these commands from the `MixGE` folder:

    Rscript R/main.R --quick --methods=Proposed,Oracle --support=shared --reps=2 --out=results/demo
    Rscript R/convergence_100.R results/convergence 100

Diagnostics and results are saved to files.

To analyze a cohort, run:

    Rscript R/clinical_main.R --input=cohort.csv --horizons=365,730 --out=results/cohort

The input CSV has columns `id`, `time`, and `event` (1 for an observed event, 0 for censoring), plus numeric `E_*` covariates and `G_*` expression values. Use the same units for `time` and the prediction horizons. The `--tail=exponential` option uses an exponential tail when no later event time is available for imputation.

Run `Rscript R/run_sim.R 2 100 1` for the baseline comparison and `Rscript R/summarize_sim.R` to summarize the outputs in `results/simulation`. The comparison uses `MASS`, `Matrix`, `ncvreg`, `grpreg`, `mclust`, `cluster`, `gtools`, `foreach`, and `doParallel`.
