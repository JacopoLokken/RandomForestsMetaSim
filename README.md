# MetaForest under within-study sampling-error correlation

A preregistered Monte Carlo simulation study evaluating **MetaForest** (a
random-forest method for exploratory moderator analysis in meta-analysis) as a
single-method robustness / stress test. The design varies the within-study
sampling-error correlation (rho_e) alongside residual heterogeneity, number of
studies, effect sizes per study, and moderator sparsity, and measures how
MetaForest's out-of-bag performance and moderator selection behave across the
grid.

This repository contains the full pipeline, i.e., data-generating process, dataset
pre-generation, the simulation engine, aggregation, the analysis and manuscript
figures, and the diagnostics used to justify design choices and monitor a long
cluster run. It is written for a
Slurm HPC cluster but reproduces on a single machine at reduced scale.




## Design overview

A fully crossed factorial over five factors (351 conditions, 1,000 replications
each = 351,000 datasets):

| Factor | Levels |
| --- | --- |
| Residual heterogeneity `tau2_total` | 0.01, 0.04, 0.16 |
| Number of studies `k` | 20, 40, 100 |
| Effect sizes per study `n_j` | 1, 3, 5, 10 |
| Sampling-error correlation `rho_e` | 0.0, 0.2, 0.5, 0.8 |
| Moderator sparsity | sparse, moderate, dense |

The grid splits into an **independent** block (`n_j = 1`, `rho_e = 0`;
27 conditions) and a **dependent** block (`n_j > 1`, fully crossed with `rho_e`;
324 conditions). Within-study variance is fixed at half of `tau2_total`
(ICC = 0.5). All factor definitions live in `R/01_DGP_functions.R`, which is the
single source of truth for the design.


## Workflow

```mermaid
flowchart TD
    A["R/01_DGP_functions.R<br/>defines the 351-condition grid and the DGP"] --> B
    B["R/02_DGP_Pregenerate.R<br/>run via slurm/pregen_array.slurm (Slurm array)<br/>generate every dataset once"] --> D[("data/datasets/<br/>cond_XXX / rep_YYYY.rds")]
    D --> C["R/03_Simulation.R<br/>run via slurm/sim.slurm, submitted by<br/>slurm/submit_light.sh and slurm/submit_heavy.sh<br/>fit MetaForest per replication, in two-tier waves"]
    C --> E[("data/results_raw/<br/>cond_XXX / rep_YYYY.rds  (one file per rep)")]
    E --> F["R/04_Results.R<br/>run via slurm/aggregate.slurm<br/>aggregate to outcome tables"]
    F --> G[("data/results/<br/>results_condition + results_moderator (.rds and .csv)")]
    G --> H["R/05_Analysis.R<br/>numbers, tables and pooled models for the Results"]
    H --> I["R/Figures.R<br/>manuscript figures (same R session as R/05_Analysis.R)"]
    I --> J[("R/Figures/<br/>fig_pred_*.pdf, fig_sel_*.pdf")]

    BM["slurm/benchmark.slurm<br/>measure per-rep cost, RAM, core scaling"] -.->|sizes the wave config| C
    CV["checks/convergence_check.R<br/>checks/tree_noise_check.R"] -.->|justify num.trees, before the run| C
    WS["checks/wave_status.R<br/>coverage, gaps, next command"] -.->|monitor, during the run| C
    WP["checks/weights_peek.R<br/>rep integrity"] -.->|validate, during the run| E
    FS["checks/fit_status_scan.R<br/>failed fits, warnings, interim looks"] -.->|triage, during the run| E
```

Read top to bottom: define the design, freeze the data, analyse each
replication, aggregate, then analyse the tables and draw the figures. The dashed
nodes are diagnostics, not pipeline stages: two of them inform choices before
the run, three monitor it while it runs.


## Repository structure

```
.
├── README.md
├── CLUSTER.md                  # cluster setup, two-tier wave scheme, monitoring
├── CITATION.cff                # how to cite this repository
├── LICENSE                     # MIT
│
├── R/                          # analysis scripts (run from the project root)
│   ├── 01_DGP_functions.R      #   design + data-generating process (sourced by 02, 03, 04)
│   ├── 02_DGP_Pregenerate.R    #   generate every (condition, rep) dataset once
│   ├── 03_Simulation.R         #   analysis engine: fit MetaForest per replication
│   ├── 04_Results.R            #   aggregate raw per-rep files into outcome tables
│   ├── 05_Analysis.R           #   Results numbers, tables and pooled models
│   ├── Figures.R               #   manuscript figures (run after 05_Analysis.R, same session)
│   └── Figures/                #   figure output (vector PDF)
│       ├── fig_prediction.pdf
│       ├── fig_pred_dist.pdf
│       ├── fig_pred_split.pdf
│       ├── fig_pred_forest.pdf
│       ├── fig_sel_rates.pdf
│       ├── fig_sel_counts.pdf
│       ├── fig_sel_recovery.pdf
│       ├── fig_sel_forest.pdf
│       └── fig_sel_gap.pdf
│
├── slurm/                      # all Slurm job scripts (run from the project root)
│   ├── pregen_array.slurm      #   array job for R/02 (one condition per task)
│   ├── sim.slurm               #   array job template for R/03 (one condition per task)
│   ├── submit_light.sh         #   wave submitter for the fast (light) conditions
│   ├── submit_heavy.sh         #   wave submitter for the slow (heavy) conditions
│   ├── benchmark.slurm         #   one-off timing / RAM / core-scaling measurement
│   └── aggregate.slurm         #   single job for R/04
│
├── checks/                     # diagnostics (safe to run alongside a live run)
│   ├── wave_status.R           #   coverage + gap report, prints the next wave command
│   ├── fit_status_scan.R       #   triage of raw rep files: failed fits, warnings, interim looks
│   ├── convergence_check.R     #   num.trees justification (OOB error vs trees, PDF)
│   ├── convergence_check.pdf   #   output of convergence_check.R
│   ├── tree_noise_check.R      #   num.trees bias/noise quantification on the worst cell
│   └── weights_peek.R          #   confirms reps are distinct and tuning is live
│
├── data/                       # GENERATED by the pipeline (git-ignored); created at runtime
│   ├── datasets/               #   from R/02: frozen input data
│   │   ├── conditions.rds
│   │   └── cond_XXX/rep_YYYY.rds
│   ├── results_raw/            #   from R/03: one result file per rep
│   │   └── cond_XXX/rep_YYYY.rds
│   └── results/                #   from R/04, R/05 and checks/fit_status_scan.R
│       ├── results_condition.rds / .csv
│       ├── results_moderator.rds / .csv
│       ├── prediction_by_condition.csv
│       └── fit_status_scan.csv, fit_status_failed_reps.csv, fit_status_warnings.csv
│
├── provenance/                 # created at runtime: sessionInfo, node hardware, diagnostic CSVs
├── logs/                       # created at runtime: Slurm stdout / stderr (git-ignored)
├── .wave_light_high            # wave state pointer (integer; written by submit_light.sh)
└── .wave_heavy_high            # wave state pointer (integer; written by submit_heavy.sh)
```

Everything under `data/` and `logs/` is regenerated by the pipeline and is not
tracked in git (see `.gitignore`); these directories, like `provenance/`, are
created at runtime. The simulation
results are archived at https://doi.org/10.5281/zenodo.25560828.


## Requirements

- R >= 4.4 (developed on 4.4.2)
- R packages: `metaforest`, `metafor`, `caret`, `ranger`, `MASS`, `clubSandwich`
- For the cluster path: a Slurm scheduler. The pipeline runs on a single
  machine without Slurm (see below).

Install the packages once:

```r
install.packages(c("metaforest", "metafor", "caret", "ranger", "MASS", "clubSandwich"))
```


## Reproducing the study

Two lines are environment-specific in every Slurm script and must be edited for
a different cluster: the `--account` and the `cd` path (and the `module load`
line). These are marked `CLUSTER-SPECIFIC` in each file. See
[CLUSTER.md](CLUSTER.md) for the full cluster setup, the two-tier wave scheme,
and monitoring.

### On a Slurm cluster

```bash
# 0. Slurm does not create the log directory itself
mkdir -p logs

# 1. Freeze the datasets (one array task per condition)
sbatch slurm/pregen_array.slurm

# 2. Size the resource requests for YOUR nodes before the main run
sbatch slurm/benchmark.slurm       # then read per-rep time / RAM / scaling from the logs

# 3. Run the analysis in waves (light and heavy tiers; see CLUSTER.md)
bash slurm/submit_light.sh 1 5
bash slurm/submit_heavy.sh 1 5
#    monitor and get the next command:
Rscript checks/wave_status.R       # run from the project root
Rscript checks/fit_status_scan.R   # failed fits and warnings so far

# 4. Aggregate once every rep file is present
sbatch slurm/aggregate.slurm
```

### Analysis and figures

`R/05_Analysis.R` reads `results_condition.csv` and `results_moderator.csv`
from `data/results/` and computes the numbers, tables and pooled models
reported in the Results. `R/Figures.R` uses objects created by
`R/05_Analysis.R`, so run both in the same R session, in that order, with the
project root as the working directory (if you only have the aggregated CSVs,
put them in `data/results/` first).

```r
setwd("path/to/RandomForestsMetaSim")   # the project root
source("R/05_Analysis.R")
source("R/Figures.R")
```

### On a single machine (no Slurm, reduced scale)

The Slurm array index is read from `SLURM_ARRAY_TASK_ID`, which defaults to `1`,
so a bare run touches only condition 1. To generate and analyse all conditions
locally, loop the id yourself and lower the replication count:

```bash
# generate all 351 conditions (this is the full dataset; reduce the loop to test)
for i in $(seq 1 351); do SLURM_ARRAY_TASK_ID=$i Rscript R/02_DGP_Pregenerate.R; done

# analyse, e.g. 5 reps per condition as a smoke test
for i in $(seq 1 351); do SLURM_ARRAY_TASK_ID=$i N_REPS=5 Rscript R/03_Simulation.R; done

# aggregate
Rscript R/04_Results.R
```

Runtime scales with the heavy cells (large `k * n_j`); the full 1,000-rep run is
an HPC-scale job, not a laptop one.


## Outputs

`R/04_Results.R` writes two tidy tables to `data/results/`, each as `.rds` (primary)
and `.csv` (mirror):

- **`results_condition`** — one row per replication, carrying Tier 1 outcomes
  (OOB R2 and MSE, two R2_max references, initial and residual tau2, selected
  weighting scheme) and Tier 2 selection metrics (sensitivity, specificity, FDR,
  rank correlation, inversion rate, weakest-true-moderator rank).
- **`results_moderator`** — one row per moderator per replication (importance,
  retained flag, pre-selection proportion, importance rank).

`R/05_Analysis.R` also writes `data/results/prediction_by_condition.csv` (mean, SD, bias and
RMSE of OOB R2 for every condition; supplementary table), and `R/Figures.R`
writes the manuscript figures to `R/Figures/`.


## Reproducibility notes

- Every dataset and every analysis is seeded deterministically per
  `(condition, replication)`. Generation and analysis use separate R sessions,
  so their seed streams do not overlap.
- `num.trees = 2000` is fixed at all fit sites and justified by
  `checks/convergence_check.R` and `checks/tree_noise_check.R`.
- `num.threads` is pinned to the Slurm allocation and baked into each MetaForest
  call as a literal (a technical constraint documented inline in
  `R/03_Simulation.R`).
- `provenance/` captures `sessionInfo()` and node hardware for the run.


## Citation

If you use this code, please cite the preregistration:

> https://doi.org/10.17605/OSF.IO/DU8FE

Key methods references:

- Van Lissa, C. J. (2020). Small sample meta-analyses: Exploring heterogeneity
  using MetaForest.
- Van den Noortgate, W. et al. (2013). Three-level meta-analysis of dependent
  effect sizes.
- Higgins, J. P. T. et al. (2003). Measuring inconsistency in meta-analyses.



## License & Citation

Released under the MIT License (see [LICENSE](LICENSE)). 
To cite this repository, see [CITATION.cff](CITATION.cff).
