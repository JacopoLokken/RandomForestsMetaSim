#!/bin/bash
#SBATCH --job-name=mf_agg
#SBATCH --account=ec600            # CLUSTER-SPECIFIC: replace with your Slurm account
#SBATCH --time=04:00:00            # single pass over all rep files; generous.
#SBATCH --mem-per-cpu=32G          # CLUSTER-SPECIFIC (resource): aggregation holds all rows in memory before writing. Verify on your nodes.
#SBATCH --cpus-per-task=1          # single-threaded.
#SBATCH --output=logs/agg_%j.out
#SBATCH --error=logs/agg_%j.err

# Runs 04_Results1.R: aggregates data/results_raw/ into the tables in data/results/.
# Run this ONCE, after every rep file is on disk (checks/wave_status.R reports
# coverage). STUDY-SPECIFIC otherwise; only the CLUSTER-SPECIFIC lines need edits.

set -o errexit
module --quiet purge
module load R/4.4.2-gfbf-2024a     # CLUSTER-SPECIFIC: your site's R (>= 4.4) module
module list

cd /projects/ec600/jacopo_metaforest   # CLUSTER-SPECIFIC: set to your project root
Rscript R/04_Results1.R
