#!/bin/bash
#SBATCH --job-name=mf_pregen
#SBATCH --account=ec600            # CLUSTER-SPECIFIC: replace with your Slurm account
#SBATCH --time=01:00:00            # CLUSTER-SPECIFIC (resource): pregen is cheap; 1h is generous. Adjust only if your nodes are slower.
#SBATCH --mem-per-cpu=4G           # CLUSTER-SPECIFIC (resource): holds one condition's dataset in memory before writing.
#SBATCH --cpus-per-task=1          # CLUSTER-SPECIFIC (resource): pregeneration is single-threaded; one core suffices.
#SBATCH --array=1-351%40           # STUDY-SPECIFIC count: 351 conditions, one task each. The %40 concurrency cap is CLUSTER-SPECIFIC (tune to your queue).
#SBATCH --output=logs/pregen_%A_%a.out
#SBATCH --error=logs/pregen_%A_%a.err

# Pre-generates the fixed datasets for all 351 conditions ONCE, before the
# simulation, so every replication reads a frozen DGP instead of regenerating
# it. Cheap and single-threaded; no benchmark needed.
#
# To reproduce as-is, edit ONLY the CLUSTER-SPECIFIC lines (account, resources,
# %cap, and the module + path below). Leave --array and the Rscript target
# alone -- those are fixed by the study design.

set -o errexit
module --quiet purge
module load R/4.4.2-gfbf-2024a     # CLUSTER-SPECIFIC: your site's R (>= 4.4) module or keep the same for reproducibility

cd /projects/ec600/jacopo_metaforest   # CLUSTER-SPECIFIC: set to project root
Rscript R/02_DGP_Pregenerate.R
