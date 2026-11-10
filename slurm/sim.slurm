#!/bin/bash
#SBATCH --job-name=mf_sim
#SBATCH --account=ec600            # CLUSTER-SPECIFIC: replace with your own Slurm account
#SBATCH --time=10:00:00            # default wall. OVERRIDDEN per-tier: submit_heavy.sh passes its own --time (command-line --time beats this directive); submit_light.sh does not, so light runs at this value. Size from your OWN benchmark, not ours.
#SBATCH --mem-per-cpu=2G           # twin benchmark (job 4173204): peak RSS ~1.12 GB on the heaviest cell, so 2G x 2 cpus leaves ~3.6x headroom. Verify on your nodes.
#SBATCH --cpus-per-task=2          # our benchmark: 2 cores most efficient (4 scaled poorly). Defines SLURM_CPUS_PER_TASK (used below and by ranger).
#SBATCH --array=1-351%80           # bare-run fallback: 351 conditions, one task each, %80 = max concurrent. OVERRIDDEN by submit_light.sh / submit_heavy.sh, which pass their own condition-ID subset and cap.
#SBATCH --output=logs/sim_%A_%a.out
#SBATCH --error=logs/sim_%A_%a.err

# BENCHMARK FIRST. The --time / --mem-per-cpu / --cpus-per-task values above are
# tuned to Fox hardware and this DGP. They will differ on other clusters. Run
# benchmark.slurm on one heavy cell to measure s/rep, peak RSS
# and core scaling before trusting them.

# No --partition line. Fox defaults to "normal" (compute nodes), so sbatch never
# lands on a login/interactive node. 
# CLUSTER-SPECIFIC: add "#SBATCH --partition=..." if your site has no suitable default partition.

set -o errexit
module --quiet purge
module load R/4.4.2-gfbf-2024a     # CLUSTER-SPECIFIC: your site's R (>= 4.4) module
module list

# Thread control, two independent layers:
#  1) ranger (the forests): set INSIDE R via num.threads = SLURM_CPUS_PER_TASK.
#     ranger ignores the env vars below.
#  2) BLAS/LAPACK (metafor's REML): governed by the vars below. Cap them to the
#     allocation so the linear algebra does not spawn threads on top of ranger's
#     and oversubscribe the cores.
# SLURM_CPUS_PER_TASK is set by Slurm from --cpus-per-task (above). It is not
# defined here. OMP/OPENBLAS/MKL_NUM_THREADS do not exist until the exports below
# create them.
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK

# Provenance, i.e., record node hardware + allocation once (first task of first chunk),
# so a completed run carries proof of what it ran on.
if [ "${SLURM_ARRAY_TASK_ID:-1}" = "1" ] && [ "${CHUNK:-1}" = "1" ]; then
  mkdir -p provenance
  {
    date -Is
    echo "job=$SLURM_JOB_ID node=$SLURMD_NODENAME nodelist=$SLURM_JOB_NODELIST"
    echo "cpus_per_task=$SLURM_CPUS_PER_TASK mem_per_cpu=$SLURM_MEM_PER_CPU"
    echo "OMP=$OMP_NUM_THREADS OPENBLAS=$OPENBLAS_NUM_THREADS MKL=$MKL_NUM_THREADS"
    module list
    lscpu
    free -h
  } > provenance/hw_sim.txt 2>&1
fi

cd /projects/ec600/jacopo_metaforest   # CLUSTER-SPECIFIC: set to your project root
# N_REPS, N_CHUNKS, CHUNK are read from the environment (set by submit_light.sh /
# submit_heavy.sh via --export). Bare-run defaults inside 03_Simulation.R:
# N_REPS=1000, N_CHUNKS=1, CHUNK=1 (one task = all 1000 reps).
Rscript R/03_Simulation.R
