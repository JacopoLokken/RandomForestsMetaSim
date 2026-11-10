#!/bin/bash
#SBATCH --job-name=mf_bench
#SBATCH --account=ec600            # CLUSTER-SPECIFIC: replace with your Slurm account
#SBATCH --time=12:00:00            # one-off ceiling. The heaviest cell dominates. Generous on purpose.
#SBATCH --mem-per-cpu=4G           # generous for measuring; the run reports actual peak RSS (see below).
#SBATCH --cpus-per-task=2          # production core count. RE-RUN at other counts to test scaling: sbatch --cpus-per-task=4 benchmark.slurm
#SBATCH --array=111,176,268        # STUDY-SPECIFIC cells: worst (CHE) / medium / heaviest-signal in OUR design (see convergence_check.R). Pick your own representative cells.
#SBATCH --output=logs/bench_%A_%a.out
#SBATCH --error=logs/bench_%A_%a.err

# WHAT THIS IS FOR
#   Measures, on your cluster, the three numbers that size sim.slurm and the
#   submit scripts, i.e., per-rep wall time, peak RAM, and core scaling. Our values
#   (e.g. ~1683 s/rep, "2 cores best") are Fox-specific and won't transfer transfer.
#   Run this first;\, feed the results into --time / --mem-per-cpu / N_CHUNKS, and decide.
#
#   It runs on compute (default "normal" partition) via sbatch (never on
#   login/int) so the measurement reflects the exact conditions production
#   uses, i.e., same partition, core count, and cgroup enforcement.

set -o errexit
module --quiet purge
module load R/4.4.2-gfbf-2024a     # CLUSTER-SPECIFIC: change to your site's R (>= 4.4) module or use this for reproducibility
module list

# Match BLAS threads to the allocation (see sim.slurm for the two-layer rationale).
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK

cd /projects/ec600/jacopo_metaforest   # CLUSTER-SPECIFIC: set to your project root

# Throwaway output dir so resume never skips (these cells may already have files
# under results_raw/) and production data is left untouched. 3 reps is enough to
# time a cell; raise N_REPS for a steadier average.
export RAW_DIR=data/bench_raw
export N_REPS=3
export N_CHUNKS=1
export CHUNK=1

# READING THE RESULT. /usr/bin/time -v writes to STDERR, so all three numbers land
#   in the .err task log, NOT the .out (which carries R stdout plus the Slurm epilogue):
#   "Elapsed (wall clock) time"   -> per-rep wall = Elapsed_seconds / N_REPS
#   "Percent of CPU this job got" -> ~100% x cores (e.g. ~200% at 2) = threads
#                                    pinned OK; thousands of % = ranger NOT
#                                    pinned (a bug -- check num.threads in R)
#   "Maximum resident set size"   -> peak RAM in KB; sets --mem-per-cpu
#   Pull all three:
#     grep -E "Elapsed|Percent of CPU|Maximum resident" logs/bench_<JOBID>_268.err
#
# CORE SCALING (is 4 cores worth it over 2?). Run the same cell at each count:
#     sbatch --cpus-per-task=2 benchmark.slurm
#     sbatch --cpus-per-task=4 benchmark.slurm
#   Then, from the two per-rep wall times:
#     speedup    = wall_2core / wall_4core
#     efficiency = speedup / 2            # 2 = the core ratio 4/2
#   efficiency ~1.0 -> 4 cores scale well; use 4.
#   efficiency ~0.5 -> 4 cores buy little; keep 2 (queues faster, half the RAM).
#   Our result was poor scaling at 4, so production uses 2. Yours may differ.
/usr/bin/time -v Rscript R/03_Simulation.R
