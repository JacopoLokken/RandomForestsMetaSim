#!/bin/bash
# submit_heavy.sh LOW HIGH   ->  submit heavy-tier waves (five rep-blocks per call)
#
# WHAT THIS TIER IS
#   HEAVY = the slowest conditions (large k * n_j). They do not fit the light
#   tier's 50 reps/task inside a 10h wall, so they run in more, smaller
#   rep-blocks (finer N_CHUNKS) and, on this cluster, a longer wall. Rep files
#   are absolute (rep_0001..rep_1000), so a heavy wave mixes safely with reps
#   written by any earlier run; resume skips files that already exist.
#
# STUDY-SPECIFIC (edit for changes in the design, keep as is for reproducibility):
#   HEAVY_IDS below are the condition numbers that count as heavy in OUR 351-cell
#   factorial. Regenerate for your own design, or drop the light/heavy split and
#   submit every condition through a single script.
#
# CLUSTER-SPECIFIC (Tuning is warranted):
#   N_CHUNKS_HEAVY, WALL_HEAVY, and the %80 concurrency cap are all sized from
#   our benchmark on Fox and will differ elsewhere. Run benchmark.slurm on one heavy cell before trusting them.
#
# CHUNK COUNT  (N_CHUNKS_HEAVY, default 65)
#   Our benchmark, cell 268 (k=100/n_j=10): 1683 s/rep -> reps_per_task = 16 ->
#   N_CHUNKS_HEAVY = ceil(1000/16) = 65.
#   Override: N_CHUNKS_HEAVY=NN bash submit_heavy.sh LOW HIGH
#
# WALLTIME  (WALL_HEAVY, default 14:30:00)
#   Passed as --time on the sbatch line, which OVERRIDES sim.slurm's 10h wall for
#   heavy only. Light does not override and stays at 10h.
#   Sizing rule --> a task must finish 16 reps inside the wall, so the per-rep
#   budget is wall_seconds / 16. Default 14:30 = 52200 s -> ~3262 s/rep, ~2x the
#   1683 s/rep benchmark. Under high concurrency real per-rep cost drifts up
#   (we hit 10h-wall timeouts from memory-bandwidth contention across concurrent
#   arrays), so the wall carries deliberate headroom.
#   Override: WALL_HEAVY=18:00:00 bash submit_heavy.sh LOW HIGH
#   Only hard ceiling is the partition MaxTime (Fox: 5 days).
#
# DIAGNOSE TIMEOUTS  (per task, not per condition -- a condition aggregates five
# tasks per wave and hides the failure mode):
#   sacct -X --name=mf_sim -S MM/DD -o State | sort | uniq -c
#   sacct -X --name=mf_sim -S MM/DD -o JobID,State,Elapsed | grep -v COMPL
#   TIMEOUT at the wall   -> raise WALL_HEAVY.
#   NODE_FAIL / CANCELLED -> wall is not the cause; a plain resubmit backfills.
#   A dead task costs only the in-flight rep: the per-rep write in
#   03_Simulation1.R (lines 295-297) is unconditional and resume skips existing
#   files, so one backfill pass per wave is a legitimate steady state.
#
# WAVES: 65 chunks = 13 waves of five.
#   bash submit_heavy.sh 1 5     # then 6 10, 11 15, ... 61 65
#   Drain the queue between waves.
#
# CONCURRENCY: %80 per array. Both tiers share the pool (up to 5 x 80 = 400
#   tasks/wave). If a wave pends on (QOSGrpCpuLimit), (QOSMaxCpuPerUserLimit) or
#   (Resources), that is a real ceiling -> lower the %cap.
#
# STATE: on success, records the highest wave-HIGH ever submitted into
#   .wave_heavy_high (project root). The value only ever increases, so a backfill
#   of an earlier wave cannot roll the 'next command' pointer back;
#   wave_status.R reads it.

N_CHUNKS_HEAVY=${N_CHUNKS_HEAVY:-65}
WALL_HEAVY=${WALL_HEAVY:-14:30:00}
LOW=${1:?usage: [N_CHUNKS_HEAVY=65] [WALL_HEAVY=14:30:00] submit_heavy.sh LOW HIGH}
HIGH=${2:?usage: [N_CHUNKS_HEAVY=65] [WALL_HEAVY=14:30:00] submit_heavy.sh LOW HIGH}

# STUDY-SPECIFIC: the 108 heavy condition IDs in our 351-cell design.
HEAVY_IDS="43,44,45,49,50,51,52,53,54,70,71,72,76,77,78,79,80,81,97,98,99,103,104,105,106,107,108,124,125,126,130,131,132,133,134,135,151,152,153,157,158,159,160,161,162,178,179,180,184,185,186,187,188,189,205,206,207,211,212,213,214,215,216,232,233,234,238,239,240,241,242,243,259,260,261,265,266,267,268,269,270,286,287,288,292,293,294,295,296,297,313,314,315,319,320,321,322,323,324,340,341,342,346,347,348,349,350,351"

# One sbatch per chunk in [LOW,HIGH]; each is an array over HEAVY_IDS at %80,
# at the heavy wall, with N_REPS/N_CHUNKS/CHUNK exported into sim.slurm.
for c in $(seq "$LOW" "$HIGH"); do
  sbatch --array="${HEAVY_IDS}%80" --time="$WALL_HEAVY" \
    --export=ALL,N_REPS=1000,N_CHUNKS="$N_CHUNKS_HEAVY",CHUNK="$c" "$(dirname "$0")/sim.slurm"
done
echo "Submitted HEAVY chunks $LOW..$HIGH of $N_CHUNKS_HEAVY (108 conditions, cap %80, wall $WALL_HEAVY)."

# Record highest wave-HIGH submitted (max only).
# Scripts live in slurm/; the state file lives at the PROJECT ROOT so that
# checks/wave_status.R (run from the root) finds it. Anchor via the script
# location so this works whether called as slurm/submit_heavy.sh or from slurm/.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
STATE="$ROOT/.wave_heavy_high"
prev=0
[ -f "$STATE" ] && prev=$(cat "$STATE" 2>/dev/null || echo 0)
if [ "$HIGH" -gt "$prev" ]; then echo "$HIGH" > "$STATE"; fi
echo "State: last HEAVY wave-HIGH = $(cat "$STATE")  ($STATE)"
