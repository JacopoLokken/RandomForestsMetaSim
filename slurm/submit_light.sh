#!/bin/bash
# submit_light.sh LOW HIGH   ->  submit light-tier waves (five rep-blocks per call)
#
# WHAT THIS TIER IS
#   LIGHT/MEDIUM = the faster conditions (smaller k * n_j). They fit 50 reps/task
#   inside sim.slurm's 10h wall, so they keep N_CHUNKS=20 (1000/20 = 50 reps per
#   task) and do not override the wall (unlike heavy). Reps already written by
#   earlier waves are skipped on resume (per-rep file.exists check in
#   03_Simulation1.R).
#   Wave sequence to reach 1000 reps: 1 5, then 6 10, 11 15, 16 20.
#     bash submit_light.sh 1 5
#
# Why the split
#   Submitting all 351 conditions at N_CHUNKS=20 would force the slow (heavy)
#   cells into 50-rep tasks that overrun the 10h wall. The split lets heavy cells
#   run finer and longer (submit_heavy.sh) while light cells stay coarse here.
#
# STUDY-SPECIFIC (edit for your design or keep as is to reproduce this one):
#   LIGHT_IDS below are the 243 light condition numbers in OUR 351-cell factorial.
#   Regenerate for your own design, or drop the split and submit everything with
#   one script if your cells are uniform in cost.
#
# CLUSTER-SPECIFIC (tune for your site):
#   N_CHUNKS=20 and the %80 concurrency cap are sized from our benchmark on Fox.
#   Benchmark your own cells (benchmark.slurm, project root) before trusting them.
#
# CONCURRENCY: %80 per array. Both tiers share the pool. With
#   AssocMaxSubmitJobLimit=5 only one tier's wave (five arrays) can be queued at a
#   time, so alternate tiers and drain the queue between waves. If a wave pends on
#   (QOSGrpCpuLimit), (QOSMaxCpuPerUserLimit) or (Resources), lower the %cap.
#
# STATE: on success, records the highest wave-HIGH ever submitted into
#   .wave_light_high (project root). The value only ever increases, so a backfill
#   of an earlier wave cannot roll the 'next command' pointer back; wave_status.R
#   reads it.

LOW=${1:?usage: submit_light.sh LOW HIGH}
HIGH=${2:?usage: submit_light.sh LOW HIGH}

# STUDY-SPECIFIC: the 243 light condition IDs in our 351-cell design.
LIGHT_IDS="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41,42,46,47,48,55,56,57,58,59,60,61,62,63,64,65,66,67,68,69,73,74,75,82,83,84,85,86,87,88,89,90,91,92,93,94,95,96,100,101,102,109,110,111,112,113,114,115,116,117,118,119,120,121,122,123,127,128,129,136,137,138,139,140,141,142,143,144,145,146,147,148,149,150,154,155,156,163,164,165,166,167,168,169,170,171,172,173,174,175,176,177,181,182,183,190,191,192,193,194,195,196,197,198,199,200,201,202,203,204,208,209,210,217,218,219,220,221,222,223,224,225,226,227,228,229,230,231,235,236,237,244,245,246,247,248,249,250,251,252,253,254,255,256,257,258,262,263,264,271,272,273,274,275,276,277,278,279,280,281,282,283,284,285,289,290,291,298,299,300,301,302,303,304,305,306,307,308,309,310,311,312,316,317,318,325,326,327,328,329,330,331,332,333,334,335,336,337,338,339,343,344,345"

# One sbatch per chunk in [LOW,HIGH]; each is an array over LIGHT_IDS at %80,
# at sim.slurm's default wall, with N_REPS/N_CHUNKS/CHUNK exported into sim.slurm.
for c in $(seq "$LOW" "$HIGH"); do
  sbatch --array="${LIGHT_IDS}%80" \
    --export=ALL,N_REPS=1000,N_CHUNKS=20,CHUNK="$c" "$(dirname "$0")/sim.slurm"
done
echo "Submitted LIGHT chunks $LOW..$HIGH (N_CHUNKS=20, 243 conditions, cap %80)."

# Record highest wave-HIGH submitted (keep the max, so a backfill of an earlier
# wave does not roll the pointer back).
# Scripts live in slurm/. The state file lives at the PROJECT ROOT so that
# checks/wave_status.R (run from the root) finds it. Anchor via the script
# location so this works whether called as slurm/submit_light.sh or from slurm/.
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
STATE="$ROOT/.wave_light_high"
prev=0
[ -f "$STATE" ] && prev=$(cat "$STATE" 2>/dev/null || echo 0)
if [ "$HIGH" -gt "$prev" ]; then echo "$HIGH" > "$STATE"; fi
echo "State: last LIGHT wave-HIGH = $(cat "$STATE")  ($STATE)"
