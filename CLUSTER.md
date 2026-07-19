# Cluster notes (Fox HPC)

This file collects everything specific to the environment the study was run on.
Nothing here is required to understand the science. It exists so the run can be
reproduced or adapted on another Slurm cluster. Anything that survives a move to
a different cluster belongs in the code and the README. The rest belongs here.

The reference environment is the **Fox HPC cluster** at the University of Oslo
(Slurm scheduler). Another Slurm site should be able to follow this file by
substituting its own account, module, partition, and paths.


## What to edit for a different cluster

Every `.slurm` script marks three environment lines `CLUSTER-SPECIFIC`:

| Line | Fox value | Change to |
| --- | --- | --- |
| `#SBATCH --account=` | `ec600` | your Slurm account |
| `module load` | `R/4.4.2-gfbf-2024a` | your site's R (>= 4.4) module |
| `cd` | `/projects/ec600/jacopo_metaforest` | your project root (absolute) |

The resource requests (`--time`, `--mem-per-cpu`, `--cpus-per-task`) and the
concurrency caps (`%N`) are tuned to Fox and should be re-derived from
`slurm/benchmark.slurm` on the target hardware. There is no default partition
line because Fox's default partition is the compute partition. Add
`#SBATCH --partition=...` if your site needs it.


## Benchmark first

`slurm/benchmark.slurm` measures, on the actual compute nodes, the three numbers
that size everything else: per-rep wall time, peak RAM, and core scaling. The
Fox measurements (for example ~1683 s/rep on the heaviest cell, best efficiency
at 2 cores) will not transfer. Run it, read the numbers from the task logs, and
feed them into `--time`, `--mem-per-cpu`, and the chunk counts. The procedure
and the scaling arithmetic are documented in the script header.


## Two-tier wave scheme

Under working cross-validation, the slowest cells do not fit into a single short
wall, so conditions are split into two tiers, each submitted in **waves of five
rep-blocks**:

| Tier | Conditions | reps/chunk | chunks | waves | wall |
| --- | --- | --- | --- | --- | --- |
| light | 243 (smaller `k * n_j`) | 50 | 20 | 4 | inherits `sim.slurm` (10h) |
| heavy | 108 (larger `k * n_j`) | 16 | 65 | 13 | `14:30:00` (overrides `sim.slurm`) |

Why the split: submitting all 351 conditions at one coarse chunk count would
force the heavy cells into rep-blocks that overrun the wall. The light tier
stays coarse; the heavy tier runs finer and longer.

Each wave is one call:

```bash
bash slurm/submit_light.sh 1 5     # then 6 10, 11 15, 16 20
bash slurm/submit_heavy.sh 1 5     # then 6 10, ..., 61 65
```

The heavy wall (`14:30:00`) was set as a compromise: a measured worst chunk ran
~12h37 (~2839 s/rep across 16 reps), 14h covers it with margin, 15h was the safe
ceiling, and 14:30 sits between. Override per invocation without editing the
file: `WALL_HEAVY=18:00:00 bash slurm/submit_heavy.sh LOW HIGH`.


## Concurrency and the one-wave rule

Each array is capped at `%80` (eligible tasks at once). Both tiers share the
pool, and `AssocMaxSubmitJobLimit=5` means only one tier's wave (five arrays)
can be queued at a time. Operational rule:

1. Submit one wave (five arrays), one tier.
2. Wait for it to drain: `squeue --me` empty.
3. `Rscript checks/wave_status.R` from the project root for coverage and the
   next command.
4. Submit the next wave.

Never queue both tiers at once. If a wave pends on `(QOSGrpCpuLimit)`,
`(QOSMaxCpuPerUserLimit)`, or `(Resources)`, that is a real ceiling! Better lower the
`%` cap.


## Wave state comes from pointer files, not disk

The heavy tier's `data/results_raw/` is contaminated by an earlier coarse run (all
351 conditions at 50 reps/chunk, never deleted). Those inherited reps are valid
data and must not be deleted, but they make `max(chunks_done)` meaningless as a
"which wave did I last submit" pointer: under heavy's 16 reps/chunk they read as
a high chunk. The submit scripts therefore record the highest wave-HIGH they
submit into two integer files at the project root:

```
.wave_light_high
.wave_heavy_high
```

The recorded value only ever increases, so a backfill of an earlier wave cannot
roll the pointer back. `checks/wave_status.R` reads these for the wave pointer
and uses disk only for coverage and gaps, which is reliable (a rep file either
exists or it does not).


## Resume and backfill semantics

- Every rep writes its own file, atomically (write to `.tmp`, then rename).
- Before any fitting, an existing rep file is skipped (`file.exists`), so
  resubmitting a wave only fills genuinely missing reps.
- A caught fit error still writes a complete (NA-filled) marker file, so it does
  not leave a coverage gap
- The only source of a missing rep file is an uncaught task death (walltime
  kill, OOM, node failure, preemption), which costs only the in-flight rep.

One backfill pass per wave is therefore a legitimate steady state, not a sign of
trouble.


## Troubleshooting a wave

Diagnose per task, not per condition (a condition aggregates five tasks per wave
and hides the failure mode):

```bash
sacct -X --name=mf_sim -S MM/DD -o State | sort | uniq -c
sacct -X --name=mf_sim -S MM/DD -o JobID,State,Elapsed | grep -v COMPL
```

- `TIMEOUT` at the wall: raise `WALL_HEAVY` (or the chunk count) and resubmit.
- `NODE_FAIL` / `CANCELLED`: the wall is not the cause; a plain resubmit
  backfills the dead reps.


## Interactive work

The I/O-heavy diagnostics (and any ad-hoc analysis) run best on an interactive
compute node rather than the login node. On Fox this is `int-1` to 4. Pin threads to
the allocation the same way the batch jobs do.


## File transfer and access

Development happens off-cluster; edited files are transferred to the project
root. The reference workflow uses WinSCP (SFTP) for transfer and PuTTY for SSH;
any SFTP client and SSH client work. 
