# 6. What was measured

This pipeline is a port. The numbers below are what establishes it does the same
thing as the version it came from, on a different cluster and a newer Boltz.

## Against a reference run

20 ITK ligands (10 actives, 10 decoys) predicted here with Boltz 2.2.1, compared
against the same 20 from the original pipeline on Boltz 2.0.3, different GPUs:

| | |
|---|---|
| SG–CB distance, median absolute difference | **0.031 Å** |
| affinity, median absolute difference | 0.066 |
| affinity, mean difference | −0.004 (no systematic bias) |
| **Spearman ρ on affinity ranking** | **0.989** |
| actives/decoys median separation | +1.251 here, +1.359 reference |
| time per ligand | 63 s vs 118–359 s |

Ranking is what a screen consumes, and at ρ = 0.989 it is reproduced.

## That the bond check discriminates

| | SG–CB |
|---|---|
| with the bond constraint | 1.7–2.0 Å |
| **constraint deleted** | **4.394 Å** |

An ideal C–S single bond is ~1.81 Å. The default 2.2 Å cutoff separates these
cleanly. Without the control, a measurement that always returns "bonded" would be
indistinguishable from a working one.

## That ligand preparation is faithful

20 of 20 components matched the reference pipeline's heavy-atom counts exactly.

## `--use_potentials`

Two full 20-ligand runs, identical but for the flag:

| | off | on |
|---|---|---|
| bonded | 20/20 | 20/20 |
| per ligand | 61 s | 74 s (+22%) |
| actives/decoys separation | +1.523 | +1.222 |
| agreement between the runs | 0.022 Å median, affinity ρ = 0.994 | |

An earlier potentials-off run had one decoy fail to bond at 2.647 Å, which the flag
fixed at 1.597 Å. Re-running the same ligand later bonded it at 1.821 Å without the
flag, so that was sampling variance.

Note what this set cannot tell you: 20 curated ligands bond 20/20 either way, so
it contains no hard cases and cannot measure a flag whose whole job is hard
cases. The defensible evidence is the 500-compound library runs on ITK and
PI3Kα in [03-inference.md](03-inference.md#-use_potentials-off-by-default),
where the cost is also higher than the +22% measured here. The flag is off by
default; that page says when to turn it on.

## Reproducing the check

`tests/test_pipeline.py` runs the whole pipeline on two ligands and compares against
stored reference values. It needs a GPU and takes a couple of minutes.
