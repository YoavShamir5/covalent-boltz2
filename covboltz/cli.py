"""Command line entry points. The bash scripts in bin/ call these and nothing else.

    python -m covboltz.cli msa      --target ITK
    python -m covboltz.cli ligands  --task 0
    python -m covboltz.cli predict  --task 0
    python -m covboltz.cli export   --format pdb
    python -m covboltz.cli analyse
    python -m covboltz.cli index
    python -m covboltz.cli status

Every command works on the current directory (the run directory) and reads
pipeline.params from it, because environment variables do not reach jobs on Golem.
Array tasks pass only --task, their SLURM_ARRAY_TASK_ID.
"""

import argparse
import csv
import sys
from pathlib import Path

from . import analysis, batching, inference, ligands, msa, results, targets
from .config import RunConfig


def _config(args):
    return RunConfig.load(args.run_dir)


def cmd_msa(args):
    """Step 1: compute the MSA for a target and record its path."""
    config = _config(args)
    name = args.target or config.target
    target = targets.load_target(name, args.run_dir)
    path = msa.compute(target.sequence,
                       Path(args.run_dir) / config.msa_dir,
                       overwrite=args.overwrite)
    targets.set_msa(name, path, args.run_dir)
    print(f"{name}: msa -> {path}")
    return 0


def cmd_ligands(args):
    """Step 2: build components for one slice of the ligand list.

    The list is read where it lies -- an absolute LIGAND_INPUT is left alone -- so a
    big library does not have to be copied into every run directory.
    """
    config = _config(args)
    source = Path(args.run_dir) / (args.input or config.ligand_input)
    id_column = args.id_column or config.id_column
    smiles_column = args.smiles_column or config.smiles_column

    with source.open() as fh:
        rows = list(csv.DictReader(fh))
    if rows and smiles_column not in rows[0]:
        print(f"{source} has no column {smiles_column!r}; it has {list(rows[0])}",
              file=sys.stderr)
        return 1

    if args.task is None:
        chunk, offset = rows, 0
    else:
        offset = args.task * config.ligands_per_task
        chunk = rows[offset:offset + config.ligands_per_task]
    if not chunk:
        print(f"task {args.task}: nothing to do (list has {len(rows)} rows)")
        return 0

    built = ligands.prepare_many(
        [r[smiles_column] for r in chunk],
        Path(args.run_dir) / config.components_dir,
        ids=[r.get(id_column) or f"lig_{offset + i + 1:05d}"
             for i, r in enumerate(chunk)],
        warhead=config.warhead,
        encoding=args.encoding or config.encoding,
        num_confs=config.num_confs,
        manifest=Path(args.run_dir) / f"manifests/part_{args.task or 0:05d}.csv",
    )
    ok = sum(c.status in ("built", "cached") for c in built)
    print(f"task {args.task or 0}: {ok}/{len(built)} prepared")
    reasons = {}
    for c in built:
        if c.status == "failed":
            reasons[c.reason] = reasons.get(c.reason, 0) + 1
            if reasons[c.reason] <= 3:        # a few examples, not thousands
                print(f"  {c.id}: {c.reason} -- {c.message}")
    for reason, count in sorted(reasons.items(), key=lambda kv: -kv[1]):
        print(f"  failed: {reason} x{count}")
    return 0


def cmd_export(args):
    """Write prepared components to SDF or PDB so they can be opened in a viewer."""
    config = _config(args)
    run_dir = Path(args.run_dir)
    fmt = args.format or "sdf"
    out = run_dir / (args.out or (f"export/components.sdf" if fmt == "sdf" else "export/pdb"))
    path = ligands.export_components(run_dir / config.components_dir, out, fmt=fmt)
    count = len(list(path.glob("*.pdb"))) if fmt == "pdb" else \
        sum(1 for line in path.read_text().splitlines() if line == "$$$$")
    print(f"exported {count} component(s) -> {path}")
    return 0


def cmd_merge(args):
    """Combine the per-task ligand manifests into one, in list order."""
    run_dir = Path(args.run_dir)
    parts = sorted((run_dir / "manifests").glob("part_*.csv"))
    if not parts:
        print("no manifest parts to merge", file=sys.stderr)
        return 1
    rows, fieldnames = [], None
    for part in parts:
        with part.open() as fh:
            reader = csv.DictReader(fh)
            fieldnames = fieldnames or reader.fieldnames
            rows.extend(reader)
    out = run_dir / batching.MANIFEST
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    ok = sum(r["status"] in ("built", "cached") for r in rows)
    print(f"merged {len(parts)} part(s): {ok}/{len(rows)} ligands ready -> {out}")
    return 0


def cmd_predict(args):
    """Step 3: predict one batch (one array task)."""
    config = _config(args)
    target = targets.load_target(args.target or config.target, args.run_dir)
    if not target.msa:
        print(f"{target.name} has no MSA; run the msa step first", file=sys.stderr)
        return 1

    plan = batching.plan(args.run_dir, config.batch_size)
    if args.task is None:
        todo = batching.pending(args.run_dir, config.batch_size, config.batches_dir)
    else:
        if args.task >= len(plan):
            print(f"task {args.task}: beyond the {len(plan)} batches in this screen")
            return 0
        todo = [plan[args.task]]

    for bid, ids in todo:
        inference.predict_batch(ids, target, config, bid, args.run_dir)
    return 0


def cmd_analyse(args):
    """Step 4: measure the covalent bond across the finished screen."""
    config = _config(args)
    target = targets.load_target(args.target or config.target, args.run_dir)
    analysis.analyse_run(
        target.cys_resnum, args.run_dir, config.batches_dir,
        max_dist=args.max_dist or config.max_bond_dist, prot_chain=target.chain,
    )
    return 0


def cmd_index(args):
    """Build results.db so ligands can be looked up by id."""
    config = _config(args)
    results.build(args.run_dir, config.batches_dir)
    for key, value in results.summary(args.run_dir).items():
        print(f"  {key:24} {value}")
    return 0


def cmd_status(args):
    """How far along is this screen?"""
    config = _config(args)
    try:
        done, total = batching.progress(args.run_dir, config.batch_size,
                                        config.batches_dir)
    except FileNotFoundError as exc:
        print(exc, file=sys.stderr)
        return 1
    pct = 100 * done / total if total else 0
    print(f"batches : {done}/{total} done ({pct:.1f}%)")
    print(f"ligands : {len(batching.ligand_ids(args.run_dir))} prepared")
    print(f"settings: batch_size={config.batch_size} "
          f"use_potentials={config.use_potentials} affinity={config.affinity}")
    return 0


COMMANDS = {
    "msa": cmd_msa,
    "ligands": cmd_ligands,
    "merge": cmd_merge,
    "export": cmd_export,
    "predict": cmd_predict,
    "analyse": cmd_analyse,
    "index": cmd_index,
    "status": cmd_status,
}


def main(argv=None):
    parser = argparse.ArgumentParser(prog="covboltz", description=__doc__)
    parser.add_argument("command", choices=sorted(COMMANDS))
    parser.add_argument("--run-dir", default=".", help="the run directory (default: .)")
    parser.add_argument("--target", help="target name; defaults to TARGET in params")
    parser.add_argument("--task", type=int,
                        help="array task index (SLURM_ARRAY_TASK_ID)")
    parser.add_argument("--input",
                        help="ligand list; overrides LIGAND_INPUT (may be absolute)")
    parser.add_argument("--id-column", help="overrides ID_COLUMN")
    parser.add_argument("--smiles-column", help="overrides SMILES_COLUMN")
    parser.add_argument("--encoding", choices=("smiles", "dockovalent"),
                        help="overrides ENCODING; dockovalent = [SiH3]-marked adducts")
    parser.add_argument("--format", choices=("sdf", "pdb"),
                        help="export format (default sdf)")
    parser.add_argument("--out", help="export destination, relative to the run dir")
    parser.add_argument("--max-dist", type=float, help="override the bond cutoff")
    parser.add_argument("--overwrite", action="store_true")
    args = parser.parse_args(argv)
    return COMMANDS[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
