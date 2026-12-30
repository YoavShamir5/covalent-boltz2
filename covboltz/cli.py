"""Command line entry points. The bash scripts in bin/ call these and nothing else.

    python -m covboltz.cli msa      --target ITK
    python -m covboltz.cli ligands  --task 0
    python -m covboltz.cli predict  --task 0
    python -m covboltz.cli export   --format pdb
    python -m covboltz.cli analyse
    python -m covboltz.cli index
    python -m covboltz.cli status
    python -m covboltz.cli trace    --digest <from a job log>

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


def _report(step, inputs, outputs, **settings):
    """State what a step read, what it wrote, and the settings that shaped it.

    Printed by every command so a .out file is self-contained: months later the log
    alone says which file produced which file, under what parameters, without
    needing the run directory to still exist. Paths are absolute for the same
    reason -- a relative path means nothing once you are reading the log elsewhere.
    """
    print(f"---- {step}: inputs ----")
    for label, path in inputs:
        path = Path(path).resolve()
        mark = "" if path.exists() else "   (MISSING)"
        print(f"  {label:12} {path}{mark}")
    if settings:
        print(f"---- {step}: settings ----")
        for key, value in settings.items():
            print(f"  {key:12} {value}")
    print(f"---- {step}: outputs ----")
    for label, path in outputs:
        print(f"  {label:12} {Path(path).resolve()}")
    print("-" * 56)


def cmd_msa(args):
    """Step 1: compute the MSA for a target and record its path."""
    config = _config(args)
    name = args.target or config.target
    target = targets.load_target(name, args.run_dir)
    out_dir = Path(args.run_dir) / config.msa_dir
    expected = msa.msa_path(target.sequence, out_dir)

    _report("msa",
            inputs=[("targets", Path(args.run_dir) / targets.TARGETS_FILE),
                    ("params", Path(args.run_dir) / "pipeline.params")],
            outputs=[("msa", expected),
                     ("targets", Path(args.run_dir) / targets.TARGETS_FILE)],
            target=name, chain=target.chain, residues=len(target.sequence),
            cys_resnum=target.cys_resnum or "not set",
            server="ColabFold (public)", overwrite=bool(args.overwrite))

    path = msa.compute(target.sequence, out_dir, overwrite=args.overwrite)
    targets.set_msa(name, path, args.run_dir)

    # The MSA is named by a hash of the sequence, which is what lets it be shared
    # between runs -- but it tells a human nothing. Put a readable name beside it.
    # targets.json keeps pointing at the real file, so deleting this link is safe.
    link = Path(out_dir) / f"{name}.a3m"
    if link.resolve() != Path(path).resolve():
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(Path(path).name)
        print(f"{name}: readable link {link} -> {Path(path).name}")

    print(f"{name}: msa -> {path}  ({msa.count_sequences(path)} sequences)")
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
    _report("ligands",
            inputs=[("ligand list", source),
                    ("params", Path(args.run_dir) / "pipeline.params")],
            outputs=[("components", Path(args.run_dir) / config.components_dir),
                     ("manifest", Path(args.run_dir)
                      / f"manifests/part_{args.task or 0:05d}.csv")],
            task=args.task, rows_in_file=len(rows),
            id_column=id_column, smiles_column=smiles_column,
            encoding=args.encoding or config.encoding, warhead=config.warhead,
            num_confs=config.num_confs, ligands_per_task=config.ligands_per_task)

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
    _report("merge",
            inputs=[(f"part {i}", p) for i, p in enumerate(parts)],
            outputs=[("manifest", out)])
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
    if not target.cys_resnum:
        print(f"{target.name} has no reactive cysteine set; the bond constraint "
              "cannot be written without one", file=sys.stderr)
        return 1

    _report("predict",
            inputs=[("manifest", Path(args.run_dir) / batching.MANIFEST),
                    ("components", Path(args.run_dir) / config.components_dir),
                    ("msa", target.msa),
                    ("params", Path(args.run_dir) / "pipeline.params")],
            outputs=[("batches", Path(args.run_dir) / config.batches_dir)],
            task=args.task, target=target.name, cys_resnum=target.cys_resnum,
            batch_size=config.batch_size, use_potentials=config.use_potentials,
            affinity=config.affinity,
            boltz_args=" ".join(config.boltz_args()))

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
    _report("analyse",
            inputs=[("batches", Path(args.run_dir) / config.batches_dir),
                    ("params", Path(args.run_dir) / "pipeline.params")],
            outputs=[("results.csv", Path(args.run_dir) / config.batches_dir
                      / "<batch>/results.csv")],
            target=target.name, cys_resnum=target.cys_resnum, chain=target.chain,
            min_dist=args.min_dist or config.min_bond_dist,
            max_dist=args.max_dist or config.max_bond_dist)

    analysis.analyse_run(
        target.cys_resnum, args.run_dir, config.batches_dir,
        max_dist=args.max_dist or config.max_bond_dist,
        min_dist=args.min_dist or config.min_bond_dist, prot_chain=target.chain,
    )
    return 0


def cmd_index(args):
    """Build results.db so ligands can be looked up by id."""
    config = _config(args)
    _report("index",
            inputs=[("batches", Path(args.run_dir) / config.batches_dir)],
            outputs=[("database", Path(args.run_dir) / "results.db")])
    results.build(args.run_dir, config.batches_dir)
    for key, value in results.summary(args.run_dir).items():
        print(f"  {key:24} {value}")
    return 0


def cmd_trace(args):
    """Find which commit produced a code digest recorded in an old log.

        python -m covboltz.cli trace --digest 34cf31ffacf0

    This is what makes repo_digest more than a number. It rebuilds each recent
    commit's source tree, digests it the same way, and reports the match -- or says
    plainly that none matches, which means the run used uncommitted code and is not
    reproducible from git alone.
    """
    import subprocess
    import tempfile
    from .config import find_git, source_digest

    wanted = (args.digest or "").strip().lower()
    if not wanted:
        print("pass --digest <hex>, the 'code digest' line from a job log",
              file=sys.stderr)
        return 1

    repo = Path(args.repo or RunConfig.load(args.run_dir).repo
                or Path(__file__).resolve().parent.parent)
    git = find_git()
    if not git:
        print(f"no git binary found; cannot search {repo}", file=sys.stderr)
        return 1

    log = subprocess.run([git, "-C", str(repo), "log", "--format=%H %h %s",
                          f"-n{args.limit}"], capture_output=True, text=True)
    if log.returncode != 0:
        print(log.stderr.strip(), file=sys.stderr)
        return 1

    print(f"searching {args.limit} commits of {repo} for digest {wanted} ...")
    for line in log.stdout.splitlines():
        full, short, subject = line.split(" ", 2)
        with tempfile.TemporaryDirectory() as tmp:
            archive = subprocess.run([git, "-C", str(repo), "archive", full],
                                     capture_output=True)
            if archive.returncode != 0:
                continue
            subprocess.run(["tar", "-x", "-C", tmp], input=archive.stdout,
                           capture_output=True)
            if source_digest(tmp) == wanted:
                print(f"\nMATCH  {short}  {subject}")
                print(f"  full commit : {full}")
                print(f"  this run used exactly the code at that commit.")
                return 0

    print(f"\nNO MATCH in the last {args.limit} commits.")
    print("  That run used code that was never committed -- an edited working tree.")
    print("  The commit recorded alongside it names the last commit, not the code")
    print("  that actually ran, so it cannot be used to reproduce the run.")
    return 2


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
    "trace": cmd_trace,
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
    parser.add_argument("--max-dist", type=float, help="override the bond ceiling")
    parser.add_argument("--min-dist", type=float,
                        help="override the bond floor (below this is a clash, "
                             "not a bond)")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--digest", help="for trace: a 'code digest' from a job log")
    parser.add_argument("--repo", help="for trace: the repository to search")
    parser.add_argument("--limit", type=int, default=50,
                        help="for trace: how many commits back to search")
    args = parser.parse_args(argv)
    return COMMANDS[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
