"""Which ligands belong to which batch, and which batches still need running.

The batch is the unit of work, of storage and of resume. A ligand's batch is fixed
by its position in the ligand list, so batch membership is reproducible: the same
list always yields the same batches, and a batch can be re-run on its own.
"""

import csv
from pathlib import Path

MANIFEST = "ligands.csv"


def batch_id(index):
    """Batch directory name from a batch index."""
    return f"b{index:06d}"


def split(ligand_ids, batch_size):
    """[(batch_id, [ligand ids]), ...] -- the whole plan for a screen."""
    return [
        (batch_id(i // batch_size), ligand_ids[i:i + batch_size])
        for i in range(0, len(ligand_ids), batch_size)
    ]


def ligand_ids(run_dir=".", manifest=MANIFEST, built_only=True):
    """Ligand ids from the manifest, in order. Skips compounds that failed to build."""
    path = Path(run_dir) / manifest
    if not path.exists():
        raise FileNotFoundError(f"{path} does not exist; run the ligand step first")
    with path.open() as fh:
        rows = list(csv.DictReader(fh))
    if built_only:
        rows = [r for r in rows if r.get("status") in ("built", "cached")]
    return [r["id"] for r in rows]


def plan(run_dir=".", batch_size=100, manifest=MANIFEST):
    """Every batch of a screen, whether or not it has run."""
    return split(ligand_ids(run_dir, manifest), batch_size)


def is_done(run_dir, batches_dir, bid, expected):
    """A batch counts as done when its results.csv covers every ligand in it."""
    results = Path(run_dir) / batches_dir / bid / "results.csv"
    if not results.exists():
        return False
    with results.open() as fh:
        have = {row["ligand_id"] for row in csv.DictReader(fh)}
    return have >= set(expected)


def pending(run_dir=".", batch_size=100, batches_dir="batches", manifest=MANIFEST):
    """Batches still to run. This is what makes re-running a screen cheap."""
    return [(bid, ids) for bid, ids in plan(run_dir, batch_size, manifest)
            if not is_done(run_dir, batches_dir, bid, ids)]


def progress(run_dir=".", batch_size=100, batches_dir="batches", manifest=MANIFEST):
    """(done, total) batches."""
    everything = plan(run_dir, batch_size, manifest)
    left = pending(run_dir, batch_size, batches_dir, manifest)
    return len(everything) - len(left), len(everything)
