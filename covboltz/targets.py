"""Protein targets, stored in targets.json in the run directory.

A target is a sequence, the 1-based index of its reactive cysteine IN THAT
SEQUENCE, and the MSA computed for it. Keeping them in one file means a GPU job
only needs the run directory and a target name.

The cysteine index is the most common thing to get wrong: construct numbering
rarely matches the UniProt entry. add() refuses a position that is not a cysteine.
"""

import json
from pathlib import Path

from .config import Target

TARGETS_FILE = "targets.json"


def _path(run_dir="."):
    return Path(run_dir) / TARGETS_FILE


def load_all(run_dir="."):
    """Every target in the run directory, as {name: Target}."""
    path = _path(run_dir)
    if not path.exists():
        return {}
    return {name: Target(**spec) for name, spec in json.loads(path.read_text()).items()}


def load_target(name, run_dir="."):
    """One target by name."""
    targets = load_all(run_dir)
    if name not in targets:
        raise KeyError(
            f"target {name!r} is not defined in {_path(run_dir)}; "
            f"known targets: {sorted(targets) or 'none'}"
        )
    return targets[name]


def save_all(targets, run_dir="."):
    path = _path(run_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(
        {name: vars(t) for name, t in targets.items()}, indent=2
    ) + "\n")
    return path


def add(name, sequence, cys_resnum, run_dir=".", chain="A", msa="", check=True):
    """Define a target and save it. Returns the Target.

    With check=True (the default) this refuses a cys_resnum that is not a cysteine,
    and prints the sequence context so you can see what you actually selected.
    """
    from .msa import check_cysteine

    sequence = "".join(sequence.split()).upper()
    if check:
        context = check_cysteine(sequence, cys_resnum)
        print(f"{name}: residue {cys_resnum} is C  {context}")

    target = Target(name=name, sequence=sequence, cys_resnum=cys_resnum,
                    msa=msa, chain=chain)
    targets = load_all(run_dir)
    targets[name] = target
    save_all(targets, run_dir)
    return target


def set_msa(name, msa_path, run_dir="."):
    """Record the MSA path for a target, after step 1 has computed it."""
    targets = load_all(run_dir)
    targets[name].msa = str(Path(msa_path).resolve())
    save_all(targets, run_dir)
    return targets[name]


def from_fasta(path, cys_resnum, name=None, run_dir=".", **kwargs):
    """Define a target from a single-sequence FASTA file."""
    lines = Path(path).read_text().splitlines()
    header = next((l for l in lines if l.startswith(">")), "")
    sequence = "".join(l.strip() for l in lines if l and not l.startswith(">"))
    name = name or header.lstrip(">").split()[0] or Path(path).stem
    return add(name, sequence, cys_resnum, run_dir=run_dir, **kwargs)
