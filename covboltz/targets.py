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


def add(name, sequence, cys_resnum=None, run_dir=".", chain="A", msa="", check=True):
    """Define a target and save it. Returns the Target.

    With check=True (the default) this refuses a cys_resnum that is not a cysteine,
    and prints the sequence context so you can see what you actually selected.

    cys_resnum may be None to defer the choice. The MSA step does not need it -- an
    MSA depends only on the sequence -- so a target can be set up and its alignment
    computed before the attachment point is settled. predict refuses a target whose
    cysteine is still unset.
    """
    from .msa import check_cysteine

    sequence = "".join(sequence.split()).upper()
    if cys_resnum is None:
        cys_resnum = 0
        print(f"{name}: no cysteine chosen yet. The MSA step does not need one; "
              f"predict will refuse this target until it is set.")
    elif check:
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


def read_fasta(path):
    """[(header, sequence), ...] -- every record in a FASTA file, in order."""
    records, header, chunks = [], None, []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:], []
        elif line and header is not None:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def from_fasta(path, cys_resnum=None, name=None, run_dir=".", record=None, **kwargs):
    """Define a target from ONE record of a FASTA file.

    `record` selects it when the file holds several: an integer index, or any
    substring of the record's header (e.g. "Chains A" for a PDB download).

    A multi-record file with no `record` is an error, not a guess. The FASTA of a
    complex holds one record per distinct chain, and silently joining them would
    produce a single chimeric sequence -- which would still fold, still align and
    still return an MSA, all of it meaningless.
    """
    records = read_fasta(path)
    if not records:
        raise ValueError(f"{path} contains no FASTA records")

    if record is None:
        if len(records) > 1:
            listing = "\n".join(f"    [{i}] {h[:90]}" for i, (h, _) in enumerate(records))
            raise ValueError(
                f"{path} holds {len(records)} records; pass record= to choose one "
                f"(an index, or a substring of its header):\n{listing}"
            )
        index = 0
    elif isinstance(record, int):
        index = record
    else:
        matches = [i for i, (h, _) in enumerate(records) if record in h]
        if len(matches) != 1:
            raise ValueError(
                f"{record!r} matches {len(matches)} records in {path}; "
                "it must match exactly one"
            )
        index = matches[0]

    header, sequence = records[index]
    name = name or header.split("|")[0].split()[0] or Path(path).stem
    print(f"{path}: record [{index}] {header[:80]}")
    print(f"  -> target {name!r}, {len(sequence)} residues")
    return add(name, sequence, cys_resnum, run_dir=run_dir, **kwargs)
