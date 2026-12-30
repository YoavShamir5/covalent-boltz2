"""Step 1: sequence -> MSA, cached by sequence.

Uses Boltz's own ColabFold mmseqs2 client, so the MSA is identical to what
`boltz predict --use_msa_server` would produce -- but computed ONCE per unique
sequence and written to a file the later steps point at. A screen of a million
ligands against one protein does this exactly once.

The cache key is a hash of the sequence itself, not a protein name, so the same
sequence under two names cannot produce two MSAs, and an edited sequence cannot
silently reuse the old one.

NOTE: this sends the protein sequence to the public ColabFold server at
api.colabfold.com. For an unpublished sequence, generate the MSA locally instead
and pass the path to predict() -- any step that takes `msa=` accepts a file.
"""

import hashlib
import shutil
from pathlib import Path

#: Where MSAs are cached when no explicit path is given.
DEFAULT_CACHE = Path("msa")


def sequence_key(sequence):
    """Stable short id for a sequence: the cache filename."""
    clean = "".join(sequence.split()).upper()
    return hashlib.sha1(clean.encode()).hexdigest()[:16]


def msa_path(sequence, cache_dir=DEFAULT_CACHE):
    """Where this sequence's MSA lives, whether or not it exists yet."""
    return Path(cache_dir) / f"{sequence_key(sequence)}.a3m"


def compute(sequence, cache_dir=DEFAULT_CACHE, overwrite=False, host_url=None,
            quiet=False):
    """Return the path to this sequence's MSA, computing it if needed.

    Safe to call from many processes: the result is written to a temporary file and
    renamed, and rename is atomic on the same filesystem, so a half-written MSA is
    never visible.
    """
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = msa_path(sequence, cache_dir)

    if out.exists() and not overwrite:
        if not quiet:
            print(f"msa: cached  {out}  ({count_sequences(out)} sequences)")
        return out

    from boltz.data.msa.mmseqs2 import run_mmseqs2

    clean = "".join(sequence.split()).upper()
    kwargs = {"use_env": True, "use_filter": True, "use_pairing": False}
    if host_url:
        kwargs["host_url"] = host_url

    if not quiet:
        print(f"msa: querying colabfold for {len(clean)} residues ...")
    # run_mmseqs2 needs a scratch prefix for its downloads. It does not use the
    # prefix verbatim: with use_env=True it appends "_env", so removing the prefix
    # path alone leaves the real directory behind -- 12 MB per MSA. Glob it.
    scratch = cache_dir / f".tmp_{sequence_key(sequence)}"
    try:
        result = run_mmseqs2(clean, prefix=str(scratch), **kwargs)
        a3m_lines = result[0] if isinstance(result, tuple) else result
        text = a3m_lines[0] if isinstance(a3m_lines, list) else a3m_lines

        tmp = out.with_suffix(".a3m.part")
        tmp.write_text(text)
        tmp.replace(out)  # atomic
    finally:
        for leftover in cache_dir.glob(f"{scratch.name}*"):
            shutil.rmtree(leftover, ignore_errors=True)

    if not quiet:
        print(f"msa: wrote   {out}  ({count_sequences(out)} sequences)")
    return out


def count_sequences(path):
    """Number of sequences in an a3m, for a sanity check. A tiny MSA means trouble."""
    with Path(path).open() as fh:
        return sum(1 for line in fh if line.startswith(">"))


def residue_at(sequence, resnum):
    """The 1-based residue at `resnum`, for checking a cysteine index before a screen.

    Off-by-one on the cysteine is the single most common way to get a run that
    completes and bonds nothing, so check it rather than trust the number.
    """
    clean = "".join(sequence.split()).upper()
    if not 1 <= resnum <= len(clean):
        raise ValueError(f"residue {resnum} is outside a {len(clean)}-residue sequence")
    return clean[resnum - 1]


def check_cysteine(sequence, resnum, context=7):
    """Raise unless `resnum` is a cysteine. Returns a human-readable context string."""
    aa = residue_at(sequence, resnum)
    clean = "".join(sequence.split()).upper()
    lo, hi = max(0, resnum - 1 - context), min(len(clean), resnum + context)
    window = f"...{clean[lo:resnum - 1]}[{aa}]{clean[resnum:hi]}..."
    if aa != "C":
        raise ValueError(
            f"residue {resnum} is {aa}, not a cysteine: {window}\n"
            "Check the numbering of your construct -- it must match the sequence you "
            "pass here, not the UniProt entry."
        )
    return window
