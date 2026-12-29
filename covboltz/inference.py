"""Step 3: predict a batch of ligands against one protein.

ONE `boltz predict` process handles a whole batch. That matters: per ligand the
real GPU work is ~22 s (9 s structure + 13 s affinity) but a fresh process spends
~39 s loading the model first. Paying that once per batch instead of once per
ligand takes a ligand from ~61 s to ~25 s.

Inference knows nothing about covalent chemistry beyond writing the bond constraint
it is given. It does not measure the bond -- that is analysis.py, run later over the
finished screen, so the cutoff can be changed without re-predicting.

Outputs per batch, two files:
    <batches>/<batch_id>/structures.zip   the cifs, deflate-compressed
    <batches>/<batch_id>/results.csv      one row per ligand

results.csv is the durable record. Each task writes its own, so there is no shared
file and no locking.
"""

import csv
import json
import shutil
import subprocess
import time
import zipfile
from pathlib import Path

RESULT_FIELDS = [
    "ligand_id", "target", "batch_id",
    "affinity_pred_value", "affinity_probability_binary",
    "affinity_pred_value1", "affinity_probability_binary1",
    "affinity_pred_value2", "affinity_probability_binary2",
    "confidence_score", "ptm", "iptm", "ligand_iptm", "protein_iptm",
    "complex_plddt", "complex_iplddt", "complex_pde", "complex_ipde",
    "seconds", "status",
]

YAML_TEMPLATE = """\
sequences:
  - protein:
      id: {chain}
      sequence: {sequence}
      msa: {msa}
  - ligand:
      id: B
      ccd: {ligand_id}

constraints:
  - bond:
      atom1: [{chain}, {cys_resnum}, SG]
      atom2: [B, 1, CB]
{affinity_block}"""

AFFINITY_BLOCK = """
properties:
  - affinity:
      binder: B
"""


def batch_codes(ligand_ids):
    """Map each ligand id to a short CCD code, unique within this batch.

    Boltz stores residue names in a numpy '<U5' field (data/types.py), so a CCD code
    longer than FIVE characters is silently truncated -- and then not found, with the
    unhelpful "CCD component XXXXX not found!" followed by a RecursionError, because
    the dataset retries item 0 on any failure.

    Ligand ids are therefore kept out of the yaml entirely. Codes only have to be
    unique inside one batch, since each batch has its own component cache, so L0000
    upwards is enough for batches of up to 10,000.
    """
    if len(ligand_ids) > 10000:
        raise ValueError("a batch of more than 10000 ligands cannot be coded in 5 chars")
    return {lid: f"L{i:04d}" for i, lid in enumerate(ligand_ids)}


def write_yaml(path, ligand_code, target, affinity=True):
    """One prediction input. `target` is a config.Target."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(YAML_TEMPLATE.format(
        chain=target.chain,
        sequence=target.sequence,
        msa=target.msa,
        ligand_id=ligand_code,
        cys_resnum=target.cys_resnum,
        affinity_block=AFFINITY_BLOCK if affinity else "",
    ))
    return path


def build_cache(cache_dir, components, source_cache=None):
    """A Boltz cache of symlinks: model weights, canonical residues, this batch's ligands.

    Boltz loads weights from <cache>/boltz2_*.ckpt and builds protein residues from
    <cache>/mols. Linking instead of copying costs a few inodes rather than 4 GB, and
    deleting the batch cache never touches the originals.

    mols.tar is linked too. Boltz gates the 1.9 GB CCD download on that file existing
    (main.py:209) BEFORE it looks at mols/, so a cache with a complete mols/ but no
    mols.tar re-downloads the whole tarball anyway.
    """
    source = Path(source_cache or Path.home() / ".boltz")
    cache_dir = Path(cache_dir)
    mols = cache_dir / "mols"
    mols.mkdir(parents=True, exist_ok=True)

    from boltz.data import const

    links = [(cache_dir / n, source / n)
             for n in ("boltz2_conf.ckpt", "boltz2_aff.ckpt", "mols.tar")]
    links += [(mols / f"{code}.pkl", source / "mols" / f"{code}.pkl")
              for code in const.canonical_tokens]

    for link, target in links:
        if link.exists():
            continue
        if not target.exists():
            raise FileNotFoundError(
                f"{target} is missing from the Boltz cache, so it cannot be linked. "
                f"Run `boltz predict` once to populate {source}, or pass source_cache."
            )
        if link.is_symlink():
            link.unlink()
        link.symlink_to(target)

    # components maps CCD code -> component .pkl path
    for code, pkl in components.items():
        link = mols / f"{code}.pkl"
        if not link.exists():
            link.symlink_to(Path(pkl).resolve())
    return cache_dir


def _scores(pred_dir, code):
    """The scalar scores Boltz wrote for one ligand, as a dict.

    Boltz writes confidence and affinity as separate json files. Everything in them
    that is a results column is kept, so adding a column to RESULT_FIELDS is enough
    to start recording it.
    """
    found = {}
    for path in (pred_dir / f"confidence_{code}_model_0.json",
                 pred_dir / f"affinity_{code}.json"):
        if path.exists():
            found.update(json.loads(path.read_text()))
    return {k: v for k, v in found.items() if k in RESULT_FIELDS}


def predict_batch(ligand_ids, target, config, batch_id, run_dir=".", boltz="boltz",
                  keep_work=False, quiet=False):
    """Predict one batch. Writes structures.zip and results.csv; returns the rows.

    Resumes for free: if results.csv already exists with every ligand, nothing runs.
    """
    run_dir = Path(run_dir)
    out_dir = run_dir / config.batches_dir / batch_id
    results_csv = out_dir / "results.csv"

    if results_csv.exists():
        rows = list(csv.DictReader(results_csv.open()))
        if {r["ligand_id"] for r in rows} >= set(ligand_ids):
            if not quiet:
                print(f"{batch_id}: already complete ({len(rows)} ligands)")
            return rows

    out_dir.mkdir(parents=True, exist_ok=True)
    work = out_dir / "work"
    shutil.rmtree(work, ignore_errors=True)
    (work / "yamls").mkdir(parents=True)

    codes = batch_codes(ligand_ids)
    components = {codes[lid]: run_dir / config.components_dir / f"{lid}.pkl"
                  for lid in ligand_ids}
    missing = [lid for lid in ligand_ids if not components[codes[lid]].exists()]
    if missing:
        raise FileNotFoundError(
            f"{len(missing)} component(s) not prepared, e.g. {missing[:3]}. "
            "Run the ligand step first."
        )
    build_cache(work / "cache", components, config.boltz_cache or None)

    for lid in ligand_ids:
        write_yaml(work / "yamls" / f"{codes[lid]}.yaml", codes[lid], target,
                   config.affinity)

    cmd = [boltz, "predict", str(work / "yamls"), "--out_dir", str(work / "out"),
           "--cache", str(work / "cache"), *config.boltz_args()]
    if not quiet:
        print(f"{batch_id}: {len(ligand_ids)} ligands -> {' '.join(cmd[:3])} ...")

    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=quiet, text=True)
    elapsed = time.time() - t0
    per_ligand = round(elapsed / max(len(ligand_ids), 1), 1)

    preds = work / "out" / "boltz_results_yamls" / "predictions"
    rows = []
    with zipfile.ZipFile(out_dir / "structures.zip", "w",
                         zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
        for lid in ligand_ids:
            code = codes[lid]
            pred_dir = preds / code
            cif = pred_dir / f"{code}_model_0.cif"
            row = {f: "" for f in RESULT_FIELDS}
            row.update(ligand_id=lid, target=target.name, batch_id=batch_id,
                       seconds=per_ligand, status="ok")
            if cif.exists():
                archive.write(cif, f"{lid}.cif")
                row.update(_scores(pred_dir, code))
            else:
                row["status"] = "no_structure"
            rows.append(row)

    with results_csv.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=RESULT_FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    if not keep_work:
        shutil.rmtree(work, ignore_errors=True)

    ok = sum(r["status"] == "ok" for r in rows)
    if not quiet:
        print(f"{batch_id}: {ok}/{len(rows)} predicted, {per_ligand}s per ligand "
              f"(boltz rc={proc.returncode})")
    return rows
