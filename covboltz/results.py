"""Access results by ligand id, at any scale.

Batching keeps the file count low -- two files per 100 ligands instead of six per
ligand -- but you still need to ask "what happened to lig_004217?" and get an
answer immediately. That is what the index is for.

    results.build()                     # merge every batch into results.db
    results.get("lig_004217")           # the row, as a dict
    results.structure("lig_004217")     # gemmi Structure, read from the zip
    results.query("bond_ok = 1 AND affinity_pred_value < -2")

results.db is an index, not a source of truth: each batch's results.csv is durable
and the index can be rebuilt from them at any time.
"""

import csv
import sqlite3
import zipfile
from pathlib import Path

DB_NAME = "results.db"
TABLE = "results"


def _connect(run_dir="."):
    return sqlite3.connect(Path(run_dir) / DB_NAME)


def build(run_dir=".", batches_dir="batches", quiet=False):
    """(Re)build results.db from every batch's results.csv. Returns the row count."""
    run_dir = Path(run_dir)
    batches = sorted((run_dir / batches_dir).glob("*/results.csv"))
    if not batches:
        raise FileNotFoundError(f"no batch results under {run_dir / batches_dir}")

    rows = []
    for path in batches:
        rows.extend(csv.DictReader(path.open()))
    if not rows:
        raise ValueError("batches exist but contain no rows")

    columns = list(dict.fromkeys(k for row in rows for k in row))
    if "ligand_id" not in columns:
        raise ValueError("results are missing a ligand_id column")

    db_path = run_dir / DB_NAME
    db_path.unlink(missing_ok=True)
    with sqlite3.connect(db_path) as db:
        cols = ", ".join(
            f'"{c}" TEXT PRIMARY KEY' if c == "ligand_id" else f'"{c}"' for c in columns
        )
        db.execute(f"CREATE TABLE {TABLE} ({cols})")
        placeholders = ", ".join("?" * len(columns))
        db.executemany(
            f"INSERT OR REPLACE INTO {TABLE} VALUES ({placeholders})",
            [[row.get(c, "") for c in columns] for row in rows],
        )
        for index_on in ("bond_ok", "affinity_pred_value", "batch_id"):
            if index_on in columns:
                db.execute(f'CREATE INDEX idx_{index_on} ON {TABLE}("{index_on}")')

    if not quiet:
        print(f"indexed {len(rows)} ligand(s) from {len(batches)} batch(es) -> {db_path}")
    return len(rows)


def _rows(cursor):
    names = [d[0] for d in cursor.description]
    return [dict(zip(names, record)) for record in cursor.fetchall()]


def get(ligand_id, run_dir="."):
    """Every score for one ligand, as a dict. None if it is not in the index."""
    with _connect(run_dir) as db:
        found = _rows(db.execute(
            f"SELECT * FROM {TABLE} WHERE ligand_id = ?", (ligand_id,)
        ))
    return found[0] if found else None


def query(where="1=1", run_dir=".", limit=None):
    """Rows matching a SQL WHERE clause, e.g. "bond_ok = 1 ORDER BY ...".

    Numeric columns are stored as text, so cast when comparing:
        query("bond_ok = 1 AND CAST(affinity_pred_value AS REAL) < -2")
    """
    sql = f"SELECT * FROM {TABLE} WHERE {where}"
    if limit:
        sql += f" LIMIT {int(limit)}"
    with _connect(run_dir) as db:
        return _rows(db.execute(sql))


#: The two affinity scores are NOT interchangeable, and the Boltz docs are explicit
#: about which is for what:
#:
#:   affinity_probability_binary  "the predicted probability that the ligand is a
#:       binder", 0 to 1, higher better. "Should be used to detect binders from
#:       decoys, for example in a hit-discovery stage" -- i.e. a screen.
#:   affinity_pred_value  log10(IC50) with IC50 in uM, LOWER is stronger (-3 strong,
#:       0 moderate, +2 weak). "Should only be used when comparing different active
#:       molecules, not inactives" -- i.e. hit-to-lead, not screening.
#:
#: So a library screen should rank on the probability. Worth knowing, though, that on
#: the one labelled set available here -- COValid ITK, 10 actives and 10 decoys -- the
#: value head discriminated BETTER: AUC 0.98 against 0.91, and `value <= -1.5` let
#: through 0 decoys where `probability >= 0.5` let through 4. Twenty compounds is far
#: too few to overturn the model authors' own guidance, so both are kept and neither
#: is hidden. Decide with your own actives once you have them.
#:
#: Neither threshold comes from the docs, which give none. 0.5 is the natural default
#: for a probability; -1.5 is where the ITK actives sat.
RANKINGS = {
    "probability": ("affinity_probability_binary", "DESC"),
    "value": ("affinity_pred_value", "ASC"),
}


def hits(run_dir=".", rank="probability", min_probability=0.5, max_affinity=None,
         limit=None):
    """Bonded ligands the model calls binders, best first.

    `rank` picks the score to sort on, "probability" (the documented choice for a
    screen) or "value". Both filters apply when both are given.
    """
    if rank not in RANKINGS:
        raise ValueError(f"rank must be one of {sorted(RANKINGS)}, not {rank!r}")
    column, direction = RANKINGS[rank]

    where = ["bond_ok = '1'", f"{column} != ''"]
    if min_probability is not None:
        where.append("affinity_probability_binary != '' AND "
                     f"CAST(affinity_probability_binary AS REAL) >= {float(min_probability)}")
    if max_affinity is not None:
        where.append("affinity_pred_value != '' AND "
                     f"CAST(affinity_pred_value AS REAL) <= {float(max_affinity)}")
    return query(
        " AND ".join(where) + f" ORDER BY CAST({column} AS REAL) {direction}",
        run_dir=run_dir, limit=limit,
    )


def cif_text(ligand_id, run_dir=".", batches_dir="batches"):
    """The predicted structure as mmCIF text, read straight out of its batch archive."""
    row = get(ligand_id, run_dir)
    if row is None:
        raise KeyError(f"{ligand_id} is not in the index; run results.build() first")
    archive = Path(run_dir) / batches_dir / row["batch_id"] / "structures.zip"
    with zipfile.ZipFile(archive) as z:
        return z.read(f"{ligand_id}.cif").decode()


def structure(ligand_id, run_dir=".", batches_dir="batches"):
    """The predicted structure as a gemmi Structure."""
    import gemmi

    text = cif_text(ligand_id, run_dir, batches_dir)
    structure = gemmi.make_structure_from_block(gemmi.cif.read_string(text).sole_block())
    structure.setup_entities()
    return structure


def extract(ligand_id, dest, run_dir=".", batches_dir="batches"):
    """Write one structure out as a .cif file, for PyMOL or ChimeraX."""
    dest = Path(dest)
    if dest.is_dir():
        dest = dest / f"{ligand_id}.cif"
    dest.write_text(cif_text(ligand_id, run_dir, batches_dir))
    return dest


def summary(run_dir="."):
    """Counts and medians for a finished screen."""
    with _connect(run_dir) as db:
        columns = {row[1] for row in db.execute(f"PRAGMA table_info({TABLE})")}
        total = db.execute(f"SELECT COUNT(*) FROM {TABLE}").fetchone()[0]
        if "bond_ok" not in columns:
            # The screen has been predicted but not analysed yet.
            return {"ligands": total, "bonded": None,
                    "note": "run the analyse step to measure bonds"}
        bonded = db.execute(
            f"SELECT COUNT(*) FROM {TABLE} WHERE bond_ok = '1'"
        ).fetchone()[0]
        # Rejected poses, split by reason: a clash and a near miss are different
        # failures and want different responses.
        rejected = {}
        if "bond_status" in columns:
            for status in ("too_short", "too_long"):
                rejected[status] = db.execute(
                    f"SELECT COUNT(*) FROM {TABLE} WHERE bond_status = ?", (status,)
                ).fetchone()[0]
        # Both scores, because they answer different questions -- see RANKINGS.
        def column(name):
            return sorted(
                r[0] for r in db.execute(
                    f"SELECT CAST({name} AS REAL) FROM {TABLE} "
                    f"WHERE bond_ok = '1' AND {name} != ''"
                )
            )
        affinities = column("affinity_pred_value")
        probabilities = column("affinity_probability_binary")

    def median(values):
        return round(values[len(values) // 2], 3) if values else None

    out_rejected = {k: v for k, v in rejected.items() if v}
    return {
        "ligands": total,
        "bonded": bonded,
        **({"too_short_CLASH": out_rejected["too_short"]}
           if out_rejected.get("too_short") else {}),
        **({"too_long": out_rejected["too_long"]}
           if out_rejected.get("too_long") else {}),
        "bonded_fraction": round(bonded / total, 4) if total else 0.0,
        # The screening score: how many bonded ligands the model calls binders.
        "likely_binders": sum(p >= 0.5 for p in probabilities) or None,
        "median_probability_bonded": median(probabilities),
        # The optimisation score; lower is stronger, valid between actives only.
        "median_affinity_bonded": median(affinities),
        "strongest": round(affinities[0], 3) if affinities else None,
    }
