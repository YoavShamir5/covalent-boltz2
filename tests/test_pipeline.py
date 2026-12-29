"""End-to-end check: two ITK ligands, start to finish.

Needs a GPU and ~2 minutes. The reference values come from the pipeline this one
was ported from, measured on Boltz 2.0.3 on another cluster, so the tolerances are
loose enough to absorb a Boltz version change and a different GPU but tight enough
to catch a real break.

    python tests/test_pipeline.py            # run it
"""

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import covboltz as cb  # noqa: E402

SEQUENCE = (
    "GSGKWVIDPSELTFVQEIGSGQFGLVHLGYWLNKDKVAIKTIREGAMSEEDFIEEAEVMMKLSHPKLVQLYGVCLE"
    "QAPICLVFEFMEHGCLSDYLRTQRGLFAAETLLGMCLDVCEGMAYLEEACVIHRDLAARNCLVGENQVIKVSDFGM"
    "TRFVLDDQYTSSTGTKFPVKWASPEVFSFSRYSSKSDVWSFGVLMWEVFSEGKIPYENRSNSEVVEDISTGFRLYK"
    "PRLASTHVYQIMNHCWRERPEDRPAFSRLLRQLAEIAESGL"
)
CYS = 91

# ligand id -> (smiles, expected heavy atoms, expected affinity)
LIGANDS = {
    "act_1": ("C=CC(=O)N1CC[C@]2(C1)C[C@H](n1c(NC(=O)c3ccc(C(F)F)s3)nc3cc(CO)ccc31)C2",
              34, -1.22),
    "act_2": ("C=CC(=O)Nc1cc(-c2cnc3[nH]cc(Cl)c3c2)ccc1F", 22, -2.08),
}
MAX_BOND = 2.2          # a bonded ligand must be within this
AFFINITY_TOLERANCE = 0.6  # ensemble members differ by ~0.5, so anything tighter is noise


def main(run_dir=None, msa=None):
    run_dir = Path(run_dir or tempfile.mkdtemp(prefix="covboltz_test_"))
    print(f"run dir: {run_dir}")

    target = cb.targets.add("ITK", SEQUENCE, CYS, run_dir=run_dir)
    target = cb.targets.set_msa(
        "ITK", msa or cb.msa.compute(SEQUENCE, run_dir / "msa"), run_dir=run_dir
    )

    components = cb.ligands.prepare_many(
        [s for s, _, _ in LIGANDS.values()], run_dir / "components", ids=list(LIGANDS),
    )
    failures = 0
    for component in components:
        expected = LIGANDS[component.id][1]
        ok = component.status in ("built", "cached") and component.heavy_atoms == expected
        print(f"  {component.id}: {component.heavy_atoms} heavy atoms "
              f"(expected {expected}) {'OK' if ok else 'FAIL'}")
        failures += not ok

    config = cb.RunConfig(target="ITK", batch_size=len(LIGANDS))
    config.write(run_dir)
    cb.inference.predict_batch(list(LIGANDS), target, config, "b000000", run_dir=run_dir)

    cb.analysis.analyse_run(run_dir=run_dir, cys_resnum=CYS, quiet=True)
    cb.results.build(run_dir=run_dir, quiet=True)

    for ligand_id, (_, _, expected_affinity) in LIGANDS.items():
        row = cb.results.get(ligand_id, run_dir)
        distance = float(row["sg_cb_dist"])
        affinity = float(row["affinity_pred_value"])
        bonded = row["bond_ok"] == "1" and distance <= MAX_BOND
        close = abs(affinity - expected_affinity) <= AFFINITY_TOLERANCE
        print(f"  {ligand_id}: SG-CB {distance:.3f} A, affinity {affinity:+.3f} "
              f"(expected {expected_affinity:+.2f}) "
              f"{'OK' if bonded and close else 'FAIL'}")
        failures += not (bonded and close)

    print("PASS" if not failures else f"FAIL: {failures} check(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
