"""covboltz -- covalent docking and affinity prediction with Boltz-2 on Slurm.

Four steps, each usable on its own, from a script or a notebook:

    1. msa       sequence           -> MSA           (once per protein)
    2. ligands   SMILES + warhead   -> CCD component (once per compound)
    3. inference protein + ligands  -> structures + affinity
    4. analysis  structures         -> bond distance, bond_ok

A one-ligand run, start to finish:

    import covboltz as cb

    target = cb.targets.add("ITK", sequence, cys_resnum=91)
    target = cb.targets.set_msa("ITK", cb.msa.compute(sequence))
    cb.ligands.prepare_one(smiles, "lig_1", "components")
    cb.inference.predict_batch(["lig_1"], target, cb.RunConfig(), "b000000")
    cb.analysis.analyse_run(cys_resnum=91)
    cb.results.build()
    cb.results.get("lig_1")

A screen of millions runs the same functions from Slurm arrays; see bin/ and
docs/05-golem.md.
"""

from .config import RunConfig, Target
from . import analysis, batching, inference, ligands, msa, results, targets, warheads

__all__ = [
    "RunConfig", "Target",
    "analysis", "batching", "inference", "ligands", "msa", "results", "targets",
    "warheads",
]

__version__ = "0.1.0"
