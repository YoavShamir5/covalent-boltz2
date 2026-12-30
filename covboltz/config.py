"""Run configuration: one object, loadable from a params file.

Environment variables do NOT reach jobs on Golem (PrologFlags=Contain), and
`sbatch --export=ALL,K=V` makes Slurm hold the job outright. So settings travel in
a plain `pipeline.params` file in the run directory, and jobs are pointed at that
directory with `--chdir`. See docs/05-golem.md.
"""

import shlex
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

PARAMS_FILE = "pipeline.params"


@dataclass
class Target:
    """The protein being screened against."""

    name: str
    sequence: str
    cys_resnum: int          # 1-based index of the reactive cysteine IN `sequence`
    msa: str = ""            # path to an a3m; computed and filled in by step 1
    chain: str = "A"


@dataclass
class RunConfig:
    """Everything a screen needs. Written to and read from pipeline.params."""

    # --- what to run -------------------------------------------------------
    target: str = ""              # target name; the yaml/sequence come from targets.json
    warhead: str = "acrylamide"
    batch_size: int = 100         # ligands per GPU task; also the archive size

    # --- Boltz inference ---------------------------------------------------
    # OFF by default. The bond is formed by the CONSTRAINT, not by this flag --
    # measured both ways on 40 predictions, 20 each. The flag adds
    # ConnectionsPotential (a 2.0 A ceiling) plus general pose potentials, costs
    # about +22%, and does not improve actives/decoys separation. See docs/06-notes.md.
    use_potentials: bool = False
    affinity: bool = True         # affinity cannot be deferred; it runs in the same pass

    # Boltz sampling knobs, at Boltz's own defaults. Every number this pipeline was
    # validated with used these, so changing them invalidates that comparison.
    diffusion_samples: int = 1          # structures generated per ligand -> that many cifs
    sampling_steps: int = 200
    recycling_steps: int = 3
    diffusion_samples_affinity: int = 5
    sampling_steps_affinity: int = 200
    step_scale: float = 1.638
    seed: int = 42

    # --- ligand preparation ------------------------------------------------
    num_confs: int = 20           # ETKDGv3 conformers tried; the best is kept
    ligands_per_task: int = 2000  # CPU array slice

    # The ligand list, and which of its columns to read. The path may be absolute,
    # so a library can be screened where it lies instead of being copied in.
    ligand_input: str = "smiles.csv"
    id_column: str = "id"
    smiles_column: str = "smiles"

    # How to read those SMILES:
    #   "smiles"      a plain acrylamide; the attachment point is found by SMARTS.
    #   "dockovalent" the adduct, with [SiH3] where the cysteine sulfur goes; the
    #                 attachment point is read off the placeholder.
    # See covboltz/dockovalent.py.
    encoding: str = "smiles"

    # --- analysis ----------------------------------------------------------
    max_bond_dist: float = 2.2    # SG-CB cutoff for bond_ok; re-runnable afterwards

    # --- cluster -----------------------------------------------------------
    # No GPU type is pinned: --gres=gpu:1 runs on whatever is free.
    partition_gpu: str = "gpu"
    partition_cpu: str = "cpu"
    gres: str = "gpu:1"
    gpu_concurrency: int = 25     # array throttle, the %N in --array=0-N%25
    cpu_concurrency: int = 50
    gpu_time: str = "12:00:00"
    cpu_time: str = "04:00:00"
    gpu_mem: str = "64G"
    cpu_mem: str = "16G"
    gpu_cpus: int = 8
    cpu_cpus: int = 16

    # --- paths -------------------------------------------------------------
    # The repository path. It lives here because environment variables do not reach
    # jobs on Golem: a job finds the code by reading this file, which --chdir puts in
    # its working directory. Filled in automatically by write().
    repo: str = ""

    components_dir: str = "components"
    msa_dir: str = "msa"
    batches_dir: str = "batches"
    boltz_cache: str = ""         # defaults to ~/.boltz

    def boltz_args(self):
        """The `boltz predict` flags implied by this config, as a list."""
        args = [
            "--diffusion_samples", str(self.diffusion_samples),
            "--sampling_steps", str(self.sampling_steps),
            "--recycling_steps", str(self.recycling_steps),
            "--step_scale", str(self.step_scale),
            "--seed", str(self.seed),
        ]
        if self.use_potentials:
            args.append("--use_potentials")
        if self.affinity:
            args += [
                "--diffusion_samples_affinity", str(self.diffusion_samples_affinity),
                "--sampling_steps_affinity", str(self.sampling_steps_affinity),
            ]
        return args

    # --- persistence -------------------------------------------------------

    def write(self, directory="."):
        """Write pipeline.params, which is also what the sbatch scripts read."""
        path = Path(directory) / PARAMS_FILE
        path.parent.mkdir(parents=True, exist_ok=True)
        if not self.repo:
            self.repo = str(Path(__file__).resolve().parent.parent)
        lines = ["# covboltz run configuration -- read by env.sh and by RunConfig.load",
                 "# Settings live here, NOT in environment variables: they do not reach",
                 "# jobs on this cluster. See docs/05-golem.md.", ""]
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, bool):
                value = int(value)
            lines.append(f"{f.name.upper()}={shlex.quote(str(value))}")
        path.write_text("\n".join(lines) + "\n")
        return path

    @classmethod
    def load(cls, directory="."):
        """Read pipeline.params from a run directory. Missing file -> defaults."""
        path = Path(directory) / PARAMS_FILE
        if not path.exists():
            return cls()
        cast = {
            bool: lambda v: v not in ("0", "", "false", "False"),
            int: int, float: float, str: str,
        }
        types = {f.name: f.type for f in fields(cls)}
        kwargs = {}
        for line in path.read_text().splitlines():
            key, _, raw = line.strip().partition("=")
            key = key.strip().lower()
            if key not in types or line.strip().startswith("#"):
                continue
            value = shlex.split(raw)[0] if raw.strip() else ""
            kwargs[key] = cast[types[key]](value)
        return cls(**kwargs)

    def as_dict(self):
        return asdict(self)
