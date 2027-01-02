"""Run configuration: one object, loadable from a params file.

Environment variables do NOT reach jobs on Golem (PrologFlags=Contain), and
`sbatch --export=ALL,K=V` makes Slurm hold the job outright. So settings travel in
a plain `pipeline.params` file in the run directory, and jobs are pointed at that
directory with `--chdir`. See docs/05-golem.md.
"""

import glob
import hashlib
import os
import shlex
import shutil
import subprocess
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

PARAMS_FILE = "pipeline.params"


#: Files whose contents define a run. Hashed into repo_digest.
SOURCE_GLOBS = ("covboltz/*.py", "bin/*.sh", "env.sh")


#: Where to look for a git binary that is not on PATH. git is an environment
#: module on this cluster, so PATH almost never has it -- but the module's binary
#: lives on a shared filesystem and is executable without loading anything. Finding
#: it is what makes "-dirty" detection work inside a job, and a commit recorded
#: without that suffix is a commit that may be lying.
GIT_CANDIDATES = ("/usr/bin/git", "/bin/git", "/usr/local/bin/git",
                  "/apps/golem/software/git/*/bin/git")


def find_git():
    """Path to a usable git binary, or None."""
    found = shutil.which("git")
    if found:
        return found
    for pattern in GIT_CANDIDATES:
        for candidate in sorted(glob.glob(pattern), reverse=True):  # newest first
            if os.access(candidate, os.X_OK):
                return candidate
    return None


def git_version(repo):
    """The repo's commit, with -dirty when the working tree has changes.

    Uses a git binary when one can be found, on PATH or in GIT_CANDIDATES, because
    only git can tell a clean tree from a modified one. Falls back to reading .git
    by hand when there is none -- that fallback CANNOT detect a dirty tree, so it
    marks the result "-unverified" rather than implying the commit is the whole
    truth. repo_digest is the identifier to trust in that case.

    Returns "" if the repo is not a checkout at all.
    """
    repo = Path(repo)
    git = find_git()
    if git:
        try:
            done = subprocess.run(
                [git, "-C", str(repo), "describe", "--always", "--dirty", "--abbrev=12"],
                capture_output=True, text=True, timeout=10,
            )
            if done.returncode == 0 and done.stdout.strip():
                return done.stdout.strip()
        except (OSError, subprocess.SubprocessError):
            pass

    # No git binary: read the ref out of .git by hand.
    head = repo / ".git" / "HEAD"
    if not head.exists():
        return ""
    try:
        text = head.read_text().strip()
        if not text.startswith("ref:"):
            return text[:12] + "-unverified"       # detached HEAD
        ref = text.split(None, 1)[1]
        loose = repo / ".git" / ref
        if loose.exists():
            return loose.read_text().strip()[:12] + "-unverified"
        packed = repo / ".git" / "packed-refs"     # a fresh clone packs its refs
        if packed.exists():
            for line in packed.read_text().splitlines():
                if line.endswith(" " + ref):
                    return line.split()[0][:12] + "-unverified"
    except OSError:
        pass
    return ""


def source_digest(repo):
    """sha256 over the source files that define a run, first 12 hex characters.

    This is the identifier that actually answers "what code ran". A commit does not,
    because an edited working tree still reports its last commit when git is absent
    and cannot flag the change. The digest changes the moment any source file does.
    """
    digest = hashlib.sha256()
    for pattern in SOURCE_GLOBS:
        for path in sorted(Path(repo).glob(pattern)):
            digest.update(path.name.encode())
            digest.update(path.read_bytes())
    return digest.hexdigest()[:12]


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
    # Ligands per GPU task, and the archive size. 50, not 100: the fixed cost
    # per task is ~48 s, so 50 ligands wastes 2.8% against 100's 1.4% -- but it
    # halves the job to ~29 min, which backfills far more easily. Measured on
    # GOLEM: a 12 h declaration sat behind 5 jobs, a 30 min one started in 2
    # minutes. When you are competing for every free GPU, schedulability beats
    # amortisation. See PI3K/optimization/RESULTS.md.
    batch_size: int = 50

    # --- Boltz inference ---------------------------------------------------
    # OFF by default. It costs 1.6x and, on the target measured, buys almost
    # nothing.
    #
    # PI3Ka cropped, 500 library compounds, same ligands and MSA, flag the only
    # variable:
    #                        ON      OFF
    #   bonded              438      433
    #   too_short (<1.5 A)   62       62     <- identical
    #   too_long (>2.2 A)     0        5
    #   median SG-CB      1.767    1.751
    #   s/ligand           32.8     19.9
    # Scores agree: Spearman 0.924 on probability, 0.942 on value. 38 ligands
    # were rescued by turning it off and 43 broken -- a wash.
    #
    # It does NOT fix the short-bond problem, which was the reason to suspect it:
    # 62 clashes either way. Those come from the pose or the adduct, not the
    # steering. What the flag does buy is the long tail -- max SG-CB 1.97 A with
    # it against 6.26 A without, and 0 unbonded against 5.
    #
    # On an EASIER target it was worth it: 500 ITK compounds went 460/500 bonded
    # to 500/500, all 40 failures rescued. So this default is a judgement for
    # hard targets where it does not help; turn it on if a run leaves many
    # ligands unbonded (too_long), which is the failure it actually fixes.
    # See docs/06-validation.md.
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
    # bond_ok requires min <= SG-CB <= max. Both re-runnable without predicting
    # again. The floor rejects atoms driven through each other, which a ceiling
    # alone counts as a perfect bond -- see covboltz/analysis.py.
    min_bond_dist: float = 1.5
    max_bond_dist: float = 2.2

    # --- cluster -----------------------------------------------------------
    # No GPU type is pinned: --gres=gpu:1 runs on whatever is free.
    partition_gpu: str = "gpu"
    partition_cpu: str = "cpu"
    gres: str = "gpu:1"
    # Array throttle, the %N in --array=0-N%M. 0 means NO CAP: submit every task
    # and let Slurm fair-share decide how many run at once. There is no MaxJobs
    # or MaxTRESPU on this cluster, and a self-imposed cap just leaves GPUs idle
    # when nobody else wants them. The old default of 25 was arbitrary and held
    # the screen to 15% of the 168 available GPUs.
    gpu_concurrency: int = 0
    cpu_concurrency: int = 0

    # Measured seconds per ligand, used to derive the GPU task time limit.
    # 34.5 s on L40S, 31.6 s on H200 for a 244-residue target (20-ligand runs,
    # potentials on). Raise it for a bigger target: cost scales with sequence
    # length, and a 1072-residue construct measured 170 s/ligand.
    seconds_per_ligand: float = 34.5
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

    # The code version this run was submitted with, e.g. "0.1.0-3-ga1b2c3-dirty".
    # Recorded by write() rather than read in the job, because git is a module on
    # this cluster and is not on PATH inside a job. "-dirty" means the working tree
    # had uncommitted changes, so the commit alone does not identify the code.
    repo_commit: str = ""

    # sha256 of the source files themselves. The commit can be stale or unverifiable;
    # this cannot. Two runs with the same digest ran identical code.
    repo_digest: str = ""

    components_dir: str = "components"
    msa_dir: str = "msa"
    batches_dir: str = "batches"
    boltz_cache: str = ""         # defaults to ~/.boltz

    def predict_time_limit(self):
        """HH:MM:SS for one GPU task: measured rate x batch, x2 margin, min 30 min.

        Declaring 12 h for a 29-minute job is not free -- Slurm can only backfill
        a job into a gap its declared limit fits, so an oversized limit keeps the
        task out of every gap it would otherwise have taken.
        """
        seconds = self.batch_size * self.seconds_per_ligand * 2 + 600
        seconds = max(int(seconds), 1800)
        return f"{seconds // 3600:02d}:{seconds % 3600 // 60:02d}:{seconds % 60:02d}"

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
        # Always refreshed, never carried over from a loaded file: these describe
        # the code as it is when this file is written. A stale value is worse than
        # none, because it looks authoritative. The job log reports its own live
        # reading regardless, and flags any mismatch with what is recorded here.
        self.repo_commit = git_version(self.repo)
        self.repo_digest = source_digest(self.repo)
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
