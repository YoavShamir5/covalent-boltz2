"""Covalent warhead chemistry: find the electrophile, make the Michael adduct.

Only acrylamide is supported. Adding another warhead means adding one entry to
WARHEADS and nothing else -- see docs/02-ligands.md.

The cysteine SG attacks Cbeta, so Cbeta is always named CB and Calpha CA. Those
fixed names are what let a single yaml template serve a whole library: the bond
constraint is always [protein, <cys>, SG] -- [B, 1, CB], never looked up per
compound.
"""

from rdkit import Chem

#: Fixed atom names for the two warhead carbons. CB bonds to the cysteine SG.
CBETA_NAME = "CB"
CALPHA_NAME = "CA"


class LigandError(Exception):
    """A compound could not be prepared. `reason` is a short machine-readable code."""

    def __init__(self, reason: str, message: str):
        super().__init__(message)
        self.reason = reason
        self.message = message


# A permissive pattern for "looks like an acrylamide", used only to tell
# "no Michael acceptor at all" apart from "has one, but not an allowed one".
#
# Calpha is [CX3H1]: the carbon next to the carbonyl, unsubstituted. X counts all
# connections including implicit H. An alpha substituent changes the Michael
# chemistry this pipeline assumes, so it is excluded.
_ACRYLAMIDE_ANY = "[CX3]=[CX3H1][CX3](=[OX1])[NX3]"

# The attachment points actually allowed, from COValid figure S1: Cbeta is either
# unsubstituted, or carries a methyl, or carries a CH2 bonded to a tertiary amine.
# Aryl (cinnamamides), larger alkyl and beta,beta-disubstituted are NOT attachment
# points.
#
# This narrower set is what disambiguates compounds with two Michael acceptors:
# 12 of the 3420 ITK decoys match the permissive pattern twice, and in every one
# exactly one site is in this allowed set -- so the benchmark's own definition picks
# the site, not a tiebreak of ours.
#
# The amine is matched neutral ([NX3H0]) and protonated ([NX4H1+]), because COValid
# ships protomers and that nitrogen is basic enough to be charged in many of them.
#
# Each entry is (kind, SMARTS, index of Cbeta in the match, index of Calpha).
_ACRYLAMIDE_SITES = (
    ("terminal", "[CX3H2]=[CX3H1][CX3](=[OX1])[NX3]", 0, 1),
    ("b_methyl", "[CX3H1]([CX4H3])=[CX3H1][CX3](=[OX1])[NX3]", 0, 2),
    ("b_aminomethyl", "[CX3H1]([CX4H2][NX3H0,NX4H1+])=[CX3H1][CX3](=[OX1])[NX3]", 0, 3),
)

#: Supported warheads. Key is what the user passes as `warhead=`.
WARHEADS = {
    "acrylamide": {
        "sites": _ACRYLAMIDE_SITES,
        "any": _ACRYLAMIDE_ANY,
        "description": "acrylamide Michael acceptor; Cys SG adds across Cbeta=Calpha",
    },
}


def _smarts(pattern):
    patt = Chem.MolFromSmarts(pattern)
    if patt is None:
        raise LigandError("bad_smarts", f"could not parse SMARTS {pattern!r}")
    return patt


def find_site(mol, warhead="acrylamide"):
    """Return (cbeta_idx, calpha_idx, kind) for the one allowed warhead.

    Raises LigandError if there is no warhead, or more than one, so an ambiguous
    compound is recorded as a failure instead of silently attaching at a guess.
    """
    if warhead not in WARHEADS:
        raise LigandError(
            "unknown_warhead",
            f"warhead {warhead!r} is not supported; available: {sorted(WARHEADS)}",
        )
    spec = WARHEADS[warhead]

    # Keyed by the carbon pair, so two patterns hitting the same site collapse to one
    # entry rather than looking like two warheads.
    sites = {}
    for kind, pattern, i_cb, i_ca in spec["sites"]:
        for match in mol.GetSubstructMatches(_smarts(pattern), uniquify=True):
            sites.setdefault((match[i_cb], match[i_ca]), kind)

    if len(sites) == 1:
        (cbeta, calpha), kind = next(iter(sites.items()))
        return cbeta, calpha, kind

    if not sites:
        loose = mol.GetSubstructMatches(_smarts(spec["any"]), uniquify=True)
        if loose:
            raise LigandError(
                "warhead_not_allowed",
                f"{len(loose)} {warhead}-like site(s) found, none with an allowed "
                "Cbeta (unsubstituted, methyl, or CH2-tertiary amine)",
            )
        raise LigandError("no_warhead", f"no {warhead} electrophile found")

    raise LigandError(
        "multi_warhead",
        f"{len(sites)} allowed warheads at Cbeta/Calpha pairs {sorted(sites)}; "
        "the attachment point is ambiguous",
    )


def make_adduct(mol, cbeta, calpha):
    """Reduce the Cbeta=Calpha double bond to a single bond.

    Boltz keeps only heavy atoms, so the stored molecule is the closed-shell
    saturated form (Cbeta as a -CH3) rather than an open-valence radical. The
    heavy-atom topology is exactly the adduct, and the S-Cbeta bond itself is added
    by Boltz from the yaml bond constraint.
    """
    rw = Chem.RWMol(mol)
    bond = rw.GetBondBetweenAtoms(cbeta, calpha)
    if bond is None or bond.GetBondType() != Chem.BondType.DOUBLE:
        raise LigandError("not_double_bond", "warhead Cbeta=Calpha is not a double bond")
    bond.SetBondType(Chem.BondType.SINGLE)
    adduct = rw.GetMol()
    try:
        Chem.SanitizeMol(adduct)  # implicit H counts are recomputed here
    except Exception as exc:
        raise LigandError("sanitize_failed", f"adduct failed sanitization: {exc}") from exc
    return adduct
