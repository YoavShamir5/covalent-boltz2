"""DOCKovalent input: a [SiH3] placeholder marks where the cysteine sulfur goes.

A dockovalent library ships the *product* -- the covalent adduct, already formed --
with a silyl group standing in for the cysteine sulfur:

    R2N-C(=O)-CH2-CH2-[SiH3]      encodes      R2N-C(=O)-CH2-CH2-S-Cys

Dropping the [SiH3] therefore leaves exactly the saturated adduct this pipeline
stores, and the carbon that carried it is Cbeta -- the atom Boltz bonds to SG.

That matters for how this module differs from warheads.find_site. There, the
attachment point is *unknown* and has to be found by SMARTS, which is why ambiguous
compounds are rejected. Here the attachment point is *given* by the placeholder, so
it is read off directly. Re-deriving it by pattern matching would be strictly worse:
it would throw away information the input already carries and could disagree with
it on any molecule that happens to hold a second Michael acceptor.

So there is no double-bond round trip. The input is already the adduct; only the
placeholder is removed.

Only the acrylamide adduct is accepted -- CB and CA both CH2, then the amide
carbonyl. A chloroacetamide library (one carbon, not two) or anything else raises
LigandError rather than being silently prepared as the wrong chemistry.
"""

from rdkit import Chem

from .warheads import LigandError

#: Si, Cbeta, Calpha, carbonyl C, O, amide N. Anchoring on [SiX4H3] is what ties the
#: match to the placeholder rather than to any other propanamide in the molecule.
ADDUCT_SMARTS = "[SiX4H3][CX4H2][CX4H2][CX3](=[OX1])[NX3]"

#: Site kind reported for these compounds. The adduct of a *terminal* acrylamide:
#: Cbeta carries two hydrogens here and becomes a -CH3 once the placeholder is gone,
#: which is exactly what warheads.make_adduct produces from `C=CC(=O)N`.
SITE_KIND = "terminal"


def strip_silyl(smiles, warhead="acrylamide"):
    """SiH3-encoded SMILES -> (adduct mol, cbeta index, calpha index, site kind).

    The returned molecule is the input minus the placeholder, ready to embed. It is
    NOT sanitized into an acrylamide and back; see the module docstring.

    Raises LigandError for anything that is not a single, unambiguous acrylamide
    adduct, so a bad compound is recorded as a failure rather than guessed at.
    """
    if warhead != "acrylamide":
        raise LigandError(
            "unknown_warhead",
            f"dockovalent input supports acrylamide only, not {warhead!r}",
        )

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise LigandError("bad_smiles", f"could not parse SMILES {smiles!r}")

    silicons = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 14]
    if len(silicons) != 1:
        raise LigandError(
            "silyl_count",
            f"expected exactly one [SiH3] placeholder, found {len(silicons)}",
        )
    silicon = silicons[0]

    matches = [m for m in mol.GetSubstructMatches(Chem.MolFromSmarts(ADDUCT_SMARTS))
               if m[0] == silicon]
    if not matches:
        raise LigandError(
            "not_acrylamide_adduct",
            "the [SiH3] placeholder does not sit on an acrylamide adduct "
            "(expected [SiH3]-CH2-CH2-C(=O)N)",
        )
    if len(matches) > 1:
        raise LigandError(
            "ambiguous_adduct",
            f"the placeholder matches {len(matches)} adducts; cannot pick Cbeta",
        )
    _, cbeta, calpha = matches[0][:3]

    editable = Chem.RWMol(mol)
    editable.RemoveAtom(silicon)
    adduct = editable.GetMol()
    try:
        # Cbeta loses a neighbour here and picks up a hydrogen instead: the implicit
        # H count is recomputed during sanitization, turning it into a -CH3.
        Chem.SanitizeMol(adduct)
    except Exception as exc:
        raise LigandError(
            "sanitize_failed", f"adduct failed sanitization after stripping SiH3: {exc}"
        ) from exc

    # RemoveAtom shifts every index above the removed atom down by one.
    def shifted(index):
        return index - 1 if index > silicon else index

    return adduct, shifted(cbeta), shifted(calpha), SITE_KIND
