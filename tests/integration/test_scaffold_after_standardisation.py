"""Regression test for the bug that silently deleted 16% of the phase-1 dataset.

``rdMolStandardize.FragmentParent`` and ``Uncharger`` mutate a molecule in place and
leave RDKit's ring information stale.  ``MurckoScaffold.GetScaffoldForMol`` requires it
and raises a bare ``RuntimeError`` ("Pre-condition Violation") when it is missing.

Because the reconnaissance kernel computed the scaffold inside the same ``try`` block as
the standardisation, each of those failures threw away a valid molecule and recorded it
as an unparseable structure: **13,167 of 81,387 rows**.  Nothing raised, nothing warned,
and the retention rate simply read 42.7%.

The structure below is the first failing case from the real ChEMBL pull -- a quaternary
ammonium tosylate salt.  Its presence in this file is the point: the bug reproduces only
*after* salt stripping and uncharging, which is why unit-testing the scaffold function
on raw SMILES never caught it.
"""

from __future__ import annotations

import pytest

pytestmark = pytest.mark.integration

pytest.importorskip("rdkit", reason="needs the chemistry stack")

#: First structure in the phase-1 pull whose scaffold call raised after standardisation.
TOSYLATE_SALT = "C[n+]1ccc2c([nH]c3ccccc32)c1-c1ccccc1.Cc1ccc(S(=O)(=O)[O-])cc1"

#: A plain neutral heterocycle, as a control: it must behave identically either way.
CONTROL = "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12"  # chloroquine


def _standardised_mol(smiles: str):  # type: ignore[no-untyped-def]
    """Reproduce the exact sequence that invalidates the ring info."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    mol = rdMolStandardize.FragmentParent(mol)
    return rdMolStandardize.Uncharger().uncharge(mol)


def test_the_raw_rdkit_call_still_fails_on_this_structure() -> None:
    """Pin the upstream behaviour, so this test keeps its meaning.

    If a future RDKit fixes the pre-condition, this test fails loudly and tells us the
    workaround can go -- rather than the workaround silently becoming dead code.
    """
    from rdkit.Chem.Scaffolds import MurckoScaffold

    mol = _standardised_mol(TOSYLATE_SALT)
    with pytest.raises(Exception, match=r"(?i)pre.?condition"):
        MurckoScaffold.GetScaffoldForMol(mol)


def test_our_wrapper_recovers_the_scaffold() -> None:
    """The fix: a scaffold is returned where the naive call raised."""
    from dse.features.molecular import murcko_scaffold_for_mol

    scaffold = murcko_scaffold_for_mol(_standardised_mol(TOSYLATE_SALT))
    assert scaffold is not None, "the molecule is valid; a scaffold must come back"
    assert scaffold != "", "this structure has rings, so its scaffold is not empty"


def test_recovered_scaffold_matches_the_clean_route() -> None:
    """The workaround must give the same answer, not merely an answer.

    Standardising and then taking the scaffold must agree with standardising,
    serialising to canonical SMILES, and taking the scaffold of that -- otherwise the
    repair has changed the chemistry.
    """
    from rdkit import Chem

    from dse.features.molecular import murcko_scaffold, murcko_scaffold_for_mol

    mol = _standardised_mol(TOSYLATE_SALT)
    via_mol = murcko_scaffold_for_mol(mol)
    via_smiles = murcko_scaffold(Chem.MolToSmiles(mol))
    assert via_mol == via_smiles


def test_control_molecule_is_unaffected() -> None:
    """The retry path must not perturb molecules that never needed it."""
    from rdkit import Chem

    from dse.features.molecular import murcko_scaffold, murcko_scaffold_for_mol

    mol = _standardised_mol(CONTROL)
    assert murcko_scaffold_for_mol(mol) == murcko_scaffold(Chem.MolToSmiles(mol))


def test_standardisation_itself_never_depended_on_the_scaffold() -> None:
    """The library's cleaning stage must not couple the two, which is what broke.

    ``standardise_molecule`` has no business computing a scaffold: a scaffold failure
    is not a reason to discard a measurement.  This asserts the coupling stays absent.
    """
    from dse.ingest.clean import standardise_molecule

    result = standardise_molecule(TOSYLATE_SALT)
    assert result is not None, "the salt must standardise to its organic parent"
    canonical, inchikey, weight = result
    assert canonical
    assert len(inchikey) == 27
    assert weight > 0
    # The tosylate counter-ion must have been stripped, leaving one fragment.
    assert "." not in canonical


def test_acyclic_and_failed_are_distinguishable() -> None:
    """An empty scaffold means "no rings"; None means "could not be computed".

    Conflating them is dangerous: the splitter treats the empty string as the acyclic
    sentinel and gives such molecules their own group, so a failed scaffold quietly
    silently becomes a leak-free singleton rather than an error.
    """
    from dse.features.molecular import murcko_scaffold

    assert murcko_scaffold("CCCCCCO") == ""  # hexanol: genuinely acyclic
    assert murcko_scaffold("not-a-molecule") is None  # genuinely unparseable
