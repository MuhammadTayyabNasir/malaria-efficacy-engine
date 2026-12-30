"""Boundary tests for the resistance-mechanism knowledge base.

These tests attack the failure modes that would otherwise be SILENT.  A wrong SMILES,
a missing citation or a drug whose "no marker" state has been flattened would all let
the whole suite pass while every layer above layer 2 quietly learned something untrue.
Coverage percentage is not the point and is not chased here.

The six things worth testing
----------------------------
1. Every recorded SMILES really does round-trip to its recorded InChIKey.  Two
   independent identifiers for one structure, checked against each other.
2. Every row carries a resolvable citation, and every citation has a real source entry.
3. "No resistance documented" and "marker yet to be validated" stay apart.  These are
   different states; conflating them fabricates certainty in both directions.
4. The loader refuses each malformed case rather than dropping the row.
5. The drugs the project actually needs are present, with the gene the literature
   attaches to them.
6. A derivative's inherited markers are labelled as inherited, so four copies of one
   WHO table row cannot be mistaken for four observations.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pandas as pd
import pytest
import yaml

from dse.mechanism.knowledge_base import (
    ALLOWED_MUTATION_KINDS,
    ALLOWED_STRENGTHS,
    INCHIKEY_LENGTH,
    MECHANISM_KB_PATH,
    MechanismKbError,
    load_combinations,
    load_resistance_markers,
    markers_for_drug,
    read_kb,
    verify_structure,
)

pytestmark = pytest.mark.boundary

rdkit = pytest.importorskip("rdkit", reason="structure verification needs RDKit")


# --------------------------------------------------------------------------------------
# Fixtures
# --------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def markers() -> pd.DataFrame:
    """The real curated table, loaded with full structure verification."""
    return load_resistance_markers()


@pytest.fixture(scope="module")
def document() -> dict[str, Any]:
    return read_kb()


def _write(tmp_path: Path, document: dict[str, Any]) -> Path:
    path = tmp_path / "kb.yaml"
    path.write_text(yaml.safe_dump(document, sort_keys=False), encoding="utf-8")
    return path


@pytest.fixture
def minimal() -> dict[str, Any]:
    """A smallest valid knowledge base, so each test can break exactly one thing.

    The structure is chloroquine, whose InChIKey is verified against the real curated
    file by :func:`test_minimal_fixture_matches_the_curated_file`.  If that structure
    were wrong, every "refuses X" test below would pass for the wrong reason.
    """
    return {
        "sources": {
            "src": {
                "citation": "A source long enough to satisfy the minimum citation length.",
                "url": "https://example.org/a",
                "kind": "who_guidance",
                "as_of": "2020-11-19",
            }
        },
        "drugs": [
            {
                "drug_name": "chloroquine",
                "drug_class": "4-aminoquinoline",
                "structure": {
                    "smiles": "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",
                    "inchikey": "WHTVZRBIWZFKQO-UHFFFAOYSA-N",
                    "source": "chembl",
                    "accession": "CHEMBL76",
                    "citation": "src",
                },
                "markers": [
                    {
                        "gene": "pfcrt",
                        "mutation": "K76T",
                        "kind": "point_mutation",
                        "strength": "listed_molecular_marker",
                        "citation": "src",
                        "note": None,
                    }
                ],
            }
        ],
    }


# --------------------------------------------------------------------------------------
# 1. Structures: every SMILES round-trips to its recorded InChIKey
# --------------------------------------------------------------------------------------


def test_every_smiles_round_trips_to_its_recorded_inchikey(markers: pd.DataFrame) -> None:
    """The one check that cannot be skipped: re-derive the key, compare, no exceptions.

    ``load_resistance_markers`` already does this, but asserting it again here, per
    drug and by name, means a failure says WHICH compound is wrong.
    """
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")

    structures = markers[["drug_name", "reference_smiles", "reference_inchikey"]].drop_duplicates()
    assert not structures.empty

    wrong: list[str] = []
    for drug, smiles, key in structures.itertuples(index=False):
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            wrong.append(f"{drug}: SMILES will not parse")
            continue
        derived = Chem.MolToInchiKey(mol)
        if derived != key:
            wrong.append(f"{drug}: recorded {key}, re-derived {derived}")
    assert wrong == [], "structures disagree with their InChIKeys: " + "; ".join(wrong)


def test_every_inchikey_has_the_shape_of_an_inchikey(markers: pd.DataFrame) -> None:
    keys = markers["reference_inchikey"].drop_duplicates()
    assert (keys.str.len() == INCHIKEY_LENGTH).all()
    blocks = keys.str.split("-")
    assert blocks.map(len).eq(3).all()
    shapes = blocks.map(lambda parts: tuple(len(part) for part in parts))
    assert shapes.map(lambda shape: shape == (14, 10, 1)).all()


def test_one_structure_per_drug(markers: pd.DataFrame) -> None:
    """A drug with two structures would silently split its markers across two molecules."""
    per_drug = markers.groupby("drug_name")[["reference_smiles", "reference_inchikey"]].nunique()
    assert (per_drug == 1).all().all()


def test_distinct_drugs_have_distinct_structures(markers: pd.DataFrame) -> None:
    """Two drugs sharing an InChIKey means one of their accessions is wrong."""
    pairs = markers[["drug_name", "reference_inchikey"]].drop_duplicates()
    collisions = pairs[pairs.duplicated("reference_inchikey", keep=False)]
    assert collisions.empty, f"InChIKey collisions across drugs:\n{collisions}"


def test_every_structure_records_its_database_and_accession(markers: pd.DataFrame) -> None:
    assert markers["structure_source"].isin({"chembl", "pubchem"}).all()
    assert markers["structure_accession"].str.strip().ne("").all()
    chembl = markers[markers["structure_source"] == "chembl"]["structure_accession"]
    assert chembl.str.match(r"^CHEMBL\d+$").all(), "a ChEMBL accession must look like CHEMBL76"


def test_verify_structure_rejects_a_key_that_belongs_to_another_molecule() -> None:
    """The exact poisoning this table is built to prevent: right SMILES, wrong key."""
    with pytest.raises(MechanismKbError, match="InChIKey disagrees"):
        verify_structure("CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "WKSAUQYGYAYLPV-UHFFFAOYSA-N")


def test_verify_structure_rejects_an_unparseable_smiles() -> None:
    with pytest.raises(MechanismKbError, match="does not parse"):
        verify_structure("this is not a molecule(((", "WHTVZRBIWZFKQO-UHFFFAOYSA-N")


def test_verify_structure_accepts_the_real_thing() -> None:
    verify_structure("CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "WHTVZRBIWZFKQO-UHFFFAOYSA-N")


def test_recorded_structures_are_already_the_cleaning_stage_parent(markers: pd.DataFrame) -> None:
    """A reference compound and a cleaned training row must be the same molecule.

    ``dse.ingest.clean`` strips salts and neutralises charges before it compares
    molecules by InChIKey.  If a reference compound here were a salt form, a similarity
    search against the cleaned table would be comparing two different structures.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")

    changed: list[str] = []
    for drug, smiles in (
        markers[["drug_name", "reference_smiles"]].drop_duplicates().itertuples(index=False)
    ):
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        parent = rdMolStandardize.Uncharger().uncharge(rdMolStandardize.FragmentParent(mol))
        if Chem.MolToInchiKey(parent) != Chem.MolToInchiKey(mol):
            changed.append(drug)
    assert changed == [], f"not already salt-stripped parents: {changed}"


def test_molecular_weights_fall_inside_the_project_window(markers: pd.DataFrame) -> None:
    """Reference compounds must survive cleaning rule C5, or they can never be joined."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors

    from dse.contracts.schemas import MW_MAX, MW_MIN

    RDLogger.DisableLog("rdApp.*")

    for drug, smiles in (
        markers[["drug_name", "reference_smiles"]].drop_duplicates().itertuples(index=False)
    ):
        mol = Chem.MolFromSmiles(smiles)
        assert mol is not None
        weight = float(Descriptors.MolWt(mol))
        assert MW_MIN <= weight <= MW_MAX, f"{drug} at {weight:.1f} Da is outside the MW window"


# --------------------------------------------------------------------------------------
# 2. Citations: every single row has one
# --------------------------------------------------------------------------------------


def test_every_row_has_a_citation(markers: pd.DataFrame) -> None:
    assert markers["citation_key"].notna().all()
    assert markers["citation_key"].str.strip().ne("").all()
    assert markers["citation"].str.strip().ne("").all()
    assert markers["citation"].str.len().gt(20).all()
    assert markers["citation_url"].str.startswith("http").all()
    assert markers["source_as_of"].str.match(r"^\d{4}-\d{2}-\d{2}$").all()


def test_every_citation_key_resolves_to_a_declared_source(
    markers: pd.DataFrame, document: dict[str, Any]
) -> None:
    declared = set(document["sources"])
    used = set(markers["citation_key"])
    assert used <= declared, f"undeclared citation keys: {sorted(used - declared)}"


def test_every_declared_source_is_who_or_peer_reviewed(document: dict[str, Any]) -> None:
    """The hard rule: a biological association traces to WHO or a peer-reviewed source."""
    allowed = {"who_guidance", "peer_reviewed", "structure_database"}
    for key, entry in document["sources"].items():
        assert entry.get("kind") in allowed, f"source {key!r} has kind {entry.get('kind')!r}"


def test_biological_rows_do_not_cite_a_structure_database(markers: pd.DataFrame) -> None:
    """ChEMBL is evidence about a molecule, never about a gene-drug association."""
    biological = markers[markers["marker_gene"].notna()]
    assert (biological["citation_kind"] != "structure_database").all()


def test_loader_refuses_a_marker_with_no_citation(tmp_path: Path, minimal: dict[str, Any]) -> None:
    del minimal["drugs"][0]["markers"][0]["citation"]
    with pytest.raises(MechanismKbError, match="no citation"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_citation_key_that_is_not_declared(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["markers"][0]["citation"] = "nobody_wrote_this"
    with pytest.raises(MechanismKbError, match="not defined under"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_structure_with_no_citation(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    del minimal["drugs"][0]["structure"]["citation"]
    with pytest.raises(MechanismKbError, match="no citation"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_structure_with_no_accession(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["structure"]["accession"] = ""
    with pytest.raises(MechanismKbError, match="no `accession`"):
        load_resistance_markers(_write(tmp_path, minimal))


# --------------------------------------------------------------------------------------
# 3. The three kinds of "no marker" stay apart
# --------------------------------------------------------------------------------------


def test_no_known_marker_and_unknown_but_expected_are_different_states(
    markers: pd.DataFrame,
) -> None:
    """The distinction this whole file turns on.

    Primaquine has no marker because WHO records no resistance to it at all.  Quinine
    has no marker because resistance IS recognised and the marker has not been found.
    Both show an absent gene; only ``association_strength`` tells them apart, and if it
    did not, a model would read primaquine as a drug with a hidden resistance mechanism
    and quinine as a drug with none.
    """
    primaquine = markers_for_drug(markers, "primaquine")
    quinine = markers_for_drug(markers, "quinine")

    assert len(primaquine) == 1
    assert len(quinine) == 1
    assert primaquine["marker_gene"].isna().all()
    assert quinine["marker_gene"].isna().all()

    assert primaquine["association_strength"].item() == "resistance_not_documented"
    assert quinine["association_strength"].item() == "yet_to_be_validated"
    assert (
        primaquine["association_strength"].item() != quinine["association_strength"].item()
    ), "the two kinds of absence have collapsed into one"


def test_both_kinds_of_absence_are_actually_present_in_the_table(markers: pd.DataFrame) -> None:
    """Guards the test above against passing because one state vanished from the file."""
    strengths = set(markers["association_strength"])
    assert "resistance_not_documented" in strengths
    assert "yet_to_be_validated" in strengths


def test_a_drug_with_no_marker_still_has_exactly_one_row(markers: pd.DataFrame) -> None:
    """Absence is recorded, never represented by the drug being missing from the table."""
    for drug in ("primaquine", "tafenoquine", "quinine", "pyronaridine"):
        rows = markers_for_drug(markers, drug)
        assert len(rows) == 1, f"{drug} should have one explicit no-marker row"
        assert rows["mutation_kind"].item() == "none"
        assert rows["marker_gene"].isna().all()
        assert rows["note"].notna().all(), f"{drug}'s empty state must explain itself"


def test_absent_gene_is_null_and_never_an_empty_string(markers: pd.DataFrame) -> None:
    """An empty string reads as "we failed to write the name down"; null reads as absent."""
    for column in ("marker_gene", "mutation", "note", "markers_shared_from"):
        present = markers[column].dropna()
        assert present.str.strip().ne("").all(), f"{column} contains a blank string"


def test_no_marker_rows_carry_no_gene_or_mutation(markers: pd.DataFrame) -> None:
    none_kind = markers[markers["mutation_kind"] == "none"]
    assert not none_kind.empty
    assert none_kind["marker_gene"].isna().all()
    assert none_kind["mutation"].isna().all()


def test_loader_refuses_a_none_marker_that_also_names_a_gene(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """Stops the two states being blurred by a row that claims both."""
    minimal["drugs"][0]["markers"] = [
        {
            "gene": "pfcrt",
            "mutation": None,
            "kind": "none",
            "strength": "resistance_not_documented",
            "citation": "src",
        }
    ]
    with pytest.raises(MechanismKbError, match="cannot carry a gene"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_drug_with_no_marker_record_at_all(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """Silence is not one of the three states; a drug must say which nothing it means."""
    del minimal["drugs"][0]["markers"]
    with pytest.raises(MechanismKbError, match="no marker record at all"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_copy_number_markers_name_a_gene_but_no_codon(markers: pd.DataFrame) -> None:
    """Extra copies of a whole gene have no codon; a guessed one would be fabrication."""
    amplified = markers[markers["mutation_kind"] == "copy_number_amplification"]
    assert not amplified.empty
    assert amplified["marker_gene"].notna().all()
    assert amplified["mutation"].isna().all()
    assert set(amplified["marker_gene"]) == {"pfmdr1", "pfplasmepsin2-3"}


def test_lumefantrine_wild_type_selection_is_not_a_resistance_mutation(
    markers: pd.DataFrame,
) -> None:
    """N86 is the WILD-TYPE allele. Recorded as a resistance mutation it would invert."""
    rows = markers_for_drug(markers, "lumefantrine")
    n86 = rows[rows["mutation"] == "N86"]
    assert len(n86) == 1
    assert n86["mutation_kind"].item() == "wild_type_allele_selection"
    assert n86["association_strength"].item() == "yet_to_be_validated"
    assert (rows["association_strength"] != "validated").all()


# --------------------------------------------------------------------------------------
# 4. The loader refuses malformed input
# --------------------------------------------------------------------------------------


def test_the_minimal_fixture_loads(tmp_path: Path, minimal: dict[str, Any]) -> None:
    """Without this, every "refuses X" test could be passing for an unrelated reason."""
    frame = load_resistance_markers(_write(tmp_path, minimal))
    assert len(frame) == 1
    assert frame["drug_name"].item() == "chloroquine"
    assert frame["marker_assignment"].item() == "direct"


def test_minimal_fixture_matches_the_curated_file(
    minimal: dict[str, Any], markers: pd.DataFrame
) -> None:
    """The fixture's structure is the real one, not a second copy that could drift."""
    real = markers_for_drug(markers, "chloroquine").iloc[0]
    assert minimal["drugs"][0]["structure"]["smiles"] == real["reference_smiles"]
    assert minimal["drugs"][0]["structure"]["inchikey"] == real["reference_inchikey"]


def test_loader_refuses_an_unparseable_smiles(tmp_path: Path, minimal: dict[str, Any]) -> None:
    minimal["drugs"][0]["structure"]["smiles"] = "C1CC1(((not a molecule"
    with pytest.raises(MechanismKbError, match="does not parse"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_an_inchikey_that_disagrees_with_its_smiles(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["structure"]["inchikey"] = "WKSAUQYGYAYLPV-UHFFFAOYSA-N"
    with pytest.raises(MechanismKbError, match="InChIKey disagrees"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_single_character_change_in_a_smiles(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """The realistic typo: one atom wrong, still a valid molecule, silently different."""
    minimal["drugs"][0]["structure"]["smiles"] = "CCN(CC)CCCC(C)Nc1ccnc2cc(Br)ccc12"
    with pytest.raises(MechanismKbError, match="InChIKey disagrees"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_salt_form_that_cleaning_would_strip(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """Chloroquine diphosphate is the same drug; recorded here it would not join."""
    minimal["drugs"][0]["structure"][
        "smiles"
    ] = "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12.OP(=O)(O)O.OP(=O)(O)O"
    minimal["drugs"][0]["structure"]["inchikey"] = "QRUDEWIWKLJBPS-UHFFFAOYSA-N"
    with pytest.raises(MechanismKbError, match=r"InChIKey disagrees|salt-stripped parent"):
        load_resistance_markers(_write(tmp_path, minimal))


@pytest.mark.parametrize(
    "strength",
    ["strong", "VALIDATED", "likely", "", "probable", "unknown"],
)
def test_loader_refuses_a_strength_outside_the_allowed_set(
    tmp_path: Path, minimal: dict[str, Any], strength: str
) -> None:
    """Includes the near-misses: wrong case and plausible synonyms are still refused."""
    minimal["drugs"][0]["markers"][0]["strength"] = strength
    with pytest.raises(MechanismKbError, match="association strength"):
        load_resistance_markers(_write(tmp_path, minimal))


@pytest.mark.parametrize("kind", ["mutation", "snp", "", "POINT_MUTATION"])
def test_loader_refuses_a_mutation_kind_outside_the_allowed_set(
    tmp_path: Path, minimal: dict[str, Any], kind: str
) -> None:
    minimal["drugs"][0]["markers"][0]["kind"] = kind
    with pytest.raises(MechanismKbError, match="mutation kind"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_point_mutation_with_no_codon(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["markers"][0]["mutation"] = None
    with pytest.raises(MechanismKbError, match="needs both a gene and a mutation"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_duplicated_drug_gene_mutation_triple(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """Two identical rows would double that marker's weight in any aggregate."""
    minimal["drugs"][0]["markers"].append(dict(minimal["drugs"][0]["markers"][0]))
    with pytest.raises(MechanismKbError, match="duplicated"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_two_identical_no_marker_rows(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """Duplicate detection has to treat an absent gene as a value, not as unknown."""
    empty = {
        "gene": None,
        "mutation": None,
        "kind": "none",
        "strength": "yet_to_be_validated",
        "citation": "src",
    }
    minimal["drugs"][0]["markers"] = [empty, dict(empty)]
    with pytest.raises(MechanismKbError, match="duplicated"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_two_gene_level_rows_of_different_kinds_are_not_duplicates(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    """A point mutation and an extra copy of a gene are different markers of that gene.

    ``mutation`` is deliberately absent for a copy-number row, so keyed on
    (drug, gene, mutation) alone lumefantrine's two gene-level ``pfmdr1`` rows collide:
    directional allele selection (Humphreys 2007) and the 2026 compendium's
    ``Amplification``, which are different observations carrying different grades.  The key
    includes ``kind``, which is what this file's own doctrine about mechanisms requires.

    The guard against genuine duplicates is unaffected and is pinned by the two tests
    above, which repeat a whole row including its kind.
    """
    gene_level = {
        "gene": "pfmdr1",
        "mutation": None,
        "kind": "allele_selection",
        "strength": "yet_to_be_validated",
        "citation": "src",
    }
    amplified = dict(gene_level, kind="copy_number_amplification", strength="potential_marker")
    minimal["drugs"][0]["markers"] = [gene_level, amplified]

    frame = load_resistance_markers(_write(tmp_path, minimal))

    assert len(frame) == 2
    assert set(frame["mutation_kind"]) == {"allele_selection", "copy_number_amplification"}
    assert set(frame["association_strength"]) == {"yet_to_be_validated", "potential_marker"}


def test_loader_refuses_the_same_drug_twice(tmp_path: Path, minimal: dict[str, Any]) -> None:
    minimal["drugs"].append(dict(minimal["drugs"][0]))
    with pytest.raises(MechanismKbError, match="appears twice"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_an_unknown_structure_database(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["structure"]["source"] = "wikipedia"
    with pytest.raises(MechanismKbError, match="structure source"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_sharing_markers_with_a_drug_that_is_not_in_the_file(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"].append(
        {
            "drug_name": "artemether",
            "drug_class": "sesquiterpene lactone (endoperoxide)",
            "structure": {
                "smiles": "CO[C@H]1O[C@@H]2O[C@@]3(C)CC[C@H]4[C@H](C)CC[C@@H]([C@H]1C)[C@@]24OO3",
                "inchikey": "SXYIRMFQILZOAM-HVNFFKDJSA-N",
                "source": "chembl",
                "accession": "CHEMBL566534",
                "citation": "src",
            },
            "shares_markers_with": "artemisinin",
        }
    )
    with pytest.raises(MechanismKbError, match="not in the file"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_both_own_markers_and_shared_markers(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["drugs"][0]["shares_markers_with"] = "chloroquine"
    with pytest.raises(MechanismKbError, match="one account of where its markers came from"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_a_missing_file(tmp_path: Path) -> None:
    with pytest.raises(MechanismKbError, match="not found"):
        load_resistance_markers(tmp_path / "absent.yaml")


def test_loader_refuses_a_file_with_no_sources_block(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    del minimal["sources"]
    with pytest.raises(MechanismKbError, match="missing required top-level key"):
        load_resistance_markers(_write(tmp_path, minimal))


def test_loader_refuses_an_empty_drug_list(tmp_path: Path, minimal: dict[str, Any]) -> None:
    minimal["drugs"] = []
    with pytest.raises(MechanismKbError, match="non-empty"):
        load_resistance_markers(_write(tmp_path, minimal))


# --------------------------------------------------------------------------------------
# 5. The content layer 4 will actually ask for
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("drug", "gene"),
    [
        ("chloroquine", "pfcrt"),
        ("amodiaquine", "pfmdr1"),
        ("sulfadoxine", "pfdhps"),
        ("pyrimethamine", "pfdhfr"),
        ("proguanil", "pfdhfr"),
        ("mefloquine", "pfmdr1"),
        ("lumefantrine", "pfmdr1"),
        ("piperaquine", "pfplasmepsin2-3"),
        ("artemisinin", "pfk13"),
        ("artesunate", "pfk13"),
        ("artemether", "pfk13"),
        ("dihydroartemisinin", "pfk13"),
        ("atovaquone", "pfcytb"),
    ],
)
def test_each_drug_carries_the_gene_the_literature_attaches_to_it(
    markers: pd.DataFrame, drug: str, gene: str
) -> None:
    rows = markers_for_drug(markers, drug)
    assert not rows.empty, f"{drug} is missing from the knowledge base"
    assert gene in set(rows["marker_gene"].dropna()), f"{drug} does not carry {gene}"


def test_chloroquine_carries_k76t_as_its_first_marker(markers: pd.DataFrame) -> None:
    """The single best-known drug-marker pair in the field; if this is wrong, all is."""
    rows = markers_for_drug(markers, "chloroquine")
    k76t = rows[(rows["marker_gene"] == "pfcrt") & (rows["mutation"] == "K76T")]
    assert len(k76t) == 1
    assert k76t["mutation_kind"].item() == "point_mutation"
    assert k76t["classification_is_inferred"].item() is False


def test_c580y_is_validated_for_every_artemisinin_derivative(markers: pd.DataFrame) -> None:
    for drug in ("artemisinin", "artesunate", "artemether", "dihydroartemisinin"):
        rows = markers_for_drug(markers, drug)
        c580y = rows[rows["mutation"] == "C580Y"]
        assert len(c580y) == 1, f"{drug} is missing pfkelch13 C580Y"
        assert c580y["association_strength"].item() == "validated"
        assert c580y["marker_gene"].item() == "pfk13"


def test_a578s_is_recorded_as_not_associated(markers: pd.DataFrame) -> None:
    """A mutation examined and found innocent. Its absence would read as a gap."""
    rows = markers_for_drug(markers, "artemisinin")
    a578s = rows[rows["mutation"] == "A578S"]
    assert len(a578s) == 1
    assert a578s["association_strength"].item() == "not_associated"


def test_the_validated_pfk13_set_is_exactly_what_who_published(markers: pd.DataFrame) -> None:
    """Pinned so that adding a mutation requires editing this list and citing the source.

    The ten from WHO's 2020 Table 4 validated column, plus the two the World malaria
    report 2025 names as validated (C469Y and A675V), which were candidates in 2020.
    """
    rows = markers_for_drug(markers, "artemisinin")
    validated = set(rows[rows["association_strength"] == "validated"]["mutation"])
    assert validated == {
        "F446I",
        "N458Y",
        "M476I",
        "Y493H",
        "R539T",
        "I543T",
        "P553L",
        "R561H",
        "P574L",
        "C580Y",
        "C469Y",
        "A675V",
    }


def test_r622i_is_not_silently_promoted_to_validated(markers: pd.DataFrame) -> None:
    """WHO's reachable documents classify R622I as candidate; promoting it is inference.

    If a later WHO document does validate it, this test should be changed together with
    the row and its citation -- which is the point of pinning it.
    """
    rows = markers_for_drug(markers, "artemisinin")
    r622i = rows[rows["mutation"] == "R622I"]
    assert len(r622i) == 1
    assert r622i["association_strength"].item() == "candidate_or_associated"
    assert r622i["classification_is_inferred"].item() is False
    assert "inference" in str(r622i["note"].item()).lower()


def test_nothing_in_the_table_is_currently_inferred(markers: pd.DataFrame) -> None:
    """Every classification is quoted from a document, not derived here."""
    assert not markers["classification_is_inferred"].any()


# --------------------------------------------------------------------------------------
# 6. Inherited markers are labelled as inherited
# --------------------------------------------------------------------------------------


def test_derivatives_declare_that_their_markers_came_from_the_class(
    markers: pd.DataFrame,
) -> None:
    """WHO has ONE table row for "Artemisinin and its derivatives".

    Four copies of it must not look like four independent observations, so each copy
    says which drug it was recorded against.
    """
    for drug in ("artesunate", "artemether", "dihydroartemisinin"):
        rows = markers_for_drug(markers, drug)
        assert (rows["marker_assignment"] == "class").all()
        assert (rows["markers_shared_from"] == "artemisinin").all()

    parent = markers_for_drug(markers, "artemisinin")
    assert (parent["marker_assignment"] == "direct").all()
    assert parent["markers_shared_from"].isna().all()


def test_shared_rows_are_identical_to_the_parents_except_for_provenance(
    markers: pd.DataFrame,
) -> None:
    compared = ["marker_gene", "mutation", "mutation_kind", "association_strength", "citation_key"]
    parent = markers_for_drug(markers, "artemisinin")[compared].reset_index(drop=True)
    for drug in ("artesunate", "artemether", "dihydroartemisinin"):
        child = markers_for_drug(markers, drug)[compared].reset_index(drop=True)
        pd.testing.assert_frame_equal(parent, child)


def test_direct_rows_never_claim_to_be_shared(markers: pd.DataFrame) -> None:
    direct = markers[markers["marker_assignment"] == "direct"]
    assert direct["markers_shared_from"].isna().all()
    shared = markers[markers["marker_assignment"] == "class"]
    assert shared["markers_shared_from"].notna().all()


# --------------------------------------------------------------------------------------
# Combinations
# --------------------------------------------------------------------------------------


def test_combinations_decompose_into_drugs_that_are_in_the_table() -> None:
    """A combination has no structure; it must resolve to components that do."""
    combos = load_combinations()
    markers = load_resistance_markers(verify_structures=False)
    assert set(combos["component_drug"]) <= set(markers["drug_name"])
    assert (combos.groupby("combination_name").size() >= 2).all()


def test_sulfadoxine_pyrimethamine_resolves_to_both_antifolate_genes() -> None:
    """SP failure tracks pfdhfr AND pfdhps; a model must join both components."""
    combos = load_combinations()
    markers = load_resistance_markers(verify_structures=False)
    components = set(
        combos[combos["combination_name"] == "sulfadoxine-pyrimethamine"]["component_drug"]
    )
    assert components == {"sulfadoxine", "pyrimethamine"}
    genes = set(markers[markers["drug_name"].isin(components)]["marker_gene"].dropna())
    assert {"pfdhfr", "pfdhps"} <= genes


def test_loader_refuses_a_combination_naming_an_unknown_component(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["combinations"] = [
        {
            "combination_name": "chloroquine-unobtainium",
            "components": ["chloroquine", "unobtainium"],
            "citation": "src",
        }
    ]
    with pytest.raises(MechanismKbError, match="not a drug in the file"):
        load_combinations(_write(tmp_path, minimal))


def test_loader_refuses_a_one_component_combination(
    tmp_path: Path, minimal: dict[str, Any]
) -> None:
    minimal["combinations"] = [
        {"combination_name": "lonely", "components": ["chloroquine"], "citation": "src"}
    ]
    with pytest.raises(MechanismKbError, match="at least two components"):
        load_combinations(_write(tmp_path, minimal))


def test_combinations_are_optional(tmp_path: Path, minimal: dict[str, Any]) -> None:
    empty = load_combinations(_write(tmp_path, minimal))
    assert empty.empty
    assert list(empty.columns) == [
        "combination_name",
        "component_drug",
        "component_index",
        "citation_key",
        "citation",
        "citation_url",
        "note",
    ]


# --------------------------------------------------------------------------------------
# Lookup behaviour
# --------------------------------------------------------------------------------------


def test_lookup_of_an_unknown_drug_returns_empty_rather_than_raising(
    markers: pd.DataFrame,
) -> None:
    """ "No mechanism knowledge about this compound" is an answer, not an error.

    It is also a different answer from "this compound has no resistance marker", which
    is why the no-marker drugs return one row and an unknown drug returns none.
    """
    assert markers_for_drug(markers, "aspirin").empty
    assert len(markers_for_drug(markers, "primaquine")) == 1


def test_lookup_ignores_case_and_surrounding_space(markers: pd.DataFrame) -> None:
    assert len(markers_for_drug(markers, "  ChloroQuine ")) == len(
        markers_for_drug(markers, "chloroquine")
    )


def test_the_curated_file_is_the_default_and_exists() -> None:
    assert MECHANISM_KB_PATH.is_file()
    assert MECHANISM_KB_PATH.name == "antimalarial_resistance.yaml"


def test_allowed_sets_are_frozen_and_non_empty() -> None:
    assert isinstance(ALLOWED_STRENGTHS, frozenset)
    assert isinstance(ALLOWED_MUTATION_KINDS, frozenset)
    assert ALLOWED_STRENGTHS and ALLOWED_MUTATION_KINDS
