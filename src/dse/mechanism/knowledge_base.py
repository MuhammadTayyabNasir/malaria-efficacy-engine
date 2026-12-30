"""Load and validate the curated drug -> resistance-marker knowledge base.

What this module is for
-----------------------
Resistance to an antimalarial is mechanism-specific.  Chloroquine failure tracks the
``pfcrt`` gene; artemisinin failure tracks ``pfkelch13``; sulfadoxine-pyrimethamine
failure tracks ``pfdhfr`` and ``pfdhps``.  Without a table that says which gene goes
with which drug, there is no way to connect a candidate molecule to the resistance
history of a region, because the region's history is recorded against genes and the
molecule is only a structure.  This module turns
``data/knowledge/antimalarial_resistance.yaml`` into that table, as a typed frame.

Three different kinds of "no marker"
------------------------------------
The single most dangerous thing this table could do is report certainty it does not
have, so the absence of a marker is never one state.  It is three, and they are kept
apart by :data:`ALLOWED_STRENGTHS`:

``resistance_not_documented``
    No resistance to this drug has been reported at all, so there is nothing to look
    for.  WHO's own wording for primaquine and tafenoquine.
``yet_to_be_validated``
    Resistance is recognised and a marker is expected, but none has been validated.
    WHO's own wording for amodiaquine, lumefantrine, quinine and pyronaridine.  This
    is the "unknown but expected" state.
``not_associated``
    A specific mutation was looked at and found NOT to be associated with resistance
    (``pfk13`` A578S).  Recording it stops its absence being read as a gap.

Conflating the first two would fabricate certainty in both directions: it would claim
primaquine has an undiscovered resistance marker, and it would claim quinine has none.

Recorded versus inferred
------------------------
Following :mod:`dse.ingest.who_gho`, every row says where it came from and whether
anybody actually wrote it down.  ``classification_is_inferred`` is ``False`` when the
cited document states the classification in its own words and ``True`` when this file
derived it.  ``marker_assignment`` says whether the row was recorded against this drug
(``direct``) or against its class and attributed here (``class``) -- WHO's table has one
row for "Artemisinin and its derivatives", so artesunate's ``pfk13`` rows are that one
observation attributed four times, not four observations.

What validation refuses
-----------------------
A missing or unknown citation, a SMILES RDKit will not parse, an InChIKey that does not
match the one RDKit derives from the SMILES, a structure that is not already the
salt-stripped parent the project's cleaning stage would produce, an association strength
or mutation kind outside the allowed set, a ``shares_markers_with`` pointing at a drug
that is not in the file or that has no markers of its own, a drug with no marker record
at all, and a duplicated (drug, gene, mutation) triple.  Each of these is a silent
poisoning of every layer above this one, so each one is a hard error rather than a
dropped row.
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Final

import pandas as pd
import pandera.pandas as pa
import yaml
from pandera.typing import Series

logger = logging.getLogger(__name__)

#: Repository root, from this file's location: src/dse/mechanism/ -> three levels up.
_PACKAGE_ROOT: Final[Path] = Path(__file__).resolve().parents[3]

#: The curated file this module exists to read.
MECHANISM_KB_PATH: Final[Path] = (
    _PACKAGE_ROOT / "data" / "knowledge" / "antimalarial_resistance.yaml"
)

#: An InChIKey is always 27 characters: 14-10-1 blocks joined by hyphens.  Mirrors
#: :data:`dse.ingest.clean.INCHIKEY_LENGTH`; duplicated rather than imported so that
#: this module stays importable on a machine with no RDKit until a structure is checked.
INCHIKEY_LENGTH: Final[int] = 27

#: How strong the literature says the drug-marker link is.
#:
#: All but ``listed_molecular_marker`` and ``not_associated`` are WHO's own words.
#:
#: **This changed in 2026 and the old comment here was wrong.**  It said WHO applied its
#: grading scheme only to PfK13.  That was true of the 2020 Table 3 and is no longer true:
#: WHO's *Compendium of molecular markers for antimalarial drug resistance* (21 October
#: 2026, contents version 2.0 of 8 July 2026) grades **every** drug it covers on a
#: three-level scale defined by how many evidence domains support the link -- potential
#: (one domain), candidate (two specific domains), validated (laboratory and clinical, or
#: all three).  ``potential_marker`` exists because of that document.
#:
#: ``listed_molecular_marker`` remains this file's own label for a 2020 Table 3 row the
#: compendium has not yet been read against; it is not a WHO grade and is named so as to be
#: obviously ours.  ``not_associated`` records a mutation examined and found innocent.
#:
#: Ordering note for callers: ``potential_marker`` is **weaker** than
#: ``candidate_or_associated``, and ``dse.decision.assemble.ACCEPTED_STRENGTHS`` does not
#: include it.  A potential marker rests on one evidence domain, which for every drug
#: graded that way today is the laboratory -- no clinical outcome data at all -- and a
#: failure probability attached to it would assert what WHO says is unsupported.
ALLOWED_STRENGTHS: Final[frozenset[str]] = frozenset(
    {
        "validated",  # WHO: laboratory and clinical, or all three domains
        "candidate_or_associated",  # WHO: two specific domains
        "potential_marker",  # WHO 2026 compendium: ONE evidence domain only
        "yet_to_be_validated",  # WHO's wording: resistance expected, no marker validated
        "resistance_not_documented",  # WHO's wording: no resistance reported at all
        "listed_molecular_marker",  # tabulated by WHO 2020 without a grade
        "not_associated",  # examined and found not to be associated
    }
)

#: What kind of genetic change the marker is.  A point mutation and an extra copy of a
#: whole gene are different mechanisms and must not share a column shape.
ALLOWED_MUTATION_KINDS: Final[frozenset[str]] = frozenset(
    {
        "point_mutation",
        "haplotype_codon",  # only meaningful alongside another mutation
        "copy_number_amplification",  # extra gene copies; `mutation` is absent by design
        "allele_selection",  # drug shifts allele frequency; not a failure marker
        "wild_type_allele_selection",  # selection TOWARDS wild type (lumefantrine N86)
        "none",  # no marker: see ALLOWED_STRENGTHS for which kind of none
    }
)

#: Where a drug's markers were recorded.
ALLOWED_ASSIGNMENTS: Final[frozenset[str]] = frozenset({"direct", "class"})

#: Structure provenance we accept.  Anything else means somebody typed a SMILES.
ALLOWED_STRUCTURE_SOURCES: Final[frozenset[str]] = frozenset({"chembl", "pubchem"})

#: Columns of the marker table, in order.
MARKER_COLUMNS: Final[tuple[str, ...]] = (
    "drug_name",
    "drug_class",
    "reference_smiles",
    "reference_inchikey",
    "structure_source",
    "structure_accession",
    "marker_gene",
    "mutation",
    "mutation_kind",
    "association_strength",
    "marker_assignment",
    "markers_shared_from",
    "classification_is_inferred",
    "citation_key",
    "citation",
    "citation_url",
    "citation_kind",
    "source_as_of",
    "note",
)


class MechanismKbError(ValueError):
    """Raised when the knowledge base is malformed, uncited or internally inconsistent.

    Deliberately a hard error.  A knowledge base that silently drops a bad row is worse
    than one that will not load: the models above it would train on a quietly smaller
    table and nothing would fail.
    """


class ResistanceMarkerSchema(pa.DataFrameModel):
    """One row per (drug, marker gene, mutation).

    Defined here rather than in :mod:`dse.contracts.schemas` on purpose: this table is
    curated knowledge rather than a pipeline stage boundary, and it is the only consumer
    of these columns.
    """

    drug_name: Series[str] = pa.Field(nullable=False, str_length={"min_value": 2, "max_value": 64})
    drug_class: Series[str] = pa.Field(nullable=False)
    reference_smiles: Series[str] = pa.Field(nullable=False)
    reference_inchikey: Series[str] = pa.Field(
        nullable=False,
        str_length={"min_value": INCHIKEY_LENGTH, "max_value": INCHIKEY_LENGTH},
    )
    structure_source: Series[str] = pa.Field(isin=sorted(ALLOWED_STRUCTURE_SOURCES), nullable=False)
    structure_accession: Series[str] = pa.Field(nullable=False)
    #: Absent where no marker gene is known.  Nullable, never the empty string: an empty
    #: string would read as a gene whose name we failed to record.
    marker_gene: Series[str] = pa.Field(nullable=True)
    #: Absent for copy-number markers and for drugs with no marker.
    mutation: Series[str] = pa.Field(nullable=True)
    mutation_kind: Series[str] = pa.Field(isin=sorted(ALLOWED_MUTATION_KINDS), nullable=False)
    association_strength: Series[str] = pa.Field(isin=sorted(ALLOWED_STRENGTHS), nullable=False)
    marker_assignment: Series[str] = pa.Field(isin=sorted(ALLOWED_ASSIGNMENTS), nullable=False)
    markers_shared_from: Series[str] = pa.Field(nullable=True)
    classification_is_inferred: Series[bool] = pa.Field(nullable=False)
    citation_key: Series[str] = pa.Field(nullable=False, str_length={"min_value": 1})
    citation: Series[str] = pa.Field(nullable=False, str_length={"min_value": 20})
    citation_url: Series[str] = pa.Field(nullable=False, str_length={"min_value": 8})
    citation_kind: Series[str] = pa.Field(nullable=False)
    source_as_of: Series[str] = pa.Field(nullable=False)
    note: Series[str] = pa.Field(nullable=True)

    class Config:
        strict = "filter"
        coerce = True


class CombinationSchema(pa.DataFrameModel):
    """One row per (fixed-dose combination, component drug).

    A combination has no structure of its own, so it gets no reference compound.  Its
    resistance exposure is the union of its components', and that union has to be taken
    explicitly rather than by treating the combination as one molecule.
    """

    combination_name: Series[str] = pa.Field(nullable=False)
    component_drug: Series[str] = pa.Field(nullable=False)
    component_index: Series[int] = pa.Field(ge=0, nullable=False)
    citation_key: Series[str] = pa.Field(nullable=False)
    citation: Series[str] = pa.Field(nullable=False, str_length={"min_value": 20})
    citation_url: Series[str] = pa.Field(nullable=False)
    note: Series[str] = pa.Field(nullable=True)

    class Config:
        strict = "filter"
        coerce = True


def _require_rdkit() -> None:
    try:
        import rdkit  # noqa: F401
    except ImportError as exc:  # pragma: no cover - environment dependent
        raise ImportError(
            "RDKit is required to verify the mechanism knowledge base's structures. "
            "Install it with `pip install rdkit` or use the project's pinned requirements."
        ) from exc


def verify_structure(smiles: str, inchikey: str) -> None:
    """Re-derive the InChIKey from the SMILES and refuse any disagreement.

    This is the point of the whole exercise rather than a formality.  A SMILES that is
    wrong by one atom still parses, still produces descriptors, and still trains a
    model; nothing downstream can tell.  The only cheap defence is to carry a second,
    independent identifier for the same structure and check that the two agree -- and to
    check it on every load, not once when the row was written.

    Also checks that the recorded structure is already the salt-stripped, neutralised
    parent that :func:`dse.ingest.clean.standardise_molecule` would produce, so a
    reference compound and a cleaned training row describe the same molecule.
    """
    _require_rdkit()
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise MechanismKbError(f"SMILES does not parse: {smiles!r}")

    derived = Chem.MolToInchiKey(mol)
    if not derived:
        raise MechanismKbError(f"RDKit produced no InChIKey for SMILES {smiles!r}")
    if derived != inchikey:
        raise MechanismKbError(
            f"InChIKey disagrees with its SMILES: recorded {inchikey!r}, "
            f"re-derived {derived!r} from {smiles!r}"
        )

    # Same two steps, in the same order, as dse.ingest.clean.standardise_molecule.
    parent = rdMolStandardize.FragmentParent(mol)
    parent = rdMolStandardize.Uncharger().uncharge(parent)
    if Chem.MolToInchiKey(parent) != derived:
        raise MechanismKbError(
            f"recorded structure is not the salt-stripped parent that dse.ingest.clean "
            f"would produce: {smiles!r} standardises to a different molecule"
        )


def _resolve_citation(key: Any, sources: dict[str, Any], where: str) -> dict[str, str]:
    """Look a citation key up, refusing a missing or unknown one."""
    if not isinstance(key, str) or not key.strip():
        raise MechanismKbError(f"{where}: no citation. Every row must cite a source.")
    entry = sources.get(key)
    if entry is None:
        raise MechanismKbError(f"{where}: citation key {key!r} is not defined under `sources`.")
    citation = str(entry.get("citation", "")).strip()
    if not citation:
        raise MechanismKbError(f"{where}: source {key!r} has an empty `citation`.")
    return {
        "citation_key": key,
        "citation": citation,
        "citation_url": str(entry.get("url", "")).strip(),
        "citation_kind": str(entry.get("kind", "")).strip(),
        "source_as_of": str(entry.get("as_of", "")).strip(),
    }


def _optional_text(value: Any) -> str | None:
    """YAML ``null`` and a blank string both mean "not recorded", never the empty text."""
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def read_kb(path: Path | str | None = None) -> dict[str, Any]:
    """Read the YAML document without interpreting it."""
    source = Path(path) if path is not None else MECHANISM_KB_PATH
    if not source.is_file():
        raise MechanismKbError(f"knowledge base not found at {source}")
    document = yaml.safe_load(source.read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise MechanismKbError(f"{source}: top level must be a mapping")
    for required in ("sources", "drugs"):
        if required not in document:
            raise MechanismKbError(f"{source}: missing required top-level key {required!r}")
    return document


def _structure_of(drug: dict[str, Any], sources: dict[str, Any], *, verify: bool) -> dict[str, str]:
    """Pull one drug's reference compound out, verifying it before it is trusted."""
    name = str(drug.get("drug_name", "<unnamed>"))
    structure = drug.get("structure")
    if not isinstance(structure, dict):
        raise MechanismKbError(f"drug {name!r}: missing a `structure` block")

    smiles = str(structure.get("smiles", "")).strip()
    inchikey = str(structure.get("inchikey", "")).strip()
    if not smiles or not inchikey:
        raise MechanismKbError(f"drug {name!r}: structure needs both `smiles` and `inchikey`")

    source_db = str(structure.get("source", "")).strip().lower()
    if source_db not in ALLOWED_STRUCTURE_SOURCES:
        raise MechanismKbError(
            f"drug {name!r}: structure source {source_db!r} is not one of "
            f"{sorted(ALLOWED_STRUCTURE_SOURCES)}"
        )
    accession = str(structure.get("accession", "")).strip()
    if not accession:
        raise MechanismKbError(
            f"drug {name!r}: structure has no `accession`. A structure with no accession "
            f"cannot be re-checked against its database, which is the only way to catch a "
            f"wrong one."
        )
    # Resolved for its side effect: a structure must cite its database too.
    _resolve_citation(structure.get("citation"), sources, f"drug {name!r} structure")

    if verify:
        verify_structure(smiles, inchikey)

    return {
        "reference_smiles": smiles,
        "reference_inchikey": inchikey,
        "structure_source": source_db,
        "structure_accession": accession,
    }


def _marker_rows(
    drug: dict[str, Any],
    markers: list[dict[str, Any]],
    sources: dict[str, Any],
    *,
    assignment: str,
    shared_from: str | None,
) -> list[dict[str, Any]]:
    """Flatten one drug's marker records into rows."""
    name = str(drug["drug_name"])
    rows: list[dict[str, Any]] = []
    for position, marker in enumerate(markers):
        if not isinstance(marker, dict):
            raise MechanismKbError(f"drug {name!r} marker #{position}: must be a mapping")
        where = f"drug {name!r} marker #{position}"

        strength = str(marker.get("strength", "")).strip()
        if strength not in ALLOWED_STRENGTHS:
            raise MechanismKbError(
                f"{where}: association strength {strength!r} is not one of "
                f"{sorted(ALLOWED_STRENGTHS)}"
            )
        kind = str(marker.get("kind", "")).strip()
        if kind not in ALLOWED_MUTATION_KINDS:
            raise MechanismKbError(
                f"{where}: mutation kind {kind!r} is not one of {sorted(ALLOWED_MUTATION_KINDS)}"
            )

        gene = _optional_text(marker.get("gene"))
        mutation = _optional_text(marker.get("mutation"))
        if kind == "none" and (gene is not None or mutation is not None):
            raise MechanismKbError(
                f"{where}: mutation kind 'none' cannot carry a gene or a mutation"
            )
        if kind == "point_mutation" and (gene is None or mutation is None):
            raise MechanismKbError(f"{where}: a point mutation needs both a gene and a mutation")

        rows.append(
            {
                "drug_name": name,
                "drug_class": str(drug.get("drug_class", "")).strip(),
                "marker_gene": gene,
                "mutation": mutation,
                "mutation_kind": kind,
                "association_strength": strength,
                "marker_assignment": assignment,
                "markers_shared_from": shared_from,
                "classification_is_inferred": bool(marker.get("is_inferred", False)),
                "note": _optional_text(marker.get("note")),
                **_resolve_citation(marker.get("citation"), sources, where),
            }
        )
    return rows


def _index_drugs(drugs: list[Any]) -> dict[str, dict[str, Any]]:
    """Key the drug entries by name, refusing a nameless or repeated one."""
    by_name: dict[str, dict[str, Any]] = {}
    for drug in drugs:
        if not isinstance(drug, dict) or not str(drug.get("drug_name", "")).strip():
            raise MechanismKbError("every entry under `drugs` needs a non-empty `drug_name`")
        name = str(drug["drug_name"]).strip()
        if name in by_name:
            raise MechanismKbError(f"drug {name!r} appears twice")
        by_name[name] = drug
    return by_name


def _rows_for_drug(
    name: str,
    drug: dict[str, Any],
    by_name: dict[str, dict[str, Any]],
    sources: dict[str, Any],
) -> list[dict[str, Any]]:
    """Resolve one drug's markers, whether its own or inherited from its class."""
    own = drug.get("markers")
    shared_with = _optional_text(drug.get("shares_markers_with"))

    if own is not None and shared_with is not None:
        raise MechanismKbError(
            f"drug {name!r}: has both `markers` and `shares_markers_with`. One drug, "
            f"one account of where its markers came from."
        )
    if own is None and shared_with is None:
        raise MechanismKbError(
            f"drug {name!r}: no marker record at all. A drug with no known marker "
            f"still needs one row saying which kind of nothing that is "
            f"(resistance_not_documented or yet_to_be_validated)."
        )

    if shared_with is None:
        if not isinstance(own, list) or not own:
            raise MechanismKbError(f"drug {name!r}: `markers` must be a non-empty list")
        return _marker_rows(drug, own, sources, assignment="direct", shared_from=None)

    parent = by_name.get(shared_with)
    if parent is None:
        raise MechanismKbError(
            f"drug {name!r}: shares_markers_with {shared_with!r}, which is not in the file"
        )
    parent_markers = parent.get("markers")
    if not isinstance(parent_markers, list) or not parent_markers:
        raise MechanismKbError(
            f"drug {name!r}: shares_markers_with {shared_with!r}, which has no markers "
            f"of its own to share"
        )
    return _marker_rows(drug, parent_markers, sources, assignment="class", shared_from=shared_with)


def load_resistance_markers(
    path: Path | str | None = None,
    *,
    verify_structures: bool = True,
) -> pd.DataFrame:
    """Load the knowledge base as a validated frame, one row per (drug, gene, mutation).

    Parameters
    ----------
    path:
        Override the curated file.  Present so the tests can feed deliberately broken
        files through exactly the code path the real file takes.
    verify_structures:
        Re-derive every InChIKey from its SMILES with RDKit and check the salt-stripped
        parent.  Default ``True``; turn it off only where RDKit is genuinely absent,
        knowing that a wrong structure then passes unnoticed.

    Raises
    ------
    MechanismKbError
        On any of the failures listed in this module's docstring.  Nothing is dropped.
    """
    document = read_kb(path)
    sources = document["sources"]
    if not isinstance(sources, dict) or not sources:
        raise MechanismKbError("`sources` must be a non-empty mapping of citation keys")
    drugs = document["drugs"]
    if not isinstance(drugs, list) or not drugs:
        raise MechanismKbError("`drugs` must be a non-empty list")

    by_name = _index_drugs(drugs)

    rows: list[dict[str, Any]] = []
    for name, drug in by_name.items():
        structure = _structure_of(drug, sources, verify=verify_structures)
        drug_rows = _rows_for_drug(name, drug, by_name, sources)
        for row in drug_rows:
            row.update(structure)
        rows.extend(drug_rows)

    frame = pd.DataFrame(rows, columns=list(MARKER_COLUMNS))
    _reject_duplicate_markers(frame)
    validated = ResistanceMarkerSchema.validate(frame)
    logger.info(
        "Mechanism KB: %d rows, %d drugs, %d genes, %d validated markers",
        len(validated),
        validated["drug_name"].nunique(),
        validated["marker_gene"].dropna().nunique(),
        int((validated["association_strength"] == "validated").sum()),
    )
    return validated


def _reject_duplicate_markers(frame: pd.DataFrame) -> None:
    """Refuse a repeated (drug, gene, mutation, kind) row.

    Done here rather than with pandera's ``unique``, because two of the four columns are
    legitimately absent on some rows and pandera's uniqueness check does not treat a
    missing value as a value.  A missing gene is a fact about the drug, so two rows that
    both say "quinine, no gene, no mutation, no kind" really are duplicates.

    ``mutation_kind`` is part of the key because this file's own doctrine says a point
    mutation and an extra copy of a whole gene are **different markers** of the same gene,
    and ``mutation`` is deliberately absent for a copy-number row.  Keyed on the triple
    alone, lumefantrine's two gene-level pfmdr1 rows -- directional allele selection
    (Humphreys 2007) and the 2026 compendium's ``Amplification``, which are different
    observations with different grades -- collided and one of them would have had to be
    dropped or given an invented codon.  A genuine duplicate repeats the kind too, so
    widening the key costs the check nothing.
    """
    if frame.empty:
        return
    key = frame[["drug_name", "marker_gene", "mutation", "mutation_kind"]].fillna("\x00<absent>")
    duplicated = key.duplicated(keep=False)
    if duplicated.any():
        offenders = sorted({tuple(row) for row in key[duplicated].to_numpy().tolist()})
        raise MechanismKbError(f"duplicated (drug, gene, mutation, kind) rows: {offenders}")


def load_combinations(path: Path | str | None = None) -> pd.DataFrame:
    """Load the fixed-dose combinations as one row per (combination, component).

    Returns an empty, correctly typed frame when the file declares no combinations.
    """
    document = read_kb(path)
    sources = document["sources"]
    known = {str(d.get("drug_name", "")).strip() for d in document["drugs"] if isinstance(d, dict)}

    rows: list[dict[str, Any]] = []
    for entry in document.get("combinations") or []:
        if not isinstance(entry, dict):
            raise MechanismKbError("every entry under `combinations` must be a mapping")
        name = str(entry.get("combination_name", "")).strip()
        if not name:
            raise MechanismKbError("a combination has no `combination_name`")
        components = entry.get("components")
        if not isinstance(components, list) or len(components) < 2:
            raise MechanismKbError(f"combination {name!r}: needs at least two components")
        citation = _resolve_citation(entry.get("citation"), sources, f"combination {name!r}")
        for index, component in enumerate(components):
            component_name = str(component).strip()
            if component_name not in known:
                raise MechanismKbError(
                    f"combination {name!r}: component {component_name!r} is not a drug in the file"
                )
            rows.append(
                {
                    "combination_name": name,
                    "component_drug": component_name,
                    "component_index": index,
                    "citation_key": citation["citation_key"],
                    "citation": citation["citation"],
                    "citation_url": citation["citation_url"],
                    "note": _optional_text(entry.get("note")),
                }
            )

    columns = [
        "combination_name",
        "component_drug",
        "component_index",
        "citation_key",
        "citation",
        "citation_url",
        "note",
    ]
    if not rows:
        return CombinationSchema.validate(
            pd.DataFrame(
                {
                    "combination_name": pd.Series(dtype="object"),
                    "component_drug": pd.Series(dtype="object"),
                    "component_index": pd.Series(dtype="int64"),
                    "citation_key": pd.Series(dtype="object"),
                    "citation": pd.Series(dtype="object"),
                    "citation_url": pd.Series(dtype="object"),
                    "note": pd.Series(dtype="object"),
                }
            )
        )
    return CombinationSchema.validate(pd.DataFrame(rows, columns=columns))


def markers_for_drug(markers: pd.DataFrame, drug_name: str) -> pd.DataFrame:
    """Rows for one drug, matched case-insensitively.  Empty when the drug is unknown.

    Returns an empty frame rather than raising, because "this engine holds no mechanism
    knowledge about that compound" is an answer a caller must be able to act on, and is
    a different thing from "that compound has no resistance marker".
    """
    return markers[markers["drug_name"].str.casefold() == drug_name.strip().casefold()]


__all__ = [
    "ALLOWED_ASSIGNMENTS",
    "ALLOWED_MUTATION_KINDS",
    "ALLOWED_STRENGTHS",
    "ALLOWED_STRUCTURE_SOURCES",
    "INCHIKEY_LENGTH",
    "MARKER_COLUMNS",
    "MECHANISM_KB_PATH",
    "CombinationSchema",
    "MechanismKbError",
    "ResistanceMarkerSchema",
    "load_combinations",
    "load_resistance_markers",
    "markers_for_drug",
    "read_kb",
    "verify_structure",
]
