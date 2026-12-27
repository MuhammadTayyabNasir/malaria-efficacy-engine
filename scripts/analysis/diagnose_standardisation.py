"""Explain why structures fail standardisation, instead of accepting a 16% loss.

Phase 1 reported ``dropped_unparseable_smiles = 13167`` out of 81,387 raw records --
16% of the data gone under a single counter labelled "unparseable".  That number is
too large to accept and too coarse to act on: it pools at least five unrelated causes,
and the right response differs for each.  A missing SMILES is an upstream join problem;
a structure RDKit refuses is a chemistry problem; a structure that parses and then
loses every atom to salt stripping is a *bug in our own pipeline* that would silently
delete legitimate compounds.

This script attributes each failure to the stage that rejected it, so the 16% becomes
a list of decisions rather than one shrug.

Usage
-----
    python scripts/analysis/diagnose_standardisation.py --input chembl_pf_raw.parquet

Reads the raw snapshot, writes a JSON summary plus a sample of failing structures per
category.  Deliberately no network access: it runs against the published snapshot so
the result is reproducible and costs no Kaggle quota.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(message)s")
log = logging.getLogger("diagnose")

SAMPLE_PER_CATEGORY = 8

#: Elements that make a record a poor fit for small-molecule QSAR regardless of whether
#: RDKit can parse it.  Organometallics and heavy metals do not share a descriptor space
#: with organic antimalarials, and boron/silicon are rare enough to be noise here.
NON_DRUGLIKE_ELEMENTS = frozenset(
    {
        "Pt",
        "Au",
        "Ag",
        "Hg",
        "Pb",
        "As",
        "Sb",
        "Bi",
        "Cd",
        "Cr",
        "Mn",
        "Fe",
        "Co",
        "Ni",
        "Cu",
        "Zn",
        "Ru",
        "Rh",
        "Pd",
        "Os",
        "Ir",
        "Ti",
        "V",
        "Mo",
        "W",
        "Re",
        "Sn",
        "Ge",
        "Te",
        "Se",
        "Si",
        "B",
        "Al",
        "Li",
        "Na",
        "K",
        "Mg",
        "Ca",
        "Ba",
        "Sr",
        "Zr",
        "Gd",
        "La",
        "Eu",
    }
)


def categorise(  # noqa: PLR0911, PLR0912 - one branch per attribution category
    smiles: object,
) -> tuple[str, dict[str, Any]]:
    """Attribute one structure to the first stage that rejects it.

    Returns ``(category, detail)``.  Categories are ordered by where they occur in
    :func:`dse.ingest.clean.standardise_molecule`, so the first failure wins and the
    counts partition the input exactly.
    """
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize

    RDLogger.DisableLog("rdApp.*")

    if smiles is None or (isinstance(smiles, float) and pd.isna(smiles)):
        return "missing_smiles", {}
    text = str(smiles).strip()
    if not text:
        return "empty_smiles", {}

    mol = Chem.MolFromSmiles(text)
    if mol is None:
        # Distinguish the common structural causes, because they need different fixes.
        detail = {"length": len(text)}
        if "." in text:
            detail["has_fragments"] = True
        sanitise_only = Chem.MolFromSmiles(text, sanitize=False)
        if sanitise_only is None:
            return "smiles_syntax_error", detail
        try:
            Chem.SanitizeMol(sanitise_only)
        except Exception as exc:
            detail["sanitize_error"] = type(exc).__name__
            elements = {atom.GetSymbol() for atom in sanitise_only.GetAtoms()}
            detail["elements"] = sorted(elements)
            if elements & NON_DRUGLIKE_ELEMENTS:
                return "sanitize_failed_inorganic", detail
            return "sanitize_failed_valence", detail
        return "parse_failed_other", detail

    elements = sorted({atom.GetSymbol() for atom in mol.GetAtoms()})
    n_fragments = len(Chem.GetMolFrags(mol))

    try:
        parent = rdMolStandardize.FragmentParent(mol)
    except Exception as exc:
        return "fragment_parent_raised", {"error": type(exc).__name__, "elements": elements}
    if parent is None or parent.GetNumAtoms() == 0:
        # Parsed fine, then salt stripping removed everything.  Happens when every
        # fragment looks inorganic to RDKit, e.g. a bare metal salt.
        return "salt_stripping_emptied", {"elements": elements, "n_fragments": n_fragments}

    try:
        neutral = rdMolStandardize.Uncharger().uncharge(parent)
    except Exception as exc:
        return "uncharger_raised", {"error": type(exc).__name__, "elements": elements}
    if neutral is None or neutral.GetNumAtoms() == 0:
        return "uncharger_emptied", {"elements": elements}

    try:
        inchikey = Chem.MolToInchiKey(neutral)
    except Exception as exc:
        return "inchikey_raised", {"error": type(exc).__name__, "elements": elements}
    if not inchikey:
        return "inchikey_empty", {"elements": elements, "n_atoms": neutral.GetNumAtoms()}
    if len(inchikey) != 27:
        return "inchikey_malformed", {"inchikey": inchikey}

    weight = float(Descriptors.MolWt(neutral))
    return "standardised_ok", {"molecular_weight": weight, "elements": elements}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="raw snapshot parquet")
    parser.add_argument("--output", type=Path, default=Path("artifacts/phase2"))
    args = parser.parse_args()

    if not args.input.exists():
        log.error("input not found: %s", args.input)
        return 2

    raw = pd.read_parquet(args.input)
    log.info("loaded %d raw records from %s", len(raw), args.input)

    # The published snapshot keeps ChEMBL's own column names; the normalised raw
    # contract renames canonical_smiles -> smiles.  Accept either so this runs against
    # a snapshot or a pipeline output without a conversion step in between.
    smiles_column = next(
        (name for name in ("smiles", "canonical_smiles") if name in raw.columns), None
    )
    if smiles_column is None:
        log.error(
            "no structure column found; expected 'smiles' or 'canonical_smiles', got %s",
            list(raw.columns)[:12],
        )
        return 2
    log.info("using structure column %r", smiles_column)

    # Attribute per *distinct* structure, then weight by how many rows each covers.
    # Doing it per row would overstate whichever failure happens to sit on a
    # frequently-screened compound, and understate rare structural problems.
    counts = raw[smiles_column].value_counts(dropna=False)
    log.info("%d distinct smiles values (including nulls)", len(counts))

    by_structure: Counter[str] = Counter()
    by_row: Counter[str] = Counter()
    samples: dict[str, list[str]] = {}
    details: dict[str, Counter[str]] = {}

    for position, (smiles, n_rows) in enumerate(counts.items()):
        category, detail = categorise(smiles)
        by_structure[category] += 1
        by_row[category] += int(n_rows)
        if category != "standardised_ok":
            samples.setdefault(category, [])
            if len(samples[category]) < SAMPLE_PER_CATEGORY:
                samples[category].append(str(smiles)[:160])
            bucket = details.setdefault(category, Counter())
            for element in detail.get("elements", []):
                bucket[f"element:{element}"] += 1
            if "sanitize_error" in detail:
                bucket[f"error:{detail['sanitize_error']}"] += 1
        if position % 5000 == 0 and position:
            log.info("  %d/%d structures attributed", position, len(counts))

    total_rows = int(by_row.total())
    failed_rows = total_rows - by_row["standardised_ok"]

    summary: dict[str, Any] = {
        "input": str(args.input),
        "structure_column": smiles_column,
        "raw_records": len(raw),
        "distinct_structures": len(counts),
        "rows_standardised": int(by_row["standardised_ok"]),
        "rows_failed": int(failed_rows),
        "row_failure_rate": failed_rows / total_rows if total_rows else 0.0,
        "by_category_rows": dict(by_row.most_common()),
        "by_category_structures": dict(by_structure.most_common()),
        "top_details": {k: dict(v.most_common(10)) for k, v in details.items()},
        "samples": samples,
    }

    args.output.mkdir(parents=True, exist_ok=True)
    out = args.output / "standardisation_diagnosis.json"
    out.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")

    log.info("\n%-32s %10s %10s", "category", "rows", "structures")
    log.info("%s", "-" * 54)
    for category, n_rows in by_row.most_common():
        log.info("%-32s %10d %10d", category, n_rows, by_structure[category])
    log.info("\nrow failure rate: %.2f%%", 100 * summary["row_failure_rate"])
    log.info("written to %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
