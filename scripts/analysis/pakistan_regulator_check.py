"""Reproduce the DRAP regulatory assessment's Pakistan call, under the default policy.

Usage: python -I scripts/analysis/pakistan_regulator_check.py [markers.xlsx]

A regulatory officer at Pakistan's drug regulator asked this framework its own question --
"will artemether-lumefantrine work in Pakistan, now?" -- and was returned 31.1% predicted
treatment failure.  Pakistan's own therapeutic efficacy studies, in ``data/who/``, measured
**0.000** failure in every artemether-lumefantrine arm of 2017 and 2019 (341 patients
across four distinct arms).

The 31.1% was not computed.  Lumefantrine's markers are graded ``yet_to_be_validated``, so
``assemble_component`` refuses that half and :func:`~dse.decision.combine.decide` ran on
artemether alone; Pakistan's accepted ``pfk13`` alleles are at zero, so the component's
expected failure is ``1.0 x phi_wt`` and ``phi_wt`` was 0.311 -- the assumed wild-type
figure from ``docs/FAILURE_RESPONSE_CURVE.md`` section 6.2, labelled
:attr:`~dse.decision.combine.PhiSource.PREDICTED`, handed back unchanged.

This script makes that path runnable, so that the effect of reversing the policy defaults
is measured rather than asserted.  It prints the decision under ``DecisionPolicy()`` -- the
default, whatever it currently is -- and the same inputs under an explicitly permissive
policy, which is what a caller must now ask for by name.
"""

from __future__ import annotations

import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))

import pandas as pd

from dse.decision.assemble import ComponentPhi, assemble_therapy
from dse.decision.combine import DecisionInputs, DecisionPolicy, PhiSource, decide
from dse.mechanism.knowledge_base import load_resistance_markers, markers_for_drug

#: ``docs/FAILURE_RESPONSE_CURVE.md`` section 6.2.  Neither is clinical for Pakistan.
PHI_WILD_TYPE = 0.311
PHI_MARKER = 0.759

THERAPY = "Artemether-lumefantrine"
COMPONENTS = ("artemether", "lumefantrine")
REGION = "PK"
YEAR = 2019
#: Artemether's InChIKey.  Carried for provenance only; it takes no part in the arithmetic.
INCHIKEY = "HPHUVLMMVZITSG-ZCFIWIBFSA-N"


def _pakistan_zero_frequencies(markers: pd.DataFrame) -> pd.DataFrame:
    """Every accepted ``pfk13`` allele at frequency zero, as Pakistan's surveys report it.

    ``assemble_component`` refuses a missing allele rather than reading it as absent, so a
    survey that found no mutants must say so explicitly, with its denominator.  121 is the
    isolate count of the Pakistani ``pfk13`` survey in ``data/who/`` that found no
    non-synonymous change at all.
    """
    alleles = sorted(
        {
            str(item)
            for item in markers_for_drug(markers, "artemether")["mutation"]
            if pd.notna(item)
        }
    )
    return pd.DataFrame(
        {
            "region_code": [REGION] * len(alleles),
            "year": [YEAR] * len(alleles),
            "marker_gene": ["pfk13"] * len(alleles),
            "mutation": alleles,
            "marker_frequency": [0.0] * len(alleles),
            "denominator": [121] * len(alleles),
            "is_imputed": [False] * len(alleles),
            "source": ["WHO Malaria Threats Map"] * len(alleles),
        }
    )


def main() -> int:
    markers = load_resistance_markers()
    values = ComponentPhi(wild_type=PHI_WILD_TYPE, marker=PHI_MARKER, source=PhiSource.PREDICTED)
    assembly = assemble_therapy(
        THERAPY,
        COMPONENTS,
        markers=markers,
        frequencies=_pakistan_zero_frequencies(markers),
        region_code=REGION,
        year=YEAR,
        phi=dict.fromkeys(COMPONENTS, values),
    )
    inputs = DecisionInputs(
        inchikey=INCHIKEY,
        region_code=REGION,
        year=YEAR,
        therapy=assembly.scope,
        chemistry_score=0.9,
        components=assembly.components,
    )

    print(f"therapy asked about : {THERAPY}")
    print(f"components modelled : {list(assembly.scope.modelled)}")
    for item in assembly.scope.refused:
        print(f"component refused   : {item.name} -- {item.reason}")
    for component in assembly.components:
        print(
            f"  {component.name}: q_c = {component.expected_failure():.4f}, "
            f"basis {component.basis.value}, phi {component.weakest_phi_source().value}"
        )
    print()
    for name, policy in (
        ("DecisionPolicy()  -- the default", DecisionPolicy()),
        (
            "explicitly permissive: DecisionPolicy(require_measured_resistance=False, "
            "require_clinical_phi=False)",
            DecisionPolicy(require_measured_resistance=False, require_clinical_phi=False),
        ),
    ):
        decision = decide(inputs, policy=policy)
        print(f"--- {name} ---")
        print(f"  therapy name     : {decision.therapy_name}")
        print(f"  label            : {decision.label}")
        print(f"  P(works)         : {decision.probability}")
        print(f"  predicted failure: {decision.predicted_failure}")
        print(f"  withheld         : {decision.withheld}")
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
