"""ChEMBL efficacy study for Mycobacterium tuberculosis.

The second study, and the one that tests whether this is a framework. Malaria was
expressed as settings because the engine was built around it. Tuberculosis was not:
it is a bacterium rather than a protozoan parasite, and it is measured by a different
endpoint. If it runs without an edit to ``dse.pipeline``, the seams are in the right
places.

Three ways it genuinely differs from the malaria study, each of which exercises a
different part of the configuration surface:

Endpoint
    Malaria is measured by IC50/EC50 against a parasite culture. Tuberculosis is
    measured overwhelmingly by **MIC** -- the minimum inhibitory concentration, the
    lowest dose at which the bacterium stops growing. Of 224,150 *M. tuberculosis*
    activity records in ChEMBL (API, 19 Dec 2026), 47,619 are MIC, against 5,827 IC50.
    A study that only asked for the malaria endpoints would retrieve almost nothing.

Threshold
    6.0 (1 uM) is the conventional antimalarial cut. For tuberculosis the common
    screening cut is MIC <= 10 uM, which is **pMIC >= 5.0**. Using malaria's threshold
    here would discard most genuinely active antitubercular compounds.

Regimes
    Not set. The malaria pull turned out to be dominated by one qHTS campaign
    (``docs/DECISIONS.md`` D-02), and separating it changed every reported number. No
    equivalent analysis has been done for tuberculosis, so no campaign identifiers are
    declared. ``CleaningSettings.regimes`` is optional precisely so that a study may
    say "unknown" rather than assert a partition it has not measured. **This is a known
    gap, not an oversight**, and it is the first thing to check before any tuberculosis
    number is reported as a result.
"""

from __future__ import annotations

from dse.pipeline.config import StudyConfig

STUDY = StudyConfig.model_validate(
    {
        "name": "tuberculosis",
        "organism": "Mycobacterium tuberculosis",
        "source": {
            "name": "chembl",
            # MIC first: it is the dominant tuberculosis endpoint by an order of
            # magnitude. MIC90 and MIC50 are the same measurement reported at a stated
            # growth-inhibition level, so they share the units and the direction.
            "params": {"standard_types": ["MIC", "MIC90", "MIC50", "IC50", "EC50"]},
        },
        "cleaning": {
            # pMIC 5.0 == MIC 10 uM, the conventional whole-cell antitubercular cut.
            "activity_threshold": 5.0,
            "recover_exact": True,
            "recover_censored": True,
            # Tuberculosis MICs are reported in mass concentration far more often than
            # antimalarial IC50s are, so ug.mL-1 is load-bearing here rather than a
            # long tail. The converter needs molecular weight, which the cleaner has.
            "units": ["M", "mM", "uM", "\u00b5M", "\u03bcM", "nM", "pM", "fM", "ug.mL-1"],
            # "regimes" deliberately absent -- see the module docstring.
        },
        "features": {
            "name": "ecfp_counts_rdkit",
            "params": {"radius": 2, "bits": 2048, "include_descriptors": True},
        },
        "splits": [
            {"name": "scaffold", "role": "reported"},
            {"name": "assay_group", "role": "reported"},
            {"name": "random", "role": "leakage_reference"},
        ],
        "models": [
            {"name": "dummy", "params": {"strategy": "prior"}},
            {
                "name": "random_forest",
                "params": {
                    "n_estimators": 500,
                    "class_weight": "balanced_subsample",
                    "random_state": 42,
                    "n_jobs": -1,
                },
            },
            {
                "name": "xgboost",
                "params": {"n_estimators": 500, "random_state": 42, "tree_method": "hist"},
            },
            {
                "name": "lightgbm",
                "params": {"n_estimators": 500, "random_state": 42, "verbosity": -1},
            },
        ],
        "evaluation": {
            "metrics": [{"name": "average_precision"}, {"name": "roc_auc"}, {"name": "bedroc"}],
            "thresholds": [0.5],
            "threshold_metrics": [
                {"name": "matthews_corrcoef_at"},
                {"name": "balanced_accuracy_at"},
            ],
            "bootstrap": {"n": 1000, "seed": 42, "group_column": "primary_assay_id"},
        },
    }
)
