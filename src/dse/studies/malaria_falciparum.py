"""ChEMBL efficacy study for Plasmodium falciparum."""

from __future__ import annotations

from dse.pipeline.config import StudyConfig

STUDY = StudyConfig.model_validate(
    {
        "name": "malaria_falciparum",
        "organism": "Plasmodium falciparum",
        "source": {
            "name": "chembl",
            "params": {"standard_types": ["IC50", "EC50", "XC50", "Ki", "Kd", "Potency"]},
        },
        "cleaning": {
            "activity_threshold": 6.0,
            "recover_exact": True,
            "recover_censored": True,
            "units": ["M", "mM", "uM", "\u00b5M", "\u03bcM", "nM", "pM", "fM", "ug.mL-1"],
            "regimes": {
                "include": ["curated", "screen"],
                "document_ids": ["CHEMBL1201862"],
                "assay_ids": ["CHEMBL1794345", "CHEMBL1794580", "CHEMBL1614221", "CHEMBL1614045"],
            },
        },
        "features": {
            "name": "ecfp_counts_rdkit",
            "params": {"radius": 2, "bits": 2048, "include_descriptors": True},
        },
        "splits": [
            {"name": "scaffold", "role": "reported"},
            {"name": "assay_group", "role": "reported"},
            {"name": "random", "role": "leakage_reference"},
            {"name": "scaffold_assay_group", "role": "appendix"},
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
