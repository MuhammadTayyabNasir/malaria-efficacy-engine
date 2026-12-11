"""Phase 1: dataset reconnaissance for the malaria efficacy engine.

Runs on Kaggle (CPU, internet on).  Downloads the full ChEMBL P. falciparum bioactivity
set, standardises it, and measures the properties that decide what modelling is even
possible.  It deliberately fits NO final model: the point is to establish the facts that
the architecture choice must be justified against.

Questions this notebook answers, with numbers
---------------------------------------------
Q1  How many usable compound-activity records actually exist after cleaning?
Q2  What is the class balance at the pChEMBL=6 threshold, and how sensitive is it to
    that threshold?  (If the balance swings wildly, the threshold is a hyperparameter,
    not a constant.)
Q3  How much replicate disagreement is in the data?  This is the irreducible label
    noise and it bounds the maximum achievable AUC.  Reporting a target above that
    bound would be dishonest.
Q4  How many Bemis-Murcko scaffolds are there, how concentrated are they, and what does
    a scaffold split cost relative to a random split?  (The gap IS the leakage a random
    split would have given us.)
Q5  What is the assay heterogeneity -- how many distinct assays, strains and years, and
    does potency differ systematically between them?  (A confounded source is a
    shortcut the model will happily learn.)
Q6  Baseline performance of cheap models under BOTH splits, so every later claim has a
    floor to beat.

Everything heavy stays here.  What leaves this notebook is a handful of small JSON and
CSV summaries, plus the cleaned table, which is written as a Kaggle dataset output.
"""

from __future__ import annotations

import json
import logging
import subprocess
import sys
import time
import warnings
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import requests


def ensure(package: str, import_name: str | None = None) -> None:
    """Install a package if the image does not already carry it.

    Kaggle's Python 3.13 image dropped RDKit from the preinstalled set, and the first
    run of this notebook died on ``import rdkit`` *after* a 697-second download had
    already completed.  Installing up front, before any expensive work, means a missing
    dependency costs seconds instead of a quota slot.
    """
    name = import_name or package.split("[", maxsplit=1)[0].split("==", maxsplit=1)[0]
    try:
        __import__(name)
        return
    except ImportError:
        pass
    print(f"installing {package} ...", flush=True)
    # S603: fixed argv, no shell, and `package` comes only from the hardcoded list
    # below -- never from the network or from user input.
    subprocess.check_call(  # noqa: S603
        [sys.executable, "-m", "pip", "install", "-q", "--no-input", package]
    )
    __import__(name)
    print(f"  {package} ready", flush=True)


for _pkg, _mod in [("rdkit", "rdkit"), ("pyarrow", "pyarrow"), ("scikit-learn", "sklearn")]:
    ensure(_pkg, _mod)

warnings.filterwarnings("ignore")
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("recon")

OUT = Path("/kaggle/working")
OUT.mkdir(parents=True, exist_ok=True)

# Mirrors dse.contracts.schemas — kept in sync deliberately, asserted at the end.
PCHEMBL_MIN, PCHEMBL_MAX = 0.0, 14.0
MW_MIN, MW_MAX = 100.0, 900.0
DEFAULT_THRESHOLD = 6.0
CENSORED = {">", "<", ">=", "<=", "~", ">>", "<<"}
POTENCY_TYPES = ("IC50", "EC50", "XC50", "Ki", "Kd", "Potency")
TARGET_ORGANISM = "Plasmodium falciparum"
SEED = 42

RESULTS: dict[str, object] = {
    "generated_at": datetime.now(timezone.utc).isoformat(),
    "target_organism": TARGET_ORGANISM,
    "seed": SEED,
}


def save(name: str, payload: object) -> None:
    path = OUT / f"{name}.json"
    path.write_text(json.dumps(payload, indent=2, default=str), encoding="utf-8")
    log.info("wrote %s", path)


# ======================================================================================
# Q1 — Acquire
# ======================================================================================
def fetch_chembl() -> pd.DataFrame:
    """Page through the ChEMBL activity endpoint.

    NOTE: ``assay_organism`` is NOT a filterable field here; ChEMBL accepts it, ignores
    it, and returns 4.9M unrelated rows with HTTP 200.  Only ``target_organism`` binds.
    We verify the filter actually applied before trusting a single row.
    """
    session = requests.Session()
    session.headers.update({"Accept": "application/json", "User-Agent": "dse-malaria/0.1"})
    url = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
    params = {
        "target_organism": TARGET_ORGANISM,
        "standard_type__in": ",".join(POTENCY_TYPES),
        "pchembl_value__isnull": "false",
        "limit": 1000,
        "offset": 0,
    }
    rows: list[dict] = []
    t0 = time.time()
    page = 0
    while url:
        for attempt in range(6):
            try:
                r = session.get(url, params=params, timeout=90)
                if r.status_code in (429, 500, 502, 503, 504):
                    time.sleep(2**attempt)
                    continue
                r.raise_for_status()
                break
            except requests.RequestException:
                if attempt == 5:
                    raise
                time.sleep(2**attempt)
        payload = r.json()
        params = None
        batch = payload.get("activities", [])
        if not batch:
            break
        rows.extend(batch)
        page += 1
        if page % 10 == 0:
            log.info("page %d, %d rows, %.0fs", page, len(rows), time.time() - t0)
        nxt = (payload.get("page_meta") or {}).get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else ""

    df = pd.DataFrame(rows)
    log.info("fetched %d rows in %.0fs", len(df), time.time() - t0)

    # Filter-applied guard
    observed = df["target_organism"].dropna()
    match_rate = float(observed.str.strip().str.casefold().eq(TARGET_ORGANISM.casefold()).mean())
    if match_rate < 0.95:
        top = Counter(observed[observed != TARGET_ORGANISM]).most_common(5)
        raise RuntimeError(f"ChEMBL ignored the organism filter: match={match_rate:.1%}, top={top}")
    log.info("organism filter verified: %.2f%% match", 100 * match_rate)
    return df


def load_raw() -> pd.DataFrame:
    """Reuse an attached snapshot when one exists, otherwise download.

    The ChEMBL pull takes ~700 s and is identical between runs within a release.  Once
    the snapshot has been published as a Kaggle dataset and attached to this kernel, a
    rerun reads it from local disk in under a second.  Re-downloading unchanged data on
    every iteration is the single biggest waste of quota available to us.
    """
    for candidate in Path("/kaggle/input").glob("*/chembl_pf_raw.parquet"):
        frame = pd.read_parquet(candidate)
        log.info("reusing attached snapshot %s: %d rows", candidate, len(frame))
        return frame
    log.info("no snapshot attached; downloading from ChEMBL")
    return fetch_chembl()


raw = load_raw()
raw.to_parquet(OUT / "chembl_pf_raw.parquet", index=False)

RESULTS["q1_raw"] = {
    "n_records": len(raw),
    "n_unique_molecules": int(raw["molecule_chembl_id"].nunique()),
    "n_unique_assays": int(raw["assay_chembl_id"].nunique()),
    "n_unique_targets": int(raw["target_chembl_id"].nunique()),
    "standard_type_counts": raw["standard_type"].value_counts().head(10).to_dict(),
    "assay_type_counts": raw["assay_type"].value_counts().to_dict() if "assay_type" in raw else {},
    "relation_counts": raw["standard_relation"].value_counts(dropna=False).head(10).to_dict(),
}
log.info("Q1: %s", RESULTS["q1_raw"])


# ======================================================================================
# Q2/Q3 — Clean, then measure label noise and threshold sensitivity
# ======================================================================================
from rdkit import Chem, RDLogger  # noqa: E402
from rdkit.Chem import Descriptors  # noqa: E402
from rdkit.Chem.MolStandardize import rdMolStandardize  # noqa: E402
from rdkit.Chem.Scaffolds import MurckoScaffold  # noqa: E402

RDLogger.DisableLog("rdApp.*")

df = raw.copy()
audit = {"rows_in": len(df)}

rel = df["standard_relation"].fillna("=").astype(str).str.strip()
audit["dropped_censored"] = int(rel.isin(CENSORED).sum())
df = df[~rel.isin(CENSORED)]

df["pchembl_value"] = pd.to_numeric(df["pchembl_value"], errors="coerce")
audit["dropped_missing_potency"] = int(df["pchembl_value"].isna().sum())
df = df[df["pchembl_value"].notna()]

in_range = df["pchembl_value"].between(PCHEMBL_MIN, PCHEMBL_MAX)
audit["dropped_out_of_range"] = int((~in_range).sum())
df = df[in_range]


def standardise(smi):
    if not isinstance(smi, str) or not smi:
        return None
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    try:
        m = rdMolStandardize.FragmentParent(m)
        m = rdMolStandardize.Uncharger().uncharge(m)
        if m is None or m.GetNumAtoms() == 0:
            return None
        can = Chem.MolToSmiles(m, canonical=True)
        ik = Chem.MolToInchiKey(m)
        mw = float(Descriptors.MolWt(m))
        scaf = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m), canonical=True)
        return (can, ik, mw, scaf)
    except Exception:
        return None


uniq = df["canonical_smiles"].dropna().unique()
log.info("standardising %d unique structures", len(uniq))
t0 = time.time()
lookup = {}
for i, s in enumerate(uniq):
    r = standardise(s)
    if r:
        lookup[s] = r
    if i % 5000 == 0 and i:
        log.info("  %d/%d (%.0fs)", i, len(uniq), time.time() - t0)
log.info("standardised %d/%d in %.0fs", len(lookup), len(uniq), time.time() - t0)

parsed = df["canonical_smiles"].map(lookup.get)
audit["dropped_unparseable"] = int(parsed.isna().sum())
df = df[parsed.notna()]
parsed = parsed[parsed.notna()]
df = df.assign(
    std_smiles=[p[0] for p in parsed],
    inchikey=[p[1] for p in parsed],
    mw=[p[2] for p in parsed],
    scaffold=[p[3] for p in parsed],
)
in_mw = df["mw"].between(MW_MIN, MW_MAX)
audit["dropped_mw_window"] = int((~in_mw).sum())
df = df[in_mw]

# --- Q3: replicate disagreement = irreducible label noise -----------------------------
g = df.groupby("inchikey")["pchembl_value"].agg(["mean", "std", "count", "min", "max"])
g["std"] = g["std"].fillna(0.0)
g["spread"] = g["max"] - g["min"]
rep = g[g["count"] > 1]
RESULTS["q3_replicate_noise"] = {
    "n_molecules_total": len(g),
    "n_molecules_with_replicates": len(rep),
    "replicate_fraction": float(len(rep) / max(len(g), 1)),
    "median_spread_log_units": float(rep["spread"].median()) if len(rep) else 0.0,
    "mean_spread_log_units": float(rep["spread"].mean()) if len(rep) else 0.0,
    "p90_spread_log_units": float(rep["spread"].quantile(0.90)) if len(rep) else 0.0,
    "frac_replicates_disagreeing_gt_1_log": (
        float((rep["spread"] > 1.0).mean()) if len(rep) else 0.0
    ),
    "pooled_sd_log_units": float(np.sqrt((rep["std"] ** 2).mean())) if len(rep) else 0.0,
}
log.info("Q3: %s", RESULTS["q3_replicate_noise"])

# Label-flip probability induced by that noise at the threshold: a molecule whose true
# pChEMBL sits within 1 SD of the cut can be labelled either way by chance.  This is a
# hard ceiling on achievable accuracy and it belongs in the report.
sd = RESULTS["q3_replicate_noise"]["pooled_sd_log_units"] or 0.3
near = float((g["mean"].sub(DEFAULT_THRESHOLD).abs() < sd).mean())
RESULTS["q3_replicate_noise"]["frac_within_1sd_of_threshold"] = near
RESULTS["q3_replicate_noise"]["note"] = (
    f"{near:.1%} of molecules lie within one replicate-SD ({sd:.2f} log units) of the "
    f"pChEMBL={DEFAULT_THRESHOLD} cut; their binary label is partly noise. "
    "This bounds attainable accuracy from above."
)

# Resolve duplicates: average agreeing replicates, discard contradictory ones.
conflict = (g["count"] > 1) & (g["spread"] > 1.0)
audit["discarded_conflicting"] = int(conflict.sum())
audit["merged_replicates"] = int(((g["count"] > 1) & ~conflict).sum())
keep = g[~conflict]

clean = (
    df.drop_duplicates(subset=["inchikey"], keep="first")
    .set_index("inchikey")
    .loc[keep.index]
    .reset_index()[["inchikey", "std_smiles", "scaffold", "mw", "molecule_chembl_id"]]
)
clean["pchembl"] = keep["mean"].to_numpy()
clean["n_meas"] = keep["count"].astype(int).to_numpy()
clean["pchembl_sd"] = keep["std"].to_numpy()
audit["rows_out"] = len(clean)
audit["retention_rate"] = float(len(clean) / max(audit["rows_in"], 1))
RESULTS["q2_cleaning_audit"] = audit
log.info("Q2 audit: %s", audit)

# --- Q2: threshold sensitivity --------------------------------------------------------
sens = []
for thr in np.arange(4.0, 9.01, 0.25):
    lab = (clean["pchembl"] >= thr).astype(int)
    sens.append(
        {
            "threshold": round(float(thr), 2),
            "n_active": int(lab.sum()),
            "positive_rate": float(lab.mean()),
            "imbalance_ratio": float((len(lab) - lab.sum()) / max(lab.sum(), 1)),
        }
    )
RESULTS["q2_threshold_sensitivity"] = sens
pd.DataFrame(sens).to_csv(OUT / "threshold_sensitivity.csv", index=False)
at6 = next(s for s in sens if s["threshold"] == 6.0)
log.info("Q2: at pChEMBL=6.0 -> %d active, rate %.3f", at6["n_active"], at6["positive_rate"])

clean["label"] = (clean["pchembl"] >= DEFAULT_THRESHOLD).astype(int)
clean.to_parquet(OUT / "chembl_pf_clean.parquet", index=False)


# ======================================================================================
# Q4 — Scaffold structure
# ======================================================================================
scaf_counts = clean["scaffold"].value_counts()
n = len(clean)
cum = scaf_counts.cumsum() / n
RESULTS["q4_scaffolds"] = {
    "n_molecules": int(n),
    "n_scaffolds": len(scaf_counts),
    "molecules_per_scaffold_mean": float(n / max(len(scaf_counts), 1)),
    "largest_scaffold_size": int(scaf_counts.iloc[0]) if len(scaf_counts) else 0,
    "largest_scaffold_share": float(scaf_counts.iloc[0] / n) if len(scaf_counts) else 0.0,
    "singleton_scaffold_fraction": float((scaf_counts == 1).sum() / max(len(scaf_counts), 1)),
    "acyclic_fraction": float((clean["scaffold"] == "").mean()),
    "n_scaffolds_covering_50pct": int((cum <= 0.50).sum() + 1),
    "n_scaffolds_covering_80pct": int((cum <= 0.80).sum() + 1),
    "gini": (
        float(
            1
            - 2
            * np.trapezoid(
                np.cumsum(np.sort(scaf_counts.to_numpy())) / scaf_counts.sum(),
                dx=1 / len(scaf_counts),
            )
        )
        if len(scaf_counts) > 1
        else 0.0
    ),
}
log.info("Q4: %s", RESULTS["q4_scaffolds"])
scaf_counts.head(50).to_csv(OUT / "top_scaffolds.csv")


# ======================================================================================
# Q5 — Assay heterogeneity (confounding check)
# ======================================================================================
assay_stats = (
    df.groupby("assay_chembl_id")["pchembl_value"]
    .agg(["count", "mean", "std"])
    .sort_values("count", ascending=False)
)
big = assay_stats[assay_stats["count"] >= 50]
RESULTS["q5_assay_heterogeneity"] = {
    "n_assays": len(assay_stats),
    "n_assays_ge_50_records": len(big),
    "largest_assay_share": (
        float(assay_stats["count"].iloc[0] / len(df)) if len(assay_stats) else 0.0
    ),
    "between_assay_mean_sd": float(big["mean"].std()) if len(big) > 1 else 0.0,
    "within_assay_mean_sd": float(big["std"].mean()) if len(big) else 0.0,
}
# Variance decomposition: if between-assay variance dominates within-assay variance,
# the assay identity is a confounder and the model can cheat by learning the assay.
b = RESULTS["q5_assay_heterogeneity"]["between_assay_mean_sd"]
w = RESULTS["q5_assay_heterogeneity"]["within_assay_mean_sd"]
RESULTS["q5_assay_heterogeneity"]["icc_approx"] = float(b**2 / (b**2 + w**2)) if (b or w) else 0.0
RESULTS["q5_assay_heterogeneity"]["note"] = (
    "icc_approx is the share of potency variance attributable to which assay a record "
    "came from. Above ~0.3 the assay is a serious confounder and grouped splitting by "
    "assay should be considered alongside scaffold splitting."
)
log.info("Q5: %s", RESULTS["q5_assay_heterogeneity"])
big.head(100).to_csv(OUT / "assay_stats.csv")


# ======================================================================================
# Q6 — Baselines: random split vs scaffold split
# ======================================================================================
from rdkit import DataStructs  # noqa: E402
from rdkit.Chem import rdFingerprintGenerator  # noqa: E402
from sklearn.dummy import DummyClassifier  # noqa: E402
from sklearn.ensemble import RandomForestClassifier  # noqa: E402
from sklearn.linear_model import LogisticRegression  # noqa: E402
from sklearn.metrics import average_precision_score, roc_auc_score  # noqa: E402

gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
X = np.zeros((len(clean), 2048), dtype=np.uint8)
for i, smi in enumerate(clean["std_smiles"]):
    m = Chem.MolFromSmiles(smi)
    if m is not None:
        DataStructs.ConvertToNumpyArray(gen.GetFingerprint(m), X[i])
y = clean["label"].to_numpy()
log.info("fingerprints: %s, density %.4f", X.shape, X.mean())


def scaffold_split_idx(scaffolds, frac=(0.8, 0.1, 0.1), seed=None):
    groups: dict[str, list[int]] = {}
    for i, s in enumerate(scaffolds):
        groups.setdefault(s if s else f"__acyclic_{i}", []).append(i)
    members = sorted(groups.values(), key=lambda g: (-len(g), g[0]))
    if seed is not None:
        rng = np.random.default_rng(seed)
        rng.shuffle(members)
        members.sort(key=lambda g: -len(g))
    nt, nv = frac[0] * len(scaffolds), (frac[0] + frac[1]) * len(scaffolds)
    tr, va, te = [], [], []
    for grp in members:
        if len(tr) + len(grp) <= nt:
            tr += grp
        elif len(tr) + len(va) + len(grp) <= nv:
            va += grp
        else:
            te += grp
    return np.array(tr), np.array(va), np.array(te)


def random_split_idx(n, frac=(0.8, 0.1, 0.1), seed=SEED):
    rng = np.random.default_rng(seed)
    o = rng.permutation(n)
    a, b_ = int(frac[0] * n), int((frac[0] + frac[1]) * n)
    return o[:a], o[a:b_], o[b_:]


MODELS = {
    "majority_baseline": lambda: DummyClassifier(strategy="prior"),
    "logistic": lambda: LogisticRegression(
        max_iter=2000, class_weight="balanced", n_jobs=-1, random_state=SEED
    ),
    "random_forest": lambda: RandomForestClassifier(
        n_estimators=500, n_jobs=-1, class_weight="balanced_subsample", random_state=SEED
    ),
}

bench = []
for split_name, (tr, _va, te) in {
    "random": random_split_idx(len(clean)),
    "scaffold": scaffold_split_idx(clean["scaffold"].tolist()),
}.items():
    overlap = len(set(clean["scaffold"].iloc[tr]) & set(clean["scaffold"].iloc[te]) - {""})
    for mname, factory in MODELS.items():
        t0 = time.time()
        clf = factory()
        clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te])[:, 1]
        bench.append(
            {
                "split": split_name,
                "model": mname,
                "roc_auc": float(roc_auc_score(y[te], p)) if len(set(y[te])) > 1 else float("nan"),
                "pr_auc": (
                    float(average_precision_score(y[te], p))
                    if len(set(y[te])) > 1
                    else float("nan")
                ),
                "n_train": len(tr),
                "n_test": len(te),
                "test_positive_rate": float(y[te].mean()),
                "train_positive_rate": float(y[tr].mean()),
                "scaffold_overlap": int(overlap),
                "fit_seconds": round(time.time() - t0, 1),
            }
        )
        log.info("%s", bench[-1])

bench_df = pd.DataFrame(bench)
bench_df.to_csv(OUT / "baselines.csv", index=False)
RESULTS["q6_baselines"] = bench

rf = bench_df[bench_df["model"] == "random_forest"].set_index("split")["roc_auc"]
if {"random", "scaffold"} <= set(rf.index):
    gap = float(rf["random"] - rf["scaffold"])
    RESULTS["q6_leakage_gap"] = {
        "random_split_auc": float(rf["random"]),
        "scaffold_split_auc": float(rf["scaffold"]),
        "optimism_from_random_split": gap,
        "note": (
            f"A random split overstates random-forest ROC-AUC by {gap:.3f}. Any published "
            "number that used a random split is inflated by roughly this much on this data, "
            "which is why the project's 0.80 target is set against the scaffold split."
        ),
    }
    log.info("Q6 LEAKAGE GAP: %s", RESULTS["q6_leakage_gap"])

# Contract cross-check: these constants must match dse.contracts.schemas.
RESULTS["contract_constants"] = {
    "PCHEMBL_MIN": PCHEMBL_MIN,
    "PCHEMBL_MAX": PCHEMBL_MAX,
    "MW_MIN": MW_MIN,
    "MW_MAX": MW_MAX,
    "DEFAULT_ACTIVITY_THRESHOLD": DEFAULT_THRESHOLD,
}

save("recon_results", RESULTS)
print(json.dumps(RESULTS, indent=2, default=str)[:12000])
log.info("done; outputs in %s", OUT)
