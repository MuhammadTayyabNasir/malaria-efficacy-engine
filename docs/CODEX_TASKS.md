# Tasks ready to hand to Codex

Each brief below is self-contained: it names the files, the acceptance criteria, and the
gates that must pass. They were chosen because they touch **disjoint files**, so two
people (or a person and an agent) can run them at the same time without conflicting.

Paste one brief at a time. Do not paste two at once — the point of the split is that
each lands as its own commit.

**Repo:** `MuhammadTayyabNasir/malaria-efficacy-engine`, branch `feat/engine-foundation`.

**Gates every task must pass before it is considered done** (CI runs exactly these, and
note that CI gates on `black`, *not* `ruff format` — the two disagree and that has
already broken one build):

```
python -m ruff check .
python -m black --check src tests scripts/quality
python -m mypy src scripts/quality
python scripts/quality/dfg_coverage.py    # must exit 0 and report no dead stores
python -m pytest -q                       # coverage ratchet is at 75%
python scripts/smoke.py                   # must end "SMOKE PASSED"
```

---

## Task A — mocked-transport test suite for `dse.ingest.chembl`

**File to test:** `src/dse/ingest/chembl.py` (currently **21% covered**, the worst in
the package). **File to create:** `tests/integration/test_chembl_transport.py`.

This module is the only place where a silent failure would be **invisible rather than
loud**. It holds the organism filter. If the filter stops being applied — a renamed
query parameter, an API change, a typo — the pipeline does not crash. It returns
activity data for the wrong organism, cleaning accepts it, the model trains on it, and
every number downstream is quietly about something other than *P. falciparum*. For a
project whose stated priority is accuracy in a health context, that is the single most
dangerous untested line in the repo.

Write tests that inject a fake transport (no network — the suite must pass offline and
must not be marked to skip) and assert:

1. **The organism filter is actually sent.** Assert on the outgoing query parameters,
   not on the parsed result. A test that only checks returned rows would pass even if
   the filter were dropped and the fake transport happened to return clean data.
2. **`require_pchembl` controls `pchembl_value__isnull`.** The parameter must be absent
   from the query when `require_pchembl=False` (the default) and present when True.
   This default was changed deliberately: requiring pChEMBL is what discarded 75% of
   the data, so a regression here silently reintroduces the project's largest bias.
3. **Pagination terminates** and concatenates in order, including the single-page case,
   the empty-result case, and a final partial page.
4. **A row whose organism does not match is a loud failure, not a filtered one.** If
   the API ever returns off-target rows despite the filter, the caller must be told.
   Decide the behaviour, state it in the test's docstring, and make the code match.
5. **HTTP errors and malformed payloads** surface as a typed exception carrying enough
   context to debug, never as a silent empty frame — an empty frame is
   indistinguishable from "this organism has no data".

Raise `fail_under` in `pyproject.toml` only if the suite genuinely lifts total
coverage, and add a dated line to the ratchet log comment there, matching the existing
style.

---

## Task B — convert mass-concentration bounds using molecular weight

**Files:** `src/dse/ingest/censoring.py`, `src/dse/ingest/clean.py`, and a new
`tests/boundary/test_mass_units.py`.

`bound_to_pchembl` converts molar units only. On the full pull that leaves **502
censored records unconvertible**, of which **491 are `ug.mL-1`** — a mass
concentration, convertible to molar given the molecular weight, which standardisation
already computes. The remaining 11 (`ug well-1`, `uM well-1`) are genuinely
unconvertible without the assay volume, and must stay unconvertible.

The arithmetic: `molar = (ug/mL × 1e-3 g/L) / MW g/mol`, so
`pChEMBL = −log10(value_ug_per_mL × 1e-3 / MW)`.

Requirements:

- The molecular weight must come from the standardised structure, **not** from a
  `molecule_weight` column in the API payload. The payload's weight refers to the salt
  form; cleaning strips salts, so the two disagree for exactly the charged species that
  dominate this population.
- Boundary tests at the window edges, plus the degenerate cases: missing MW, zero MW,
  negative MW, and a MW so small or large that the derived pChEMBL leaves `[0, 14]`.
- A new report counter for records recovered this way, and the existing
  `censored_unconvertible_units` must fall by exactly the number recovered. Assert that
  relationship in a test rather than just reading both numbers.
- `rows_unaccounted` must remain 0.

Do **not** apply this to the exact-value path in the same commit. That path has 30
`ug.mL-1` records and mixing the two changes would make the censoring result
impossible to attribute.

---

## Task C — epidemiology signal test (depends on A and B being merged; do last)

**File:** `scripts/analysis/epi_signal.py`.

Test whether WHO epidemiological features add predictive signal over chemistry alone.
Fit two models on the **same** train/test split: fingerprints only, and fingerprints
plus epidemiology. Compare with **DeLong's test on the shared test set**.

The constraint that matters: DeLong is only valid on a shared test set. Comparing a
model from one split against a model from another split is invalid, and the earlier
phase-1 write-up made exactly that mistake. One split, two feature sets, paired test.

Report the AUC difference with a confidence interval and the p-value. **A null result
is a real result here** — if epidemiology adds nothing, say so and keep the chemistry
model. Do not go looking for a split or a threshold that makes it significant.

---

## Context a Codex session will not have

- The dataset is **410,250 records**, not the 81,387 the proposal and phase-1 notes
  describe. Phase 1 filtered on `pchembl_value` being present, which ChEMBL does not
  populate for most high-throughput `Potency` readouts, and so discarded 75% of the
  data — the 10.9%-active part of it.
- Therefore **every class-balance and model number in `docs/FINDINGS_PHASE1.md` is
  superseded**, including the 0.808 AUC. Do not treat any of them as a baseline to beat.
  `docs/FINDINGS_PHASE2.md` has the corrected figures.
- `scaffold_assay_group` splitting is **degenerate**: one connected component holds
  73.1% of molecules, so it necessarily takes the training fold and the held-out folds
  are leftovers. `SplitResult.grouping_is_degenerate` flags it. Its AUC must not be
  quoted as a headline number.
- The assay ICC(1) is **0.466**, not the 0.568 phase 1 reported (that figure ignored
  group sizes and so was not an ICC). The conclusion is unchanged: assay provenance is
  a serious confounder and any split that ignores it leaks.
- GPU use requires the repo owner's explicit permission. CPU and TPU are free to use.
