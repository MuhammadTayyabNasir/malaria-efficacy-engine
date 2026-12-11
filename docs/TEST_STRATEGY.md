# Test strategy

Requirement mappings use sections 5.3 and 6 of the Group 16 proposal. Targets below are engineering acceptance criteria. The executable gate in `pyproject.toml` owns repository-wide branch coverage at 85%. NFR-21 also calls for at least 70% line coverage of the feature, model-wrapper and indicator modules. Verify that separately when those modules are present.

| Technique | Scope and proposal traceability | Entry criteria | Exit criteria and coverage target |
| --- | --- | --- | --- |
| Unit | Potency conversion, cleaning counters, epidemiology selection, feature calculations, scoring and SHAP grouping. FR-02–06, NFR-04, NFR-21. | Callable has a contract and small deterministic fixtures. | All exposed rules and known regressions pass. Meet the repository gate and report the NFR-21 module figures. |
| Boundary-value analysis | Scalar schemas, tabular limits, molecular-weight filtering and the activity threshold. FR-01–02, FR-04–05, NFR-08, NFR-14. | Bounds and inclusivity are available from contracts or configuration. | Exercise all five points for two-sided bounds, three points for one-sided limits and below, at and above decision cut-offs. Negative cases identify the offending field or drop reason. |
| Equivalence partitioning | Empty, whitespace, embedded controls, Unicode, request and checksum lengths, and enumerated values. FR-01, FR-08, NFR-08, NFR-14. | Contract specifies acceptance, normalisation or rejection. | Every named partition has a representative. Run API-level malformed-input checks against at least 50 cases for NFR-08. |
| Decision table | Eligibility, trend, prevalence band and resistance uplift. FR-07, NFR-01, NFR-20. | Indicator callable, config and expected behaviour for unknown trend approved. | Exercise every feasible row in the table below, each threshold equality, every band edge and scale saturation. Assert rule ID and public output. |
| FSM | Stage order, failure propagation, reachability and export path. NFR-09, NFR-17, NFR-23, NFR-27. | Modelled states and events available. Engine binding requires a public lifecycle interface. | Exercise 100% of legal and illegal state/event pairs, reach both terminal states, and enumerate exactly one simple export path. Inject failures through the real pipeline once available. |
| Data-flow | Reaching definitions and potential unbound locals across stages and reporting code. NFR-08, NFR-17, NFR-21. | Parseable source and an analysis report per function. | Static all-defs target 100% for non-discard bindings and zero unbound-use findings. For dynamic all-uses, exercise each feasible definition-to-use pair in changed high-risk logic and record evidence. Review any infeasible pair. |
| Property-based | Retention, monotone acceptance, bit-exact probability round-trips and idempotent request normalisation. FR-01, FR-04–05, FR-08, NFR-02, NFR-14, NFR-29. | Strategies produce schema-valid inputs and include boundary regressions. | All invariants hold under the CI Hypothesis profile. Resolve and remove known expected failures before milestone acceptance. |
| Metamorphic | Equivalent molecular encodings, permuted rows and stable dataset identity. FR-03–05, NFR-22. | Frozen model, configuration, preprocessing and molecular fixtures with RDKit available. | Cover both relations below across efficacy and safety. Record tolerances, seed, fixture IDs and observed differences. |
| Statistical and Markov | Bit-identical seeded execution, balanced scaffold holdout concentration, stationary distribution recovery and stratified label fit. NFR-02–03, NFR-22. | Fixed seeds, documented assumptions and known synthetic populations. | Same-seed equality, no fold leakage, bounded mean error, lower block-mean variance, total-variation and chi-squared checks pass. Record real retraining drift separately against the NFR-22 tolerance of 0.01. |
| Mutation testing with mutmut | Wrong comparisons, polarity, dropped clauses and swapped outputs in cleaning, eligibility and reporting. NFR-08, NFR-20–21. | Stable suite and a supported mutmut environment with the relevant paths configured. | Milestone target of at least 80% killed non-equivalent mutants in scope and all boundary comparator mutants killed. Record and review equivalent, surviving and timed-out mutants. |
| Integration | Raw data through export and load, predict, explain, audit log, startup and REST/JSON/CSV. FR-01–09, NFR-01, NFR-09, NFR-23–24, NFR-27–29. | Versioned offline fixtures, full engine entry points and identified chemistry/API extras. | Pass success and injected-failure paths and startup prediction. Verify all five outputs on 200 valid requests for NFR-01, Windows and Linux evidence for NFR-24, and a separate 500-request run and restart drill for NFR-09. |

## Production decision table

Run the eligibility truth table independently of the downstream decisions.

| Efficacy reaches threshold | Safety reaches threshold | Result |
| --- | --- | --- |
| No | No | Not recommended |
| No | Yes | Not recommended |
| Yes | No | Not recommended |
| Yes | Yes | Apply trend and scale rules |

For eligible requests, test rising as plan now, stable as next cycle and falling as monitor. Cross each trend with low, medium and high starting prevalence bands and both resistance regimes. Normal resistance preserves the initial band. High resistance raises low to medium, medium to high and leaves high at high. Repeat below, at and above configured cut-offs. Confirm the unknown-trend rule and threshold inclusivity for prevalence bands and resistance with the engine team.

## Metamorphic relations

- Rewrite a molecule as multiple randomised SMILES encodings with the same graph and stereochemistry. Keep disease, region, year and model fixed. Canonical identity and model-input features should agree, and the corresponding probabilities should match within the model's agreed numerical tolerance.
- Permute input rows for frozen-model batch inference. Recover each row by request ID and compare its predictions and attribution groups within tolerance. Permuting rows or columns of a dataset should preserve its normalised content checksum. Check retraining reproducibility separately because some trainers intentionally depend on input order.
