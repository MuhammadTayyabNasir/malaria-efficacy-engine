# Quality engineering

## Delivered

| Evidence | How to run it |
| --- | --- |
| Scalar and tabular contract BVA, text partitions, checksum rules, molecular-weight window and activity cut-off | `pytest -q -m boundary` |
| Lifecycle specification, legal and illegal event coverage, reachability and unique export path | `pytest -q -m fsm` |
| Seeded bootstrap and engine scaffold-split evidence, concentration, known Markov chain and stratified chi-squared test | `pytest -q -m markov` |
| Hypothesis invariants and synthetic def-use cases | `pytest -q -m property` |
| Static def-use chains, all-defs coverage, dead stores and potential unbound uses | `python scripts/quality/dfg_coverage.py > dfg.json` |
| Python 3.10–3.12 CI, CodeQL workflow, PR title validation and issue/PR templates | Review workflow check results and the reports attached to each run. |
| Configuration control and proposal traceability | [SCM plan](SCM_PLAN.md) and [test strategy](TEST_STRATEGY.md). |

`pyproject.toml` owns tool settings, pytest markers and the 85% branch coverage gate. Run `pytest -q` for that gate. A marker-only run still inherits the repository gate, so add `--no-cov` for an isolated diagnostic. The `dev` Hypothesis profile is the default and CI selects the larger `ci` profile. Set `DSE_ALLOW_NETWORK=1` to include network-marked cases in a run.

The DFG command writes JSON to stdout and a Rich table to stderr. Its denominator is reachable local definitions, including parameters and comprehension targets, with `_` excluded. Overwriting a definition before any reachable read is a dead store. An unbound reaching path is reported even when the same use also has a valid reaching definition. The analysis follows syntactic control flow, including loop back edges and conservative exception edges. It approximates branch feasibility, closure use, deferred generators and runtime effects. Review findings against those semantics. The JSON records static chains for test design. Dynamic all-uses coverage requires runtime evidence.

## Sonar

Generate the reports at the repository root in the development environment. Use the configured coverage gate and retain the reports even when a check reports findings.

```sh
pytest -q
ruff check --output-format=json --output-file=ruff.json .
bandit -c pyproject.toml -r src scripts/quality -f json -o bandit.json
```

Install `bandit[toml]` if Bandit requires TOML support in the local Python environment. The CI lint job also saves Ruff SARIF for review. Sonar imports the Ruff JSON, Bandit JSON and coverage XML from the Python 3.11 jobs. [Sonar external-analyser report settings](https://docs.sonarsource.com/sonarqube-community-build/analyzing-source-code/importing-external-issues/external-analyzer-reports)

### SonarQube Cloud (SonarCloud)

Import the GitHub repository, set `sonar.projectKey` and replace `REPLACE_ME` with the assigned organisation key. Add the project analysis token as the GitHub Actions secret `SONAR_TOKEN`. Use `SONAR_HOST_URL` as a GitHub Actions variable if the instance differs from `https://sonarcloud.io`. The scan steps skip when Actions supplies an empty token. [GitHub Actions secrets](https://docs.github.com/en/actions/how-tos/write-workflows/choose-what-workflows-do/use-secrets)

The free OSS plan applies to public repositories. Sonar also lists a separate Free plan with limited private analysis. Use Community Build for this private FYP repository if the team wants to keep analysis and reports local or the hosted plan is unsuitable. [SonarQube Cloud plans](https://docs.sonarsource.com/sonarqube-cloud/administering-sonarcloud/managing-subscription/subscription-plans)

### Where the gate runs, and where it cannot

Sonar runs on **pull requests, and on pushes to `main`**. It is skipped, with a notice
naming the reason, on a push to any other branch.

This is not a preference. SonarCloud bills *branch* analysis separately from *pull-request*
analysis, and this organization's plan carries only the latter, so a push to `develop`
answers

```
ERROR Failed to get Quality Gate status - Organization is not allowed to access data
from non main branches.
```

and exits 3. That is a billing answer, not a finding. Until 27 December it turned **every
merge into `develop` red** — three in a row on 26 and 27 December — while every
`pull_request` run over the same code passed. A red check that cannot be made green trains
people to stop reading red checks, which costs more than the check was worth.

Nothing is given up. The pull request is where the gate earns its keep, because it reads
the diff: coverage, duplication and new issues are measured **on new code**, which is the
measurement that caught the 77 % coverage on PR #3. Pushes to `main` still get a full
branch analysis, since `main` is the branch the plan covers.

The decision lives in the `sonar_config` job rather than in the `sonar` job's `if`, so that
a skip always states which of the two reasons applied. A gate that stops guarding without
saying so is the failure this arrangement is meant to avoid.

### Local SonarQube Community Build

```sh
docker run --name dse-sonarqube -p 127.0.0.1:9000:9000 -d sonarqube:community
```

Open `http://localhost:9000`, finish the initial sign-in and create a local project with key `group16-malaria-efficacy-engine`. Generate an analysis token and set it in the shell environment as `SONAR_TOKEN`. Generate the reports above and run SonarScanner CLI from the repository root. The empty organisation override removes the cloud placeholder for the local scan.

```sh
sonar-scanner -Dsonar.host.url=http://localhost:9000 -Dsonar.organization=
```

Review coverage, external issues and the quality gate in the local dashboard. [Community Build Docker instructions](https://docs.sonarsource.com/sonarqube-community-build/try-out-sonarqube)

On an eligible private GitHub repository, enable GitHub Code Security and set the repository variable `DSE_ENABLE_CODEQL=1` to activate the separate workflow. SARIF remains available from lint regardless of CodeQL availability. [GitHub code scanning setup](https://docs.github.com/en/code-security/how-tos/find-and-fix-code-vulnerabilities/configure-code-scanning/configuring-advanced-setup-for-code-scanning)

## Dependency advisories

The runtime audit (`pip-audit` over `pyproject.toml`'s `dependencies`) is **blocking**: these are
the packages the engine ships with. The development audit is advisory, for the reason its own
workflow comment gives.

Two advisories are currently accepted — `CVE-2026-92786` (lightgbm) and `CVE-2026-137940`
(pillow). Both lack a fixed release and neither is reachable from this code. The reasoning, with
the greps that establish it, is in
[`scripts/quality/accepted_advisories.py`](../scripts/quality/accepted_advisories.py) and in
decision D-23.

**An exemption here cannot go stale silently.** A second CI step re-runs the audit with nothing
ignored and fails the build if an accepted advisory gains a fix version, or stops firing at all
and leaves a dead entry. To check it by hand:

```bash
pip-audit --skip-editable -r runtime-requirements.txt --format json --output runtime-audit.json
python scripts/quality/accepted_advisories.py runtime-audit.json
```

Adding an entry means writing why the vulnerable path is not one this project enters. "No fix
exists" explains why upgrading is not the answer; it is not by itself an acceptance.

## Deferred work

- The FSM executes its reference model now. The engine state-vocabulary check activates when `PipelineState` is available. Testing engine stage transitions and rollback requires the runtime interface.
- The bootstrap and balanced scaffold checks use synthetic input populations and exercise the engine's resampling entry points. The Markov convergence case uses a synthetic chain with a known stationary distribution.
- The strategy defines the production decision table, RDKit-backed metamorphic checks, dynamic all-uses measurement, mutation runs and full-pipeline evaluation. These require the relevant engine entry points, model artefacts or milestone fixtures.
- Repository protection and reviewer assignment require repository administration. The SCM plan records the required settings and reviewer responsibilities.

## Verification

Python syntax was checked against the 3.10 grammar. Isolated execution passed the FSM structural checks and all 67 illegal event cases, 12 synthetic def-use cases and seven PR title examples. The workflow and issue-template YAML parsed. The workspace could not start the project's Python launcher or install a replacement through `uv`, so the full pytest suite, coverage gate and linters still need a runnable environment.

## Requests to the engine track

- Raise Pandera's lower bound to 0.24 if retaining the `pandera.pandas` import. The engine track widened the range to `>=0.22,<0.26`, which allows a compatible fresh install but still declares support for 0.22 and 0.23. The imported module was introduced in 0.24. [Pandera 0.24 documentation](https://pandera.readthedocs.io/en/v0.24.0/)
- Move RDKit into an optional chemistry extra. CI currently installs the declared package and removes RDKit from its test environment before `pytest -q`. Keep chemistry imports lazy so the test and contract paths remain importable in that environment.
- Replace Python 3.11-only `datetime.UTC` in `dse.utils.provenance` and any other core modules with a Python 3.10-compatible equivalent.
- Review the initial DFG findings for unused `cls` parameters in three Pydantic validators and probe-only RDKit imports in the chemistry modules. The configured dead-store gate treats those as local definitions. Use an explicit discard binding where the protocol permits it, or propose a narrower policy for framework parameters with a rationale.
- Validate request key lengths after trimming. Currently `" X "` becomes `"X"` and fails on a second validation. Empty and one-character normalised keys should be handled consistently. Update the recorded partitions and remove the strict expected-failure markers when fixed.
- Confirm the policy for missing toxic recall. `EvaluationResult.meets_targets` currently returns a pass for missing recall after the ROC-AUC gate, while its docstring and the proposal's safety acceptance criterion call for evidence of toxic-class recall.
- Publish `dse.pipeline.PipelineState` and the real transition entry point, including the exception contract for invalid events. Confirm the FR-07 unknown-trend and epidemiology cut-off semantics before wiring the decision-table cases to the indicator.
- Add `ruff.json`, `ruff.sarif`, `bandit.json` and `dfg.json` to the ignore policy if reports are routinely generated at the root.
