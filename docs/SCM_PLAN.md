# Software configuration management plan

Group 16 manages the malaria efficacy engine, its evaluation evidence and the artefacts used in the FYP demonstration. The milestone baseline is an annotated Git tag and a record that identifies the exact inputs and exported model reviewed by the supervisor.

## Configuration identification

| Configuration item | Identifier and version | Evidence at baseline |
| --- | --- | --- |
| Source, contracts and quality tooling | Git commit SHA for each build. Annotated `vMAJOR.MINOR.PATCH` tag for each baseline. | Tag, CI run and package version. The commit includes tests, workflow definitions and the project's tool configuration. |
| Disease, training and indicator configuration | Name disease configurations by stable disease key, for example `malaria_pf`. Identify run configuration by its repository path, Git SHA and SHA-256 of the resolved configuration. | Record the effective thresholds, split strategy and seeds with the run. Record any override in the PR and run metadata. |
| Raw and processed datasets | Stable `DatasetManifest.dataset_id` such as `malaria-pf-bioactivity-clean`. Use `YYYY.MM.DD` with an incrementing revision suffix for multiple snapshots on one day. Identify the exact content by `MANIFEST.json` and its SHA-256. | Source name, URL, upstream version, licence, retrieval time, dimensions and producing commit. Keep the data bytes in access-controlled artefact storage. |
| Trained models and preprocessing | Name models by disease, feature set and model family. Use an independent semantic model version. Identify the exported bundle by a SHA-256 manifest accompanying its `ModelCard`. | Model card, input dataset checksums, configuration checksum, seeds, feature list, split, metrics and producing commit. Keep model bytes in the artefact store. |
| Documentation and milestone evidence | Repository path and Git SHA for living documents. Milestone submission date or release tag for submitted copies. | Supervisor-reviewed report, test and security reports, CI links and audit sign-off under the same baseline tag. |

`DatasetManifest.sha256` identifies normalised table content when created by the engine's dataframe provenance utility. Use a separate file checksum to verify stored bytes when exporting or transferring a dataset. For models, record the bundle digest beside the model card and verify it before loading.

## Configuration control

| Branch | Purpose | Control |
| --- | --- | --- |
| `main` | Reviewed milestone and release line | Protect against direct pushes, deletion and force pushes. Require current PR approval and the checks below. The milestone owner tags the reviewed commit. |
| `develop` | Integration for the next baseline | Merge task branches through reviewed PRs. Run the same required checks before integration. Promote to `main` via a release PR. |
| `feat/*`, `fix/*` | Requirement or defect work from `develop` | Include an issue or requirement in the PR. Use `fix/*` from `main` for urgent baseline fixes and forward-port the fix to `develop`. |
| `exp/*` | Controlled experiments from a known baseline | Record the base revision, dataset checksum, effective configuration and seeds. Submit a PR with the retained change and evaluation evidence when promoting an experiment. |

Require one independent team reviewer. For changes to contract semantics, data provenance, split policy or model acceptance thresholds, require a reviewer from the affected track and approval from the milestone owner. Record supervisor sign-off on milestone PRs. Dismiss stale approvals when the diff changes and resolve review threads before merge.

Require `lint`, `security`, `test` and `dfg` for each of Python 3.10, 3.11 and 3.12, plus `conventional-title`. Register the exact check names after the workflows have run. Sonar and CodeQL supplement these checks where the service is enabled. A repository administrator applies branch protection and assigns the track reviewers.

Use [Conventional Commits 1.0.0](https://www.conventionalcommits.org/en/v1.0.0/) for PR titles and squash messages. Use `type(scope): summary` with an optional scope, for example `fix(cleaning): retain compounds at the lower weight bound`. Put `!` before the colon for a breaking title and describe the migration in the commit's `BREAKING CHANGE` footer. Under [Semantic Versioning 2.0.0](https://semver.org/spec/v2.0.0.html), increment PATCH for compatible corrections, MINOR for compatible capabilities and MAJOR for incompatible public changes after 1.0. During 0.x, review and document breaking changes before a new minor baseline.

## Configuration status accounting

| Record | Maintainer | Required content |
| --- | --- | --- |
| Issues and PRs | Change author and reviewer | Requirement or defect, track label (`engine` or `quality`), change type, affected baselines, status and linked evidence. Apply `release-blocker` to unresolved milestone failures. |
| `CHANGELOG` | Milestone owner | User-facing changes, compatibility or migration notes, linked PRs and artefact version changes under each release tag. |
| Model registry | Engine track | Candidate, approved and retired model versions. Record artefact URI, SHA-256, card URI, training inputs, holdout metrics, code revision and approval date. Retain previous approved records for rollback. |
| Milestone checklist | Quality track | Code tag, manifest and registry IDs, CI run, exceptions with owner and due date, and reviewer sign-off. |

## Configuration audit

| Audit | Verify before tagging each milestone | Evidence |
| --- | --- | --- |
| Functional | Run the required matrix. Exercise invalid requests, the complete lifecycle, startup prediction and export. Run the production decision-table cases against the recorded configuration. | CI run URL, requirement-to-test mapping and failed-case resolutions. |
| Functional | Repeat held-out scaffold evaluation from the recorded seeds. Verify zero cross-fold scaffold overlap, proposal metric targets or supervisor-approved revisions, and the paired chemistry-only comparison. | Fold membership, metric report, ablation results and model card. |
| Physical | Resolve the tag to its reviewed SHA. Recompute dataset and bundle checksums. Compare actual schemas and dimensions with the dataset manifests. | Git SHA, manifest validation and checksum log. |
| Physical | Load the archived model and preprocessing on a fresh environment, verify versions and one known prediction, and reconcile artefact paths and licences with the registry and submission package. | Fresh-environment smoke log, registry snapshot, licences and signed checklist. |
