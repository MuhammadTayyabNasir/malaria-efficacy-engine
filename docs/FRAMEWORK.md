# How the framework is built

*Written 18 December 2026, after the supervisor asked for a framework rather than a
malaria predictor. This describes what exists in `src/dse/`, not what is planned.*

> **Scope, clarified 23 December 2026.** This document describes the **chemistry pipeline**
> — Layer 1 — and the plugin machinery around it. That is where the framework property is
> machine-checked, and it is not the whole framework: Layers 2, 3 and 4 are not
> plugin-shaped in the same way, and the framework's actual answer comes out of Layer 4,
> not out of this pipeline. All ten plugins registered below are Layer 1 plugins.
> [`ARCHITECTURE_LAYERS.md`](ARCHITECTURE_LAYERS.md) describes the four layers, says which
> three of them join, and states what each layer's output is allowed to mean.
>
> **[`SCOPE.md`](SCOPE.md) is the load-bearing statement of what this framework covers and
> what it does not**, with a measured count behind each claim. Read it before quoting this
> document's framework property anywhere outside it.

## The idea in one paragraph

A **study** is a question of the form *"for organism X, using data source Y, which
molecules work?"* The framework knows how to answer that question in general. A study
says which organism, which source, which threshold. Malaria is one study. **Layer 1's
orchestration engine — `src/dse/pipeline/` — contains no malaria.** The rest of `src/dse/`
does: 15 of its 41 files, 153 occurrences, counted in [`SCOPE.md`](SCOPE.md) §1. The
sentence here read "The engine contains no malaria" until 31 December 2026, which was true
of the four files the test covers and not of the package the reader would take it for.

## The proof that it is a framework

Two things, and both are machine-checked rather than asserted.

**1. The engine contains no disease.** `tests/boundary/test_pipeline_config.py` greps
every file under `src/dse/pipeline/` for `falciparum`, `Potency`, `pchembl` and the
literal `6.0`, and fails the build on any hit. Current count: **zero**. The test's
failure message tells whoever trips it to move the value into a study instead.

**2. The malaria study is 66 lines of settings.** `src/dse/studies/malaria_falciparum.py`
is a single `StudyConfig.model_validate({...})` call. It contains no `def`, no `if`, no
`for`. Everything that makes the project *about malaria* — the organism string, the
activity threshold of 6.0, the four screening assay IDs, the unit list — is data in that
file. Swap the file, get a different disease.

## The five pieces

```
                    studies/malaria_falciparum.py      ← 66 lines of settings. Swap me.
                                 │
                                 ▼
  pipeline/config.py     StudyConfig: validates everything before any work starts
                                 │
                                 ▼
  pipeline/runner.py     Pipeline: ingest → clean → featurise → split → train → evaluate
                                 │
                                 ▼
  pipeline/registry.py   name → implementation, for 5 kinds of plugin
                                 │
                                 ▼
          ingest/  features/  splits/  eval/   ← the existing, tested work
```

### `config.py` — fail before the expensive part

`StudyConfig` is a Pydantic model. Everything is validated at construction: split
fractions must sum to one, a plugin name must be registered, an unknown metric is
rejected, `inf` in a parameter is refused because the config must survive a JSON
round-trip.

This exists because of a specific scar. A Kaggle run died **nineteen minutes in** on a
split-fractions tuple of the wrong length. Nineteen minutes of compute to learn about a
typo. Now that failure happens in milliseconds, before anything is downloaded.

The whole config serialises to JSON and back unchanged, so **a study is a file**, and a
run is reproducible from that file alone.

### `registry.py` — adding a plugin without touching the engine

Five namespaces: `source`, `featuriser`, `splitter`, `model`, `metric`. Registration is
a decorator:

```python
@register_model("xgboost")
def _xgboost(params): ...
```

Three deliberate properties:

- **An unknown name lists the known ones.** A bare `KeyError` wastes a person's
  afternoon.
- **Registering a name twice raises.** A silent overwrite means two plugins fight and
  the winner depends on import order — the worst kind of bug, because it moves.
- **Heavy dependencies load lazily.** Plugins are factory functions, not imported
  classes. CI runs the whole suite once with RDKit uninstalled, and the registry still
  imports.

### `runner.py` — six stages, resumable

`STAGES = ("ingest", "clean", "featurise", "split", "train", "evaluate")`.

Each stage's output is **cached against a hash of the config slice that produced it**.
Change a model, and ingest/clean/featurise are read from disk rather than recomputed.
This matters concretely: featurisation of this dataset takes about **40 minutes**, and
before caching, every model experiment paid that cost again. The phase-3 Kaggle run
finished in 2.47 hours against my own 6–8.5 hour estimate, and caching is why.

`StudyResult` records, per stage, what ran, how long it took, rows in and out, and the
config hash. This project has already had to **retract numbers it could not
reconstruct**; provenance is not decoration here.

### The guard that cannot be argued with

`Evaluation.rank()` refuses to rank models on a protocol whose role is not `reported`:

```python
if self.roles[protocol] != "reported":
    raise ValueError(f"Ranking requires a reported protocol. {protocol!r} is {...!r}")
```

`docs/EVALUATION_PROTOCOL.md` says random splits are a leakage reference and must never
be quoted as a result. That document can be ignored. **This line cannot.** Asking the
framework which model won on the random split raises an exception.

This is the single most defensible thing in the codebase, because it is the rule most
papers in this field break, and here it is impossible to break by accident.

## Adding a second disease

Four steps, none of which touch `src/dse/pipeline/`:

1. Write `src/dse/studies/<name>.py` — a `StudyConfig` with the new organism, threshold
   and unit conventions.
2. If the data comes from somewhere new, `@register_source("<name>")`.
3. If it needs a different molecule representation, `@register_featuriser(...)`.
4. Run it.

**If step 1 alone is enough, the Layer 1 framework claim is proven.** If any step requires
editing the engine, the seam was in the wrong place and that is worth knowing — a
negative result here is still a result, and is more honest than quietly widening a
plugin interface until it fits.

*Qualified 31 December 2026: this read "the framework claim is proven".* Step 1 **was**
enough — `src/dse/studies/tuberculosis.py` (commit `74359d6`) needed no new field, no new
plugin and no widened interface. What that proves is bounded by what the four steps touch,
which is Layer 1. They produce no knowledge base, no marker frequency and no decision, and
there is no `artifacts/tuberculosis/`. The four-layer framework claim is **not** proven by
this route and is not proven by any other yet. [`SCOPE.md`](SCOPE.md) §2.

## What is deliberately not here yet

`src/dse/explain/` is an **empty stub**. There is no applicability domain, no
per-prediction uncertainty, and no interface. These are not oversights; they are the
next phases, and `docs/ROADMAP.md` says when and why.

Nor is Layer 3 reachable from here. `ingest/who_gho.py` and `ingest/environment.py` are
built and tested but registered with nothing, so no `StudyConfig` can name them — a grep
for either module under `src/dse/pipeline/` returns nothing. That is the largest piece of
unfinished work in the project, and `ARCHITECTURE_LAYERS.md` §5 lists it with the rest.
