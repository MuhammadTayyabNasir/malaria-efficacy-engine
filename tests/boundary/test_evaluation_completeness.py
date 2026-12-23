"""A skipped protocol must be impossible to report as an absence.

``Evaluation.scores`` is a plain mapping.  A caller that loops over it to build a
results table omits whatever was skipped, and the table that comes out is simply
shorter -- there is no row saying a protocol was attempted and could not be scored.
That is how an infeasible grouping becomes invisible: not by being reported wrongly,
but by not being reported at all.

These tests pin the guard that closes it, and the first one exists to show what is
being guarded against rather than to check the guard itself.
"""

from __future__ import annotations

import pytest

from dse.pipeline.runner import Evaluation, IncompleteEvaluationError, ModelScore


def _score(model: str, auroc: float = 0.8) -> ModelScore:
    return ModelScore(model=model, metrics={"auroc": auroc}, thresholds={}, intervals={})


def _evaluation(
    *, scored: tuple[str, ...] = ("scaffold",), skipped: dict[str, str] | None = None
) -> Evaluation:
    skipped = skipped or {}
    roles = dict.fromkeys((*scored, *skipped), "reported")
    return Evaluation(
        roles=roles,  # type: ignore[arg-type]
        scores={(None, protocol): [_score("lightgbm")] for protocol in scored},
        skipped={(None, protocol): why for protocol, why in skipped.items()},
    )


def test_iterating_scores_alone_hides_a_skipped_protocol() -> None:
    """The defect itself: the published table is short and says nothing about why."""
    evaluation = _evaluation(
        scored=("scaffold", "random"),
        skipped={"assay_group": "Largest group holds 77.5% of rows; cannot be partitioned."},
    )

    published = {protocol for _regime, protocol in evaluation.scores}

    assert len(published) == 2
    assert "assay_group" not in published
    # It was configured and attempted, and the table gives a reader no way to tell.
    assert "assay_group" in evaluation.roles


def test_a_whole_evaluation_is_complete_and_passes() -> None:
    evaluation = _evaluation(scored=("scaffold", "random"))

    assert evaluation.complete is True
    evaluation.require_complete()


def test_a_skip_makes_the_evaluation_incomplete() -> None:
    evaluation = _evaluation(skipped={"assay_group": "cannot be partitioned"})

    assert evaluation.complete is False


def test_require_complete_names_the_protocol_and_the_reason() -> None:
    evaluation = _evaluation(
        skipped={"assay_group": "Largest group holds 77.5% of rows; cannot be partitioned."}
    )

    with pytest.raises(IncompleteEvaluationError) as raised:
        evaluation.require_complete()

    message = str(raised.value)
    assert "assay_group" in message
    assert "77.5%" in message, "the reason must survive, not just the name"
    assert "1 of 2" in message, "the reader needs the scale of what is missing"


def test_an_acknowledged_skip_is_allowed_through() -> None:
    """An infeasible grouping is often the correct answer -- but it must be stated."""
    evaluation = _evaluation(skipped={"assay_group": "cannot be partitioned"})

    evaluation.require_complete(allow=[(None, "assay_group")])


def test_acknowledging_one_skip_does_not_excuse_another() -> None:
    evaluation = _evaluation(
        skipped={
            "assay_group": "cannot be partitioned",
            "scaffold_assay_group": "empty fold",
        }
    )

    with pytest.raises(IncompleteEvaluationError) as raised:
        evaluation.require_complete(allow=[(None, "assay_group")])

    message = str(raised.value)
    assert "scaffold_assay_group" in message
    assert "assay_group: cannot be partitioned" not in message, "the allowed one is not reported"


def test_a_regime_is_part_of_the_identity_of_a_skip() -> None:
    """Allowing a skip in one regime must not allow the same protocol in another."""
    evaluation = Evaluation(
        roles={"assay_group": "reported"},  # type: ignore[arg-type]
        scores={},
        skipped={
            ("curated", "assay_group"): "cannot be partitioned",
            ("screen", "assay_group"): "four assays form one component",
        },
    )

    with pytest.raises(IncompleteEvaluationError) as raised:
        evaluation.require_complete(allow=[("curated", "assay_group")])

    assert "screen/assay_group" in str(raised.value)


def test_summary_carries_the_skips_beside_the_scores() -> None:
    evaluation = _evaluation(
        scored=("scaffold",),
        skipped={"assay_group": "cannot be partitioned"},
    )

    summary = evaluation.summary()

    assert summary["scored"] == {"all/scaffold": ["lightgbm"]}
    assert summary["skipped"] == {"all/assay_group": "cannot be partitioned"}
    assert summary["complete"] is False


def test_summary_of_a_whole_evaluation_still_reports_the_empty_skips() -> None:
    """An empty ``skipped`` is a claim that nothing was skipped, so it must be present."""
    summary = _evaluation(scored=("scaffold",)).summary()

    assert summary["skipped"] == {}
    assert summary["complete"] is True
