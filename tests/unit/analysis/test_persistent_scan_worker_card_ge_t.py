"""
Regression test for the Phase 1-REFINE ``feasibility_first`` strategy's
``CARD_GE_T`` cardinality-threshold constraint.

Background
----------
The 2026-05-10/11 worker 1 investigation traced a ~11-hour Phase 1-REFINE
stall to a positional-argument bug at
``persistent_scan_worker.py:3148-3169``: the ``feasibility_first`` strategy
called ``solver.add_constraint(name="CARD_GE_T", expression_map={...},
lb=T - 0.5, update_problem=True)`` — missing the ``ub`` keyword
argument that ``GurobiInterface.add_constraint`` (`gurobi_interface.py:
363-371`) requires. Python raised ``TypeError``, the surrounding
``try`` swallowed it, the worker logged a ``WARNING`` and silently fell
back to the much-slower ``proof_first`` mode, turning a 20-40 min refine
pass into an ~11-hour stall at 0.01 rxn/s.

The fix (v8 2026-05-11) is the one-line addition ``ub=float("inf")``,
which routes the call through ``add_constraint``'s ``elif lb >
-float("inf"):`` branch (``gurobi_interface.py:389``) to produce the
intended single-sided ``Σ NU ≥ T`` constraint.

This test suite guards against regression of:

1. ``GurobiInterface.add_constraint``'s signature — ensures both ``lb``
   and ``ub`` remain required (non-keyword-only-with-default) parameters.
   If a future refactor makes them optional, the silent-fallback class of
   bugs becomes possible again.

2. The Phase 1-REFINE call site — ensures the source of
   ``persistent_scan_worker.py`` still contains an ``add_constraint`` call to
   ``name="CARD_GE_T"`` that passes BOTH ``lb=`` AND ``ub=``. Source-
   level grep is intentional: a behavioural unit test would require
   spinning up a Gurobi solver in-process (expensive + license-gated),
   which we want to keep out of the unit tier.

3. The runtime behaviour — ensures a ``GurobiInterface``-shaped mock
   accepts the corrected call shape without raising ``TypeError``, and
   rejects the buggy shape with a ``TypeError`` (the original failure
   mode).
"""

from __future__ import annotations

import inspect
from pathlib import Path
import re
from unittest.mock import MagicMock

import pytest


def _read_persistent_scan_worker_source() -> str:
    """Read the persistent_scan_worker.py source as text for grep-style assertions."""
    # The package as Python finds it: src/ in a checkout, site-packages in an
    # installed copy without src/.
    import importlib.util

    package = Path(importlib.util.find_spec("stoika").submodule_search_locations[0])
    return (package / "analysis" / "persistent_scan_worker.py").read_text(encoding="utf-8")


class TestGurobiInterfaceAddConstraintSignature:
    """
    Pin ``GurobiInterface.add_constraint``'s signature so a future
    refactor cannot silently re-open the FU=-1-class fallback pathway.
    """

    def test_lb_and_ub_are_both_required_positional_parameters(self) -> None:
        """
        ``add_constraint`` must keep ``lb`` and ``ub`` as required
        (i.e., no default value) positional-or-keyword parameters. If
        either ever defaults to ``+/-inf`` or ``None``, callers can omit
        the argument and the strategy-fallback bug class becomes
        possible again on any solver backend that does the same.
        """
        from stoika.solvers.gurobi_interface import GurobiInterface

        sig = inspect.signature(GurobiInterface.add_constraint)
        params = sig.parameters

        assert "lb" in params, "GurobiInterface.add_constraint must declare lb"
        assert "ub" in params, "GurobiInterface.add_constraint must declare ub"
        # Both must be REQUIRED (no default) — this is the essential
        # invariant that, when violated by a caller, triggered the
        # ~11-hour Phase 1-REFINE stall on 2026-05-11.
        assert params["lb"].default is inspect.Parameter.empty, (
            "lb must remain a required parameter (no default value); "
            "any default value re-opens the silent-fallback bug class."
        )
        assert params["ub"].default is inspect.Parameter.empty, (
            "ub must remain a required parameter (no default value); "
            "any default value re-opens the silent-fallback bug class."
        )
        # Both should be POSITIONAL_OR_KEYWORD (the default kind); kwd-
        # only is also acceptable but POSITIONAL_OR_KEYWORD is what the
        # current call sites assume.
        for name in ("lb", "ub"):
            assert params[name].kind in (
                inspect.Parameter.POSITIONAL_OR_KEYWORD,
                inspect.Parameter.KEYWORD_ONLY,
            )


class TestCardGeTCallSite:
    """
    Source-level regression: the ``feasibility_first`` call site in
    ``persistent_scan_worker.py`` must pass both ``lb=`` and ``ub=`` to
    ``add_constraint`` on the ``CARD_GE_T`` constraint.
    """

    def test_card_ge_t_call_passes_both_lb_and_ub(self) -> None:
        src = _read_persistent_scan_worker_source()

        # Find the add_constraint call that names CARD_GE_T. Tolerate
        # whitespace variation; the call spans multiple lines so use
        # DOTALL-style across-line matching with a non-greedy boundary.
        pattern = re.compile(
            r"solver\.add_constraint\(\s*"
            r"name=\"CARD_GE_T\".*?"
            r"\)",
            re.DOTALL,
        )
        match = pattern.search(src)
        assert match is not None, (
            'Could not locate solver.add_constraint(name="CARD_GE_T", ...) '
            "in persistent_scan_worker.py — has the call site moved or been "
            "renamed?"
        )
        call_text = match.group(0)
        # Both lb= and ub= must appear inside the call.
        assert "lb=" in call_text, (
            "CARD_GE_T add_constraint call is missing lb= argument."
        )
        assert "ub=" in call_text, (
            "CARD_GE_T add_constraint call is missing ub= argument — "
            "this is the exact bug fixed on 2026-05-11; absence causes "
            "TypeError -> silent fallback to proof_first -> ~11-hour "
            "Phase 1-REFINE stall."
        )
        # Specifically verify the fix's chosen ub value (or at least a
        # very-large-upper-bound idiom).
        assert any(
            tok in call_text
            for tok in ('ub=float("inf")', "ub=float('inf')", "ub=math.inf")
        ), (
            "CARD_GE_T ub= should be +inf (single-sided ≥ semantics). "
            "If a finite ub is intended, the constraint becomes ranged "
            "and may change Phase 1-REFINE semantics."
        )


class TestCardGeTRuntimeShape:
    """
    Mock-based check that the corrected call shape is accepted and
    the buggy shape is rejected by a ``GurobiInterface``-compatible
    callable.
    """

    @staticmethod
    def _make_signature_matching_callable() -> MagicMock:
        """
        Return a MagicMock whose ``add_constraint`` enforces the same
        signature as the real ``GurobiInterface.add_constraint``.
        """
        from stoika.solvers.gurobi_interface import GurobiInterface

        real_sig = inspect.signature(GurobiInterface.add_constraint)

        captured_calls: list[dict[str, object]] = []

        def add_constraint_mock(*args: object, **kwargs: object) -> object:
            # Bind args against the REAL signature (less the ``self``
            # parameter) so a missing-required-arg call raises TypeError
            # in the same way Python would on the real interface.
            params_no_self = [p for n, p in real_sig.parameters.items() if n != "self"]
            shim_sig = real_sig.replace(parameters=params_no_self)
            bound = shim_sig.bind(*args, **kwargs)
            bound.apply_defaults()
            captured_calls.append(dict(bound.arguments))
            return MagicMock(name="constraint")

        mock = MagicMock()
        mock.add_constraint.side_effect = add_constraint_mock
        mock._captured_calls = captured_calls  # type: ignore[attr-defined]
        return mock

    def test_corrected_call_with_ub_inf_succeeds(self) -> None:
        """The fix shape — both lb and ub passed — binds cleanly."""
        solver = self._make_signature_matching_callable()
        # Mirror the production variable name semantically while
        # satisfying Ruff's N806 lowercase-variable rule. The production
        # code at persistent_scan_worker.py uses `T` (cardinality threshold).
        card_threshold = 832.0
        nu_witness = ["R1", "R2", "R3"]

        # This is the exact shape used in persistent_scan_worker.py at the
        # CARD_GE_T call site post-fix.
        solver.add_constraint(
            name="CARD_GE_T",
            expression_map={f"NU_{k}": 1.0 for k in nu_witness},
            lb=card_threshold - 0.5,
            ub=float("inf"),
            update_problem=True,
        )

        assert len(solver._captured_calls) == 1
        call = solver._captured_calls[0]
        assert call["name"] == "CARD_GE_T"
        assert call["lb"] == pytest.approx(card_threshold - 0.5)
        assert call["ub"] == float("inf")
        assert call["update_problem"] is True

    def test_buggy_call_without_ub_raises_typeerror(self) -> None:
        """
        The pre-fix shape — lb passed, ub omitted — raises
        ``TypeError``. This was the originally-swallowed failure mode.
        """
        solver = self._make_signature_matching_callable()
        card_threshold = 832.0
        nu_witness = ["R1", "R2", "R3"]

        with pytest.raises(TypeError, match=r"\bub\b"):
            solver.add_constraint(
                name="CARD_GE_T",
                expression_map={f"NU_{k}": 1.0 for k in nu_witness},
                lb=card_threshold - 0.5,
                update_problem=True,
            )
