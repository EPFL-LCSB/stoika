"""No ``try``/``except``/``pass`` may sit over a constraint-emission call.

``persistent_scan_worker._add_per_probe_activity_witness`` called
``GurobiInterface.add_constraint`` without its required ``ub``, so every call
raised ``TypeError`` — and a bare ``except Exception: pass`` around each one
swallowed it. The witness layer was inert from ``55443c88`` (2026-05-07) to
2026-08-09 and nothing said so. Fifteen months of MiN probe classifications were
made with no activity witness at any ε.

The missing argument is one defect. The swallow is the other, and the swallow is
the one that generalises: a call that emits or removes a row changes the
feasible set, so a failure means the solver is answering a different problem
than the caller described. This walks the AST of ``src/stoika`` and fails on
any ``try`` whose body calls such a function and whose handler neither logs nor
re-raises.

``utils.emission_guard`` exists so the fix is one call rather than a hand-rolled
handler at each site.
"""

from __future__ import annotations

import ast
from pathlib import Path

SRC = Path(__file__).resolve().parents[3] / "src" / "stoika"

#: Functions whose failure changes the emitted constraint matrix. Variable
#: creation is deliberately NOT here: ``add_variable`` / ``addVar`` failures
#: surface immediately as a missing name in the next constraint, and the one
#: place that guards ``addVar`` is a Gurobi licence probe that returns the
#: error in its result dict rather than dropping it.
EMISSION_CALLS = frozenset(
    {
        "add_constraint",
        "add_constraints",
        "remove_constraint",
        "update_constraint",
        "set_constraint_bounds",
        "add_indicator_constraint",
        "addConstr",
        "addLConstr",
        "addQConstr",
        "addGenConstrIndicator",
        "chgCoeff",
    }
)

LOGGING_METHODS = frozenset(
    {"debug", "info", "warning", "warn", "error", "exception", "critical", "log"}
)

#: The guard's own implementation: one ``try``/``except`` that reports.
ALLOWED = {SRC / "utils" / "emission_guard.py"}


def _called_names(nodes: list[ast.stmt]) -> set[str]:
    names: set[str] = set()
    for node in nodes:
        for child in ast.walk(node):
            if isinstance(child, ast.Call):
                fn = child.func
                if isinstance(fn, ast.Attribute):
                    names.add(fn.attr)
                elif isinstance(fn, ast.Name):
                    names.add(fn.id)
    return names


GUARD_CALLS = frozenset(
    {"report_emission_failure", "remove_constraint_or_report"}
)


def _reporting_helpers(tree: ast.Module) -> set[str]:
    """Module-level functions that themselves log or hand off to the guard.

    A handler is allowed to delegate — ``persistent_scan_worker`` routes its two
    witness sites through ``_warn_witness_emission_failed``, which adds the
    context that makes the log useful. Delegation is only acceptable if the
    delegate reports, so this resolves one level rather than allow-listing a
    name, which would let an empty function satisfy the guard.
    """
    reporting: set[str] = set()
    for node in tree.body:
        if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        for child in ast.walk(node):
            if isinstance(child, ast.Call):
                fn = child.func
                name = (
                    fn.attr
                    if isinstance(fn, ast.Attribute)
                    else fn.id
                    if isinstance(fn, ast.Name)
                    else None
                )
                if name in LOGGING_METHODS or name in GUARD_CALLS:
                    reporting.add(node.name)
                    break
    return reporting


def _handler_reports(handler: ast.ExceptHandler, delegates: set[str] = frozenset()) -> bool:
    """True when the handler logs, re-raises, or hands off to something that does."""
    for stmt in handler.body:
        for child in ast.walk(stmt):
            if isinstance(child, ast.Raise):
                return True
            if isinstance(child, ast.Call):
                fn = child.func
                name = (
                    fn.attr
                    if isinstance(fn, ast.Attribute)
                    else fn.id
                    if isinstance(fn, ast.Name)
                    else None
                )
                if name in LOGGING_METHODS or name in GUARD_CALLS:
                    return True
                if name in delegates:
                    return True
    return False


#: Directories under ``src/`` that this check does not walk.
#:
#: ``OLD_tree`` is a retired pre-rewrite tree kept on developer machines and
#: EXCLUDED FROM GIT (``.gitignore:141``, 0 files tracked, 18 on disk). It does
#: not import, is not shipped, and one of its files has not parsed since
#: 2025-10-14. Walking it made this test's result depend on which worktree it
#: ran in: a fresh ``git worktree`` has no gitignored files, so the same commit
#: passed there and died here on a ``SyntaxError`` in code that is not part of
#: the package. A test whose verdict changes with the checkout is worse than no
#: test.
#:
#: This does not weaken the check. Its subject is new silent swallows in shipped
#: code; a directory git does not carry cannot contain one.
SKIPPED_DIRS: frozenset[str] = frozenset({"OLD_tree"})


def _offenders() -> list[str]:
    found: list[str] = []
    for path in sorted(SRC.rglob("*.py")):
        if path in ALLOWED:
            continue
        if SKIPPED_DIRS.intersection(path.parts):
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        delegates = _reporting_helpers(tree)
        for node in ast.walk(tree):
            if not isinstance(node, ast.Try):
                continue
            hit = sorted(_called_names(node.body) & EMISSION_CALLS)
            if not hit:
                continue
            for handler in node.handlers:
                if _handler_reports(handler, delegates):
                    continue
                exc = ast.unparse(handler.type) if handler.type else "bare except"
                found.append(
                    f"{path.relative_to(SRC.parent.parent)}:{handler.lineno} "
                    f"'except {exc}' swallows a failure of {', '.join(hit)}"
                )
    return found


def test_no_emission_failure_is_swallowed_silently() -> None:
    offenders = _offenders()
    assert not offenders, (
        "A constraint-emission failure is being swallowed without a log or a "
        "re-raise. Route it through stoika.utils.emission_guard "
        "(remove_constraint_or_report / report_emission_failure) instead:\n  "
        + "\n  ".join(offenders)
    )


def test_removal_failure_is_logged_at_error_and_counted(caplog) -> None:
    """The guard must actually report, not just exist."""
    import logging

    from stoika.utils.emission_guard import (
        emission_failure_summary,
        remove_constraint_or_report,
        reset_emission_failures,
    )

    class _Broken:
        def remove_constraint(self, name: str) -> None:
            raise RuntimeError(f"gurobi says no: {name}")

    reset_emission_failures()
    try:
        with caplog.at_level(logging.ERROR):
            assert remove_constraint_or_report(_Broken(), "PIN_NU_X") is False
            assert remove_constraint_or_report(_Broken(), "PIN_NU_Y") is False
        assert emission_failure_summary() == {"remove_constraint/RuntimeError": 2}
        errors = [r for r in caplog.records if r.levelno >= logging.ERROR]
        # First failure logged in full; the rest counted, not repeated.
        assert len(errors) == 1
        assert "gurobi says no: PIN_NU_X" in errors[0].getMessage()
        assert "RuntimeError" in errors[0].getMessage()
    finally:
        reset_emission_failures()


def test_a_successful_removal_records_nothing() -> None:
    from stoika.utils.emission_guard import (
        emission_failure_summary,
        remove_constraint_or_report,
        reset_emission_failures,
    )

    class _Fine:
        def __init__(self) -> None:
            self.removed: list[str] = []

        def remove_constraint(self, name: str) -> None:
            self.removed.append(name)

    reset_emission_failures()
    try:
        solver = _Fine()
        assert remove_constraint_or_report(solver, "PIN_NU_X") is True
        assert solver.removed == ["PIN_NU_X"]
        assert emission_failure_summary() == {}
    finally:
        reset_emission_failures()


def test_the_scan_itself_can_see_a_planted_offender(tmp_path: Path) -> None:
    """The guard has to be able to fail, or it guards nothing."""
    planted = tmp_path / "planted.py"
    planted.write_text(
        "def f(solver, name):\n"
        "    try:\n"
        "        solver.add_constraint(name=name, expression_map={}, lb=0.0)\n"
        "    except Exception:\n"
        "        pass\n",
        encoding="utf-8",
    )
    tree = ast.parse(planted.read_text(encoding="utf-8"))
    tries = [n for n in ast.walk(tree) if isinstance(n, ast.Try)]
    assert len(tries) == 1
    assert _called_names(tries[0].body) & EMISSION_CALLS == {"add_constraint"}
    assert not _handler_reports(tries[0].handlers[0])
