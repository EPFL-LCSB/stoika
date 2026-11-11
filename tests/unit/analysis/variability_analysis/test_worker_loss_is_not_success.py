"""A VVA run in which the workers die must not report a finished analysis.

This is the failure that motivated the guard. A profiling harness was launched
through stdin, so every spawned worker raised ``FileNotFoundError: <stdin>``
while trying to re-import ``__main__``. All sixteen died. The run nevertheless
logged ``2334/2334 tasks`` and returned a full-shape result: the streaming
loop counted each dead task as *completed*, and the caller filled every absent
variable with ``[None, None]``. Total worker loss was therefore indistinguishable
from a model whose every reaction happens to be unmeasurable -- and three
digits of "speedup" were read off the wreckage before anyone noticed.
"""

from __future__ import annotations

import concurrent.futures

import pytest

from stoika.analysis.variability_analysis import core


class _DeadFuture:
    """A future whose task never produced a value."""

    def __init__(self, exc: BaseException) -> None:
        self._exc = exc

    def result(self):
        raise self._exc


class _LiveFuture:
    def __init__(self, payload) -> None:
        self._payload = payload

    def result(self):
        return self._payload


class _FakeExecutor:
    """Stands in for the spawn pool; hands back futures we choose."""

    def __init__(self, futures) -> None:
        self._futures = futures

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def submit(self, *task):
        return self._futures.pop(0)

    def shutdown(self, **kwargs):
        pass


@pytest.fixture
def _patched(monkeypatch):
    """Route the loop through our executor and make as_completed order-stable."""

    def _install(futures):
        monkeypatch.setattr(core, "_spawn_executor",
                            lambda **kwargs: _FakeExecutor(list(futures)))
        monkeypatch.setattr(concurrent.futures, "as_completed",
                            lambda fs: list(fs))

    return _install


def test_total_worker_loss_raises_instead_of_returning_an_empty_result(_patched):
    boom = FileNotFoundError("<stdin>")
    _patched([_DeadFuture(boom), _DeadFuture(boom)])

    with pytest.raises(RuntimeError, match="every one of the 2 VVA tasks failed"):
        core._stream_vva_results([("R1", "minmax", "m.json", "gurobi", {}),
                                  ("R2", "minmax", "m.json", "gurobi", {})],
                                 num_processes=2)


def test_partial_loss_keeps_the_survivors_and_does_not_raise(_patched):
    _patched([_LiveFuture(("R1", "minmax", (0.0, 10.0), 0.01)),
              _DeadFuture(RuntimeError("worker vanished"))])

    out = core._stream_vva_results([("R1", "minmax", "m.json", "gurobi", {}),
                                    ("R2", "minmax", "m.json", "gurobi", {})],
                                   num_processes=2)

    assert out["R1"] == [0.0, 10.0]
    assert "R2" not in out          # absent, so the caller writes [None, None]


def test_a_healthy_run_is_untouched(_patched):
    _patched([_LiveFuture(("R1", "minmax", (-5.0, 5.0), 0.01)),
              _LiveFuture(("R2", "minmax", (0.0, 1.0), 0.01))])

    out = core._stream_vva_results([("R1", "minmax", "m.json", "gurobi", {}),
                                    ("R2", "minmax", "m.json", "gurobi", {})],
                                   num_processes=2)

    assert out == {"R1": [-5.0, 5.0], "R2": [0.0, 1.0]}
