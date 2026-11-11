"""The construction section of the architecture benchmark (arch_bench.py).

The solve-and-extraction benchmark timed STRATA's repetition 0 with its module imports inside the
timed call, a constant 0.55-0.62 s that no other route paid. These tests pin
the harness change made before the quiet-window construction re-run: one untimed warm-up build per
route ahead of repetition 0, kept out of the timed records, and the machine
state recorded around every build. Builders are stubs; no solver is needed.
"""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from stoika.repo_root import repository_root  # noqa: E402
ROOT = repository_root(__file__)
sys.path.insert(0, str(ROOT / "scripts" / "strata" / "arch"))


@pytest.fixture
def bench(monkeypatch):
    import arch_bench as AB

    calls = []

    def stub(route):
        def build(reg):
            first = route not in {r for r, _ in calls}
            calls.append((route, first))
            # a once-per-process cost, as an in-function import is
            return object(), {"total_s": 1.0 if first else 0.1}
        return build

    monkeypatch.setattr(AB.LED, "may_launch", lambda: True)
    monkeypatch.setattr(AB.RT, "BUILDERS", {r: stub(r) for r in "GMSP"})
    return AB, calls


def test_every_route_is_warmed_before_repetition_0(bench):
    AB, calls = bench
    records = []
    AB.section_construction({}, "X", 3, records, routes=("G", "M", "S", "P"))
    assert [r for r, _ in calls[:4]] == ["G", "M", "S", "P"]
    assert all(first for _, first in calls[:4])
    warm = [x for x in records if x["kind"] == "construction_warmup"]
    timed = [x for x in records if x["kind"] == "construction"]
    assert [x["route"] for x in warm] == ["G", "M", "S", "P"]
    assert len(timed) == 3 * 4
    # the first-call cost lands in the warm-up, never in a timed repetition
    assert all(x["components_total_s"] == 1.0 for x in warm)
    assert all(x["components_total_s"] == 0.1 for x in timed)


def test_warmup_zero_reproduces_the_v2_harness(bench):
    AB, _ = bench
    records = []
    AB.section_construction({}, "X", 2, records, routes=("G", "S"),
                            warmup_builds=0)
    assert all(x["kind"] == "construction" for x in records)
    rep0 = {x["route"]: x["components_total_s"] for x in records if x["rep"] == 0}
    assert rep0 == {"G": 1.0, "S": 1.0}


def test_every_build_records_the_machine_around_it(bench):
    AB, _ = bench
    records = []
    AB.section_construction({}, "X", 2, records, routes=("G", "S"))
    for x in records:
        m = x["machine"]
        for k in ("load1_start", "load1_end", "load5_start", "load5_end",
                  "interval_s", "others_cpu_pct_total"):
            assert isinstance(m[k], float)
        assert isinstance(m["busiest_others"], list)


def test_busiest_others_ranks_by_cpu_in_the_interval_and_skips_itself():
    import arch_bench as AB

    tck = AB._CLK_TCK
    a = {"t": 0.0, "load": [1.0, 1.1, 1.2],
         "ticks": {1: ("me", 0), 2: ("idle", 50), 3: ("busy", 0),
                   4: ("half", 0)}}
    b = {"t": 2.0, "load": [1.5, 1.2, 1.2],
         "ticks": {1: ("me", 10 * tck), 2: ("idle", 50), 3: ("busy", 4 * tck),
                   4: ("half", tck), 5: ("new", 9 * tck)}}
    m = AB.machine_interval(a, b, own_pid=1)
    # a process absent at the start has no interval to measure
    assert [p["comm"] for p in m["busiest_others"]] == ["busy", "half"]
    assert [p["cpu_pct"] for p in m["busiest_others"]] == [200.0, 50.0]
    assert m["others_cpu_pct_total"] == pytest.approx(250.0)
    assert (m["load1_start"], m["load1_end"]) == (1.0, 1.5)


def test_a_live_snapshot_can_be_read():
    import arch_bench as AB

    m = AB.machine_interval(AB.machine_snapshot(), AB.machine_snapshot())
    assert m["interval_s"] > 0
    assert len(m["busiest_others"]) <= 5


# --- Garbage collection held out of the timed region ----------
#
# The quiet-window construction re-run found full collections, walking the registry the harness keeps
# alive, inside some timed builds. v4 freezes the heap after the registry
# loads and after the warm-up, collects just before every timed build (outside
# the clock), and records the collections that still start inside each build.


@pytest.fixture
def gc_events(monkeypatch):
    import gc

    import arch_bench as AB

    events = []
    monkeypatch.setattr(gc, "collect", lambda *a: events.append("collect"))
    monkeypatch.setattr(gc, "freeze", lambda: events.append("freeze"))

    def stub(route):
        def build(reg):
            events.append(route)
            return object(), {"total_s": 0.1}
        return build

    monkeypatch.setattr(AB.LED, "may_launch", lambda: True)
    monkeypatch.setattr(AB.RT, "BUILDERS", {r: stub(r) for r in "GMSP"})
    return AB, events


def test_a_full_collection_runs_before_every_timed_build(gc_events):
    AB, ev = gc_events
    records = []
    AB.section_construction({}, "X", 2, records, routes=("G", "S"))
    builds = [i for i, e in enumerate(ev) if e in "GS"]
    assert len(builds) == 2 + 2 * 2
    assert all(ev[i - 1] == "collect" for i in builds)
    # the heap is frozen once the warm-up is over, before repetition 0
    assert ev[builds[1] + 1:builds[2]] == ["collect", "freeze", "collect"]
    assert all(x["gc_control"] for x in records if x["kind"] == "construction")


def test_the_heap_is_frozen_after_the_registry_loads(gc_events, monkeypatch):
    AB, ev = gc_events
    monkeypatch.setattr(AB.REG, "registry_path", lambda c, p: f"{c}_{p}")
    monkeypatch.setattr(AB.REG, "load", lambda p: ev.append("load") or {"p": p})
    assert AB.load_registry("X", "lp") == {"p": "X_lp"}
    assert ev == ["load", "collect", "freeze"]


def test_settle_heap_really_moves_the_registry_out_of_the_collector():
    import gc

    import arch_bench as AB

    reg = {"rows": [[1.0, 2.0]]}
    try:
        AB.settle_heap()
        assert gc.get_freeze_count() > 0
        assert not any(o is reg for o in gc.get_objects())
    finally:
        gc.unfreeze()


def test_collections_inside_each_timed_build_are_recorded(monkeypatch):
    import gc

    import arch_bench as AB

    def build_G(reg):
        return object(), {"total_s": 0.1}

    def build_S(reg):
        gc.collect(2)               # a full collection inside the timed region
        return object(), {"total_s": 0.1}

    monkeypatch.setattr(AB.LED, "may_launch", lambda: True)
    monkeypatch.setattr(AB.RT, "BUILDERS", {"G": build_G, "S": build_S})
    monkeypatch.setattr(gc, "freeze", lambda: None)
    records = []
    AB.section_construction({}, "X", 2, records, routes=("G", "S"))
    timed = [x for x in records if x["kind"] == "construction"]
    # the collection run just BEFORE each build is not counted inside it
    assert all(x["gc_collections"] == [0, 0, 0] for x in timed
               if x["route"] == "G")
    assert all(x["gc_collections"][2] == 1 for x in timed if x["route"] == "S")
    assert AB._count_gc not in gc.callbacks


def test_gc_control_off_reproduces_the_v3_harness(gc_events, monkeypatch):
    AB, ev = gc_events
    records = []
    AB.section_construction({}, "X", 2, records, routes=("G", "S"),
                            gc_control=False)
    assert "collect" not in ev and "freeze" not in ev
    assert all("gc_collections" in x for x in records)
    assert not any(x["gc_control"] for x in records
                   if x["kind"] == "construction")
    monkeypatch.setattr(AB.REG, "registry_path", lambda c, p: p)
    monkeypatch.setattr(AB.REG, "load", lambda p: {})
    AB.load_registry("X", "lp", gc_control=False)
    assert ev == ["G", "S", "G", "S", "S", "G"]
