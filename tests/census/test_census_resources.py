"""A parent process is not a worker: prove the concurrency test can tell."""

from __future__ import annotations

import json
from pathlib import Path
import sys

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts" / "census"))

from census_resources import classify, concurrency, read_trace  # noqa: E402


def _r(pid, t0, w):
    return {"pid": pid, "t_start_unix": t0, "wall_sec": w}


def test_sequential_solves_in_two_processes_are_one_productive_worker():
    """The parent solves, hands off, the child solves: never simultaneous."""
    recs = [_r("100", 0.0, 1.0), _r("200", 1.5, 1.0), _r("200", 3.0, 1.0)]
    c = concurrency(recs)
    assert c["productive_workers"] == 1
    assert c["cross_pid_overlap_sec"] == 0.0
    assert c["overlapping_pid_pairs"] == []


def test_genuinely_simultaneous_solves_are_detected():
    recs = [_r("100", 0.0, 5.0), _r("200", 1.0, 5.0)]
    c = concurrency(recs)
    assert c["productive_workers"] == 2
    assert c["cross_pid_overlap_sec"] > 3.9
    assert c["overlapping_pid_pairs"] == ["100|200"]


def test_four_way_concurrency_is_counted():
    recs = [_r(str(100 + i), 0.0, 2.0) for i in range(4)]
    assert concurrency(recs)["productive_workers"] == 4


def test_no_timed_solves_is_reported_not_guessed():
    c = concurrency([])
    assert c["productive_workers"] == 0
    assert "no timed solves" in c["concurrency_basis"]


def test_classify_calls_parent_plus_child_a_serial_match():
    trace = {"productive_workers": 1, "n_pids": 2, "cross_pid_overlap_sec": 0.0}
    v = classify(trace, {"threads_per_worker_logged": [1]}, "serial_one_thread")
    assert v["actual_stratum"] == "serial_one_worker"
    assert v["matched"] is True


def test_classify_refuses_a_serial_claim_with_real_overlap():
    trace = {"productive_workers": 3, "n_pids": 3, "cross_pid_overlap_sec": 4.2}
    v = classify(trace, {"threads_per_worker_logged": [1]}, "serial_one_thread")
    assert v["actual_stratum"] == "multi_worker"
    assert v["matched"] is False


def test_classify_flags_multi_thread_single_worker():
    trace = {"productive_workers": 1, "n_pids": 1, "cross_pid_overlap_sec": 0.0}
    v = classify(trace, {"threads_per_worker_logged": [4]}, "serial_one_thread")
    assert v["actual_stratum"] == "one_worker_multi_thread"
    assert v["matched"] is False


def test_event_ids_are_unique_per_call_and_stable(tmp_path):
    d = tmp_path / "arm"
    d.mkdir()
    f = d / "milp_trace_4242.jsonl"
    f.write_text(
        "\n".join(
            json.dumps({"t_start_unix": 10.0 + i, "wall_sec": 0.5, "status": "optimal"})
            for i in range(3)
        )
        + "\n"
    )
    a = read_trace(d)
    b = read_trace(d)
    assert a["n_solves"] == 3
    assert len(set(a["event_ids"])) == 3
    assert a["event_ids"] == b["event_ids"], "ids must be stable across reads"
    assert all(i.startswith("4242:") for i in a["event_ids"])


def test_absent_thread_evidence_is_unknown_not_one():
    trace = {"productive_workers": 1, "n_pids": 1, "cross_pid_overlap_sec": 0.0}
    v = classify(trace, {"threads_per_worker_logged": []}, "serial_one_thread")
    assert v["actual_stratum"] == "one_worker_threads_unknown"
    assert v["threads_evidence"] == "not observed"
    assert v["matched"] is False


def test_requested_threads_fill_in_only_when_nothing_was_observed():
    trace = {"productive_workers": 1, "n_pids": 1, "cross_pid_overlap_sec": 0.0}
    v = classify(
        trace,
        {"threads_per_worker_logged": []},
        "serial_one_thread",
        requested_threads=1,
    )
    assert v["actual_stratum"] == "serial_one_worker"
    assert v["threads_evidence"] == "requested config"
    obs = classify(
        trace,
        {"threads_per_worker_logged": [4]},
        "serial_one_thread",
        requested_threads=1,
    )
    assert obs["threads_effective"] == 4, "an observation beats a request"
    assert obs["matched"] is False


def test_a_four_core_declaration_is_checked_not_assumed():
    """
    The 2026-09-14 classifier matched ``four_core`` unconditionally.

    An arm declared four-core but observed on one thread is a MIS-declaration
    and the record has to say so; otherwise the stratum that exists to keep
    multi-thread timings out of the serial comparison verifies nothing.
    """
    one = {"productive_workers": 1, "n_pids": 1, "cross_pid_overlap_sec": 0.0}
    mis = classify(one, {"threads_per_worker_logged": [1]}, "four_core")
    assert mis["threads_effective"] == 1
    assert mis["matched"] is False
    assert "four_core" in mis["note"]

    real = classify(one, {"threads_per_worker_logged": [4]}, "four_core")
    assert real["actual_stratum"] == "one_worker_multi_thread"
    assert real["matched"] is True
    assert "timing does not belong" in real["note"]


def test_the_parent_plus_child_note_is_not_printed_on_a_single_process():
    """The note was a constant string and was emitted even when untrue."""
    one_pid = {"productive_workers": 1, "n_pids": 1, "cross_pid_overlap_sec": 0.0}
    v = classify(one_pid, {"threads_per_worker_logged": [1]}, "serial_one_thread")
    assert "parent plus" not in v["note"]

    two_pids = {"productive_workers": 1, "n_pids": 2, "cross_pid_overlap_sec": 0.0}
    w = classify(two_pids, {"threads_per_worker_logged": [1]}, "serial_one_thread")
    assert "parent plus" in w["note"]
