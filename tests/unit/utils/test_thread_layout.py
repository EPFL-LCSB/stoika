"""The two scan-layout helpers live in the neutral ``stoika.utils.threads``.

The layout rule stated in the docstring must hold.
"""

from __future__ import annotations

import pytest

from stoika.utils.threads import (
    compute_scan_worker_layout,
    get_sequential_thread_budget,
)


@pytest.mark.parametrize(
    ("cpu", "expected"),
    [(1, (1, 1)), (3, (1, 3)), (4, (1, 4)), (8, (2, 4)), (10, (2, 5)),
     (12, (3, 4)), (14, (3, 4)), (72, (18, 4))],
)
def test_scan_layout_matches_the_documented_rule(cpu, expected):
    assert compute_scan_worker_layout(cpu_count=cpu) == expected
    n, t = expected
    assert n * t <= cpu


def test_scan_layout_honours_a_custom_floor():
    assert compute_scan_worker_layout(cpu_count=8, min_threads_per_worker=2) == (4, 2)


def test_sequential_budget_is_the_whole_machine():
    assert get_sequential_thread_budget(cpu_count=6) == 6
    assert get_sequential_thread_budget(cpu_count=0) == 1
    assert get_sequential_thread_budget() >= 1


