"""Solver-free checks of the exact participation and certificate contract."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/census"))

from census_rational_smt import audit_point, commands, negative_qualified, prepare


def problem():
    return {"variables": [{"name": "R", "type": "continuous", "lb": -1., "ub": 1.}],
            "constraints": [{"name": "balance", "expression": {"R": 1.}, "lb": None, "ub": 0.}],
            "indicators": []}


def test_reversed_flux_and_zero_tolerance():
    data = problem()
    assert audit_point(data, {"R": "-1/2"}, ["R"], 1e-7, ceiling=1)["valid"]
    assert not audit_point(data, {"R": "1/1000000000000000000000000"}, [], 1e-7)["valid"]


def test_floor_and_query_are_part_of_the_certificate():
    data = problem()
    assert not audit_point(data, {"R": "-1/1000000000"}, ["R"], 1e-7)["valid"]
    assert not audit_point(data, {"R": "-1/2"}, ["R"], 1e-7, ceiling=0)["valid"]
    assert not audit_point(data, {"R": "0"}, ["R"], 1e-7, unseen=["R"])["valid"]
    assert prepare(data, ["R"], 1e-7, ceiling=1)["sha256"] != prepare(data, ["R"], 1e-7, ceiling=0)["sha256"]


def test_negative_needs_matching_engines_and_checked_refutation():
    first = {"status": "unsat", "engine": "z3", "query_sha256": "a"}
    second = {"status": "unsat", "engine": "cvc5", "query_sha256": "a"}
    assert negative_qualified(first, second, {"qualified": True})
    assert not negative_qualified(first, {**second, "query_sha256": "b"}, {"qualified": True})
    assert not negative_qualified(first, second, {"qualified": False})
    assert not negative_qualified({**first, "point": {"R": "1"}}, second, {"qualified": True})


def test_proof_commands_keep_strings_comments_and_outer_wrapper():
    assert commands('; comment (\n((declare-const r Real) (step p false :args ("(text)")))') == [
        '(declare-const r Real)', '(step p false :args ("(text)"))']
