from fractions import Fraction
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/census"))
from census_exact_point import verify_exact_point


def test_decimal_approximation_cannot_satisfy_exact_binary_bound():
    variables = [{"name": "x", "type": "C", "lb": .1, "ub": None}]
    assert not verify_exact_point([], variables, {"x": "1/10"})["valid"]
    assert verify_exact_point([], variables, {"x": str(Fraction.from_float(.1))})["valid"]


def test_equalities_and_integer_helpers_are_checked_without_tolerance():
    variables = [{"name": "x", "type": "B", "lb": 0., "ub": 1.}]
    rows = [{"name": "r", "sense": "=", "rhs": 1., "expression": {"x": 1.}}]
    assert verify_exact_point(rows, variables, {"x": "1"})["valid"]
    assert not verify_exact_point(rows, variables, {"x": "999999999999999/1000000000000000"})["valid"]
    assert not verify_exact_point(rows, variables, {})["valid"]
