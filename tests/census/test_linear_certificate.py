"""Adversarial certificate checks do not invoke a native optimizer."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/census"))
from census_linear_certificate import audit_linear_point, verify_farkas


def row(name, sense, rhs, coefficient=1.):
    return {"name": name, "sense": sense, "rhs": rhs, "expression": {"x": coefficient}}


def variable(lb=0., ub=10., kind="C"):
    return {"name": "x", "lb": lb, "ub": ub, "type": kind}


def test_exact_positive_ray_and_multiplier_sign():
    rows = [row("lower", ">", 2.), row("upper", "<", 1.)]
    assert verify_farkas(rows, [variable()], [-1., 1.])["valid"]
    assert not verify_farkas(rows, [variable()], [1., -1.])["valid"]


def test_tiny_cancellation_cannot_be_rounded_into_a_proof():
    result = verify_farkas([row("upper", "<", 1.), row("lower", ">", 1. - 2**-52)],
                           [variable()], [1., -1.])
    assert not result["valid"]
    assert result["margin_float"] == -2**-52


def test_nonzero_combined_coefficient_uses_all_bounds():
    assert verify_farkas([row("upper", "<", -1.)], [variable()], [1.])["valid"]
    assert not verify_farkas([row("upper", "<", -1.)], [variable(lb=None)], [1.])["valid"]


def test_zero_ray_and_incomplete_data_are_rejected():
    assert not verify_farkas([row("r", "=", 0.)], [variable()], [0.])["valid"]
    with pytest.raises(ValueError):
        verify_farkas([row("r", "=", 0.)], [variable()], [])
    with pytest.raises(ValueError):
        verify_farkas([row("r", "=", 0.)], [variable()], [float("nan")])


def test_lp_fractional_point_is_not_an_integer_witness():
    rows = [row("r", "=", .5)]
    assert audit_linear_point(rows, [variable(kind="B")], {"x": .5})["valid"]
    assert not audit_linear_point(rows, [variable(kind="B")], {"x": .5}, integer=True)["valid"]
    assert not audit_linear_point(rows, [variable()], {})["valid"]
