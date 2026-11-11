"""A flux target is a net flux, and not every representation has a column for it.

The compact TFA representation carries ``F_<rxn>`` and ``R_<rxn>`` and defines
the net flux as their difference. Asking it for the envelope of ``<rxn>`` used
to look up a name that does not exist: the target was skipped with a warning,
the interval came back ``[None, None]``, and the run reported success. On
iJO1366 that meant 100 of 100 flux intervals empty while the record claimed 200
solver calls -- and with preprocessing on, a third of the envelopes were filled
in analytically, so the panel showed data that was inference.
"""

from __future__ import annotations

import pytest

from stoika.solvers.fva_targets import (
    SEP, decode, encode, label_of, net_flux_target)


def test_a_bare_column_name_still_means_itself():
    """Every existing caller and every existing record must be unaffected."""
    assert decode("R1") == ("R1", [(1.0, "R1")])
    assert label_of("R1") == "R1"


def test_net_of_a_forward_reverse_pair_round_trips():
    token = encode("R1", [(1.0, "F_R1"), (-1.0, "R_R1")])
    label, terms = decode(token)
    assert label == "R1"
    assert terms == [(1.0, "F_R1"), (-1.0, "R_R1")]
    assert label_of(token) == "R1"


def test_results_are_filed_under_the_reaction_not_the_token():
    """The worker returns `label_of(token)`, so results merge back correctly."""
    token = net_flux_target("R1", {"F_R1", "R_R1"})
    assert token != "R1"            # travels as a combination
    assert label_of(token) == "R1"  # reported as the reaction


@pytest.mark.parametrize("columns,expected_terms", [
    ({"R1"}, [(1.0, "R1")]),                               # explicit_net
    ({"F_R1", "R_R1"}, [(1.0, "F_R1"), (-1.0, "R_R1")]),   # compact
    ({"F_R1"}, [(1.0, "F_R1")]),                           # forward only
])
def test_resolution_against_the_columns_a_problem_actually_has(
        columns, expected_terms):
    token = net_flux_target("R1", columns)
    assert token is not None
    assert decode(token)[1] == expected_terms


def test_a_reaction_with_no_column_at_all_is_unresolvable():
    """None is a refusal, not an empty objective -- the caller must not be
    handed the bounds of nothing."""
    assert net_flux_target("R9", {"F_R1", "R_R1"}) is None


def test_a_separator_in_a_name_is_refused_rather_than_silently_split():
    with pytest.raises(ValueError, match="record separator"):
        encode(f"bad{SEP}label", [(1.0, "F_R1")])
    with pytest.raises(ValueError, match="record separator"):
        encode("R1", [(1.0, f"F{SEP}R1")])


def test_a_target_with_no_terms_is_refused():
    with pytest.raises(ValueError, match="no terms"):
        encode("R1", [])
