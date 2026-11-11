"""``discover_variable_names_from_problem`` must not sweep the correlated block.

The flux sweep is a *negative* prefix filter -- a reaction's column is named
after the reaction, so anything not carrying a known prefix is called a flux.
``LC_ DG_ DGSTD_ FU_ BU_ NU_ F_ R_`` were listed; the correlated ΔG′°
columns ``Z_CC_`` / ``G_CC_`` / ``W_CC_`` were not, so every one of them was
classified as a flux and swept.

Measured 2026-08-11: 249 extra columns on ``e_coli_core`` (344 "fluxes"
discovered against 95 real ones) and 2749 on ``iML1515`` (5461 against 2712),
each costing one min and one max solve.

They are also the one part of the problem whose envelope is known in advance.
``Z_CC_k`` returns exactly its own declared ``±(ci_factor + slack_k)``: a
``z_k = ±ci`` excursion moves ``DGSTD_j`` by ``ci·U[j,k]``, and that column's
own box is ``±ci·σ_j = ±ci·‖U_j‖``, which is ``≥ ci·|U[j,k]|`` by construction.
So the ``DGSTD`` boxes can never bind ``z`` -- structurally, not because they
happen to be wide. ``test_no_dgstd_box_can_bind_a_shared_component`` pins the
inequality; only the thermodynamic-feasibility rows further down could tighten
it, and on the measured instances they did not.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from stoika.analysis.variability_analysis.core import VariableMapper
from stoika.optim.problem_builder import (
    CC_G_PREFIX,
    CC_W_PREFIX,
    CC_Z_PREFIX,
)


@dataclass
class _Var:
    name: str


@dataclass
class _Problem:
    variables: list[_Var]


def _problem(names: list[str]) -> _Problem:
    return _Problem(variables=[_Var(n) for n in names])


def test_the_cc_columns_are_not_fluxes() -> None:
    problem = _problem(
        [
            "PGI",
            "SUCDi",
            "EX_glc__D_e",
            f"{CC_Z_PREFIX}0",
            f"{CC_Z_PREFIX}187",
            f"{CC_G_PREFIX}0",
            f"{CC_G_PREFIX}60",
            f"{CC_W_PREFIX}SUCDi",
        ]
    )

    found = VariableMapper.discover_variable_names_from_problem(problem, "flux")

    assert found == ["PGI", "SUCDi", "EX_glc__D_e"]


def test_the_prefixes_that_were_already_excluded_still_are() -> None:
    """Not a rewrite of the filter -- an addition to it."""
    problem = _problem(
        [
            "PGI",
            "LC_atp_c",
            "DG_PGI",
            "DGSTD_PGI",
            "FU_PGI",
            "BU_PGI",
            "NU_PGI",
            "F_PGI",
            "R_PGI",
            f"{CC_Z_PREFIX}0",
        ]
    )

    assert VariableMapper.discover_variable_names_from_problem(problem, "flux") == [
        "PGI"
    ]


def test_an_explicit_target_list_is_still_honoured_verbatim() -> None:
    """Callers that name their targets bypass the filter, as before."""
    problem = _problem(["PGI", f"{CC_Z_PREFIX}0"])

    assert VariableMapper.discover_variable_names_from_problem(
        problem, "flux", target_ids=[f"{CC_Z_PREFIX}0"]
    ) == [f"{CC_Z_PREFIX}0"]


def test_no_dgstd_box_can_bind_a_shared_component() -> None:
    """Why the sweep returned each ``Z_CC_k``'s own declared bound.

    ``σ_j = ‖U_j‖`` and the ``DGSTD_j`` box is ``±ci·σ_j``, so
    ``|U[j,k]| / σ_j ≤ 1`` for every reaction ``j`` and component ``k``. It is
    an identity of the 2-norm, not a property of any particular model -- and it
    is tight (measured exactly 1.000000 on both ``e_coli_core`` and
    ``iML1515``), which is why the envelope is the bound itself rather than
    something inside it.
    """
    rng = np.random.default_rng(20260811)
    u = rng.normal(size=(40, 12))
    u[3] = 0.0  # a reaction with no uncertainty at all
    sigma = np.linalg.norm(u, axis=1)
    live = sigma > 0

    ratio = np.abs(u[live]) / sigma[live, None]

    assert ratio.max() <= 1.0
    # tightness: a row with a single nonzero attains it
    one_hot = np.zeros((1, 12))
    one_hot[0, 5] = -3.25
    assert np.abs(one_hot).max() / np.linalg.norm(one_hot) == 1.0
