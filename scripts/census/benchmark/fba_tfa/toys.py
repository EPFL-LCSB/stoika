"""Small exhaustible toy networks for the correctness suite (PI spec section 5).

``toy_branch`` (synthetic; it tests semantics, not physiology):

    EX_in : -> A          uncounted, [0, 10]
    U1    : A -> B        uncounted, [0, 10]   (an uncounted alternative route)
    R1    : A -> B        counted,   [0, 10],  dG0 = -5
    R2    : A -> B        counted,   [0, 10],  dG0 = -5   (isozyme: feasible supersets)
    R3    : B + X -> C + Y counted,  [0, 10],  dG0 = -5   (energised by the X/Y pair)
    R4    : B <-> C       counted, [-10, 10],  dG0 = +5   (TFA: only C -> B is possible)
    R5    : A -> C        counted,   [0, 10],  dG0 = +10  (TFA: never possible)
    UX    : Y -> X        uncounted, [0, 10]   (regenerates the pair; no thermodynamics)
    EX_out: C ->          uncounted, [1, 10]   (the task: EX_out >= 1)

Log-concentrations LC_m in [-1, 1] for m in {A, B, C, X, Y}; dG_j = dG0_j + sum_m s_mj LC_m.
The TFA family uses the native indicator formulation of the frozen core family
(F/R split, FU + BU + NU = 1, coupling and TD_FEAS indicators, GIBBS rows), so it
is the FBA family plus added variables, rows and indicators.

Under TFA, R4 can be active only backwards (C -> B), which needs R3 as the cycle
partner. So support {R3, R4} is TFA-feasible, but NOT through its parallel FBA
realisation (R4 forwards): the existential case of spec section 5.

The oracle (:func:`oracle_supports`) is independent of the frozen JSON and of the
SMT encoding: it enumerates every subset of J and every direction of the
reversible members, and solves one small LP per case with scipy/HiGHS from the
network definition above.
"""
from __future__ import annotations

from itertools import combinations, product

import bench_common as bc  # noqa: F401
from bench_family import Family, assert_nesting
from census_rational_smt import digest

TOYS = {
    "toy_branch": {
        "metabolites": ["A", "B", "C", "X", "Y"],
        "reactions": {
            "EX_in": ({"A": 1}, 0.0, 10.0, None),
            "U1": ({"A": -1, "B": 1}, 0.0, 10.0, None),
            "R1": ({"A": -1, "B": 1}, 0.0, 10.0, -5.0),
            "R2": ({"A": -1, "B": 1}, 0.0, 10.0, -5.0),
            "R3": ({"B": -1, "X": -1, "C": 1, "Y": 1}, 0.0, 10.0, -5.0),
            "R4": ({"B": -1, "C": 1}, -10.0, 10.0, 5.0),
            "R5": ({"A": -1, "C": 1}, 0.0, 10.0, 10.0),
            "UX": ({"Y": -1, "X": 1}, 0.0, 10.0, None),
            "EX_out": ({"C": -1}, 1.0, 10.0, None),
        },
        "counted": ["R1", "R2", "R3", "R4", "R5"],
        "lc_bounds": (-1.0, 1.0),
        "epsilon": 1e-3,
    },
    # ``toy_eps6``: the frozen core epsilon (the binary double of 1e-6, which lies strictly
    # below 10^-6). R1 and R4 have upper bound 1e-6, so whenever either is active its flux
    # is exactly that double: every such point lies in the band [double(1e-6), 10^-6).
    #   EX_in -> A ; U1: A -> B (uncounted) ; R1, R2: A -> B ; R3: B -> C ; R4: B -> C
    #   (dG0 = +10, so TFA never admits it) ; EX_out: C -> with EX_out >= 1.
    # FBA supports: R3 plus any subset of {R1, R2, R4}; TFA supports: R3 plus any subset of {R1, R2}.
    "toy_eps6": {
        "metabolites": ["A", "B", "C"],
        "reactions": {
            "EX_in": ({"A": 1}, 0.0, 10.0, None),
            "U1": ({"A": -1, "B": 1}, 0.0, 10.0, None),
            "R1": ({"A": -1, "B": 1}, 0.0, 1e-6, -5.0),
            "R2": ({"A": -1, "B": 1}, 0.0, 10.0, -5.0),
            "R3": ({"B": -1, "C": 1}, 0.0, 10.0, -5.0),
            "R4": ({"B": -1, "C": 1}, 0.0, 1e-6, 10.0),
            "EX_out": ({"C": -1}, 1.0, 10.0, None),
        },
        "counted": ["R1", "R2", "R3", "R4"],
        "lc_bounds": (-1.0, 1.0),
        "epsilon": 1e-6,
    },
}
DG_BOUND = 100.0


def build_families(name: str = "toy_branch") -> tuple[Family, Family]:
    toy = TOYS[name]
    rx = toy["reactions"]
    variables = [{"name": j, "lb": lb, "ub": ub, "type": "continuous"} for j, (_, lb, ub, _) in rx.items()]
    rows = []
    for m in toy["metabolites"]:
        expr = {j: float(s[m]) for j, (s, *_rest) in rx.items() if m in s}
        rows.append({"name": "MB_" + m, "expression": expr, "lb": 0.0, "ub": 0.0})
    fba_data = {"name": name + "_fba", "variables": variables, "constraints": rows, "indicators": []}
    fba_data["sha256"] = digest({k: v for k, v in fba_data.items() if k != "sha256"})
    tv = [dict(v) for v in variables]
    tc = [dict(r) for r in rows]
    ind = []
    lo, hi = toy["lc_bounds"]
    tv += [{"name": "LC_" + m, "lb": lo, "ub": hi, "type": "continuous"} for m in toy["metabolites"]]
    for j in toy["counted"]:
        s, lb, ub, dg0 = rx[j]
        if dg0 is None:
            continue
        tv += [{"name": "F_" + j, "lb": 0.0, "ub": max(ub, 0.0), "type": "continuous"},
               {"name": "R_" + j, "lb": 0.0, "ub": max(-lb, 0.0), "type": "continuous"},
               {"name": "FU_" + j, "lb": 0.0, "ub": 1.0, "type": "binary"},
               {"name": "BU_" + j, "lb": 0.0, "ub": 1.0, "type": "binary"},
               {"name": "NU_" + j, "lb": 0.0, "ub": 1.0, "type": "binary"},
               {"name": "DGSTD_" + j, "lb": dg0, "ub": dg0, "type": "continuous"},
               {"name": "DG_" + j, "lb": -DG_BOUND, "ub": DG_BOUND, "type": "continuous"}]
        tc += [{"name": "NET_FLUX_DEF_" + j, "expression": {j: 1.0, "F_" + j: -1.0, "R_" + j: 1.0}, "lb": 0.0, "ub": 0.0},
               {"name": "USE_SUM_" + j, "expression": {"FU_" + j: 1.0, "BU_" + j: 1.0, "NU_" + j: 1.0}, "lb": 1.0, "ub": 1.0},
               {"name": "GIBBS_" + j, "expression": {"DG_" + j: 1.0, "DGSTD_" + j: -1.0,
                                                     **{"LC_" + m: -float(c) for m, c in s.items()}}, "lb": 0.0, "ub": 0.0}]
        ind += [{"name": "V_FU_COUPLING_" + j, "binary_variable": "FU_" + j, "active_value": 0, "sense": "<=", "expression": {"F_" + j: 1.0}, "rhs": 0.0},
                {"name": "V_BU_COUPLING_" + j, "binary_variable": "BU_" + j, "active_value": 0, "sense": "<=", "expression": {"R_" + j: 1.0}, "rhs": 0.0},
                {"name": "NU_NET_FLUX_" + j, "binary_variable": "NU_" + j, "active_value": 1, "sense": "==", "expression": {j: 1.0}, "rhs": 0.0},
                {"name": "TD_FEAS_F_" + j, "binary_variable": "FU_" + j, "active_value": 1, "sense": "<=", "expression": {"DG_" + j: 1.0}, "rhs": 0.0},
                {"name": "TD_FEAS_B_" + j, "binary_variable": "BU_" + j, "active_value": 1, "sense": ">=", "expression": {"DG_" + j: 1.0}, "rhs": 0.0}]
    tfa_data = {"name": name + "_tfa", "variables": tv, "constraints": tc, "indicators": ind}
    tfa_data["sha256"] = digest({k: v for k, v in tfa_data.items() if k != "sha256"})
    fba = Family("fba", fba_data, list(toy["counted"]), toy["epsilon"], source={"toy": name})
    tfa = Family("tfa", tfa_data, list(toy["counted"]), toy["epsilon"], source={"toy": name})
    assert_nesting(fba, tfa)
    return fba, tfa


def _lp_feasible(name, support, signs, thermo, fixed=None) -> bool:
    import numpy as np
    from scipy.optimize import linprog
    toy = TOYS[name]
    rx = toy["reactions"]
    rnames = list(rx)
    mets = toy["metabolites"]
    nv = len(rnames) + (len(mets) if thermo else 0)
    col = {j: i for i, j in enumerate(rnames)}
    lc = {m: len(rnames) + i for i, m in enumerate(mets)}
    bounds = [(lb, ub) for (_, lb, ub, _) in rx.values()] + ([toy["lc_bounds"]] * len(mets) if thermo else [])
    eps = toy["epsilon"]
    A_eq, b_eq, A_ub, b_ub = [], [], [], []
    for m in mets:
        row = np.zeros(nv)
        for j, (s, *_r) in rx.items():
            row[col[j]] = s.get(m, 0)
        A_eq.append(row)
        b_eq.append(0.0)
    for j in toy["counted"]:
        if j not in support:
            lb, ub = 0.0, 0.0
            bounds[col[j]] = (lb, ub)
            continue
        row = np.zeros(nv)
        row[col[j]] = -signs[j]                      # sign * v >= eps
        A_ub.append(row)
        b_ub.append(-eps)
        if thermo and rx[j][3] is not None:
            row = np.zeros(nv)                       # dG = dG0 + s.LC ; forward: dG <= 0 ; backward: dG >= 0
            for m, c in rx[j][0].items():
                row[lc[m]] = c * signs[j]
            A_ub.append(row)
            b_ub.append(-rx[j][3] * signs[j])
    for j, value in (fixed or {}).items():
        bounds[col[j]] = (value, value)
    res = linprog(np.zeros(nv), A_ub=np.array(A_ub) if A_ub else None, b_ub=b_ub or None,
                  A_eq=np.array(A_eq), b_eq=b_eq, bounds=bounds, method="highs")
    return res.status == 0


def oracle_supports(name: str, ceiling: int, *, thermo: bool) -> set[frozenset]:
    """Every counted support with |S| <= ceiling, by brute force over subsets and directions."""
    toy = TOYS[name]
    rx = toy["reactions"]
    J = toy["counted"]
    found = set()
    for k in range(0, min(ceiling, len(J)) + 1):
        for subset in combinations(J, k):
            choices = [[+1, -1] if rx[j][1] < 0 < rx[j][2] else ([+1] if rx[j][2] > 0 else [-1]) for j in subset]
            for signs in product(*choices):
                if _lp_feasible(name, set(subset), dict(zip(subset, signs)), thermo):
                    found.add(frozenset(subset))
                    break
    return found
