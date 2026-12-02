"""Evidence level W: exact validation of a feasible witness against the full original constraints.

A point is accepted only if BOTH checks pass, with tolerance 0 in exact rationals:

* the benchmark's independent evaluator (``fba_tfa_benchmark/validate_witness.evaluate_family``,
  which imports no CENSUS checker): every bound, binary integrality, row and indicator of
  the frozen family; the activity semantics on J (v_j = 0 or |v_j| >= epsilon); the
  ceiling; and the query condition (exact pattern, unseen participant, not an already
  blocked support);
* the archived CENSUS audit (``census_mixed_exact.audit_point``), recorded alongside.

One epsilon. Activity is checked at the frozen family epsilon only, the exact rational of
the stored binary double (``Fraction(family.epsilon)``; for the core family
4722366482869645/2^72, strictly below 10^-6). That is the value every discovery query and
every exhaustion, residual and filter proof is posed with, so W accepts exactly the points
of the family the proofs speak about. Active fluxes in [double(1e-6), 10^-6) are valid and
are listed under ``active_in_decimal_band`` as an annotation, never as a failure.
"""
from __future__ import annotations

from fractions import Fraction
import time

import bench_common as bc  # noqa: F401
from census_mixed_exact import audit_point as census_audit
from validate_witness import evaluate_family

EPS_DECIMAL = Fraction(1, 10**6)


def validate_point(family, point: dict, *, ceiling: int, pattern=None, unseen=None, blocked=None,
                   nesting_family=None) -> dict:
    t0 = time.perf_counter()
    x = {k: Fraction(v) for k, v in point.items()}
    independent = evaluate_family(family.data, x)
    counted = family.counted
    support = sorted(j for j in counted if x.get(j, 0) != 0)
    eps_binary = Fraction(family.epsilon)
    failures = []
    if not independent["valid"]:
        failures.append("original constraints: " + "; ".join(independent["failures"][:5]))
    below = [j for j in support if abs(x[j]) < eps_binary]
    band = [j for j in support if eps_binary <= abs(x[j]) < EPS_DECIMAL]
    if below:
        failures.append("active below epsilon: " + ",".join(below[:5]))
    if len(support) > ceiling:
        failures.append("ceiling")
    if pattern is not None and set(support) != set(pattern):
        failures.append("support differs from the fixed pattern")
    if unseen is not None and not set(support) & set(unseen):
        failures.append("no unseen participant")
    if blocked is not None and frozenset(support) in blocked:
        failures.append("support already blocked")
    census = census_audit(family.data, point, counted, family.epsilon, ceiling=ceiling,
                          unseen=None if unseen is None else sorted(unseen),
                          fixed_support=None if pattern is None else sorted(pattern))
    if not census["valid"]:
        failures.append("CENSUS audit: " + "; ".join(census["failures"][:5]))
    nesting = None
    if nesting_family is not None:
        names = {v["name"] for v in nesting_family.data["variables"]}
        nesting = evaluate_family(nesting_family.data, {k: x[k] for k in names if k in x}, require_all=True)
        if not nesting["valid"]:
            failures.append("flux part violates the nesting family")
    active = [abs(x[j]) for j in support]
    return {"valid": not failures, "failures": failures, "support": support, "size": len(support),
            "min_abs_active": str(min(active)) if active else None,
            "epsilon": str(eps_binary), "active_in_decimal_band": band,
            "independent": {k: independent[k] for k in ("valid", "n_failures", "variables_checked",
                                                       "rows_checked", "indicators_checked",
                                                       "indicators_triggered")},
            "census_audit_valid": census["valid"],
            "nesting_valid": None if nesting is None else nesting["valid"],
            "tolerance": 0, "wall_sec": time.perf_counter() - t0}
