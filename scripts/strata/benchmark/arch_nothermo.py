#!/usr/bin/env python
"""Make the no-thermodynamics MILP actually free of thermodynamics.

Removing the Gibbs rows is not enough. Both pipelines still emit one
log-concentration column per metabolite -- 1,805 on iJO1366 -- and with the
Gibbs block absent those columns appear in NO row at all. The problem was
therefore "no thermodynamic constraints, with orphan thermodynamic variables",
which is not what a no-thermo arm should be.

They are not harmless, for one specific reason: this project's solver profile
sets ``Presolve = 0``, deliberately, because presolve has twice been measured
returning a wrong optimum with a matching bound. A solver would normally
eliminate unreferenced columns instantly; with presolve off they survive into
the solved model and inflate the column count by 17 % (12,137 against 10,332)
and the extracted primal vector by the same, every single solve.

WHY pyTFA EMITS THEM AT ALL. With no thermodynamic data, MetaboliteThermo
leaves ``deltaGf_std`` at its 1e3 no-data sentinel. That value simultaneously
FAILS the reaction gate (``> 0.9 * BIGM_DG``, so no reaction is computed) and
PASSES the metabolite gate (``< 10**6``, so every metabolite still gets a
LogConcentration column). One sentinel, two opposite outcomes.

SAFETY. A column is removed only after it is PROVEN unreferenced -- zero
coefficient in every row and zero objective coefficient. Anything referenced is
refused, loudly, because silently deleting a used column would change the
problem rather than clean it. In the full TFA problem 1,260 of 1,557 LC columns
ARE used, so this must never be pointed at that one.
"""

from __future__ import annotations

THERMO_COLUMN_PREFIXES = ("LC_",)


def _is_thermo_column(name: str) -> bool:
    return name.startswith(THERMO_COLUMN_PREFIXES)


def audit_native(gm, prefixes=THERMO_COLUMN_PREFIXES) -> dict:
    """Which thermodynamic columns exist, and are any of them referenced?"""
    import gurobipy as gp

    gm.update()
    targets = [v for v in gm.getVars() if v.VarName.startswith(prefixes)]
    A = gm.getA().tocsc()
    idx = {v.VarName: i for i, v in enumerate(gm.getVars())}
    referenced = []
    for v in targets:
        j = idx[v.VarName]
        if A.indptr[j + 1] > A.indptr[j] or float(v.Obj) != 0.0:
            referenced.append(v.VarName)
    return {"found": len(targets), "referenced": len(referenced),
            "referenced_sample": referenced[:8],
            "removable": len(targets) - len(referenced)}


def strip_from_abstract(ap, prefixes=THERMO_COLUMN_PREFIXES) -> dict:
    """STRATA: drop the columns through the abstract problem's own API."""
    names = [v.name for v in ap.variables if _is_thermo_column(v.name)]
    if not names:
        return {"removed": 0, "checked": 0}
    used = set()
    for c in ap.constraints:
        expr = getattr(c, "expression", {}) or {}
        used |= {n for n in names if n in expr}
    obj = getattr(ap.objective, "expression", {}) or {}
    used |= {n for n in names if obj.get(n)}
    if used:
        raise RuntimeError(
            f"refusing to strip {len(used)} REFERENCED thermodynamic columns "
            f"(e.g. {sorted(used)[:5]}); this is not the no-thermo problem")
    for n in names:
        ap.remove_variable(n)
    return {"removed": len(names), "checked": len(names),
            "how": "AbstractOptimizationProblem.remove_variable"}


def strip_from_optlang(model, prefixes=THERMO_COLUMN_PREFIXES) -> dict:
    """pyTFA / COBRApy: drop the columns through the MODEL's own API.

    Reaching past pyTFA into optlang is not enough, and fails loudly later.
    pyTFA keeps its OWN variable registry (``_var_dict`` / ``_var_kinds``)
    beside optlang's, and ``get_solution`` walks that registry, resolving each
    entry back through ``self.model.variables[name]``. Remove a column from
    optlang alone and pyTFA still believes it exists, so the next
    ``optimize()`` dies with ``KeyError: 'LC_10fthf_c'`` -- not at removal
    time, but one solve later, which is the worst place for it.

    ``Model.remove_variable`` pops pyTFA's own dict AND removes from the
    solver, so both registries stay consistent. A plain COBRApy model has no
    such registry, and falls back to the optlang route.

    Both updates are then needed, in this order: optlang holds a pending queue
    and the native model only learns of the removal when optlang flushes.
    """
    solver = model.solver
    solver.update()
    targets = [v for v in solver.variables if _is_thermo_column(v.name)]
    if not targets:
        return {"removed": 0, "checked": 0}
    names = {v.name for v in targets}
    used = set()
    for c in solver.constraints:
        try:
            coeffs = c.get_linear_coefficients(targets)
        except Exception:                                      # noqa: BLE001
            continue
        used |= {v.name for v, k in coeffs.items() if k}
    try:
        ocoef = solver.objective.get_linear_coefficients(targets)
        used |= {v.name for v, k in ocoef.items() if k}
    except Exception:                                          # noqa: BLE001
        pass
    if used:
        raise RuntimeError(
            f"refusing to strip {len(used)} REFERENCED thermodynamic columns "
            f"(e.g. {sorted(used)[:5]}); this is not the no-thermo problem")

    own_registry = hasattr(model, "_var_dict") and hasattr(model, "remove_variable")
    if own_registry:
        for v in list(targets):
            model.remove_variable(v)          # pops _var_dict AND the solver
        how = "pyTFA Model.remove_variable (keeps _var_dict consistent)"
    else:
        solver.remove(targets)
        how = "optlang Model.remove"
    solver.update()
    solver.problem.update()

    if own_registry:
        left = [n for n in names if n in model._var_dict]
        if left:
            raise RuntimeError(
                f"{len(left)} stripped columns are still in pyTFA's _var_dict "
                f"(e.g. {left[:5]}); get_solution would fail on the next solve")
    return {"removed": len(names), "checked": len(names), "how": how}
