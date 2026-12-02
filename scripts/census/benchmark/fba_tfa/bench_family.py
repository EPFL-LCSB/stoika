"""The frozen common family and its query fingerprints (PI spec section 3).

One ``Family`` holds a frozen constraint set (``original_data``: the full
original constraints), the counted universe J, the activity threshold epsilon
and the per-arm label. The TFA family is the FBA family plus thermodynamic
variables, rows and indicators; :func:`assert_nesting` checks this
structurally (same variables with the same bounds and types, the same rows
verbatim, no FBA indicators, the same J and epsilon) before any arm runs.

Every query is a CENSUS spec built by the archived Boolean prefix-counter
encoding (``census_boolean_cardinality.prepare``, over the guarded-row exact
encoding of ``census_mixed_exact``) with the absolute ceiling C. Three query
extensions are added here and only here:

* exact-pattern no-good cuts  sum_{j in S}(1 - z_j) + sum_{j in J\\S} z_j >= 1,
  written as the clause  OR_{j in S} not a_j  OR  OR_{j in J\\S} a_j ;
* an exact pattern: a_j for j in S and not a_j for j in J\\S;
* the CENSUS unseen-participation disjunction (already in the archived spec).

``spec["sha256"]`` is the digest of the whole spec (family digest, J, epsilon,
C, cuts, pattern, unseen set, assertions), so it is the complete query
fingerprint that binds every cached or saved item.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction
import time

import bench_common as bc  # noqa: F401  (sets sys.path)
from census_boolean_cardinality import prepare as bool_prepare
from census_rational_smt_reduced import fold
from census_rational_smt import digest, rat

EPSILON = 1e-6  # stored as the binary double 4722366482869645 / 2**72, as historically


@dataclass
class Family:
    label: str                     # "fba" or "tfa"
    data: dict                     # frozen constraint set (original_data)
    counted: list                  # J, ordered as in the bundle
    epsilon: float = EPSILON
    annotations: dict = field(default_factory=dict)
    source: dict = field(default_factory=dict)

    @property
    def family_sha256(self) -> str:
        return digest(self.data)

    @property
    def possible(self) -> list:
        """Counted reactions whose frozen bounds do not fix them at zero (the CENSUS 'possible' set)."""
        bounds = {v["name"]: (v["lb"], v["ub"]) for v in self.data["variables"]}
        return sorted(j for j in self.counted if bounds[j] != (0.0, 0.0))

    def eps_fraction(self) -> Fraction:
        return rat(self.epsilon)


def _active_term(spec, j):
    return ["boolvar", j] if j in spec["cardinality_encoding"]["counted_activity_bits"] else ["truth", False]


def cut_term(spec, counted, support) -> list:
    """Exact-pattern no-good clause for one support: blocks that counted pattern and nothing else."""
    inside = set(support)
    literals = [["not", _active_term(spec, j)] for j in counted if j in inside]
    literals += [_active_term(spec, j) for j in counted if j not in inside]
    return fold(["or", *literals])


def pattern_terms(spec, counted, support) -> list:
    inside = set(support)
    terms = [fold(_active_term(spec, j)) if j in inside else fold(["not", _active_term(spec, j)]) for j in counted]
    return terms


def build_spec(family: Family, ceiling: int, *, cuts=(), pattern=None, unseen=None) -> dict:
    """The complete query for one question on the frozen family, with its fingerprint."""
    if pattern is not None and unseen is not None:
        raise ValueError("pattern and unseen queries are separate questions")
    spec = bool_prepare(family.data, family.counted, family.epsilon, ceiling=ceiling,
                        unseen=None if unseen is None else sorted(unseen),
                        fixed_support=None if pattern is None else sorted(pattern))
    spec.pop("sha256")
    added = []
    cut_list = [sorted(s) for s in cuts]
    for s in cut_list:
        term = cut_term(spec, family.counted, s)
        if term != ["truth", True]:
            added.append(term)
    if pattern is not None:
        # census_mixed_exact already forces not a_j outside the pattern; add a_j inside it.
        added += [t for t in pattern_terms(spec, family.counted, pattern)
                  if t[0] != "not" and t != ["truth", True]]
    spec["assertions"] += added
    spec["query"].update({
        "family_label": family.label,
        "family_sha256": family.family_sha256,
        "exact_pattern": None if pattern is None else sorted(pattern),
        "blocked_supports": cut_list,
        "n_blocked_supports": len(cut_list),
        "cut_form": "exact-pattern no-good: OR_{j in S} not a_j OR OR_{j in J\\S} a_j",
    })
    spec["sha256"] = digest(spec)
    return spec


def assert_nesting(fba: Family, tfa: Family) -> dict:
    """Structural nesting: TFA = FBA + added variables, rows and indicators. Raises on any violation."""
    fv = {v["name"]: v for v in fba.data["variables"]}
    tv = {v["name"]: v for v in tfa.data["variables"]}
    fc = {c["name"]: c for c in fba.data["constraints"]}
    tc = {c["name"]: c for c in tfa.data["constraints"]}
    problems = []
    for name, v in fv.items():
        w = tv.get(name)
        if w is None or (v["lb"], v["ub"], v["type"]) != (w["lb"], w["ub"], w["type"]):
            problems.append("variable " + name)
    for name, c in fc.items():
        if tc.get(name) != c:
            problems.append("row " + name)
    if fba.data.get("indicators"):
        problems.append("FBA family has indicators")
    if fba.counted != tfa.counted:
        problems.append("counted universe differs")
    if rat(fba.epsilon) != rat(tfa.epsilon):
        problems.append("epsilon differs")
    if problems:
        raise ValueError("TFA family is not FBA family plus additions: " + "; ".join(problems[:10]))
    return {"nested": True, "fba_variables": len(fv), "tfa_variables": len(tv),
            "fba_rows": len(fc), "tfa_rows": len(tc),
            "added_variables": len(tv) - len(fv), "added_rows": len(tc) - len(fc),
            "added_indicators": len(tfa.data.get("indicators", [])),
            "counted_identical": True, "epsilon_identical": True,
            "fba_family_sha256": fba.family_sha256, "tfa_family_sha256": tfa.family_sha256}


def load_core(*, rebuild=True) -> tuple[Family, Family, dict]:
    """The archived E. coli core glucose families, rebuilt by the canonical CENSUS builder.

    ``rebuild=True`` runs ``census_union_thermo.build_metabolic_problem`` (model
    construction) and requires the rebuilt variables, rows and indicators to equal
    the frozen ``original_data`` exactly; the rebuilt object is then used.
    """
    timings = {}
    t0 = time.perf_counter()
    bundles = {arm: bc.load(bc.FROZEN / f"core_{arm}.json.gz") for arm in ("fba", "tfa")}
    timings["bundle_load_sec"] = time.perf_counter() - t0
    out = {}
    for arm, b in bundles.items():
        data = b["original_data"]
        source = {"bundle": str((bc.FROZEN / f"core_{arm}.json.gz").relative_to(bc.REPO)),
                  "bundle_sha256": bc.sha256_file(bc.FROZEN / f"core_{arm}.json.gz"),
                  "original_data_sha256_field": data.get("sha256"), "case_id": b["case"].get("case_id")}
        if rebuild:
            from census_union_thermo import build_metabolic_problem
            t1 = time.perf_counter()
            frozen, reactions, _req, _ann, info = build_metabolic_problem("core", "glucose", arm=arm)
            timings[f"rebuild_{arm}_sec"] = time.perf_counter() - t1
            same = all(frozen.get(k) == data.get(k) for k in ("variables", "constraints", "indicators"))
            if not same or frozen.get("sha256") != data.get("sha256"):
                raise ValueError(f"canonical rebuild of core {arm} differs from the frozen family")
            exchanges = sorted(r for r in reactions if r.startswith("EX_")) if isinstance(reactions, (list, dict)) else None
            source.update(rebuilt_by="census_union_thermo.build_metabolic_problem('core','glucose',arm)",
                          rebuilt_identical=True, rebuild_info={k: v for k, v in info.items()
                                                                if not isinstance(v, (dict, list))})
            if exchanges is not None:
                if set(b["counted"]) & set(exchanges):
                    raise ValueError("an exchange is counted")
            # The rebuilt rows equal the frozen ones exactly, so the frozen object is used and
            # every query fingerprint is the same with or without the rebuild.
        out[arm] = Family(label=arm, data=data, counted=list(b["counted"]), epsilon=EPSILON,
                          annotations=b["annotations"], source=source)
    nesting = assert_nesting(out["fba"], out["tfa"])
    return out["fba"], out["tfa"], {"timings": timings, "nesting": nesting}
