#!/usr/bin/env python
"""The full list of strategy arms CENSUS could test, after the model-reduction workflow audit.

The 2026-09-11 registry had 14 entries, all drawn from ``run_superset_strategy``
and the backbone runners.  The 2026-09-22 audit of the model-reduction track
added four routes and showed that several AXES around those calls change what an
arm can report at all -- most sharply ``certified``, which left five of six
superset arms unable to exclude anything in the whole replay.

This emits one row per CANDIDATE ARM: a (callable, parameterisation) pair with a
stated scientific object, so a chapter can select a subset by role rather than
by name.  Measured cost is attached where the arm has already run.

Rows are curated facts with a source reference each, not derived from a run, so
they are written here rather than scraped.  Starts no solver.

    python3 scripts/census/t7_strategy_candidates.py
"""
from __future__ import annotations

import csv
import json
import pathlib

REPO = pathlib.Path(__file__).resolve().parents[2]
COST = REPO / "results/census/probe_transport/arm_cost_table.json"
OUTDIR = REPO / "configs/census/probe_transport"
DOC = REPO / "results/census/probe_transport"

COLUMNS = [
    "candidate_id", "role", "principle", "reports", "can_exclude",
    "object", "entry_point", "parameterisation", "adapter_status",
    "soundness", "in_2026_09_registry", "source", "notes",
]

#: role = what the arm's answer IS, which is how a chapter should pick.
#:
#:   union_closer      decides every counted component; never lists a member of
#:                     F_min
#:   union_discovery   lists SOME supports as witnesses but stops on a UNION
#:                     criterion, so the list is a by-product and not the answer
#:   partition         reports each component as obligatory / possible / absent
#:                     / unresolved; enumerates internally, if at all
#:   family_enumerator lists members of F_min, one per entry, and can report
#:                     whether any remain
#:   single_witness    one optimal solution, labelled as if it were a proof
#:   unavailable       not reachable without an engine change
#:
#: RETYPED 2026-09-25 after the 2026-09-22 review.  Two moves, both taken from
#: the code rather than from the names:
#:
#: 1. `max_coverage`, `expansion`, `convergence_kbest` and
#:    `exhaustive_enumeration` were `family_enumerator`.  All four leave their
#:    loop on the Layer-2 early exit (`strategy_runners.py:3155`), which fires
#:    once `always_inactive` is empty -- that is, once every candidate has been
#:    active in AT LEAST ONE alternative.  That is a statement about the UNION.
#:    The alternatives they happen to have listed when it fires are witnesses
#:    for the union, not an enumeration of F_min, and `converged_by` records
#:    which of `always_inactive_empty` / `cap` / `polytope_exhausted` /
#:    `ambiguous_stop:*` ended it.  They are `union_discovery`.
#: 2. the six `backbone.*` arms were split between `union_closer` and
#:    `family_enumerator`.  `BackboneResult` returns a four-way partition with
#:    an `obligatory` class that no superset result carries, so all six are
#:    `partition` producers; two of them additionally enumerate on the way.
#:
#: The consequence is why the retyping mattered: NO arm in the 2026-09 registry
#: has role `family_enumerator`.  `check_invariants()` asserts it, so the claim
#: cannot drift from this table.
ROWS: list[dict] = [
    # ---------------- family A: shared-context superset strategies ---------
    dict(candidate_id="superset.per_reaction_scan",
         role="union_closer", principle="per-component classification",
         reports="union", can_exclude="yes (self-certifying)",
         object="A* over the counted universe at k*",
         entry_point="run_superset_strategy(strategy='per_reaction_scan')",
         parameterisation="scan_processes, scan_per_probe_time_limit_sec",
         adapter_status="available", soundness="QUARANTINED",
         in_2026_09_registry="yes",
         source="strategy_runners.py:2775",
         notes="falsely excludes EX_2dhglcn_e on the carbon control at 2 of 8 "
               "seeds; hold until T1 closes it.  Shares "
               "persistent_variable_scan with backbone_by_probing "
               "(strategy_runners.py:1048), so the two are one construction "
               "seen twice"),
    dict(candidate_id="superset.maxflip",
         role="partition", principle="flip-directed enumeration",
         reports="partition (union in its single entry)", can_exclude="only with certified=True",
         object="A* plus a positive/negative/flexible partition",
         entry_point="run_superset_strategy(strategy='maxflip')",
         parameterisation="maxflip_time_limit_sec, maxflip_global_time_limit_sec, "
                          "maxflip_early_stop_phi, sparse_phi",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="yes",
         source="strategy_runners.py:2847, :2987",
         notes="'maxflip's primary output is the partition, not the "
               "alternatives themselves' -- it never lists a member of F_min"),
    dict(candidate_id="superset.max_coverage",
         role="union_discovery", principle="coverage-greedy k-best",
         reports="union (+ support witnesses)",
         can_exclude="only with certified=True",
         object="A* closed by coverage; the alternatives listed are witnesses",
         entry_point="run_superset_strategy(strategy='max_coverage')",
         parameterisation="K, M, k_hard_cap", adapter_status="available",
         soundness="accepted", in_2026_09_registry="yes",
         source="strategy_runners.py:3015",
         notes="stops on always_inactive_empty or the K_EFFECTIVE cap, both "
               "union criteria; 'coverage reaches zero' is coverage OF THE "
               "UNION"),
    dict(candidate_id="superset.expansion",
         role="union_discovery", principle="k-best with an expansion cut",
         reports="union (+ support witnesses)",
         can_exclude="only with certified=True",
         object="A* closed by the Layer-2 exit, or a lower bound on it",
         entry_point="run_superset_strategy(strategy='expansion')",
         parameterisation="K, M, k_hard_cap", adapter_status="available",
         soundness="accepted (lower bound when it stops ambiguously)",
         in_2026_09_registry="yes", source="strategy_runners.py:2622",
         notes="the model-reduction workflow's validated default (STAGE4_STRATEGY)"),
    dict(candidate_id="superset.convergence_kbest",
         role="union_discovery", principle="k-best, convergence stop",
         reports="union (+ support witnesses)",
         can_exclude="only with certified=True",
         object="A* closed when the union stops growing",
         entry_point="run_superset_strategy(strategy='convergence_kbest')",
         parameterisation="K, M, k_hard_cap", adapter_status="available",
         soundness="accepted (lower bound when it stops ambiguously)",
         in_2026_09_registry="yes", source="strategy_runners.py:2623",
         notes="the k-best loop breaks at :3155 once every candidate has been "
               "active once; 12 arms of the replay instead stopped at "
               "ambiguous_stop:cutoff and returned 4, 2 and 10 supports "
               "against a reference family of 10"),
    dict(candidate_id="superset.exhaustive_enumeration",
         role="union_discovery",
         principle="k-best, no stopping heuristic of its own",
         reports="union (+ support witnesses)",
         can_exclude="only with certified=True",
         object="A* closed by the same Layer-2 exit as the other three",
         entry_point="run_superset_strategy(strategy='exhaustive_enumeration')",
         parameterisation="K, M, k_hard_cap", adapter_status="available",
         soundness="accepted (lower bound when it stops ambiguously)",
         in_2026_09_registry="yes", source="strategy_runners.py:2623",
         notes="'exhaustive' names the absence of an EXTRA stopping heuristic, "
               "not exhaustion: it shares the Layer-2 union exit and the "
               "K_EFFECTIVE cap with the other three"),

    # ---------------- family A axes, NEW ----------------------------------
    dict(candidate_id="axis.certified",
         role="AXIS", principle="residual certify pass",
         reports="turns the residual into certified_absent instead of undefined",
         can_exclude="this IS the exclude switch",
         object="whether the arm has an outer bound at all",
         entry_point="run_superset_strategy(certified=True)",
         parameterisation="certified: False (CENSUS) vs True (the model-reduction workflow default)",
         adapter_status="one-line change", soundness="accepted",
         in_2026_09_registry="NO",
         source="mt_lumper/superset_scan.py:524; certified_flag_audit.json",
         notes="at certified=False five of six superset arms never excluded "
               "anything and A+ was the whole universe in all 21 runs each"),
    dict(candidate_id="axis.pool_K_M",
         role="AXIS", principle="cap the enumeration and rank",
         reports="fewer alternatives, union of the top M",
         can_exclude="unchanged",
         object="a ranked sample of F_min instead of all of it",
         entry_point="run_superset_strategy(K=..., M=...)",
         parameterisation="K=10**9,M=10**9 (CENSUS) vs K=10,M=5 (the model-reduction workflow); "
                          "K_EFFECTIVE = min(K, 2*|J|, k_hard_cap)",
         adapter_status="available", soundness="accepted (cap must be reported)",
         in_2026_09_registry="NO",
         source="mt_lumper/superset_scan.py:764 (parsimonious_pool)",
         notes="the model-reduction workflow's 'parsimonious pool' is this parameterisation, not a "
               "separate strategy; ranks by in-subsystem count.  K is capped "
               "at strategy_runners.py:2546, so no registry arm can ever pay "
               "2**q solves and a requested K above 2*|J| changes nothing.  M "
               "feeds top_m_union, a DIAGNOSTIC, and does not truncate the "
               "returned set"),
    dict(candidate_id="axis.parsimony_window",
         role="AXIS", principle="the family definition",
         reports="a different F_min", can_exclude="unchanged",
         object="F_min on the parsimonious face vs F_min outright",
         entry_point="build_shared_context(gap=...)",
         parameterisation="gap=inf omits the row (CENSUS) vs gap=0.05 (the model-reduction workflow)",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="NO",
         source="census_engine_adapter.build_shared_context",
         notes="NEVER neutralise by inflating the RHS; gap=1e6 is the 2026-09 "
               "defect and is kept only as a diagnostic"),
    dict(candidate_id="axis.cardinality_relaxation",
         role="AXIS", principle="the +/-k relaxed family",
         reports="a larger family", can_exclude="unchanged",
         object="F_{k*+k} rather than F_min",
         entry_point="persistent_variable_scan(cardinality_optimality_gap=k) / "
                     "find_alternative_activity_states(min_plus_p=p)",
         parameterisation="0 (CENSUS) vs 100 (BBBLumperConfig default)",
         adapter_status="needs a thin adapter", soundness="accepted",
         in_2026_09_registry="NO", source="a separate workflow's configuration",
         notes="at gap=100 the object is NOT F_min; two registry arms answer a "
               "different question in production than in the replay"),
    dict(candidate_id="axis.subsystem_prior_weight",
         role="AXIS", principle="in-subsystem preference",
         reports="a subsystem-biased sample", can_exclude="unchanged",
         object="F_min ranked by in-subsystem membership",
         entry_point="context.in_subsystem_rxn_ids / s_max",
         parameterisation="empty (CENSUS, s_max=0) vs a declared subsystem set",
         adapter_status="available (needs subsystems defined on the cases)",
         soundness="accepted", in_2026_09_registry="NO",
         source="strategy_runners.py:2367 (MT_LUMP_SUBSYSTEM_LOCK)", notes=""),

    # ---------------- family B: backbone runners --------------------------
    dict(candidate_id="backbone.probing.two_pass",
         role="partition", principle="per-component probing, two passes",
         reports="partition (obligatory / possible / absent / unresolved)",
         can_exclude="yes",
         object="A* over the counted universe at k*, plus the obligatory class",
         entry_point="backbone_by_probing(min_scan_strategy='two_pass')",
         parameterisation="worker_count, max_threads, per_probe_time_limit_sec",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="yes", source="strategy_runners.py:1048",
         notes="shares persistent_variable_scan with "
               "superset.per_reaction_scan -- the two are NOT independent "
               "constructions, and agreement between them is not "
               "corroboration"),
    dict(candidate_id="backbone.probing.proof_first_concurrent",
         role="partition", principle="probing, proof-first, ConcurrentMIP",
         reports="partition (obligatory / possible / absent / unresolved)",
         can_exclude="yes", object="A* at k*, plus the obligatory class",
         entry_point="backbone_by_probing(min_scan_strategy='proof_first_concurrent')",
         parameterisation="concurrent_mip_count=4, max_threads=4",
         adapter_status="available",
         soundness="accepted (four-core stratum: timings not comparable)",
         in_2026_09_registry="yes", source="strategy_runners.py", notes=""),
    dict(candidate_id="backbone.maxflip",
         role="partition", principle="backbone maxflip enumeration",
         reports="partition (it enumerates on the way, but reports the "
                 "partition)",
         can_exclude="yes", object="the backbone partition at k*",
         entry_point="backbone_by_maxflip_enumeration()",
         parameterisation="time_limit_sec, global_time_limit_sec, max_threads, "
                          "concurrent_mip_count",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="yes", source="strategy_runners.py", notes=""),
    dict(candidate_id="backbone.maxflip.concurrent4",
         role="partition", principle="backbone maxflip, 4 envs",
         reports="partition (as backbone.maxflip)", can_exclude="yes",
         object="the backbone partition at k*",
         entry_point="backbone_by_maxflip_enumeration(concurrent_mip_count=4)",
         parameterisation="max_threads=4", adapter_status="available",
         soundness="accepted (four-core stratum)", in_2026_09_registry="yes",
         source="strategy_runners.py", notes=""),
    dict(candidate_id="backbone.hybrid_lprefix_probe",
         role="partition", principle="L-prefix then probe the remainder",
         reports="partition (obligatory / possible / absent / unresolved)",
         can_exclude="yes", object="A* at k*, plus the obligatory class",
         entry_point="backbone_hybrid_lprefix_probe(L=20)",
         parameterisation="L, probe_time_limit_sec", adapter_status="available",
         soundness="accepted (k* not derivable: z* is the probe sub-pool's)",
         in_2026_09_registry="yes", source="strategy_runners.py:1563", notes=""),
    dict(candidate_id="backbone.hybrid_maxflip_probe",
         role="partition", principle="maxflip then probe the remainder",
         reports="partition (obligatory / possible / absent / unresolved)",
         can_exclude="yes", object="A* at k*, plus the obligatory class",
         entry_point="backbone_hybrid_maxflip_probe()",
         parameterisation="maxflip_*_time_limit_sec, probe_*",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="yes", source="strategy_runners.py", notes=""),

    # ---------------- family F: the family enumerator CENSUS built --------
    dict(candidate_id="census.family_enumeration",
         role="family_enumerator",
         principle="no-good cuts to proof-eligible exhaustion",
         reports="family (+ a separate completeness state)",
         can_exclude="yes, and only on a proof-eligible exhaustion",
         object="F_min itself, listed, with whether any member remains",
         entry_point="census_family_enumerator.enumerate_family()",
         parameterisation="max_attempts, min_plus_p, activity_variable_type, "
                          "accept_pruned_status_as_proof",
         adapter_status="available", soundness="accepted",
         in_2026_09_registry="NO (built 2026-09-25)",
         source="scripts/census/census_family_enumerator.py",
         notes="the registry had no family enumerator at all, so the chapter's "
               "union-versus-family contrast had nothing to compare against.  "
               "Wraps find_alternative_activity_states and only ever moves its "
               "claim DOWN: it refuses a pruned status as a proof, voids the "
               "proof if any numerically-invalid candidate was cut, and "
               "reports |F_min|+1 as the attempts a proof would have needed "
               "beside the attempts requested"),

    # ---------------- family C: the model-reduction workflow routes, NEW ------------------------
    dict(candidate_id="reduction.subsystem_prior",
         role="single_witness", principle="one lexicographic solve",
         reports="one optimal solution, labelled as a partition",
         can_exclude="claims to, without evidence",
         object="ONE minimum-cardinality solution, subsystem-biased",
         entry_point="_solve_lexicographic_with_subsystem_prior()",
         parameterisation="in_subsystem_rxn_ids",
         adapter_status="needs a thin adapter", soundness="DIAGNOSTIC ONLY",
         in_2026_09_registry="NO",
         source="mt_lumper/superset_scan.py:282, :849",
         notes="surfaces one solution's active set as always_present and its "
               "complement as always_absent; the code says it has no such "
               "distinction to report"),
    dict(candidate_id="reduction.alternatives_l1_bounded",
         role="family_enumerator",
         principle="integer cuts under an L1 parsimony bound",
         reports="family", can_exclude="no (enumeration only)",
         object="F_min intersected with the (1+eps) L1-parsimony ball",
         entry_point="find_alternative_activity_states("
                     "additional_constraints_for_base=[L1 bound], min_plus_p=0)",
         parameterisation="eps, K, max_attempts",
         adapter_status="needs a thin adapter", soundness="accepted",
         in_2026_09_registry="NO",
         source="mt_lumper/alternative_enumeration_strategy.py",
         notes="the parsimony window is PART OF THE OBJECT here, not "
               "neutralised -- a different family definition, compare, "
               "do not merge"),
    dict(candidate_id="reduction.alt_states.directional",
         role="family_enumerator", principle="enumerate on FU or BU, not NU",
         reports="family over a DIRECTIONAL activity variable",
         can_exclude="no", object="F_min over forward- or reverse-use",
         entry_point="find_alternative_activity_states("
                     "activity_variable_type='FU'|'BU')",
         parameterisation="activity_variable_type",
         adapter_status="needs a thin adapter", soundness="accepted",
         in_2026_09_registry="NO",
         source="alternative_states.py:762",
         notes="a DIFFERENT counted universe: directional use, not net "
               "activity.  Only meaningful if the chapter defines it"),
    dict(candidate_id="reduction.per_alternative_full_focus",
         role="family_enumerator",
         principle="exhaustive cuts over the FULL objective set",
         reports="family", can_exclude="no",
         object="F_min in the lumpGEM 2017 sense",
         entry_point="find_alternative_activity_states("
                     "reaction_focus=scan_objective_rxns)",
         parameterisation="reaction_focus",
         adapter_status="needs a thin adapter", soundness="accepted",
         in_2026_09_registry="NO",
         source="bbb_lumper/per_alternative_strategy.py",
         notes="the W19 fix: scoping reaction_focus to the superset drifts off "
               "the master face (2044 vs z*=2083).  CENSUS's four enumerators "
               "were audited and are clean"),

    # ---------------- family D: unavailable -------------------------------
    dict(candidate_id="foreign.dorfman_group_scan",
         role="unavailable", principle="Dorfman group testing",
         reports="union", can_exclude="unknown", object="A* at k*",
         entry_point="persistent_variable_scan(use_dorfman_group_testing=True)",
         parameterisation="dorfman_initial_group_size, dorfman_num_processes",
         adapter_status="needs an ENGINE signature change",
         soundness="unavailable", in_2026_09_registry="yes",
         source="census_engine_adapter.FAMILY_C_UNAVAILABLE",
         notes="the scan branch's call list does not include the flag; also "
               "needs a serialized MILP file and an external witness"),
    dict(candidate_id="foreign.persistent_variable_backbone_scan",
         role="unavailable", principle="backbone scan",
         reports="union", can_exclude="no",
         object="unsound: no undefined bucket",
         entry_point="backbone_scan.py (call site commented out)",
         parameterisation="-", adapter_status="dead code",
         soundness="unavailable", in_2026_09_registry="yes",
         source="min_network.py:770-781, backbone_scan.py:866",
         notes="anything unproven is silently labelled optional"),

    # ---------------- family E: soundness diagnostics ---------------------
    dict(candidate_id="diag.trust_pruned_status",
         role="DIAGNOSTIC", principle="a status string as an absence proof",
         reports="unsound exclusions", can_exclude="unsoundly",
         object="the pre-2026-09-14 defect",
         entry_point="STOIKA_TRUST_PRUNED_STATUS=1",
         parameterisation="env var", adapter_status="available",
         soundness="DIAGNOSTIC ONLY (harness refuses the arm)",
         in_2026_09_registry="NO (was a defect, now a named arm)",
         source="persistent_scan_worker.absence_status_certifies",
         notes="every acceptance is announced and counted; the arm is refused "
               "on PERMISSION, not on use"),
    dict(candidate_id="diag.topology_grouping",
         role="DIAGNOSTIC", principle="minimise coupled GROUPS",
         reports="a non-matching family", can_exclude="yes, of the wrong object",
         object="minimum number of coupled groups, not components",
         entry_point="use_topology_preprocessing=True",
         parameterisation="flag", adapter_status="available",
         soundness="DIAGNOSTIC ONLY", in_2026_09_registry="NO (was a defect)",
         source="census_engine_adapter.run_family_b",
         notes="on F2 it establishes 2 of 3 components falsely"),
    dict(candidate_id="diag.dense_phi_cut",
         role="DIAGNOSTIC", principle="legacy dense flip-forcing cut",
         reports="a silently under-counted support", can_exclude="unsoundly",
         object="the false-infeasibility failure mode",
         entry_point="run_superset_strategy(strategy='maxflip', sparse_phi=False)",
         parameterisation="sparse_phi", adapter_status="available",
         soundness="DIAGNOSTIC ONLY", in_2026_09_registry="NO",
         source="strategy_runners.py:3640",
         notes="'can let MILP presolve certify a false infeasibility and "
               "silently under-count the support at biological flux scales'"),
    dict(candidate_id="diag.undefined_as_optional",
         role="DIAGNOSTIC", principle="lenient labelling of the unproven",
         reports="an unsound inner bound", can_exclude="no",
         object="the 'undefined becomes optional' failure mode",
         entry_point="solve_certified_superset(undefined_as_optional=True)",
         parameterisation="flag", adapter_status="available",
         soundness="DIAGNOSTIC ONLY", in_2026_09_registry="NO",
         source="strategy_runners.py:1916", notes=""),
    dict(candidate_id="diag.inflated_parsimony_rhs",
         role="DIAGNOSTIC", principle="neutralise a row by inflating its RHS",
         reports="false infeasibilities", can_exclude="unsoundly",
         object="the 2026-09-11 harness defect",
         entry_point="build_shared_context(gap=1e6)",
         parameterisation="gap", adapter_status="available",
         soundness="DIAGNOSTIC ONLY", in_2026_09_registry="NO (was the defect)",
         source="scan_probe_diagnosis_*.json",
         notes="feasibility is non-monotone in the RHS of a <= row"),
    dict(candidate_id="diag.maxflip_early_stop",
         role="DIAGNOSTIC", principle="a hidden stopping rule",
         reports="a time-limited prefix as if converged", can_exclude="unchanged",
         object="the early-stop / wall-clock reporting failure mode",
         entry_point="run_superset_strategy(maxflip_early_stop_phi=1 vs None, "
                     "maxflip_global_time_limit_sec=600 vs inf)",
         parameterisation="maxflip_early_stop_phi, maxflip_*_time_limit_sec",
         adapter_status="available", soundness="accepted if REPORTED",
         in_2026_09_registry="NO",
         source="strategy_runners.py:1918-1928",
         notes="hard-coded at 600 s until 2026-08-06, which made maxflip the "
               "only strategy in the family carrying a wall"),
]


#: The claims this table is quoted for, asserted against the table itself.
#:
#: Each one was true when written and each one is the kind of statement that
#: quietly stops being true when a row is edited, which is why they are checked
#: at build time rather than repeated in prose.
def check_invariants(rows: list[dict]) -> list[str]:
    """Return the invariants checked, or raise on the first that fails."""
    by_id = {r["candidate_id"]: r for r in rows}
    in_registry = [r for r in rows if r["in_2026_09_registry"] == "yes"]
    checked: list[str] = []

    offenders = [r["candidate_id"] for r in in_registry
                 if r["role"] == "family_enumerator"]
    assert not offenders, (
        "the 2026-09 registry is supposed to contain NO family enumerator, but "
        f"{offenders} are typed as one")
    checked.append(
        f"no family enumerator among the {len(in_registry)} registry arms")

    fam = [r["candidate_id"] for r in rows if r["role"] == "family_enumerator"]
    assert fam, "a chapter that contrasts union with family needs at least one"
    assert "census.family_enumeration" in fam
    checked.append(f"{len(fam)} family enumerator(s) exist as candidates: "
                   f"{', '.join(fam)}")

    four = ["superset.max_coverage", "superset.expansion",
            "superset.convergence_kbest", "superset.exhaustive_enumeration"]
    for cid in four:
        assert by_id[cid]["role"] == "union_discovery", (
            f"{cid} stops on the Layer-2 union criterion; it is not a family "
            "enumerator")
    checked.append("the four k-best/coverage arms are union discovery")

    backbone = [r for r in rows if r["candidate_id"].startswith("backbone.")]
    assert backbone and all(r["role"] == "partition" for r in backbone), (
        "every backbone arm returns a four-way partition with an obligatory "
        "class")
    checked.append(f"all {len(backbone)} backbone arms are partition producers")

    shared = ("superset.per_reaction_scan", "backbone.probing.two_pass")
    for cid in shared:
        assert "persistent_variable_scan" in by_id[cid]["notes"], (
            f"{cid} must record that it shares persistent_variable_scan; "
            "agreement between the two is not corroboration")
    checked.append("the shared persistent_variable_scan is recorded on both "
                   "arms that reach it")

    assert len({r["candidate_id"] for r in rows}) == len(rows), "duplicate id"
    checked.append(f"{len(rows)} distinct candidate ids")
    return checked


def main() -> int:
    invariants = check_invariants(ROWS)
    cost = {}
    if COST.exists():
        for r in json.loads(COST.read_text())["rows"]:
            if r["tier"] == "biological":
                cost[r["method_id"]] = r

    OUTDIR.mkdir(parents=True, exist_ok=True)
    cols = [*COLUMNS, "measured_solves_median", "measured_solves_max",
            "measured_wall_sec_median"]
    path = OUTDIR / "strategy_candidates.tsv"
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in ROWS:
            c = cost.get(r["candidate_id"], {})
            w.writerow({**r,
                        "measured_solves_median": c.get("solves_median", ""),
                        "measured_solves_max": c.get("solves_max", ""),
                        "measured_wall_sec_median": c.get("wall_sec_median", "")})
    # The three cost columns are empty for every non-biological arm, so those
    # rows end in tabs -- which the repository's trailing-whitespace pre-commit
    # hook strips, editing the file after it was written.  Normalise here so
    # the artefact is already in the form the hook would leave it.
    path.write_text(
        "\n".join(ln.rstrip() for ln in path.read_text().splitlines()) + "\n")

    by_role: dict[str, list[str]] = {}
    for r in ROWS:
        by_role.setdefault(r["role"], []).append(r["candidate_id"])
    new = [r["candidate_id"] for r in ROWS
           if r["in_2026_09_registry"].startswith("NO")]

    print(f"{len(ROWS)} candidate arms, {len(new)} of them new since the "
          f"2026-09 registry")
    print()
    role_order = ("union_closer", "union_discovery", "partition",
                  "family_enumerator", "single_witness", "AXIS", "DIAGNOSTIC",
                  "unavailable")
    unlisted = sorted(set(by_role) - set(role_order))
    assert not unlisted, f"role(s) with no place in the report: {unlisted}"
    for role in role_order:
        ids = by_role.get(role, [])
        print(f"{role:18s} {len(ids):>2d}  {', '.join(ids)}")
    print()
    for line in invariants:
        print(f"  checked: {line}")
    print()
    print("new since 2026-09:", ", ".join(new))
    print()
    print("wrote", path.relative_to(REPO))

    (DOC / "strategy_candidates_v2.json").write_text(json.dumps({
        "n_candidates": len(ROWS),
        "n_new_since_2026_09": len(new),
        "by_role": by_role,
        "role_definitions": {
            "union_closer": "decides every counted component; never lists a "
                            "member of F_min",
            "union_discovery": "lists some supports as witnesses but stops on "
                               "a UNION criterion, so the list is a by-product",
            "partition": "reports obligatory / possible / absent / unresolved",
            "family_enumerator": "lists members of F_min and reports whether "
                                 "any remain",
            "single_witness": "one optimal solution, labelled as if it were a "
                              "proof",
            "AXIS": "a parameterisation of another arm, not an arm",
            "DIAGNOSTIC": "an instrument for exhibiting a failure mode",
            "unavailable": "not reachable without an engine change",
        },
        "invariants_checked": invariants,
        "retyped_utc": "2026-09-25",
        "retyping_note": (
            "max_coverage / expansion / convergence_kbest / "
            "exhaustive_enumeration were typed family_enumerator until "
            "2026-09-25.  All four leave on the Layer-2 early exit "
            "(strategy_runners.py:3155), which fires once every candidate has "
            "been active at least once -- a UNION criterion.  The six "
            "backbone.* arms were split between union_closer and "
            "family_enumerator and are all partition producers.  The "
            "consequence: no arm in the 2026-09 registry enumerates a family."
        ),
        "new": new,
        "rows": ROWS,
    }, indent=2) + "\n")
    print("wrote", (DOC / "strategy_candidates_v2.json").relative_to(REPO))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
