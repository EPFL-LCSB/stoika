"""Correctness suite of the controlled FBA/TFA benchmark (PI spec section 5).

Toy checks compare IDENTITIES (sets of counted reaction names), never counts, against an
independent brute-force oracle (every subset of J and every direction, one scipy/HiGHS LP
each, written from the network definition, not from the frozen JSON or the SMT encoding).
Core checks use the frozen E. coli core family of the benchmark.

Run (single process; the exact solvers use one thread):
  CENSUS_TEST_LEDGER=$(mktemp -d)/l.jsonl python -m pytest tests/census/test_fba_tfa_benchmark.py -o addopts="" -q
"""
from __future__ import annotations

from fractions import Fraction
import hashlib
from pathlib import Path
import sys

import pytest

BENCH = Path(__file__).resolve().parents[2] / "scripts/census/benchmark/fba_tfa"
sys.path.insert(0, str(BENCH))

import bench_common as bc  # noqa: E402

for _module in ("z3", "cvc5"):
    pytest.importorskip(_module, reason=f"{_module} is not installed: exact toolchain of docs/census/TOOLCHAIN.md")

#: Inputs that a clean checkout does not hold: the benchmark records and the frozen core
#: families (CENSUS data archive), and the pinned Ethos checker with its CPC signatures.
HAVE_RECORDS = (bc.EXPERIMENT / "manifest.json").is_file() and all(
    (bc.FROZEN / f"core_{arm}.json.gz").is_file() for arm in ("fba", "tfa"))
HAVE_PROOF_TOOLS = any((folder / "ethos").is_file()
                       for folder in (bc.EXPERIMENT / "proof_tools", bc.PROOF_TOOLS_SOURCE))
NO_RECORDS = ("needs the benchmark records and the frozen core families under results/census/ "
              "(CENSUS data archive, docs/census/DATA.md)")
NO_PROOF_TOOLS = ("needs the pinned Ethos checker and CPC signatures (docs/census/TOOLCHAIN.md) in "
                  "the benchmark's proof_tools folder")
needs_records = pytest.mark.skipif(not HAVE_RECORDS, reason=NO_RECORDS)
needs_proof_tools = pytest.mark.skipif(not HAVE_PROOF_TOOLS, reason=NO_PROOF_TOOLS)

from bench_arms import RunContext, run_arm, summarize  # noqa: E402
from bench_engine import Z3Session, ensure_proof_tools  # noqa: E402
from bench_family import Family, assert_nesting, build_spec  # noqa: E402
from bench_validate import validate_point  # noqa: E402
from census_rational_smt import digest  # noqa: E402
import toys  # noqa: E402

CEILINGS = (5, 3)


def ids(sets):
    return {bc.support_id(s) for s in sets}


@pytest.fixture(scope="module")
def toy():
    if not HAVE_PROOF_TOOLS:
        pytest.skip(NO_PROOF_TOOLS)
    ensure_proof_tools()
    return toys.build_families("toy_branch")


@pytest.fixture(scope="module")
def oracle():
    return {(c, thermo): toys.oracle_supports("toy_branch", c, thermo=thermo)
            for c in CEILINGS for thermo in (False, True)}


@pytest.fixture(scope="module")
def runs(toy, tmp_path_factory):
    fba, tfa = toy
    root = tmp_path_factory.mktemp("toy_runs")
    out = {}
    for c in CEILINGS:
        for arm in "ABCDE":
            ctx = RunContext(root / f"C{c}_{arm}", arm=arm, ceiling=c, seed=0, budget_s=120)
            run_arm(ctx, arm, fba, tfa)
            out[(c, arm)] = {"summary": summarize(ctx.folder), "folder": ctx.folder,
                             "events": bc.read_jsonl(ctx.folder / "events.jsonl")}
    return out


def supports_of(run, stage):
    return {e["support_id"] for e in run["events"] if e["event"] == "support" and e["stage"] == stage}


def witness(run, sid, role):
    for w in bc.read_jsonl(run["folder"] / "witnesses.jsonl"):
        if w["support_id"] == sid and w["role"] == role:
            return {k: Fraction(v) for k, v in w["point"].items()}
    raise KeyError(sid)


# ---------------------------------------------------------------- family and nesting

def test_toy_tfa_family_is_fba_family_plus_additions(toy):
    fba, tfa = toy
    rep = assert_nesting(fba, tfa)
    assert rep["nested"] and rep["added_indicators"] == 25
    broken = Family("tfa", {**tfa.data, "variables": [dict(v, ub=5.0) if v["name"] == "R3" else v
                                                      for v in tfa.data["variables"]]}, tfa.counted, tfa.epsilon)
    with pytest.raises(ValueError):
        assert_nesting(fba, broken)


def test_query_fingerprint_binds_cuts_pattern_and_ceiling(toy):
    fba, _ = toy
    base = build_spec(fba, 5)
    assert base["sha256"] == digest({k: v for k, v in base.items() if k != "sha256"})
    shas = {base["sha256"], build_spec(fba, 4)["sha256"], build_spec(fba, 5, cuts=[["R3"]])["sha256"],
            build_spec(fba, 5, pattern=["R3"])["sha256"], build_spec(fba, 5, unseen=["R5"])["sha256"]}
    assert len(shas) == 5


# ---------------------------------------------------------------- 1. all expected supports, incl. supersets

@pytest.mark.parametrize("c", CEILINGS)
def test_A_returns_every_expected_fba_support_including_supersets(runs, oracle, c):
    run = runs[(c, "A")]
    got = supports_of(run, "enumerate_fba")
    assert got == ids(oracle[(c, False)])
    assert run["summary"]["enumeration"]["enumerate_fba"]["complete"]
    if c == 5:  # feasible supersets, not only minimal supports
        assert {"R3", "R1+R3", "R1+R2+R3", "R1+R2+R3+R4", "R1+R2+R3+R4+R5"} <= got


# ---------------------------------------------------------------- 2. no duplicates from fluxes or directions

def test_directions_and_fluxes_do_not_duplicate_supports(runs):
    run = runs[(5, "A")]
    listed = [e["support_id"] for e in run["events"] if e["event"] == "support"]
    assert len(listed) == len(set(listed))
    assert not run["summary"]["defects"]
    # {R3, R4} has FBA realisations with R4 forwards (parallel) and backwards (cycle): one support.
    assert toys._lp_feasible("toy_branch", {"R3", "R4"}, {"R3": 1, "R4": 1}, False)
    assert toys._lp_feasible("toy_branch", {"R3", "R4"}, {"R3": 1, "R4": -1}, False)
    assert listed.count("R3+R4") == 1


# ---------------------------------------------------------------- 3. the TFA filter is existential

def test_B_filter_is_existential_not_an_extension_of_one_fba_vector(toy, runs):
    fba, tfa = toy
    # An FBA realisation of {R3, R4} with R4 forwards: valid in the FBA family ...
    v = {"EX_in": 1, "U1": 1, "R1": 0, "R2": 0, "R3": Fraction(1, 2), "R4": Fraction(1, 2), "R5": 0,
         "UX": Fraction(1, 2), "EX_out": 1}
    rep = validate_point(fba, {k: str(x) for k, x in v.items()}, ceiling=5, pattern={"R3", "R4"})
    assert rep["valid"], rep["failures"]
    # ... that has NO TFA extension (exact: fix every FBA flux and ask the TFA family) ...
    session = Z3Session(build_spec(tfa, 5), seed=0)
    for j, x in v.items():
        session.add(["eq", ["var", j], ["num", Fraction(x).numerator, Fraction(x).denominator]])
    assert session.check(timeout_sec=60)["status"] == "unsat"
    assert not toys._lp_feasible("toy_branch", {"R3", "R4"}, {"R3": 1, "R4": 1}, True)
    # ... yet the support is TFA-feasible through another realisation, and B accepts it.
    b = runs[(5, "B")]["summary"]["filter"]
    assert b["classes"]["R3+R4"] == "feasible_W"
    w = witness(runs[(5, "B")], "R3+R4", "B_filter")
    assert w["R4"] < 0 < w["R3"]
    # In B's own run: wherever the extension of B's first FBA vector failed, the support was
    # still accepted through the existential query (and this happens at least once here).
    events = runs[(5, "B")]["events"]
    ext = {e["support_id"]: e["status"] for e in events if e["event"] == "filter_query" and e["path"] == "extension"}
    via_existential = [e["support_id"] for e in events if e["event"] == "filter" and e.get("path") == "existential"
                       and e["result"] == "feasible"]
    assert via_existential and all(ext[s] == "unsat" for s in via_existential)
    for sid in via_existential:
        assert witness(runs[(5, "B")], sid, "B_enumerate_fba")["R4"] > 0   # the first FBA vector runs R4 forwards
        assert witness(runs[(5, "B")], sid, "B_filter")["R4"] < 0          # the accepted TFA realisation


# ---------------------------------------------------------------- 4. uncounted reactions keep their freedom

def test_uncounted_reactions_keep_their_original_freedom(toy, runs):
    fba, _ = toy
    spec = build_spec(fba, 5)
    assert set(spec["cardinality_encoding"]["counted_activity_bits"]) == set(fba.counted)
    assert "U1" not in spec["active_names"] and "U1" in spec["real_names"]
    # {R3} alone needs the uncounted route U1 (A -> B) to carry flux.
    for arm, stage in (("A", "enumerate_fba"), ("C", "enumerate_tfa")):
        assert "R3" in supports_of(runs[(5, arm)], stage)
        assert witness(runs[(5, arm)], "R3", stage)["U1"] > 0


# ---------------------------------------------------------------- 5. B and C: identical TFA support identities

@pytest.mark.parametrize("c", CEILINGS)
def test_B_and_C_return_identical_tfa_support_identities(runs, oracle, c):
    b = runs[(c, "B")]["summary"]["filter"]
    assert b["tfa_support_count_complete"]
    c_ids = supports_of(runs[(c, "C")], "enumerate_tfa")
    assert set(b["tfa_support_ids"]) == c_ids == ids(oracle[(c, True)])


# ---------------------------------------------------------------- 6. B, C, D: identical TFA reaction identities

@pytest.mark.parametrize("c", CEILINGS)
def test_B_C_D_return_identical_tfa_unions_when_complete(runs, oracle, c):
    expected = sorted(set().union(*oracle[(c, True)]))
    unions = {}
    for arm in "BCD":
        u = runs[(c, arm)]["summary"]["union"]
        assert u["complete"], arm
        unions[arm] = u["complete_union"]
    assert unions["B"] == unions["C"] == unions["D"] == expected
    fba_expected = sorted(set().union(*oracle[(c, False)]))
    assert runs[(c, "A")]["summary"]["union"]["complete_union"] == fba_expected
    assert runs[(c, "E")]["summary"]["union"]["complete_union"] == fba_expected


def test_B_union_closure_argument_is_recorded(runs):
    arg = runs[(5, "B")]["summary"]["union"]["argument"]
    assert arg["fba_enumeration"] == "certified exhaustive (Q)"
    assert set(arg["union"]) == {"R1", "R2", "R3", "R4"}


# ---------------------------------------------------------------- 7. nesting: TFA inside FBA

@pytest.mark.parametrize("c", CEILINGS)
def test_tfa_supports_and_participants_lie_inside_the_fba_family(runs, c):
    assert supports_of(runs[(c, "C")], "enumerate_tfa") <= supports_of(runs[(c, "A")], "enumerate_fba")
    assert set(runs[(c, "D")]["summary"]["union"]["complete_union"]) <= \
        set(runs[(c, "E")]["summary"]["union"]["complete_union"])
    # every TFA witness of C was also validated against the FBA family (flux part)
    assert not runs[(c, "C")]["summary"]["defects"]


# ---------------------------------------------------------------- evidence levels and the pipeline

def test_exhaustion_query_is_qualified_with_ethos_and_bound_to_its_fingerprint(runs):
    run = runs[(5, "C")]
    q = next(e for e in run["events"] if e["event"] == "qualification")
    assert q["label"] == "qualified_negative" and q["ethos"] == "correct"
    spec = bc.load(run["folder"] / "queries" / "enumerate_tfa_exhaustion_spec.json.gz")
    assert spec["sha256"] == q["query_sha256"] == digest({k: v for k, v in spec.items() if k != "sha256"})
    assert len(spec["query"]["blocked_supports"]) == len(supports_of(run, "enumerate_tfa"))
    z3r = bc.load(run["folder"] / "raw" / "enumerate_tfa_exhaustion_z3_worker.json.gz")
    cvr = bc.load(run["folder"] / "raw" / "enumerate_tfa_exhaustion_cvc5_worker.json.gz")
    assert z3r["query_sha256"] == cvr["query_sha256"] == spec["sha256"]
    assert z3r["status"] == cvr["status"] == "unsat"


def test_a_satisfiable_query_is_never_promoted_to_an_exclusion(toy, tmp_path):
    from bench_engine import qualify
    fba, _ = toy
    spec = build_spec(fba, 5, unseen=["R5"])
    ctx = RunContext(tmp_path / "q", arm="E", ceiling=5, seed=0, budget_s=60)
    q = qualify(spec, fba, seed=0, folder=ctx.folder, key="sat_control", remaining=ctx.remaining,
                ledger=ctx.ledger, validate=lambda p: validate_point(fba, p, ceiling=5, unseen=["R5"]))
    assert q["label"] == "exact_point" and q["positive"]["valid"]


def test_validator_rejects_points_below_epsilon_or_off_pattern(toy):
    fba, _ = toy
    v = {"EX_in": "1", "U1": "1", "R1": "0", "R2": "0", "R3": "1", "R4": "0", "R5": "0", "UX": "1", "EX_out": "1"}
    assert validate_point(fba, v, ceiling=5, pattern={"R3"})["valid"]
    assert not validate_point(fba, v, ceiling=5, pattern={"R3", "R4"})["valid"]
    tiny = dict(v, U1="1/2", R1="1/2000", R3="1/2", EX_in="1/2", UX="1/2", EX_out="1/2")
    assert not validate_point(fba, tiny, ceiling=5)["valid"]   # R1 active below epsilon; EX_out below the task


# ---------------------------------------------------------------- one epsilon: the frozen double of 1e-6

EPS6_C = 4


@pytest.fixture(scope="module")
def eps6(tmp_path_factory):
    if not HAVE_PROOF_TOOLS:
        pytest.skip(NO_PROOF_TOOLS)
    ensure_proof_tools()
    fba, tfa = toys.build_families("toy_eps6")
    root = tmp_path_factory.mktemp("eps6_runs")
    out = {}
    for arm in "ABCDE":
        ctx = RunContext(root / f"C{EPS6_C}_{arm}", arm=arm, ceiling=EPS6_C, seed=0, budget_s=120)
        run_arm(ctx, arm, fba, tfa)
        out[arm] = {"summary": summarize(ctx.folder), "folder": ctx.folder,
                    "events": bc.read_jsonl(ctx.folder / "events.jsonl")}
    return fba, tfa, out


def test_validator_accepts_activity_at_the_frozen_binary_epsilon():
    fba, _ = toys.build_families("toy_eps6")
    eps = Fraction(fba.epsilon)
    assert eps < Fraction(1, 10**6)                     # the frozen value lies below 10^-6
    v = {"EX_in": "1", "U1": str(1 - eps), "R1": str(eps), "R2": "0", "R3": "1", "R4": "0", "EX_out": "1"}
    report = validate_point(fba, v, ceiling=EPS6_C)
    assert report["valid"], report["failures"]
    assert report["active_in_decimal_band"] == ["R1"]   # recorded as an annotation, not a failure
    half = dict(v, U1=str(1 - eps / 2), R1=str(eps / 2))
    report = validate_point(fba, half, ceiling=EPS6_C)
    assert not report["valid"] and any("active below epsilon" in f for f in report["failures"])


def test_arms_complete_and_agree_at_the_frozen_epsilon(eps6):
    _, _, runs = eps6
    for arm in "ABCDE":
        assert not runs[arm]["summary"]["defects"], (arm, runs[arm]["summary"]["defects"])
    fba_oracle = toys.oracle_supports("toy_eps6", EPS6_C, thermo=False)
    tfa_oracle = toys.oracle_supports("toy_eps6", EPS6_C, thermo=True)
    assert len(fba_oracle) == 8 and len(tfa_oracle) == 4
    assert supports_of(runs["A"], "enumerate_fba") == ids(fba_oracle)
    assert supports_of(runs["C"], "enumerate_tfa") == ids(tfa_oracle)
    b = runs["B"]["summary"]["filter"]
    assert b["tfa_support_count_complete"] and set(b["tfa_support_ids"]) == ids(tfa_oracle)
    fba_union, tfa_union = sorted(set().union(*fba_oracle)), sorted(set().union(*tfa_oracle))
    for arm, expected in (("A", fba_union), ("E", fba_union), ("B", tfa_union), ("C", tfa_union), ("D", tfa_union)):
        u = runs[arm]["summary"]["union"]
        assert u["complete"] and u["complete_union"] == expected, arm
    # every support holding R1 was realised at exactly the frozen double, and that is annotated
    band = [e for e in runs["A"]["events"] if e["event"] == "support" and "R1" in e["members"]]
    assert band and all("R1" in e["active_in_decimal_band"] for e in band)


@needs_records
def test_arm_order_reproduces_the_frozen_manifest():
    from driver import arm_order
    manifest = bc.load(bc.EXPERIMENT / "manifest.json")
    for block, order in manifest["arm_orders_main"].items():
        c, s = block.split("_")
        assert arm_order("ABCDE", int(c[1:]), int(s[1:]), bc.EXPERIMENT_TAG) == order, block


# ---------------------------------------------------------------- core model

@pytest.fixture(scope="module")
def core():
    if not HAVE_RECORDS:
        pytest.skip(NO_RECORDS)
    from bench_family import load_core
    return load_core(rebuild=True)


def test_core_family_rebuilds_identically_and_is_nested(core):
    fba, tfa, info = core
    assert info["nesting"]["nested"] and len(fba.counted) == 75
    assert fba.source["rebuilt_identical"] and tfa.source["rebuilt_identical"]
    assert tfa.data["sha256"].startswith("10ac6557") and fba.data["sha256"].startswith("02a04fea")


def test_core_witness36_revalidates_exactly(core):
    fba, tfa, _ = core
    w = bc.load(bc.EXPERIMENT / "witness" / "witness36_core_tfa_C37_z3_seed0.json.gz")
    recorded = bc.load(bc.EXPERIMENT / "witness" / "witness36_validation.json")
    rep = validate_point(tfa, w["point"], ceiling=36, nesting_family=fba)
    assert rep["valid"], rep["failures"]
    assert rep["size"] == 36 and rep["support"] == recorded["support"]["support"]
    assert hashlib.sha256((bc.EXPERIMENT / "witness" / "witness36_core_tfa_C37_z3_seed0.json.gz").read_bytes()
                          ).hexdigest() == recorded["inputs"]["worker_sha256"]


def test_core_B_filter_path_accepts_the_witness36_support(core):
    """B's filter on the core, as arm_filter runs it: an FBA vector of the exact support (fixed-pattern
    FBA query), then the TFA fixed-pattern query with every FBA-family flux fixed to it (the extension
    step). The full existential step on this support takes > 10 min with z3 (probed 2026-11-26), so the
    suite exercises it on the toy network only."""
    fba, tfa, _ = core
    w = bc.load(bc.EXPERIMENT / "witness" / "witness36_core_tfa_C37_z3_seed0.json.gz")
    support = sorted(j for j in tfa.counted if Fraction(w["point"][j]) != 0)
    f = Z3Session(build_spec(fba, 36, pattern=support), seed=0).check(timeout_sec=120)
    assert f["status"] == "sat"
    assert validate_point(fba, f["point"], ceiling=36, pattern=support)["valid"]
    session = Z3Session(build_spec(tfa, 36, pattern=support), seed=0)
    for v in fba.data["variables"]:
        if v["name"] in session.x:
            x = Fraction(f["point"][v["name"]])
            session.add(["eq", ["var", v["name"]], ["num", x.numerator, x.denominator]])
    r = session.check(timeout_sec=600)
    assert r["status"] == "sat"
    rep = validate_point(tfa, r["point"], ceiling=36, pattern=support, nesting_family=fba)
    assert rep["valid"], rep["failures"]


CORE_SMALL_C = 20  # below every known core support size (FBA and TFA minima are >= 34 numerically)


@pytest.fixture(scope="module")
def core_small(core, tmp_path_factory):
    fba, tfa, _ = core
    ensure_proof_tools()
    root = tmp_path_factory.mktemp("core_small")
    out = {}
    for arm in "ABCDE":
        ctx = RunContext(root / arm, arm=arm, ceiling=CORE_SMALL_C, seed=0, budget_s=600)
        run_arm(ctx, arm, fba, tfa)
        out[arm] = summarize(ctx.folder)
    return out


def test_core_small_ceiling_runs_agree_and_certify_their_empty_families(core_small):
    for arm, s in core_small.items():
        assert not s["defects"], arm
        assert s["union"]["complete"], arm
        assert s["union"]["complete_union"] == [], arm
    for arm, stage in (("A", "enumerate_fba"), ("C", "enumerate_tfa"), ("B", "B_enumerate_fba")):
        e = core_small[arm]["enumeration"][stage]
        assert e["complete"] and e["support_count"] == 0
        assert e["exhaustion_qualification"]["label"] == "qualified_negative"
        assert e["exhaustion_qualification"]["ethos"] == "correct"
    for arm in "DE":
        assert core_small[arm]["census"]["residual_qualification"]["label"] == "qualified_negative"
    assert core_small["B"]["union"]["evidence"] == "Q"


# ---------------------------------------------------------------- driver: process groups, ledger, resume

@needs_proof_tools
def test_driver_runs_process_groups_and_resumes_without_repeating_final_runs():
    import subprocess
    import uuid
    out = bc.EXPERIMENT / "correctness" / "pytest_driver" / uuid.uuid4().hex[:12]
    cmd = [sys.executable, str(BENCH / "driver.py"), "--arms", "D,E", "--ceilings", "5", "--seeds", "0",
           "--budget-s", "60", "--memory-gib", "8", "--global-limit-s", "300", "--family", "toy_branch",
           "--out", str(out)]
    for _ in range(2):
        subprocess.run(cmd, cwd=bc.REPO, check=True, capture_output=True, timeout=600)
    ledger = bc.read_jsonl(out / "attempt_ledger.jsonl")
    started = [e["run_id"] for e in ledger if e["event"] == "run_started"]
    assert sorted(started) == ["C5_s0_D", "C5_s0_E"]          # the second invocation repeated nothing
    assert sum(e["event"] == "driver_started" for e in ledger) == 2
    for run_id in started:
        fin = bc.load(out / "runs" / run_id / "final.json")
        assert fin["status"] == "completed" and fin["summary"]["union"]["complete"]
        assert fin["driver"]["n_samples"] >= 1 and fin["automatic_retries"] == 0
    assert (out / "RESUME.md").exists()


def test_every_spec_build_is_charged_as_construction(toy, tmp_path, monkeypatch):
    """Accounting: exhaustion, residual and B's fixed-pattern specs are construction cost too."""
    import time as _time
    import bench_arms
    fba, tfa = toy
    calls: list = []
    real = bench_arms.build_spec

    def slow(*a, **k):
        _time.sleep(0.05)
        calls.append(1)
        return real(*a, **k)

    monkeypatch.setattr(bench_arms, "build_spec", slow)
    for arm in "ABCDE":
        n0 = len(calls)
        ctx = RunContext(tmp_path / arm, arm=arm, ceiling=5, seed=0, budget_s=120)
        run_arm(ctx, arm, fba, tfa)
        n = len(calls) - n0
        summary = summarize(ctx.folder)
        assert n >= (3 if arm == "B" else 1), (arm, n)  # base session (+ exhaustion / residual / patterns)
        assert summary["cost"]["construction_wall_sec"] >= 0.05 * n * 0.99, (arm, n, summary["cost"])
        # a run killed before arm_end: the reconstruction keeps the spec builds recorded in events
        ev = [e for e in bc.read_jsonl(ctx.folder / "events.jsonl") if e["event"] != "arm_end"]
        killed = tmp_path / (arm + "_killed")
        for e in ev:
            bc.append_jsonl(killed / "events.jsonl", e)
        spec_sec = sum(e.get("spec_build_sec") or 0.0 for e in ev)
        assert (spec_sec > 0) == (n > 1)
        assert summarize(killed)["cost"]["construction_wall_sec"] >= spec_sec


@needs_proof_tools
def test_driver_global_limit_is_cumulative_and_resume_is_bound_to_the_fingerprint():
    import subprocess
    import uuid
    out = bc.EXPERIMENT / "correctness" / "pytest_driver" / uuid.uuid4().hex[:12]
    base = [sys.executable, str(BENCH / "driver.py"), "--arms", "D,E", "--ceilings", "5", "--seeds", "0",
            "--budget-s", "60", "--memory-gib", "8", "--family", "toy_branch", "--out", str(out)]
    subprocess.run(base + ["--global-limit-s", "0"], cwd=bc.REPO, check=True, capture_output=True, timeout=300)
    clock = bc.load(out / "global_clock.json")
    clock["used_s"] = 250.0               # as if an earlier invocation had used 250 s of the global limit
    bc.save(out / "global_clock.json", clock)
    subprocess.run(base + ["--global-limit-s", "300"], cwd=bc.REPO, check=True, capture_output=True, timeout=300)
    ledger = bc.read_jsonl(out / "attempt_ledger.jsonl")
    assert not [e for e in ledger if e["event"] == "run_started"]   # 50 s left < 60 s per run
    assert sum(e["event"] == "run_not_started" for e in ledger) == 4
    assert any(e["event"] == "global_limit_changed" for e in ledger)
    assert bc.load(out / "global_clock.json")["used_s"] >= 250.0
    plan = bc.load(out / "plan.json")
    plan["fingerprint"]["digest"] = "0" * 64
    bc.save(out / "plan.json", plan)
    r = subprocess.run(base + ["--global-limit-s", "300"], cwd=bc.REPO, capture_output=True, text=True, timeout=300)
    assert r.returncode != 0 and "fingerprint" in r.stderr


@needs_proof_tools
def test_campaign_supervisor_writes_running_done_and_failed_markers():
    import subprocess
    import uuid
    root = bc.EXPERIMENT / "correctness" / "pytest_campaign" / uuid.uuid4().hex[:12]
    camp = {"arms": ["D", "E"], "ceilings": [5], "seeds": [0], "budget_s_per_run": 60, "memory_gib": 8,
            "global_limit_s": 300, "order_seed": bc.EXPERIMENT_TAG, "family": "toy_branch", "resume_command": "test"}

    def launch(folder):
        cmd = [sys.executable, str(BENCH / "campaign.py"), "--campaign", str(folder / "CAMPAIGN.json")]
        return subprocess.run(cmd, cwd=bc.REPO, capture_output=True, text=True, timeout=600)

    bc.save(root / "a" / "CAMPAIGN.json", camp)
    assert launch(root / "a").returncode == 0
    running, done = bc.load(root / "a" / "RUNNING.json"), bc.load(root / "a" / "DONE.json")
    assert running["pid"] > 0 and running["pgid"] > 0 and running["campaign_sha256"] == done["campaign_sha256"]
    assert done["reason"] == "finished" and done["state_counts"] == {"completed": 2}
    assert {r["run_id"] for r in done["status_table"]} == {"C5_s0_D", "C5_s0_E"}
    # a different plan in the same folder: the driver refuses, FAILED.json; earlier markers kept
    bc.save(root / "a" / "CAMPAIGN.json", {**camp, "arms": ["D"]})
    assert launch(root / "a").returncode == 1
    failed = bc.load(root / "a" / "FAILED.json")
    assert failed["reason"] == "driver_nonzero_exit" and failed["driver_returncode"] not in (0, None)
    assert (root / "a" / "DONE.prev_0.json").exists() and (root / "a" / "RUNNING.prev_0.json").exists()
    assert not (root / "a" / "DONE.json").exists()
    # global limit below one run: nothing starts, DONE says so
    bc.save(root / "b" / "CAMPAIGN.json", {**camp, "global_limit_s": 0})
    assert launch(root / "b").returncode == 0
    done_b = bc.load(root / "b" / "DONE.json")
    assert done_b["reason"] == "global_limit_reached" and done_b["state_counts"] == {"not_started": 2}


@needs_proof_tools
def test_campaign_supervisor_sigterm_writes_failed_and_ends_the_run_group(tmp_path):
    import os
    import signal
    import subprocess
    import time as _time
    import uuid
    import campaign as cp
    # only ledger lines of this launch count: an earlier launch's open pgid is never touched
    led = tmp_path / "l.jsonl"
    bc.append_jsonl(led, {"event": "run_started", "run_id": "old", "pgid": 1})
    assert cp._open_run_group(led, 1) is None and cp._open_run_group(led, 0)["run_id"] == "old"
    folder = bc.EXPERIMENT / "correctness" / "pytest_campaign" / uuid.uuid4().hex[:12]
    bc.save(folder / "CAMPAIGN.json", {"arms": list("ABCDE"), "ceilings": [5, 3], "seeds": [0, 1],
                                       "budget_s_per_run": 60, "memory_gib": 8, "global_limit_s": 3600,
                                       "order_seed": bc.EXPERIMENT_TAG, "family": "toy_branch",
                                       "resume_command": "test"})
    proc = subprocess.Popen([sys.executable, str(BENCH / "campaign.py"), "--campaign", str(folder / "CAMPAIGN.json")],
                            cwd=bc.REPO, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    t_end = _time.monotonic() + 120
    while _time.monotonic() < t_end:
        ledger = folder / "attempt_ledger.jsonl"
        if ledger.exists() and any(e["event"] == "run_started" for e in bc.read_jsonl(ledger)):
            break
        _time.sleep(0.2)
    proc.send_signal(signal.SIGTERM)
    assert proc.wait(timeout=120) == 1
    failed = bc.load(folder / "FAILED.json")
    assert failed["reason"] == "terminated_by_SIGTERM" and not (folder / "DONE.json").exists()
    if failed["run_in_flight"]:
        with pytest.raises(ProcessLookupError):
            os.killpg(failed["run_in_flight"]["pgid"], 0)


def test_cost_components_sum_to_the_runner_wall_and_discovery_wall_matches_its_cpu_window(toy, tmp_path):
    """Pilot finding: discovery CPU included model extraction but its wall did not, and cut compilation
    and logging were charged nowhere (A on the core: 15.5 of 94.6 s). Components now close the wall."""
    fba, tfa = toy
    for arm in "ABCDE":
        ctx = RunContext(tmp_path / arm, arm=arm, ceiling=5, seed=0, budget_s=120)
        run_arm(ctx, arm, fba, tfa)
        ev = bc.read_jsonl(ctx.folder / "events.jsonl")
        end = next(e for e in ev if e["event"] == "arm_end")
        walls = {k: v for k, v in end["cost"].items() if k.endswith("_wall_sec")}
        assert "unattributed_harness_wall_sec" in walls
        assert abs(sum(walls.values()) - end["t"]) < 0.05, (arm, walls, end["t"])
        native = sum(e.get("native_sec") or 0.0 for e in ev if e["event"] == "discovery_query")
        assert walls.get("discovery_solving_wall_sec", 0.0) >= native - 1e-9


def test_killed_run_costs_are_reconstructed_from_events_and_the_call_ledger(toy, tmp_path):
    """Pilot run_2 finding: B was killed at the group deadline (z3 overshoot) and its reconstructed costs
    kept only construction and discovery (10 of 302 s). Worker and checker costs now come from calls.jsonl."""
    import shutil
    fba, tfa = toy
    for arm in "AB":
        ctx = RunContext(tmp_path / arm, arm=arm, ceiling=5, seed=0, budget_s=120)
        run_arm(ctx, arm, fba, tfa)
        ev = bc.read_jsonl(ctx.folder / "events.jsonl")
        full = next(e for e in ev if e["event"] == "arm_end")["cost"]
        killed = tmp_path / (arm + "_killed")
        killed.mkdir()
        shutil.copy(ctx.folder / "calls.jsonl", killed / "calls.jsonl")
        for e in ev:
            if e["event"] != "arm_end":
                bc.append_jsonl(killed / "events.jsonl", e)
        s = summarize(killed)
        assert not s["runner_finished"] and "calls.jsonl" in s["cost_note"] and s["in_flight_calls_at_kill"] == []
        for comp in ("qualification_solving", "proof_production_export", "independent_checking", "filter_solving"):
            k = comp + "_wall_sec"
            if full.get(k):
                assert k in s["cost"], (arm, k)
                assert s["cost"][k] <= full[k] + 0.05, (arm, k, s["cost"][k], full[k])
                if comp != "filter_solving":  # the extension step's model extraction is not in its event
                    assert s["cost"][k] >= 0.95 * full[k] - 0.05, (arm, k, s["cost"][k], full[k])
