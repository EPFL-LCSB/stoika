# CENSUS examples

Short scripts that check their own results; run them from the repository root.

* `direct_union_e_coli_core.py`: the minimum size k* of ATP maintenance on
  e_coli_core and its union A(k*) by one direct query per counted reaction,
  with the coverage bracket (needs Gurobi and a Gurobi licence, free for
  academic users or commercial; the size-limited licence bundled with
  `gurobipy` 12.0.3 expired on 23 November 2026).

The tutorials in `tutorials/census/` explain the ideas step by step:
support families and k* (1), coverage semantics (2) and exact certificate
checks (3, no solver needed). `tests/census/test_tutorials_and_examples.py`
runs all of them.
