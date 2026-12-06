"""Listing S1 of the STRATA paper: a medium is set by reaction bounds.

Glucose uptake is limited to 5 mmol/gDW/h and acetate secretion of at least
2 mmol/gDW/h is required, by editing two exchange-reaction bounds before the
FBA problem is formulated. No additional constraint is needed. Expected
result: growth 0.369765 /h with acetate secretion 2 mmol/gDW/h.

Run with ``python examples/strata/medium_bounds.py`` after installing the
package with its Gurobi extra and a Gurobi licence (the size-limited licence
bundled with ``gurobipy`` 12.0.3 expired on 23 November 2026).
"""
from pathlib import Path
import json

from stoika.io import load_model_auto_detect
from stoika.optim.problem_builder import ProblemBuilder
from stoika.solvers import GurobiInterface, SolverConfig

SOURCE = Path(__file__).resolve().parents[2] / "models/e_coli/e_coli_core/model.json"
model = load_model_auto_detect(SOURCE)
model.reactions.get_by_id("EX_glc__D_e").lower_bound = -5.0
model.reactions.get_by_id("EX_ac_e").lower_bound = 2.0
problem = ProblemBuilder().build_fba_problem(model, representation="signed_net")
solver = GurobiInterface(model_name="medium_bounds")
solver.build_problem_from_abstract(problem, config=SolverConfig(
    output_verbosity_level=0, solver_specific_params={"gurobi": {"Threads": 1}}))
solution = solver.optimize()
assert solution.status == "optimal" and solution.primals is not None
print(json.dumps({"status": solution.status,
                  "growth_h_inverse": solution.objective_value,
                  "glucose_flux": solution.primals["EX_glc__D_e"],
                  "acetate_flux": solution.primals["EX_ac_e"]}))

# Self-check: the values reported in the paper.
assert abs(solution.objective_value - 0.369765) < 1e-6
assert abs(solution.primals["EX_glc__D_e"] + 5.0) < 1e-9
assert solution.primals["EX_ac_e"] >= 2.0 - 1e-9
