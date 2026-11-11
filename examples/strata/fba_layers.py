"""The three STRATA objects on a model declared in code, with no input file.

A three-reaction network (FEED -> a -> b -> BIOMASS) is written as a
metabolic model, formulated as a stored FBA problem, serialized and restored, then
constructed as a Gurobi solver model and solved. The flux witness is checked
against the declared mass balances.

Run with ``python examples/strata/fba_layers.py`` after installing the package
with its Gurobi extra. Add ``--build-only`` to stop before the solver: that
part needs neither Gurobi nor a licence.
"""
# ruff: noqa: INP001, T201

from __future__ import annotations

import argparse
import pickle

from stoika.core.base_metabolic_model import BaseMetabolicModel
from stoika.core.metabolite import StoikaMetabolite
from stoika.core.reaction import StoikaReaction
from stoika.optim.canonical import problem_digest
from stoika.optim.problem_builder import ProblemBuilder

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--build-only", action="store_true")
args = parser.parse_args()

# 1. Metabolic model: metabolites, reactions with bounds, and an objective.
model = BaseMetabolicModel("three_reaction_example")
a = StoikaMetabolite("a_c", compartment="c")
b = StoikaMetabolite("b_c", compartment="c")
model.add_metabolites([a, b])
reactions = {name: StoikaReaction(name, lower_bound=0.0, upper_bound=10.0)
             for name in ("FEED", "CONVERSION", "BIOMASS")}
reactions["FEED"].add_metabolites({a: 1.0})
reactions["CONVERSION"].add_metabolites({a: -1.0, b: 1.0})
reactions["BIOMASS"].add_metabolites({b: -1.0})
model.add_reactions(list(reactions.values()))
model.objective = "BIOMASS"

# 2. Stored optimization problem: named variables and rows, no solver yet.
problem = ProblemBuilder().build_fba_problem(model, representation="signed_net")
variables = [v.name for v in problem.variables]
constraints = [c.name for c in problem.constraints]
print("variables:", variables)
print("constraints:", constraints)
assert variables == ["FEED", "CONVERSION", "BIOMASS"]
assert constraints == ["stoich_a_c", "stoich_b_c"]

# Saving and restoring the stored problem keeps its mathematical identity.
# (Pickle is for your own trusted files, not an exchange format.)
restored = pickle.loads(pickle.dumps(problem))  # noqa: S301 - our own object
assert problem_digest(restored)["digest"] == problem_digest(problem)["digest"]
print("restored problem has the same digest")

if not args.build_only:
    # 3. Solver model: construct from the restored problem and optimize.
    from stoika.solvers import GurobiInterface, SolverConfig

    solver = GurobiInterface(model_name=model.id)
    solver.build_problem_from_abstract(restored, config=SolverConfig(
        output_verbosity_level=0, solver_specific_params={"gurobi": {"Threads": 1}}))
    solution = solver.optimize()
    flux = solution.primals
    print("status:", solution.status, "| objective:", solution.objective_value,
          "| fluxes:", flux)
    assert solution.status == "optimal"
    assert abs(solution.objective_value - 10.0) < 1e-8  # FEED's upper bound limits growth
    for row in problem.constraints:  # every mass balance holds
        assert abs(sum(k * flux[x] for x, k in row.expression.items())) < 1e-8
