# src/stoika/optim/__init__.py
"""
Optimization problem definition and building tools for stoika.
This module provides solver-agnostic representations of optimization problems.
"""

from .constraints import ConstraintSense, IndicatorConstraint, OptimizationConstraint
from .objective import ObjectiveDirection, OptimizationObjective
from .problem import AbstractOptimizationProblem
from .problem_builder import DEFAULT_FORMULATION, FormulationType, ProblemBuilder
from .variables import OptimizationVariable, VariableType

__all__ = [
    "DEFAULT_FORMULATION",
    "AbstractOptimizationProblem",
    "ConstraintSense",
    "FormulationType",
    "IndicatorConstraint",
    "ObjectiveDirection",
    "OptimizationConstraint",
    "OptimizationObjective",
    "OptimizationVariable",
    "ProblemBuilder",
    "VariableType",
]
