"""
Custom exceptions for the stoika package.
"""


class StoikaError(Exception):
    """Base class for exceptions in stoika."""


class SolverError(StoikaError):
    """Raised for errors related to the optimization solver interaction."""

    def __init__(
        self: "SolverError",
        message: str,
        solver_name: str = "UnknownSolver",
        solver_status: str = "N/A",
        solver_message: str = "",
    ) -> None:
        self.solver_name = solver_name
        self.solver_status = solver_status
        self.solver_message = solver_message
        full_message = (
            f"Solver Error ({solver_name} | Status: {solver_status}): {message}"
        )
        if solver_message:
            full_message += f"\nSolver Message: {solver_message}"
        super().__init__(full_message)


class ModelError(StoikaError):
    """
    Raised for errors related to model definition, consistency,
    or conversion.
    """


class ThermodynamicDataError(StoikaError):
    """
    Raised for errors related to loading, processing, or
    applying thermodynamic data.
    """


class CompartmentPotentialError(ThermodynamicDataError):
    """Raised when ``membranePot`` cannot define one consistent potential field.

    ``membranePot[src][dest]`` states a *difference*, so a whole table of them
    only defines absolute per-compartment potentials if the differences agree:
    the table must be antisymmetric and every cycle must close. When it is not,
    there is no potential field to derive, and deriving one anyway means
    inventing physics.

    This is raised rather than warned because the failure is otherwise silent
    and total. A contradictory table resolves to a *uniform* potential, which
    makes the electrical work term F.sum(nu_i z_i psi_i) identically zero on
    every charge-balanced reaction in the model -- the membrane term dies
    model-wide, no missing-data path is taken because a curation file *was*
    supplied, and nothing in the output says so.

    Note that pyTFA indexes the same field with the OPPOSITE sign convention
    (``membranePot[src][dest] = V_dest - V_src``, against this package's
    ``V_src - V_dest``), so a table written for pyTFA describes the mirrored
    physics here. pyTFA never needs the table to be consistent because it uses
    each entry pairwise, per reaction, and never derives absolute potentials.
    That is why a file can serve pyTFA and still be unusable here.

    Tagged ``compartment_potential_failure`` so callers that legitimately
    tolerate a missing or unreadable curation file do not also tolerate one
    that loaded and then described impossible physics.
    """

    compartment_potential_failure = True


class OptimizationError(StoikaError):
    """
    Raised when an optimization problem cannot be solved or
    yields an unexpected result.
    """


class ConfigurationError(StoikaError):
    """Raised for errors in package or model configuration."""


class YieldConstraintError(StoikaError):
    """Raised when the yield-imposition step fails its post-conditions.

    Used by the substrate-centric branch of
    a separate workflow to hard-error when the pinned
    operating point is not realised by the LP (status not optimal,
    achieved μ outside the η · μ_max tolerance window, or achieved
    v_uptake outside the V_max,effective tolerance window). Under the
    PLAN_v8 equality framing these are infeasibility signals, not
    "V_max binding" warnings.
    """


# Add more specific exceptions as needed, inheriting from these.
