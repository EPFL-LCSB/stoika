# File: src/stoika/analysis/variability_analysis/sessions.py
"""
VVA Session management for context-managed variability analysis operations.
"""

import os
import time
import logging
from threading import Event
from typing import TYPE_CHECKING, Callable

import pandas as pd
import psutil

from .utils import VariableType, VariableTarget

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel
    from stoika.solvers.config import SolverConfig

logger = logging.getLogger(__name__)


class ResourceMonitor:
    """Monitor system resources and provide adaptive scaling recommendations"""

    def __init__(self, memory_limit_gb: float | None = None):
        if memory_limit_gb is None:
            available_memory = psutil.virtual_memory().available / (1024**3)
            memory_limit_gb = max(4.0, available_memory * 0.8)

        self.memory_limit = memory_limit_gb * 1024**3  # Convert to bytes
        self.memory_limit_gb = memory_limit_gb

    def get_available_memory_gb(self) -> float:
        """Get available system memory in GB"""
        return psutil.virtual_memory().available / (1024**3)

    def get_memory_usage_gb(self) -> float:
        """Get current memory usage in GB"""
        return psutil.virtual_memory().used / (1024**3)

    def should_reduce_processes(self, current_processes: int) -> int:
        """Dynamically adjust process count based on memory usage"""
        memory_usage = psutil.virtual_memory().used
        if memory_usage > self.memory_limit:
            new_processes = max(1, current_processes // 2)
            logger.warning(
                f"High memory usage detected ({self.get_memory_usage_gb():.1f}GB used, "
                f"limit: {self.memory_limit_gb:.1f}GB). Reducing processes from {current_processes} to {new_processes}"
            )
            return new_processes
        return current_processes


class VVASession:
    """Context manager for Variable Variability Analysis operations"""

    def __init__(
        self,
        thermo_model: "ThermoModel",
        solver_config: "SolverConfig | None" = None,
        enable_cache: bool = False,
        memory_limit_gb: float | None = None,
    ):
        self.thermo_model = thermo_model
        self.solver_config = solver_config
        self.enable_cache = enable_cache
        self.memory_limit_gb = memory_limit_gb
        self.temp_files = []
        self.cancellation_event = Event()
        self.start_time = None

        # Initialize resource monitor
        self.resource_monitor = ResourceMonitor(memory_limit_gb)

        logger.debug(
            f"Created VVA session for model '{thermo_model.id}' "
            f"(cache: {enable_cache}, memory_limit: {self.resource_monitor.memory_limit_gb:.1f}GB, "
        )

    def __enter__(self):
        self.start_time = time.time()
        logger.debug(f"Entering VVA session for model '{self.thermo_model.id}'")

        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        # Signal cancellation for any running operations
        self.cancellation_event.set()

        # Log session summary
        if self.start_time:
            session_time = time.time() - self.start_time
            logger.debug(f"VVA session completed in {session_time:.1f}s")

        # Clean up temporary files
        cleaned_files = 0
        for temp_file in self.temp_files:
            if os.path.exists(temp_file):
                try:
                    os.remove(temp_file)
                    cleaned_files += 1
                except OSError as e:
                    logger.warning(f"Could not remove temporary file {temp_file}: {e}")

        if cleaned_files > 0:
            logger.debug(f"Cleaned up {cleaned_files} temporary files")

    def run_vva(
        self,
        variable_type: VariableType = "flux",
        targets: list[VariableTarget] | None = None,
        fraction_of_optimum: float = 1.0,
        processes: int | None = None,
        progress_callback: Callable | None = None,
    ) -> pd.DataFrame:
        """Run Variable Variability Analysis within this session context"""
        # Import here to avoid circular imports
        from .core import variable_variability_analysis

        return variable_variability_analysis(
            thermo_model=self.thermo_model,
            variable_type=variable_type,
            targets=targets,
            fraction_of_optimum=fraction_of_optimum,
            processes=processes,
            solver_config=self.solver_config,
            progress_callback=progress_callback,
            cancellation_event=self.cancellation_event,
            enable_cache=self.enable_cache,
        )

    def run_flux_analysis(self, **kwargs) -> pd.DataFrame:
        """Convenience method for flux variability analysis"""
        return self.run_vva(variable_type="flux", **kwargs)

    def run_concentration_analysis(self, **kwargs) -> pd.DataFrame:
        """Convenience method for log concentration analysis"""
        return self.run_vva(variable_type="log_concentration", **kwargs)

    def run_gibbs_analysis(self, **kwargs) -> pd.DataFrame:
        """Convenience method for actual Gibbs energy analysis"""
        return self.run_vva(variable_type="dg_actual", **kwargs)

    def run_gibbs_std_analysis(self, **kwargs) -> pd.DataFrame:
        """Convenience method for standard Gibbs energy analysis"""
        return self.run_vva(variable_type="dg_std", **kwargs)

    def cancel(self):
        """Cancel any running VVA operations"""
        self.cancellation_event.set()
        logger.info(
            f"VVA session cancellation requested for model '{self.thermo_model.id}'"
        )

    def get_memory_usage(self) -> dict[str, float]:
        """Get current memory usage statistics"""
        return {
            "available_gb": self.resource_monitor.get_available_memory_gb(),
            "used_gb": self.resource_monitor.get_memory_usage_gb(),
            "limit_gb": self.resource_monitor.memory_limit_gb,
        }
