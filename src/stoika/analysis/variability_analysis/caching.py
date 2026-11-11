# File: src/stoika/analysis/variability_analysis/caching.py
"""
Caching system for Variable Variability Analysis results.
"""

import hashlib
import logging
import pickle
from pathlib import Path
from typing import TYPE_CHECKING

from .utils import VariableType

if TYPE_CHECKING:
    from stoika.core.thermo_model import ThermoModel

logger = logging.getLogger(__name__)


class VVACache:
    """Unified caching system for all types of variability analysis results"""

    def __init__(self, cache_dir: Path | None = None, enable_cache: bool = True):
        self.enable_cache = enable_cache
        if enable_cache:
            self.cache_dir = cache_dir or Path.home() / ".pytfa_cache" / "vva"
            self.cache_dir.mkdir(parents=True, exist_ok=True)
            logger.debug(f"VVA cache directory: {self.cache_dir}")

    def _create_cache_key(
        self,
        thermo_model: "ThermoModel",
        variable_type: VariableType,
        variable_ids: list[str],
        fraction_of_optimum: float,
    ) -> str:
        """Create cache key from model and analysis parameters"""
        cache_signature = {
            "model_id": thermo_model.id,
            "num_reactions": len(thermo_model.reactions),
            "num_metabolites": len(thermo_model.metabolites),
            "variable_type": variable_type,
            "fraction_of_optimum": fraction_of_optimum,
            "variable_count": len(variable_ids),
            "variable_hash": hashlib.md5(
                str(sorted(variable_ids)).encode()
            ).hexdigest()[:8],
            "objective": getattr(thermo_model, "objective", {}),
            "temperature_k": getattr(thermo_model, "temperature_k", 298.15),
        }

        signature_str = str(cache_signature)
        return hashlib.md5(signature_str.encode()).hexdigest()

    def get_cached_results(
        self, cache_key: str, variable_ids: list[str]
    ) -> dict[str, list[float | None]]:
        """Retrieve cached VVA results"""
        if not self.enable_cache:
            return {}

        cache_file = self.cache_dir / f"vva_{cache_key}.pkl"
        if cache_file.exists():
            try:
                with open(cache_file, "rb") as f:
                    cached_data = pickle.load(f)
                    matching_results = {
                        vid: cached_data[vid]
                        for vid in variable_ids
                        if vid in cached_data
                    }
                    if matching_results:
                        logger.info(
                            f"Cache hit: Found {len(matching_results)}/{len(variable_ids)} cached VVA results"
                        )
                    return matching_results
            except (pickle.PickleError, KeyError, FileNotFoundError) as e:
                logger.debug(f"Cache read failed for {cache_file}: {e}")
        return {}

    def save_results(self, cache_key: str, results: dict[str, list[float | None]]):
        """Save VVA results to cache"""
        if not self.enable_cache:
            return

        cache_file = self.cache_dir / f"vva_{cache_key}.pkl"
        try:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            with open(cache_file, "wb") as f:
                pickle.dump(results, f)
            logger.info(f"Cached {len(results)} VVA results to {cache_file}")
        except (pickle.PickleError, OSError) as e:
            logger.warning(f"Failed to cache results to {cache_file}: {e}")

    def clear_cache(self):
        """Clear all cached results"""
        if not self.enable_cache or not self.cache_dir.exists():
            return

        try:
            for cache_file in self.cache_dir.glob("vva_*.pkl"):
                cache_file.unlink()
            logger.info(f"Cleared VVA cache directory: {self.cache_dir}")
        except OSError as e:
            logger.warning(f"Failed to clear cache: {e}")
