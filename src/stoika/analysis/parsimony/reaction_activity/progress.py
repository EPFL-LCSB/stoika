# File: src/stoika/analysis/reaction_activity/progress.py
"""
Progress Tracking Utilities
============================

Provides consistent progress reporting across different types of reaction
activity analyses. Supports both simple logging and rich progress bars (tqdm).

Progress trackers handle:
- Multi-phase analysis progress
- Time estimation (ETA)
- Throughput metrics (reactions/second)
- Classification statistics

Classes
-------
PersistentScanProgressTracker
    Comprehensive progress tracking for multi-phase persistent scans
MINProgressTracker
    Specialized tracker for MIN feasibility classification
"""

from __future__ import annotations

import logging
import time
from typing import Any

logger = logging.getLogger(__name__)


# ============================================================================
# Persistent Scan Progress Tracker
# ============================================================================


class PersistentScanProgressTracker:
    """
    Track and display progress for persistent variable scans.

    Supports both tqdm-based progress bars and simple logging-based progress.
    Automatically handles multi-phase analyses with separate progress tracking
    for each phase.

    Parameters
    ----------
    display_interval : float, optional
        Minimum seconds between progress updates (default: 2.0)
    use_tqdm : bool, optional
        Whether to use tqdm progress bars if available (default: True)

    Attributes
    ----------
    last_update : float
        Timestamp of last progress update
    pbar : tqdm.tqdm or None
        Progress bar instance if tqdm is available and enabled

    Examples
    --------
    >>> tracker = PersistentScanProgressTracker(display_interval=5.0)
    >>> # Use as callback
    >>> results = persistent_variable_scan(..., progress_callback=tracker)
    >>> tracker.close()

    Notes
    -----
    The tracker expects a dictionary with the following keys:
    - 'phase': Current phase ('initialization', 'phase_1', 'phase_2')
    - 'overall_progress': Float in [0, 1]
    - 'current_operation': String description
    - 'total_reactions': Total reactions being analyzed
    - 'phase_1_completed': Reactions completed in phase 1
    - 'phase_2_fu_completed': FU scans completed in phase 2
    - 'phase_2_bu_completed': BU scans completed in phase 2
    - 'estimated_completion': Unix timestamp of estimated completion (optional)

    """

    def __init__(self, display_interval: float = 2.0, use_tqdm: bool = True):
        self.display_interval = display_interval
        self.use_tqdm = use_tqdm
        self.last_update = 0
        self.pbar = None

        if self.use_tqdm:
            try:
                from tqdm import tqdm

                self.tqdm = tqdm
            except ImportError:
                logger.warning(
                    "tqdm not available, falling back to basic progress display"
                )
                self.use_tqdm = False

    def __call__(self, progress_state: dict[str, Any]):
        """
        Progress callback function for the persistent scan.

        Parameters
        ----------
        progress_state : dict[str, Any]
            Dictionary containing progress information

        """
        current_time = time.time()

        if self.use_tqdm:
            if self.pbar is None:
                self.pbar = self.tqdm(total=100, desc="Persistent Scan", unit="%")

            progress_percent = int(progress_state["overall_progress"] * 100)
            self.pbar.n = progress_percent
            self.pbar.set_description(
                f"Persistent Scan - {progress_state['current_operation']}"
            )

            postfix = {
                "Phase": progress_state["phase"],
                "Reactions": f"{progress_state.get('phase_1_completed', 0) + progress_state.get('phase_2_fu_completed', 0)}/{progress_state['total_reactions']}",
            }

            if progress_state.get("estimated_completion"):
                eta = progress_state["estimated_completion"] - current_time
                postfix["ETA"] = f"{eta:.0f}s"

            self.pbar.set_postfix(postfix)
            self.pbar.refresh()

        elif current_time - self.last_update > self.display_interval:
            progress_percent = progress_state["overall_progress"] * 100
            logger.info(
                f"Progress: {progress_percent:.1f}% - {progress_state['current_operation']}"
            )

            if progress_state["phase"] == "phase_1":
                logger.info(
                    f"  Phase 1: {progress_state['phase_1_completed']}/{progress_state['total_reactions']} reactions classified"
                )
            elif progress_state["phase"] == "phase_2":
                logger.info(
                    f"  Phase 2: FU {progress_state['phase_2_fu_completed']}/{progress_state['phase_2_total_reactions']}, BU {progress_state['phase_2_bu_completed']}/{progress_state['phase_2_total_reactions']}"
                )

            if progress_state.get("estimated_completion"):
                eta = progress_state["estimated_completion"] - current_time
                logger.info(f"  Estimated time remaining: {eta:.0f}s")

            self.last_update = current_time

    def close(self):
        """
        Close the progress bar if using tqdm.

        Should be called after analysis completes to clean up resources.
        """
        if self.pbar:
            self.pbar.close()


# ============================================================================
# MIN Progress Tracker
# ============================================================================


class MINProgressTracker:
    """
    Track and report MIN scan progress with detailed metrics.

    Specialized tracker for MIN feasibility classification that provides
    detailed throughput metrics and time estimates.

    Parameters
    ----------
    total_reactions : int
        Total number of reactions to be classified

    Attributes
    ----------
    completed_reactions : int
        Number of reactions classified so far
    start_time : float
        Unix timestamp when tracking started
    last_report_time : float
        Unix timestamp of last progress report
    report_interval : float
        Minimum seconds between progress reports (default: 5.0)

    Examples
    --------
    >>> tracker = MINProgressTracker(total_reactions=1000)
    >>> tracker.update(250)  # Report progress at 250 reactions
    >>> tracker.update(500)
    >>> tracker.final_report()

    Notes
    -----
    Progress is reported automatically based on report_interval when
    update() is called. The final_report() method should be called
    after all reactions are processed.

    """

    def __init__(self, total_reactions: int):
        self.total_reactions = total_reactions
        self.completed_reactions = 0
        self.start_time = time.time()
        self.last_report_time = self.start_time
        self.report_interval = 5.0  # Report every 5 seconds

    def update(self, completed: int):
        """
        Update progress and report if interval elapsed.

        Parameters
        ----------
        completed : int
            Total number of reactions completed so far (cumulative)

        """
        self.completed_reactions = completed
        current_time = time.time()

        if current_time - self.last_report_time >= self.report_interval:
            self.report()
            self.last_report_time = current_time

    def report(self):
        """
        Log current progress with metrics.

        Logs include:
        - Progress fraction and percentage
        - Throughput (reactions/second)
        - Estimated time remaining
        """
        elapsed = time.time() - self.start_time
        rate = self.completed_reactions / elapsed if elapsed > 0 else 0
        remaining = self.total_reactions - self.completed_reactions
        eta = remaining / rate if rate > 0 else 0
        pct = (self.completed_reactions / self.total_reactions) * 100

        logger.info(
            "[MIN-PROGRESS] %d/%d reactions (%.1f%%) | %.2f rxn/s | ETA: %.1fs",
            self.completed_reactions,
            self.total_reactions,
            pct,
            rate,
            eta,
        )

    def final_report(self):
        """
        Log final summary.

        Logs total time and average throughput for the entire operation.
        Should be called after all reactions are processed.
        """
        elapsed = time.time() - self.start_time
        rate = self.total_reactions / elapsed if elapsed > 0 else 0

        logger.info(
            "[MIN-PROGRESS] COMPLETE: %d reactions in %.2fs (%.2f rxn/s)",
            self.total_reactions,
            elapsed,
            rate,
        )


# ============================================================================
# Helper for Creating Enhanced Progress Callbacks
# ============================================================================


def create_enhanced_progress_callback(
    progress_state: dict,
    description: str,
    total_reactions: int,
    phase_key: str,
):
    """
    Create an enhanced progress callback for detailed tracking.

    This factory function creates a closure that updates a shared progress
    state dictionary and optionally calls an update_progress function if
    attached to the callback.

    Parameters
    ----------
    progress_state : dict
        Shared dictionary to update with progress information
    description : str
        Human-readable description of this progress phase
    total_reactions : int
        Total number of reactions in this phase
    phase_key : str
        Key prefix for storing completion count (e.g., 'phase_2_fu')

    Returns
    -------
    callable
        Callback function that accepts a float in [0, 1] representing
        completed fraction

    Examples
    --------
    >>> progress_state = {"overall_progress": 0.0}
    >>> callback = create_enhanced_progress_callback(
    ...     progress_state, "FU scan", 100, "phase_2_fu"
    ... )
    >>> callback.update_progress = lambda msg: print(msg)
    >>> callback(0.5)  # Reports 50% completion

    """

    def callback(completed_fraction: float):
        progress_state[f"{phase_key}_completed"] = int(
            completed_fraction * total_reactions
        )
        if hasattr(callback, "update_progress"):
            callback.update_progress(
                f"{description}: {progress_state[f'{phase_key}_completed']}/{total_reactions} reactions"
            )

    return callback
