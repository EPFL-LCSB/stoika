# src/stoika/utils/run_ownership.py
"""
Who owns an output root, and how a solver-heavy run is stopped.

WHY THIS EXISTS
---------------
Two solver-heavy jobs ran against one output root on 2026-08-17. The
mechanism, in order:

1. a PID lock file was present, and was removed by hand because it *looked*
   stale — its owner was alive;
2. the kill used ``pgrep -f ... | head -1``, which selects whichever match
   sorts first. That was the *bash wrapper*, not the Python process;
3. terminating the wrapper left the Python process and its Gurobi children
   running for another 25 minutes.

Each of those is a separate failure, so each gets a separate defence here:

* ownership is an ATOMIC directory with metadata, and clearing it requires
  PROOF of staleness rather than an absent-looking file;
* a live-process SCAN runs independently of the lock, so deleting the lock does
  not grant permission;
* termination targets the recorded PROCESS GROUP, never a text match.

A PID alone is not identity — PIDs are recycled. Ownership is
``(pid, process_start_time)``, and a recycled PID with a different start time
is a different process.
"""

from __future__ import annotations

import json
import os
import signal
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

__all__ = [
    "RUN_OWNERSHIP_SCHEMA_VERSION",
    "OwnershipError",
    "RunOwner",
    "acquire_run_ownership",
    "clear_stale_run_lock",
    "find_live_owners",
    "release_run_ownership",
    "terminate_process_group",
]

#: 1 -> atomic lock directory; identity is (pid, start_time); an independent
#:      live-process scan; termination by process group.
RUN_OWNERSHIP_SCHEMA_VERSION = 1

LOCK_DIRNAME = ".run_ownership"
META_FILENAME = "owner.json"

#: How long to wait for a process group to exit on SIGTERM before SIGKILL.
DEFAULT_GRACE_SEC = 20.0


class OwnershipError(RuntimeError):
    """Another run owns this output root, or ownership cannot be established."""


@dataclass
class RunOwner:
    launcher_pid: int
    process_group_id: int
    command: str
    cwd: str
    output_root: str
    case: str
    started_utc: str
    process_start_time: float
    git_head: str = ""
    python_pid: int | None = None
    schema_version: int = RUN_OWNERSHIP_SCHEMA_VERSION
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


# ═══════════════════════════════════════════════════════════════════════════
# Identity
# ═══════════════════════════════════════════════════════════════════════════

def _start_time(pid: int) -> float | None:
    """Process creation time, or None if the process is gone.

    This is what makes ownership checkable: a PID can be recycled within
    minutes on a busy machine, and a recycled PID that happens to match would
    otherwise look like a live owner forever.
    """
    try:
        import psutil

        return float(psutil.Process(pid).create_time())
    except Exception:  # noqa: BLE001 - absent process, permissions, no psutil
        return None


def _same_process(pid: int, start_time: float, *, tol: float = 1.0) -> bool:
    actual = _start_time(pid)
    if actual is None:
        return False
    return abs(actual - float(start_time)) <= tol


def _descendants(pid: int) -> list[int]:
    """Every descendant of `pid`, or [] if it is gone.

    A run is a TREE: a shell wrapper, the Python process, its worker children,
    and Gurobi's own descendants. Matching only the process whose argv names the
    script misses every one of the others, and those are precisely what keeps
    running after a wrapper is killed.
    """
    import psutil

    try:
        return [c.pid for c in psutil.Process(pid).children(recursive=True)]
    except Exception:  # noqa: BLE001
        return []


def find_live_owners(script_marker: str, output_root: str | Path,
                     *, exclude_pids: set[int] | None = None
                     ) -> list[dict[str, Any]]:
    """Live processes that may be running `script_marker` against `output_root`.

    Independent of whether the lock file is honoured, which is the point: a lock
    deleted by hand must not grant permission. There are three ways in, and all
    three are used, because each one alone has been observed to miss a live run:

      A. the LOCK'S RECORDED IDENTITY -- (pid, process_start_time) and the
         process group. This is checked first and needs no argv at all, so it
         survives a truncated or unreadable ``/proc/<pid>/cmdline``.
      B. DESCENDANTS of the recorded process group. A worker or a Gurobi child
         outlives its wrapper and holds the same output root.
      C. an ARGV SCAN for the script marker, for runs whose lock is missing.

    ROOT CONFIRMATION IS ADVISORY, NOT A FILTER. Measured 2026-08-18: a live LB
    certification at 2240 % CPU, holding the lock, was reported as NO live
    owner, because its runner derives its own output directory and so names the
    root neither in argv nor in its cwd. Dropping it was the wrong resolution --
    a same-script process whose root cannot be RULED OUT is exactly the
    competitor this scan exists to catch, so it is REPORTED and flagged.
    """
    import psutil

    root = str(Path(output_root).resolve())
    exclude = set(exclude_pids or set())
    exclude.add(os.getpid())
    try:
        proc = psutil.Process(os.getpid())
        # ANCESTORS only. A wrapper whose command line mentions the script would
        # otherwise make the scanner report its own launcher as a competitor.
        #
        # CHILDREN are deliberately NOT excluded. A process this one spawned is
        # a real run holding a real lock -- excluding them made the scanner blind
        # to exactly the launched-child case the integration test exercises, and
        # would make any supervisor that starts a run unable to see it.
        for parent in proc.parents():
            exclude.add(parent.pid)
    except Exception:  # noqa: BLE001
        pass

    # Process-control tools carry their target pattern in their own argv, so a
    # `pkill -f <marker>` looks exactly like a run of <marker> to a substring
    # match. Excluding them by name is not cosmetic: matching one would refuse
    # every future launch because somebody once tried to stop a run.
    PROCESS_TOOLS = {"pgrep", "pkill", "kill", "killall", "ps", "grep", "awk",
                     "xargs", "sh", "bash", "zsh"}

    found: dict[int, dict[str, Any]] = {}

    def _record(pid: int, basis: str, *, root_confirmed: bool | None = None,
                note: str = "") -> None:
        if pid in exclude or pid in found:
            return
        try:
            p = psutil.Process(pid)
            with p.oneshot():
                if p.status() == psutil.STATUS_ZOMBIE:
                    return          # a zombie answers signal 0 but runs nothing
                cmdline = " ".join(p.cmdline() or [])
                cwd = ""
                try:
                    cwd = p.cwd() or ""
                except Exception:  # noqa: BLE001 - permissions, or gone
                    cwd = ""
                create_time = p.create_time()
        except Exception:  # noqa: BLE001 - vanished mid-scan
            return
        confirmed = (root in cmdline) or (root in cwd) if root_confirmed is None \
            else root_confirmed
        found[pid] = {
            "pid": pid,
            "create_time": create_time,
            "cmdline": cmdline[:400] or "<unavailable>",
            "cwd": cwd,
            "root_confirmed": bool(confirmed),
            "match_basis": basis,
            "note": note or (
                "output root named in the command line or cwd" if confirmed else
                "root neither confirmed nor ruled out -- treated as a competitor"),
        }

    # ── A. the lock's recorded identity, argv not required ────────────────
    owner = read_owner(root)
    if owner is not None:
        if _same_process(owner.launcher_pid, owner.process_start_time):
            _record(owner.launcher_pid, "lock_recorded_pid_and_start_time",
                    root_confirmed=True,
                    note="the lock names this pid and its start time matches")
        # ── B. descendants of the recorded group ──────────────────────────
        for child in _descendants(owner.launcher_pid):
            _record(child, "descendant_of_lock_owner", root_confirmed=True,
                    note="child of the process the lock names; a worker or "
                         "solver descendant outlives its wrapper")

    # ── C. argv scan, for a run whose lock is absent ──────────────────────
    for p in psutil.process_iter(["pid", "cmdline", "name"]):
        try:
            pid = p.info["pid"]
            if pid in exclude or pid in found:
                continue
            cmdline = p.info.get("cmdline") or []
            if not cmdline:
                continue
            if (p.info.get("name") or "") in PROCESS_TOOLS:
                continue
            if Path(cmdline[0]).name in PROCESS_TOOLS:
                continue
            # The marker must be the BASENAME of an argument -- i.e. that
            # argument is a path to the script. `pkill -f "<marker> --case m9"`
            # contains the marker inside an argument but is not a path to it.
            if not any(Path(arg).name == script_marker for arg in cmdline):
                continue
            _record(pid, "argv_names_the_script")
            for child in _descendants(pid):
                _record(child, "descendant_of_argv_match",
                        root_confirmed=found.get(pid, {}).get("root_confirmed"),
                        note="child of a process whose argv names the script")
        except Exception:  # noqa: BLE001
            continue

    return sorted(found.values(), key=lambda x: x["pid"])


# ═══════════════════════════════════════════════════════════════════════════
# Acquire / release
# ═══════════════════════════════════════════════════════════════════════════

def acquire_run_ownership(output_root: str | Path, *, case: str,
                          script_marker: str, command: str = "",
                          git_head: str = "") -> RunOwner:
    """Claim `output_root`, or raise.

    Two independent guards, both of which must pass:

      A. the lock DIRECTORY does not exist (``mkdir`` is atomic, so two racing
         launchers cannot both succeed);
      B. no live process is running `script_marker` against this root.

    Guard B exists precisely because guard A was defeated by hand.
    """
    root = Path(output_root)
    root.mkdir(parents=True, exist_ok=True)
    lock = root / LOCK_DIRNAME

    live = find_live_owners(script_marker, root)
    if live:
        raise OwnershipError(
            f"refusing to launch: {len(live)} live process(es) already running "
            f"{script_marker!r} against {root}. "
            + "; ".join(f"pid {x['pid']}" for x in live[:4])
            + ". This check is INDEPENDENT of the lock file, because a lock "
              "that was deleted by hand once let two solver-heavy jobs share "
              "one output root."
        )

    try:
        lock.mkdir()                      # atomic
    except FileExistsError:
        meta = read_owner(root)
        detail = (f"pid {meta.launcher_pid}, pgid {meta.process_group_id}, "
                  f"started {meta.started_utc}" if meta else "metadata unreadable")
        raise OwnershipError(
            f"{root} is already claimed ({detail}). If the owner is genuinely "
            f"gone, use clear_stale_run_lock() — it proves staleness from the "
            f"process start time. Do not remove the lock by hand."
        ) from None

    pid = os.getpid()
    owner = RunOwner(
        launcher_pid=pid,
        process_group_id=os.getpgid(pid),
        command=command,
        cwd=str(Path.cwd()),
        output_root=str(root.resolve()),
        case=case,
        started_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        process_start_time=_start_time(pid) or 0.0,
        git_head=git_head,
        python_pid=pid,
    )
    (lock / META_FILENAME).write_text(json.dumps(owner.to_dict(), indent=2))
    return owner


def read_owner(output_root: str | Path) -> RunOwner | None:
    meta = Path(output_root) / LOCK_DIRNAME / META_FILENAME
    if not meta.exists():
        return None
    try:
        data = json.loads(meta.read_text())
        data.pop("schema_version", None)
        notes = data.pop("notes", [])
        return RunOwner(**data, notes=notes)
    except Exception:  # noqa: BLE001
        return None


def release_run_ownership(output_root: str | Path) -> bool:
    """Release a lock this process owns. Refuses to release another's."""
    root = Path(output_root)
    owner = read_owner(root)
    if owner is not None and owner.launcher_pid != os.getpid():
        raise OwnershipError(
            f"{root} is owned by pid {owner.launcher_pid}, not {os.getpid()}; "
            f"refusing to release another run's ownership")
    lock = root / LOCK_DIRNAME
    if not lock.exists():
        return False
    (lock / META_FILENAME).unlink(missing_ok=True)
    lock.rmdir()
    return True


def clear_stale_run_lock(output_root: str | Path, *, script_marker: str,
                         operator: str = "unknown") -> dict[str, Any]:
    """Clear a lock ONLY when staleness is proven. The single sanctioned route.

    Staleness requires BOTH:
      * the recorded PID is absent, or is a different process (start time
        differs — PIDs are recycled), AND
      * no live process is running `script_marker` against this root.

    An uncertain state is refused rather than resolved optimistically, because
    the optimistic resolution is exactly what happened by hand.
    """
    root = Path(output_root)
    lock = root / LOCK_DIRNAME
    if not lock.exists():
        return {"cleared": False, "reason": "no lock present"}

    owner = read_owner(root)
    if owner is None:
        raise OwnershipError(
            f"{lock} exists but its metadata is unreadable. That is an "
            f"UNCERTAIN state, not a stale one, and it is refused: the lock may "
            f"belong to a live run whose metadata write was interrupted.")

    pid_alive = _same_process(owner.launcher_pid, owner.process_start_time)
    live = find_live_owners(script_marker, root)
    if pid_alive or live:
        raise OwnershipError(
            f"refusing to clear {lock}: "
            + (f"pid {owner.launcher_pid} is alive with the recorded start time"
               if pid_alive else "")
            + (f"; {len(live)} matching live process(es): "
               + ", ".join(str(x["pid"]) for x in live[:4]) if live else "")
        )

    reason = (f"recorded pid {owner.launcher_pid} absent or recycled "
              f"(start_time {owner.process_start_time}); no live process "
              f"matching {script_marker!r} owns {root}")
    record = {
        "cleared": True, "reason": reason, "operator": operator,
        "cleared_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "previous_owner": owner.to_dict(),
    }
    (root / "stale_lock_clearances.jsonl").open("a").write(
        json.dumps(record) + "\n")
    (lock / META_FILENAME).unlink(missing_ok=True)
    lock.rmdir()
    return record


# ═══════════════════════════════════════════════════════════════════════════
# Termination
# ═══════════════════════════════════════════════════════════════════════════

def terminate_process_group(pgid: int, *, grace_sec: float = DEFAULT_GRACE_SEC
                            ) -> dict[str, Any]:
    """SIGTERM the group, then SIGKILL what survives.

    The GROUP, not a PID matched by text. Killing a shell wrapper leaves the
    Python process and its Gurobi children running — measured: 25 further
    minutes of contention against results that were being written concurrently.
    """
    import psutil

    result: dict[str, Any] = {"pgid": pgid, "sigterm": False, "sigkill": False}
    try:
        os.killpg(pgid, signal.SIGTERM)
        result["sigterm"] = True
    except ProcessLookupError:
        result["note"] = "process group already gone"
        return result
    except PermissionError as exc:
        result["error"] = f"permission denied: {exc}"
        return result

    deadline = time.monotonic() + grace_sec
    while time.monotonic() < deadline:
        try:
            os.killpg(pgid, 0)
        except ProcessLookupError:
            result["exited_within_grace"] = True
            return result
        time.sleep(0.5)

    try:
        os.killpg(pgid, signal.SIGKILL)
        result["sigkill"] = True
    except ProcessLookupError:
        result["exited_within_grace"] = True
    return result
