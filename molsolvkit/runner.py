"""Subprocess runner shared by the MOPAC, ORCA and Multiwfn wrappers."""

from __future__ import annotations

import os
import shutil
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_ACTIVE_LOCK = threading.Lock()
_ACTIVE_PROCS: List[subprocess.Popen] = []


class EngineError(Exception):
    """Raised when an external engine fails to run or its output is unusable."""


class ParseError(Exception):
    """Raised when engine output cannot be parsed."""


def clean_error(text: Optional[str], max_len: int = 300) -> str:
    """Make an error message single-line and bounded."""
    if not text:
        return ""
    s = " ".join(str(text).split())
    if len(s) > max_len:
        s = s[: max_len - 3].rstrip() + "..."
    return s


def prepare_job_dir(path: Path) -> Path:
    """Create a fresh, empty job directory (removing stale outputs)."""
    p = Path(path)
    try:
        if p.exists():
            shutil.rmtree(p)
        p.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        raise EngineError(f"could not prepare job directory '{p}': {exc}") from exc
    return p


def read_text(path: Path) -> str:
    try:
        return Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def tail_text(path: Path, max_chars: int = 400) -> str:
    """Last few non-empty lines of a log file, as a single line."""
    text = read_text(path)
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return ""
    joined = " | ".join(lines[-4:])
    return joined[-max_chars:]


def last_nonempty_line(text: str, max_chars: int = 300) -> str:
    for line in reversed(text.splitlines()):
        s = line.strip()
        if s:
            return clean_error(s, max_chars)
    return ""


def failure_hint(text: str, markers: Sequence[str], max_chars: int = 300) -> str:
    """Pick the most relevant failure line from engine output."""
    for line in reversed(text.splitlines()):
        s = line.strip()
        if not s:
            continue
        low = s.lower()
        if "error threshold" in low or "no error" in low or "0 error" in low:
            continue
        if any(m in low for m in markers):
            return clean_error(s, max_chars)
    return ""


def _kill_process_tree(proc: subprocess.Popen) -> None:
    if proc.poll() is not None:
        return
    if os.name == "nt":
        try:
            subprocess.run(
                ["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                timeout=30,
            )
        except Exception:
            pass
    else:
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        except Exception:
            pass
    if proc.poll() is None:
        try:
            proc.kill()
        except Exception:
            pass


def terminate_active_processes() -> None:
    """Kill engine processes started by this Python process (used on Ctrl-C)."""
    with _ACTIVE_LOCK:
        procs = list(_ACTIVE_PROCS)
    for proc in procs:
        try:
            _kill_process_tree(proc)
        except Exception:
            pass


def exe_command(exe: str, args: Sequence[str]) -> List[str]:
    """Build the command line for an engine executable.

    Files ending in ``.py`` are run with the current Python interpreter (this
    keeps test doubles and Python-based wrappers portable on Windows).
    """
    if Path(exe).suffix.lower() == ".py":
        return [sys.executable, str(exe)] + list(args)
    return [str(exe)] + list(args)


def run_command(
    cmd: Sequence[str],
    cwd: Path,
    env: Dict[str, str],
    timeout: float = 0.0,
    stdout_name: str = "stdout.log",
    stderr_name: str = "stderr.log",
    stdin_path: Optional[Path] = None,
) -> Tuple[int, float, bool]:
    """Run a command with output redirected to log files.

    Returns (returncode, elapsed_seconds, timed_out). Raises EngineError when
    the process cannot be started.  If ``stdin_path`` is given, that file is
    connected to the process standard input (used for Multiwfn batch menus).
    """
    cwd = Path(cwd)
    out_path = cwd / stdout_name
    err_path = cwd / stderr_name
    start = time.monotonic()

    popen_kwargs: Dict[str, object] = {}
    if os.name == "nt":
        popen_kwargs["creationflags"] = getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
    else:
        popen_kwargs["start_new_session"] = True

    try:
        with open(out_path, "wb") as out_f, open(err_path, "wb") as err_f:
            if stdin_path is not None:
                stdin_f = open(stdin_path, "rb")
            else:
                stdin_f = None
            try:
                proc = subprocess.Popen(
                    list(cmd),
                    cwd=str(cwd),
                    env=env,
                    stdin=stdin_f if stdin_f is not None else subprocess.DEVNULL,
                    stdout=out_f,
                    stderr=err_f,
                    **popen_kwargs,
                )
                with _ACTIVE_LOCK:
                    _ACTIVE_PROCS.append(proc)
                timed_out = False
                try:
                    rc = proc.wait(timeout=timeout if timeout and timeout > 0 else None)
                except KeyboardInterrupt:
                    # Sequential run (main thread waiting): do not leave the engine running.
                    _kill_process_tree(proc)
                    try:
                        proc.wait(timeout=15)
                    except Exception:
                        pass
                    raise
                except subprocess.TimeoutExpired:
                    timed_out = True
                    _kill_process_tree(proc)
                    try:
                        rc = proc.wait(timeout=15)
                    except subprocess.TimeoutExpired:
                        rc = -9
                finally:
                    with _ACTIVE_LOCK:
                        if proc in _ACTIVE_PROCS:
                            _ACTIVE_PROCS.remove(proc)
            finally:
                if stdin_f is not None:
                    stdin_f.close()
    except OSError as exc:
        raise EngineError(f"could not start command {cmd[0]!r}: {exc}") from exc

    return int(rc), time.monotonic() - start, timed_out
