"""Process-wide ownership for the persistent GPU service on Windows and Linux."""
import os
from contextlib import contextmanager
from pathlib import Path
from tempfile import NamedTemporaryFile

import psutil
from filelock import FileLock, Timeout


@contextmanager
def worker_singleton(pid_path: Path):
    guard = FileLock(str(pid_path) + ".guard")
    try:
        guard.acquire(timeout=0)
    except Timeout:
        raise SystemExit("[singleton] Another persistent worker owns the GPU service.") from None

    try:
        # Older workers publish only a PID. Query it without sending a signal.
        try:
            legacy_pid = int(pid_path.read_text(encoding="ascii").strip())
        except FileNotFoundError:
            legacy_pid = None
        except ValueError:
            raise SystemExit("[singleton] Could not identify the existing worker from its PID file.") from None
        if legacy_pid is not None:
            if legacy_pid <= 0:
                raise SystemExit("[singleton] Invalid PID in the existing worker file.")
            if psutil.pid_exists(legacy_pid):
                raise SystemExit(f"[singleton] Active process {legacy_pid} owns the worker PID file.")

        with NamedTemporaryFile(mode="w", encoding="ascii", dir=pid_path.parent, delete=False) as stream:
            temporary = Path(stream.name)
            stream.write(str(os.getpid()))
        try:
            temporary.replace(pid_path)
        finally:
            temporary.unlink(missing_ok=True)

        try:
            yield
        finally:
            pid_path.unlink(missing_ok=True)
    finally:
        guard.release()
