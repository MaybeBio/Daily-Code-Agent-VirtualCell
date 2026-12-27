"""A tiny in-process job queue.

Analyses and model runs are CPU/GPU heavy, so they run one at a time on a single
worker thread. The browser polls job state (progress, log lines, result id).
"""

import threading
import time
import traceback
import uuid
from collections import deque
from dataclasses import dataclass, field
from typing import Any, Callable


class JobCancelled(Exception):
    pass


@dataclass
class Job:
    id: str
    kind: str
    title: str
    dataset_id: str | None
    status: str = "queued"  # queued | running | done | error | cancelled
    progress: float = 0.0
    message: str = "Sırada bekliyor"
    logs: list = field(default_factory=list)
    result: Any = None
    error: str | None = None
    created: float = field(default_factory=time.time)
    started: float | None = None
    finished: float | None = None
    cancel_requested: bool = False

    def to_dict(self, log_from: int = 0):
        return {
            "id": self.id,
            "kind": self.kind,
            "title": self.title,
            "dataset_id": self.dataset_id,
            "status": self.status,
            "progress": round(self.progress, 4),
            "message": self.message,
            "logs": self.logs[log_from:],
            "log_count": len(self.logs),
            "result": self.result,
            "error": self.error,
            "created": self.created,
            "started": self.started,
            "finished": self.finished,
        }


class JobContext:
    """Handed to job functions so they can report progress and log lines."""

    def __init__(self, job: Job):
        self.job = job

    def log(self, msg: str):
        stamp = time.strftime("%H:%M:%S")
        self.job.logs.append(f"[{stamp}] {msg}")
        if len(self.job.logs) > 2000:
            del self.job.logs[:500]
        self.check_cancel()

    def progress(self, value: float, message: str | None = None):
        self.job.progress = max(0.0, min(1.0, float(value)))
        if message:
            self.job.message = message
        self.check_cancel()

    def check_cancel(self):
        if self.job.cancel_requested:
            raise JobCancelled()


class JobManager:
    def __init__(self):
        self.jobs: dict[str, Job] = {}
        self.queue: deque = deque()
        self.cv = threading.Condition()
        self.worker = threading.Thread(target=self._loop, daemon=True, name="job-worker")
        self.worker.start()

    def submit(self, kind: str, title: str, fn: Callable[[JobContext], Any], dataset_id: str | None = None) -> Job:
        job = Job(id=uuid.uuid4().hex[:12], kind=kind, title=title, dataset_id=dataset_id)
        with self.cv:
            self.jobs[job.id] = job
            self.queue.append((job, fn))
            self.cv.notify()
        return job

    def get(self, job_id: str) -> Job | None:
        return self.jobs.get(job_id)

    def list(self, dataset_id: str | None = None, active_only: bool = False):
        out = [j for j in self.jobs.values() if dataset_id is None or j.dataset_id == dataset_id]
        if active_only:
            out = [j for j in out if j.status in ("queued", "running")]
        return sorted(out, key=lambda j: j.created, reverse=True)

    def cancel(self, job_id: str) -> bool:
        job = self.jobs.get(job_id)
        if not job or job.status not in ("queued", "running"):
            return False
        job.cancel_requested = True
        if job.status == "queued":
            job.status = "cancelled"
            job.message = "İptal edildi"
            job.finished = time.time()
        return True

    def _loop(self):
        while True:
            with self.cv:
                while not self.queue:
                    self.cv.wait()
                job, fn = self.queue.popleft()
            if job.status == "cancelled":
                continue
            ctx = JobContext(job)
            job.status = "running"
            job.started = time.time()
            job.message = "Çalışıyor"
            try:
                job.result = fn(ctx)
                job.status = "done"
                job.progress = 1.0
                job.message = "Tamamlandı"
            except JobCancelled:
                job.status = "cancelled"
                job.message = "İptal edildi"
            except Exception as exc:  # noqa: BLE001 - report every failure to the UI
                job.status = "error"
                job.error = f"{type(exc).__name__}: {exc}"
                job.message = "Hata"
                job.logs.append(traceback.format_exc())
            finally:
                job.finished = time.time()


manager = JobManager()
