"""Run model notebooks one after another (a "queue") and log progress.

Usage (from the code/ folder, with any Python that has nbclient + nbformat):

    python run_queue.py cpu  hvg_pca hvg_pca_harmony scdreamer
    python run_queue.py gpu  scimilarity scgpt scvi geneformer
    python run_queue.py tasks Tasks/tasks.ipynb      # any notebook, path relative to the current folder

* each notebook runs in its own kernel (``cgbench-<model>``; ``cgbench-tasks`` for the ``tasks`` queue) with the
  usual .env settings
* executed notebooks and logs go to ``<CGBENCH_EMBEDDINGS_DIR>/../logs/``
* a failed model is logged and the queue moves on to the next one
* runs resume: re-running a queue skips datasets that are already complete
* while it runs, Windows is asked not to idle-sleep (closing the lid still sleeps)
"""
from __future__ import annotations

import ctypes
import json
import os
import sys
import time
import traceback
from pathlib import Path

import nbformat
from nbclient import NotebookClient

CODE = Path(__file__).resolve().parent   # the code/ folder
sys.path.insert(0, str(CODE / "common"))
from cgbench.config import embeddings_dir, load_settings  # noqa: E402


def keep_awake(on: bool) -> None:
    if os.name != "nt":
        return
    ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
    ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | (ES_SYSTEM_REQUIRED if on else 0))


def main() -> None:
    queue, models = sys.argv[1], sys.argv[2:]
    load_settings()
    logs = embeddings_dir().parent / "logs"
    logs.mkdir(parents=True, exist_ok=True)
    status_file = logs / f"queue_{queue}.json"
    status = {"queue": queue, "models": models, "started": time.strftime("%Y-%m-%d %H:%M:%S"),
              "results": {}}

    def save():
        status_file.write_text(json.dumps(status, indent=2))

    keep_awake(True)
    try:
        for m in models:
            if m.endswith(".ipynb"):   # any notebook (e.g. a task), path relative to the current folder
                nbp = Path(m).resolve()
                m = nbp.stem
            else:
                nbp = CODE / "models" / m / f"{m}.ipynb"
            out = logs / f"{m}.executed.ipynb"
            status["results"][m] = {"state": "running", "start": time.strftime("%H:%M:%S")}
            save()
            print(f"[{time.strftime('%H:%M:%S')}] {queue}: {m} started", flush=True)
            t0 = time.time()
            nb = nbformat.read(nbp, as_version=4)
            kernel = nb.metadata.get("kernelspec", {}).get("name", "")
            if kernel in ("", "python3"):   # a generic kernel (e.g. code/Tasks/tasks.ipynb, so it runs on Kaggle):
                kernel = f"cgbench-{queue}" if queue == "tasks" else f"cgbench-{m}"   # use the project's env
            try:
                NotebookClient(nb, timeout=None, kernel_name=kernel,
                               resources={"metadata": {"path": str(nbp.parent)}}).execute()
                state = "ok"
                err = ""
            except Exception as e:  # noqa: BLE001
                state = "failed"
                err = f"{type(e).__name__}: {str(e)[-2000:]}"
            finally:
                nbformat.write(nb, out)
            mins = (time.time() - t0) / 60
            status["results"][m] = {**status["results"][m], "state": state, "minutes": round(mins, 1),
                                    "end": time.strftime("%H:%M:%S"), "notebook": str(out)}
            if err:
                status["results"][m]["error"] = err
            save()
            print(f"[{time.strftime('%H:%M:%S')}] {queue}: {m} {state.upper()} after {mins:.1f} min",
                  flush=True)
            if err:
                print(err[-1500:], flush=True)
    except Exception:  # noqa: BLE001
        traceback.print_exc()
    finally:
        keep_awake(False)
        status["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        save()
        print(f"[{time.strftime('%H:%M:%S')}] {queue}: queue finished", flush=True)


if __name__ == "__main__":
    main()
