"""HTTP API around bphbench, plus the built website. Uploaded files are never stored."""
import hashlib
import io
import json
import os
import threading
import time
import uuid
from collections import OrderedDict, defaultdict, deque
from pathlib import Path

from fastapi import FastAPI, File, Header, HTTPException, Request, UploadFile
from fastapi.concurrency import run_in_threadpool
from fastapi.responses import JSONResponse
from fastapi.staticfiles import StaticFiles
from sqlalchemy import Column, Float, MetaData, String, Table, Text, create_engine, delete, insert, select

from bphbench import BenchError, __version__, evaluate
from bphbench.io import read_table
from server.reference import baseline

ROOT = Path(__file__).resolve().parents[1]
MAX_BYTES = int(os.getenv("MAX_UPLOAD_MB", "60")) * 1024 * 1024
RATE, WINDOW = int(os.getenv("RATE_LIMIT", "6")), 3600

db_meta = MetaData()
runs = Table("runs", db_meta,
             Column("id", String(36), primary_key=True), Column("workspace", String(36), index=True),
             Column("name", String(80)), Column("created", Float), Column("report", Text))


def create_app(database_url: str | None = None) -> FastAPI:
    url = database_url or os.getenv("DATABASE_URL") or f"sqlite:///{ROOT / 'runs.db'}"
    url = url.replace("postgres://", "postgresql://", 1)
    engine = create_engine(url, pool_pre_ping=True)
    db_meta.create_all(engine)
    app = FastAPI(title="bphbench", version=__version__, docs_url="/api/docs", openapi_url="/api/openapi.json")
    hits: dict[str, deque] = defaultdict(deque)
    busy = threading.Semaphore(1)
    stages: dict[str, str] = {}
    cache: OrderedDict[str, str] = OrderedDict()  # file hash -> report; repeats cost nothing

    def workspace(value: str | None) -> str:
        try:
            return str(uuid.UUID(value or ""))
        except ValueError as e:
            raise HTTPException(400, "A workspace id (UUID) is required.") from e

    @app.middleware("http")
    async def guard(request: Request, call_next):
        length = request.headers.get("content-length", "0")
        if length.isdigit() and int(length) > MAX_BYTES + 4096:
            return JSONResponse({"detail": "The file is too large."}, status_code=413)
        response = await call_next(request)
        response.headers["X-Content-Type-Options"] = "nosniff"
        response.headers["X-Frame-Options"] = "DENY"
        response.headers["Referrer-Policy"] = "no-referrer"
        if not request.url.path.startswith("/api/docs"):
            response.headers["Content-Security-Policy"] = (
                "default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self' 'unsafe-inline'; "
                "img-src 'self' data: blob:; connect-src 'self' blob:; worker-src 'self' blob:")
        return response

    @app.get("/health")
    def health():
        with engine.connect() as c:
            c.execute(select(runs.c.id).limit(1))
        return {"status": "ok", "database": engine.dialect.name, "version": __version__}

    @app.post("/api/evaluate")
    async def run(file: UploadFile = File(...), x_workspace: str | None = Header(None)):
        ws = workspace(x_workspace)
        now = time.time()
        q = hits[ws]
        while q and now - q[0] > WINDOW:
            q.popleft()
        data = await file.read(MAX_BYTES + 1)
        if len(data) > MAX_BYTES:
            raise HTTPException(413, "The file is too large.")
        key = hashlib.sha256(data).hexdigest()
        if key in cache:
            report = json.loads(cache[key])
        else:
            if len(q) >= RATE:
                raise HTTPException(429, "Hourly limit reached. Run bphbench locally for more.")
            if not busy.acquire(blocking=False):
                raise HTTPException(503, "Another evaluation is running. Try again in a minute.")
            try:
                def work():
                    stages[ws] = "reading"
                    gz = "gzip" if data[:2] == b"\x1f\x8b" else None
                    X, meta = read_table(io.BytesIO(data), compression=gz)
                    report = evaluate(X, meta, progress=lambda s: stages.__setitem__(ws, s), detail=True)
                    stages[ws] = "baseline"
                    report["reference"] = baseline(meta)
                    return report
                report = await run_in_threadpool(work)
            except BenchError as e:
                raise HTTPException(422, str(e)) from e
            finally:
                busy.release()
                stages.pop(ws, None)
            q.append(now)
            cache[key] = json.dumps(report)
            while len(cache) > 32:
                cache.popitem(last=False)
        row = dict(id=str(uuid.uuid4()), workspace=ws, name=Path(file.filename or "embedding").name[:80],
                   created=now, report=json.dumps(report))
        with engine.begin() as c:
            c.execute(insert(runs).values(**row))
        return {"id": row["id"], "name": row["name"], "created": now, "report": report}

    @app.get("/api/progress")
    def progress(x_workspace: str | None = Header(None)):
        return {"stage": stages.get(workspace(x_workspace))}

    @app.get("/api/runs")
    def list_runs(x_workspace: str | None = Header(None)):
        ws = workspace(x_workspace)
        with engine.connect() as c:
            rows = c.execute(select(runs).where(runs.c.workspace == ws).order_by(runs.c.created.desc()).limit(20))
            return [{"id": r.id, "name": r.name, "created": r.created, "report": json.loads(r.report)} for r in rows]

    @app.delete("/api/runs/{run_id}")
    def remove(run_id: str, x_workspace: str | None = Header(None)):
        ws = workspace(x_workspace)
        with engine.begin() as c:
            n = c.execute(delete(runs).where(runs.c.id == run_id, runs.c.workspace == ws)).rowcount
        if not n:
            raise HTTPException(404, "No such run.")
        return {"deleted": run_id}

    dist = Path(os.getenv("WEB_DIST", ROOT / "web" / "dist"))
    if dist.is_dir():
        app.mount("/", StaticFiles(directory=dist, html=True), name="web")
    return app
