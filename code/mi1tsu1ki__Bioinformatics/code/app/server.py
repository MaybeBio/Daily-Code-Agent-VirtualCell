"""FastAPI backend for scBridge-FM Interactive Single-Cell Foundation Model Workbench."""

from __future__ import annotations

from contextlib import asynccontextmanager
import json
import mimetypes
import os
import tempfile
import threading
import webbrowser
from pathlib import Path
from typing import Any

from fastapi import FastAPI, File, Form, HTTPException, UploadFile
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse, HTMLResponse
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel
from starlette.concurrency import run_in_threadpool

# Ensure standard JS/CSS MIME types on Windows regardless of registry overrides
mimetypes.add_type("application/javascript", ".js")
mimetypes.add_type("text/css", ".css")

from scbridge_fm.configs import BENCHMARK_METADATA
from scbridge_fm.paths import configure_local_caches
from scbridge_fm.pipeline import ScBridgePipeline

paths = configure_local_caches()
pipeline = ScBridgePipeline()

_demo_annotate_cache: dict[tuple[str, str, int], dict[str, Any]] = {}


@asynccontextmanager
async def _lifespan(_app: FastAPI):
    if os.environ.get("SCBRIDGE_OPEN_BROWSER") == "1":
        port = os.environ.get("PORT", "8000")
        url = f"http://127.0.0.1:{port}"
        threading.Timer(1.5, webbrowser.open, args=[url]).start()
    yield


app = FastAPI(
    title="scBridge-FM 单细胞基因基础模型工作台",
    description="跨测序平台单细胞转录组自动注释、标记基因归因、虚拟基因敲除与 GPTCelltype 新亚群命名平台",
    version="0.1.0",
    lifespan=_lifespan,
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)

STATIC_DIR = Path(__file__).resolve().parent / "static"
STATIC_DIR.mkdir(parents=True, exist_ok=True)
app.mount("/static", StaticFiles(directory=str(STATIC_DIR)), name="static")

MAX_UPLOAD_BYTES = 100 * 1024 * 1024  # 100 MB safety guard for .h5ad uploads


class AttributeRequest(BaseModel):
    dataset: str = "hpancreas"
    cell_type: str
    tier: str | None = None
    top_k: int = 15


class PerturbRequest(BaseModel):
    dataset: str = "hpancreas"
    cell_type: str
    genes: list[str]
    tier: str | None = None
    use_llm: bool = False
    ollama_model: str | None = None


class GptCellTypeRequest(BaseModel):
    genes: list[str]
    tissue: str = "Human Pancreas"
    model: str | None = None


def _resolve_demo_h5ad(dataset: str) -> Path:
    demo = paths.data_demo / f"{dataset}_demo.h5ad"
    if demo.exists():
        return demo
    fallbacks = {
        "hpancreas": paths.data_raw / "hpancreas" / "demo_test.h5ad",
        "myeloid": paths.data_raw / "myeloid" / "query_adata.h5ad",
        "ms": paths.data_raw / "ms" / "filtered_ms_adata.h5ad",
    }
    fb = fallbacks.get(dataset)
    if fb and fb.exists():
        return fb
    raise HTTPException(status_code=404, detail=f"未找到数据集 {dataset} 的演示切片或测试文件。")


@app.get("/", response_class=HTMLResponse)
def index() -> HTMLResponse:
    idx_file = STATIC_DIR / "index.html"
    if not idx_file.exists():
        return HTMLResponse("<h1>scBridge-FM API Running</h1>")
    return HTMLResponse(
        idx_file.read_text(encoding="utf-8"),
        headers={"Cache-Control": "no-store"},
    )


@app.get("/api/status")
def get_status() -> dict[str, Any]:
    st = pipeline.system_status()
    demos = []
    for key, meta in BENCHMARK_METADATA.items():
        if key not in {"hpancreas", "myeloid", "ms"}:
            continue
        has_demo = (paths.data_demo / f"{key}_demo.h5ad").exists()
        has_ckpt = any(c["name"].startswith(f"scbridge_{key}_") for c in st["checkpoints"])
        demos.append(
            {
                "key": key,
                "display_name": meta["display_name"],
                "tissue": meta["tissue"],
                "description": meta["description"],
                "has_demo": has_demo,
                "has_checkpoint": has_ckpt,
            }
        )
    st["datasets"] = demos
    return st


@app.get("/api/summary")
def get_summary() -> dict[str, Any]:
    summary_path = paths.outputs_summary / "experiment_summary.json"
    summary_data: dict[str, Any] = {}
    if summary_path.exists():
        summary_data = json.loads(summary_path.read_text(encoding="utf-8"))

    figures = [
        {"name": p.name, "url": f"/figures/{p.name}"}
        for p in sorted(paths.outputs_figures.glob("*.png"))
    ]
    return {"summary": summary_data, "figures": figures}


@app.get("/figures/{filename}")
def get_figure(filename: str) -> FileResponse:
    safe_name = Path(filename).name
    fpath = paths.outputs_figures / safe_name
    if not fpath.exists():
        raise HTTPException(status_code=404, detail="Figure not found")
    return FileResponse(fpath)


@app.post("/api/annotate")
async def annotate_endpoint(
    dataset: str = Form("hpancreas"),
    tier: str | None = Form(None),
    max_cells: int = Form(1200),
    file: UploadFile | None = File(None),
) -> dict[str, Any]:
    try:
        norm_tier = tier or None
        if file is not None and file.filename:
            if not file.filename.lower().endswith(".h5ad"):
                raise HTTPException(status_code=400, detail="仅支持上传标准 AnnData (.h5ad) 文件。")
            payload = await file.read()
            if len(payload) > MAX_UPLOAD_BYTES:
                raise HTTPException(status_code=413, detail="上传的 .h5ad 文件超过 100 MB 上限，请抽样后再试。")
            with tempfile.NamedTemporaryFile(suffix=".h5ad", dir=str(paths.cache_dir), delete=False) as tmp:
                tmp.write(payload)
                tmp_path = Path(tmp.name)
            try:
                res = await run_in_threadpool(
                    pipeline.annotate_h5ad,
                    tmp_path,
                    dataset=dataset,
                    tier=norm_tier,
                    max_cells=max_cells,
                )
            finally:
                tmp_path.unlink(missing_ok=True)
            res["source"] = f"upload:{file.filename}"
            return res

        cache_key = (dataset, norm_tier or "", int(max_cells))
        if cache_key in _demo_annotate_cache:
            return _demo_annotate_cache[cache_key]

        demo_path = _resolve_demo_h5ad(dataset)
        res = await run_in_threadpool(
            pipeline.annotate_h5ad,
            demo_path,
            dataset=dataset,
            tier=norm_tier,
            max_cells=max_cells,
        )
        res["source"] = f"demo:{dataset}"
        _demo_annotate_cache[cache_key] = res
        return res
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/api/attribute")
def attribute_endpoint(req: AttributeRequest) -> dict[str, Any]:
    try:
        demo_path = _resolve_demo_h5ad(req.dataset)
        return pipeline.attribute_cell_type(
            demo_path,
            cell_type=req.cell_type,
            dataset=req.dataset,
            tier=req.tier,
            top_k=req.top_k,
        )
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/perturb")
def perturb_endpoint(req: PerturbRequest) -> dict[str, Any]:
    try:
        demo_path = _resolve_demo_h5ad(req.dataset)
        return pipeline.perturb_genes(
            demo_path,
            cell_type=req.cell_type,
            knockout_genes=req.genes,
            dataset=req.dataset,
            tier=req.tier,
            use_llm=req.use_llm,
            ollama_model=req.ollama_model,
        )
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc


@app.post("/api/gptcelltype")
def gptcelltype_endpoint(req: GptCellTypeRequest) -> dict[str, Any]:
    try:
        cleaned = [g.strip().upper() for g in req.genes if g.strip()]
        if not cleaned:
            raise HTTPException(status_code=400, detail="请至少输入 1 个基因符号。")
        return pipeline.name_genes_gptcelltype(genes=cleaned, tissue=req.tissue, model=req.model)
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
