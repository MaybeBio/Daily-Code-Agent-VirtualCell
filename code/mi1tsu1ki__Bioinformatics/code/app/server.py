"""FastAPI backend for scBridge-FM Interactive Single-Cell Foundation Model Workbench."""

from __future__ import annotations

from contextlib import asynccontextmanager
import json
import mimetypes
import os
import sys
import tempfile
import threading
import webbrowser
from pathlib import Path
from typing import Any

# Set macOS / cross-platform safety env vars & local caches BEFORE importing anndata/torch/numba
os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")
os.environ.setdefault("PYTORCH_ENABLE_MPS_FALLBACK", "1")
os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")

# Ensure local src/ package is importable even without editable install
_SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if _SRC_DIR.is_dir() and str(_SRC_DIR) not in sys.path:
    sys.path.insert(0, str(_SRC_DIR))

from scbridge_fm.paths import configure_local_caches

paths = configure_local_caches()

import anndata as ad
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
from scbridge_fm.pipeline import ScBridgePipeline

pipeline = ScBridgePipeline()

_demo_annotate_cache: dict[tuple[Any, ...], dict[str, Any]] = {}
_demo_celltype_cache: dict[str, dict[str, int]] = {}


def _get_demo_celltype_counts(dataset: str) -> dict[str, int]:
    if dataset in _demo_celltype_cache:
        return _demo_celltype_cache[dataset]
    demo = paths.data_demo / f"{dataset}_demo.h5ad"
    if not demo.exists():
        return {}
    try:
        adata = ad.read_h5ad(demo, backed="r")
        try:
            label_col = next(
                (c for c in ("Celltype", "cell_type", "celltype", "str_labels", "label") if c in adata.obs.columns),
                None,
            )
            if label_col is None:
                counts: dict[str, int] = {}
            else:
                vc = adata.obs[label_col].dropna().astype(str).value_counts()
                counts = {str(k): int(v) for k, v in vc.items()}
        finally:
            if getattr(adata, "file", None) is not None:
                adata.file.close()
        _demo_celltype_cache[dataset] = counts
        return counts
    except Exception:
        return {}


def _open_browser_safely(target: str) -> None:
    try:
        webbrowser.open(target)
    except Exception:
        pass


@asynccontextmanager
async def _lifespan(_app: FastAPI):
    if os.environ.get("SCBRIDGE_OPEN_BROWSER") == "1":
        port = os.environ.get("PORT", "8000")
        url = f"http://127.0.0.1:{port}"
        t = threading.Timer(1.5, _open_browser_safely, args=[url])
        t.daemon = True
        t.start()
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
        available_tiers = [c["tier"] for c in st["checkpoints"] if c.get("dataset") == key]
        demos.append(
            {
                "key": key,
                "display_name": meta["display_name"],
                "tissue": meta["tissue"],
                "description": meta["description"],
                "has_demo": has_demo,
                "has_checkpoint": len(available_tiers) > 0,
                "available_tiers": available_tiers,
                "demo_cell_type_counts": _get_demo_celltype_counts(key),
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
        if max_cells < 1:
            raise HTTPException(status_code=400, detail="max_cells 必须为正整数（>= 1）。")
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

        ckpt_sig = tuple(c["name"] for c in pipeline.available_checkpoints() if c["dataset"] == dataset)
        cache_key = (dataset, norm_tier or "", int(max_cells), ckpt_sig)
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
    except OSError as exc:
        raise HTTPException(
            status_code=400,
            detail=f"无法读取上传的 .h5ad 文件，请确认其为合法未损坏的 HDF5/AnnData 格式（{exc}）。",
        ) from exc
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/api/attribute")
def attribute_endpoint(req: AttributeRequest) -> dict[str, Any]:
    try:
        if req.top_k < 1:
            raise HTTPException(status_code=400, detail="top_k 必须为正整数（>= 1）。")
        demo_path = _resolve_demo_h5ad(req.dataset)
        return pipeline.attribute_cell_type(
            demo_path,
            cell_type=req.cell_type,
            dataset=req.dataset,
            tier=req.tier,
            top_k=req.top_k,
        )
    except HTTPException:
        raise
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/api/perturb")
def perturb_endpoint(req: PerturbRequest) -> dict[str, Any]:
    try:
        cleaned = [g.strip() for g in req.genes if g and g.strip()]
        if not cleaned:
            raise HTTPException(status_code=400, detail="请至少输入 1 个要敲除的基因符号。")
        demo_path = _resolve_demo_h5ad(req.dataset)
        return pipeline.perturb_genes(
            demo_path,
            cell_type=req.cell_type,
            knockout_genes=cleaned,
            dataset=req.dataset,
            tier=req.tier,
            use_llm=req.use_llm,
            ollama_model=req.ollama_model,
        )
    except HTTPException:
        raise
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc


@app.post("/api/gptcelltype")
def gptcelltype_endpoint(req: GptCellTypeRequest) -> dict[str, Any]:
    try:
        cleaned = [g.strip().upper() for g in req.genes if g.strip()]
        if not cleaned:
            raise HTTPException(status_code=400, detail="请至少输入 1 个基因符号。")
        return pipeline.name_genes_gptcelltype(genes=cleaned, tissue=req.tissue, model=req.model)
    except HTTPException:
        raise
    except (FileNotFoundError, ValueError) as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except Exception as exc:
        raise HTTPException(status_code=500, detail=str(exc)) from exc
