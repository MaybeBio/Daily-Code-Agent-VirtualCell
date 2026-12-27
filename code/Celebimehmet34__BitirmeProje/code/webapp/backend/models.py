"""Foundation-model availability checks and runs via the project's own scripts."""

import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import datasets as dsm
from .config import BUILTIN_DATASETS, FOUNDATION_MODELS, WORK


def cuda_info() -> dict:
    try:
        import torch

        if torch.cuda.is_available():
            return {"available": True, "device": torch.cuda.get_device_name(0), "torch": torch.__version__}
        return {"available": False, "device": "CPU", "torch": torch.__version__}
    except Exception as exc:  # noqa: BLE001
        return {"available": False, "device": "CPU", "torch": None, "error": str(exc)}


def model_availability(key: str) -> dict:
    spec = FOUNDATION_MODELS[key]
    missing = [a for a in spec["assets"] if not (WORK / a).exists()]
    script_ok = (WORK / spec["script"]).exists()
    cuda = cuda_info()["available"]
    reasons = []
    if missing:
        reasons.append("Model dosyaları bulunamadı: " + ", ".join(f"work/{m}" for m in missing))
    if not script_ok:
        reasons.append(f"Betik yok: work/{spec['script']}")
    if spec.get("needs_cuda") and not cuda:
        reasons.append("Bu model resmi betikte CUDA (NVIDIA GPU) gerektiriyor; PyTorch GPU görmüyor.")
    return {
        "key": key,
        "display": spec["display"],
        "runnable": not reasons,
        "reasons": reasons,
        "missing_assets": missing,
        "dim": spec["dim"],
        "input": spec["input"],
        "pooling": spec["pooling"],
        "script": f"work/{spec['script']}",
    }


def all_availability() -> dict:
    return {k: model_availability(k) for k in FOUNDATION_MODELS}


def gene_overlap(key: str, var_names: pd.Index, ensembl_ids: pd.Series | None) -> dict | None:
    """Report how many input genes the model vocabulary covers (when the list is on disk)."""
    spec = FOUNDATION_MODELS[key]
    try:
        if "gene_list" in spec:
            rel, col = spec["gene_list"]
            p = WORK / rel
            if p.exists():
                genes = pd.read_csv(p, sep="\t")[col].astype(str)
                matched = int(pd.Index(var_names).isin(genes).sum())
                return {"matched": matched, "vocab": int(len(genes))}
        if key == "geneformer":
            if ensembl_ids is None:
                return {"matched": 0, "vocab": None, "note": "Ensembl kimliği yok"}
            p = WORK / "geneformer_v2_104m/geneformer/token_dictionary_gc104M.pkl"
            n_ens = int(ensembl_ids.astype(str).str.startswith("ENS").sum())
            if p.exists():
                import pickle

                with p.open("rb") as f:
                    tokens = pickle.load(f)
                matched = int(ensembl_ids.astype(str).isin(set(tokens)).sum())
                return {"matched": matched, "vocab": len(tokens), "ensembl_mapped": n_ens}
            return {"matched": None, "vocab": None, "ensembl_mapped": n_ens}
        if key == "scbert":
            p = WORK / "scBERT_assets/Neurips_scbert_300.h5ad"
            if p.exists():
                import anndata as ad

                ref = ad.read_h5ad(p, backed="r")
                genes = pd.Index(ref.var_names.astype(str))
                ref.file.close()
                return {"matched": int(pd.Index(var_names).isin(genes).sum()), "vocab": int(len(genes))}
        if key == "scgpt":
            p = WORK / "scGPT_human/vocab.json"
            if p.exists():
                import json

                vocab = json.loads(p.read_text(encoding="utf-8"))
                return {"matched": int(pd.Index(var_names).isin(list(vocab)).sum()), "vocab": len(vocab)}
    except Exception as exc:  # noqa: BLE001
        return {"matched": None, "vocab": None, "note": str(exc)}
    return None


def register_fm_output(ds_id: str, key: str, h5ad_path: Path, cell_ids: pd.Index, source: str):
    """Register a model's embedding .h5ad (scBERT yields three pooling variants)."""
    spec = FOUNDATION_MODELS[key]
    mats = dsm.read_embedding_file(h5ad_path, cell_ids)
    names = []
    if key == "scbert":
        variants = {"": "scBERT (mean all)", "X_scbert_mean_detected": "scBERT (mean detected)", "X_scbert_max": "scBERT (max)"}
        for k, mat in mats.items():
            nm = variants.get(k, f"scBERT ({k})")
            dsm.register_representation(ds_id, nm, mat, "foundation", source, {"model": key})
            names.append(nm)
    else:
        dsm.register_representation(ds_id, spec["display"], mats[""], "foundation", source, {"model": key})
        names.append(spec["display"])
    return names


def attach_builtin_embeddings(ds_id: str, builtin_key: str, cell_ids: pd.Index, ctx) -> dict:
    """Link the embeddings the project already computed for the benchmark tissues."""
    tag = BUILTIN_DATASETS[builtin_key]["embedding_tag"]
    status = {}
    for key, spec in FOUNDATION_MODELS.items():
        p = WORK / f"{spec['prefix']}_local_{tag}_embeddings.h5ad"
        if p.exists():
            try:
                names = register_fm_output(ds_id, key, p, cell_ids, f"Projede hazır: work/{p.name}")
                status[key] = {"status": "done", "detail": f"Hazır embedding yüklendi ({', '.join(names)})"}
                ctx.log(f"{spec['display']}: hazır embedding yüklendi → {', '.join(names)}")
            except Exception as exc:  # noqa: BLE001
                status[key] = {"status": "error", "detail": str(exc)}
                ctx.log(f"{spec['display']}: hazır embedding yüklenemedi: {exc}")
        else:
            status[key] = {"status": "missing", "detail": "Bu doku için hazır embedding yok"}
    return status


def run_fm(ds_id: str, key: str, prepared_path: Path, n_cells: int, cell_ids: pd.Index, ctx, progress_span=(0.0, 1.0)) -> dict:
    """Run work/run_<model>_local.py on the prepared file and register its output."""
    spec = FOUNDATION_MODELS[key]
    avail = model_availability(key)
    if not avail["runnable"]:
        ctx.log(f"{spec['display']} atlandı: " + " | ".join(avail["reasons"]))
        return {"status": "skipped", "detail": " ".join(avail["reasons"])}

    tag = f"web_{ds_id}"
    cmd = [
        sys.executable, "-u", str(WORK / spec["script"]),
        "--cells", str(n_cells),
        "--input", str(prepared_path),
        "--batch-key", "batch",
        "--tag", tag,
    ]
    ctx.log(f"{spec['display']} çalıştırılıyor: {' '.join(cmd[2:])}")
    started = time.perf_counter()
    proc = subprocess.Popen(cmd, cwd=str(WORK), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
    lo, hi = progress_span
    try:
        for line in proc.stdout:
            line = line.rstrip()
            if not line:
                continue
            ctx.job.logs.append(f"    {spec['display']}> {line}")
            if line.startswith("Embedded ") and "/" in line:
                try:
                    done, total = line.split()[1].split("/")
                    ctx.progress(lo + (hi - lo) * int(done) / int(total), f"{spec['display']}: {done}/{total} hücre")
                except ValueError:
                    pass
            if ctx.job.cancel_requested:
                proc.kill()
                ctx.check_cancel()
    finally:
        proc.wait()
    if proc.returncode != 0:
        return {"status": "error", "detail": f"Betik {proc.returncode} koduyla bitti; ayrıntı günlükte."}

    out = WORK / f"{spec['prefix']}_local_{tag}_embeddings.h5ad"
    if not out.exists():
        return {"status": "error", "detail": f"Çıktı bulunamadı: {out.name}"}
    target = dsm.dataset_dir(ds_id) / "fm_outputs" / out.name
    target.parent.mkdir(exist_ok=True)
    shutil.move(str(out), target)
    info = WORK / f"{spec['prefix']}_local_{tag}_run_info.json"
    if info.exists():
        shutil.move(str(info), target.parent / info.name)
    names = register_fm_output(ds_id, key, target, cell_ids, f"Bu arayüzde çalıştırıldı ({round(time.perf_counter() - started, 1)} sn)")
    return {"status": "done", "detail": f"{', '.join(names)} üretildi ({round(time.perf_counter() - started, 1)} sn)"}


def embedding_dims(arrs: dict[str, np.ndarray]) -> dict:
    return {k: list(v.shape) for k, v in arrs.items()}
