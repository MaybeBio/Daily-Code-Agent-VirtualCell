"""FastAPI server for the single-cell representation comparison interface."""

import importlib.util
import shutil
import tempfile
from pathlib import Path

from fastapi import Body, FastAPI, File, Form, HTTPException, UploadFile
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles

from . import analyses as an
from . import datasets as dsm
from . import models as fmm
from . import pipeline
from .config import BUILTIN_DATASETS, CLASSIFIERS, FOUNDATION_MODELS, STATIC_DIR, STORAGE
from .jobs import manager

app = FastAPI(title="Tek Hücre Temsil Karşılaştırma Arayüzü")


@app.middleware("http")
async def _no_cache_static(request, call_next):
    resp = await call_next(request)
    if request.url.path == "/" or request.url.path.endswith((".js", ".css", ".html")):
        resp.headers["Cache-Control"] = "no-store, must-revalidate"
    return resp


def _err(exc: Exception, code: int = 400):
    raise HTTPException(status_code=code, detail=str(exc))


def _meta_or_404(ds_id: str) -> dict:
    try:
        return dsm.load_meta(ds_id)
    except (FileNotFoundError, ValueError) as exc:
        _err(exc, 404)


# ---------------------------------------------------------------- system

@app.get("/api/system")
def system():
    pkgs = {}
    for p in ("anndata", "sklearn", "scipy", "torch", "harmonypy", "transformers", "umap"):
        pkgs[p] = importlib.util.find_spec(p) is not None
    return {
        "cuda": fmm.cuda_info(),
        "packages": pkgs,
        "models": fmm.all_availability(),
        "classifiers": CLASSIFIERS,
        "builtin": {
            k: {"name": v["name"], "description": v["description"], "available": v["file"].exists(),
                "dataset_id": f"builtin_{k}", "registered": (dsm.DATASETS_DIR / f"builtin_{k}" / "meta.json").exists()}
            for k, v in BUILTIN_DATASETS.items()
        },
    }


# ---------------------------------------------------------------- datasets

@app.get("/api/datasets")
def list_datasets():
    return dsm.list_datasets()


@app.post("/api/datasets/upload")
async def upload(file: UploadFile = File(...), name: str = Form("")):
    if not file.filename.lower().endswith(".h5ad"):
        _err(ValueError("Lütfen AnnData .h5ad dosyası yükleyin"))
    tmp_dir = STORAGE / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(delete=False, dir=tmp_dir, suffix=".h5ad") as tmp:
        while chunk := await file.read(8 * 1024 * 1024):
            tmp.write(chunk)
        tmp_path = Path(tmp.name)
    try:
        meta = dsm.create_from_upload(name or Path(file.filename).stem, tmp_path)
    except Exception as exc:  # noqa: BLE001
        tmp_path.unlink(missing_ok=True)
        _err(exc)
    return meta


@app.post("/api/datasets/builtin/{key}")
def add_builtin(key: str):
    if key not in BUILTIN_DATASETS:
        _err(KeyError(key), 404)
    try:
        return dsm.create_builtin(key)
    except Exception as exc:  # noqa: BLE001
        _err(exc)


@app.get("/api/datasets/{ds_id}")
def get_dataset(ds_id: str):
    meta = _meta_or_404(ds_id)
    meta["active_jobs"] = [j.to_dict() for j in manager.list(ds_id, active_only=True)]
    return meta


@app.delete("/api/datasets/{ds_id}")
def delete_dataset(ds_id: str):
    _meta_or_404(ds_id)
    if manager.list(ds_id, active_only=True):
        _err(ValueError("Bu veri setinde çalışan bir iş var"))
    an.invalidate(ds_id)
    dsm.delete_dataset(ds_id)
    return {"ok": True}


@app.post("/api/datasets/{ds_id}/prepare")
def prepare(ds_id: str, config: dict = Body(...)):
    meta = _meta_or_404(ds_id)
    if any(j.kind == "prepare" for j in manager.list(ds_id, active_only=True)):
        _err(ValueError("Ön hazırlık zaten çalışıyor"))
    an.invalidate(ds_id)
    job = manager.submit("prepare", f"Ön hazırlık: {meta['name']}", lambda ctx: pipeline.prepare_dataset(ds_id, config, ctx), ds_id)
    dsm.update_meta(ds_id, lambda m: m.__setitem__("status", "queued"))
    return job.to_dict()


@app.post("/api/datasets/{ds_id}/models/{key}/run")
def run_model(ds_id: str, key: str):
    _meta_or_404(ds_id)
    if key not in FOUNDATION_MODELS:
        _err(KeyError(key), 404)
    job = manager.submit("model", f"{FOUNDATION_MODELS[key]['display']} embedding", lambda ctx: pipeline.run_single_model(ds_id, key, ctx), ds_id)
    return job.to_dict()


@app.post("/api/datasets/{ds_id}/embeddings")
async def upload_embedding(ds_id: str, file: UploadFile = File(...), name: str = Form(...), model: str = Form(""), obsm_key: str = Form("")):
    meta = _meta_or_404(ds_id)
    if meta.get("status") != "ready":
        _err(ValueError("Önce ön hazırlığı tamamlayın"))
    name = name.strip()
    if not name:
        _err(ValueError("Temsil adı gerekli"))
    suffix = Path(file.filename).suffix.lower()
    tmp_dir = STORAGE / "tmp"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(delete=False, dir=tmp_dir, suffix=suffix) as tmp:
        while chunk := await file.read(8 * 1024 * 1024):
            tmp.write(chunk)
        tmp_path = Path(tmp.name)
    try:
        import anndata as ad
        import pandas as pd

        prepared = ad.read_h5ad(dsm.dataset_dir(ds_id) / "prepared.h5ad", backed="r")
        cell_ids = pd.Index(prepared.obs_names.astype(str))
        prepared.file.close()
        if model in FOUNDATION_MODELS and suffix == ".h5ad" and not obsm_key:
            # Known model + .h5ad: register under the model's standard name(s), as the project does.
            names = fmm.register_fm_output(ds_id, model, tmp_path, cell_ids, f"Yüklenen dosya: {file.filename}")
            dsm.update_meta(ds_id, lambda m: m["fm_status"].setdefault(model, {}).update({"status": "done", "detail": f"Yüklenen dosyadan: {file.filename}"}))
        else:
            mats = dsm.read_embedding_file(tmp_path, cell_ids, obsm_key or None)
            kind = "foundation" if model in FOUNDATION_MODELS else "user"
            names = []
            for suffix_key, mat in mats.items():
                nm = name if not suffix_key else f"{name} ({suffix_key.replace('X_', '')})"
                dsm.register_representation(ds_id, nm, mat, kind, f"Yüklenen dosya: {file.filename}", {"model": model or None})
                names.append(nm)
            if model in FOUNDATION_MODELS:
                dsm.update_meta(ds_id, lambda m: m["fm_status"].setdefault(model, {}).update({"status": "done", "detail": f"Yüklenen dosyadan: {file.filename}"}))
    except Exception as exc:  # noqa: BLE001
        _err(exc)
    finally:
        tmp_path.unlink(missing_ok=True)
    an.invalidate(ds_id)
    return {"registered": names}


@app.delete("/api/datasets/{ds_id}/representations")
def delete_rep(ds_id: str, name: str):
    _meta_or_404(ds_id)
    dsm.remove_representation(ds_id, name)
    return {"ok": True}


@app.get("/api/datasets/{ds_id}/download/{what}")
def download(ds_id: str, what: str):
    _meta_or_404(ds_id)
    files = {"prepared": ("prepared.h5ad", "application/octet-stream"), "manifest": ("manifest.csv", "text/csv")}
    if what not in files:
        _err(KeyError(what), 404)
    p = dsm.dataset_dir(ds_id) / files[what][0]
    if not p.exists():
        _err(FileNotFoundError(p.name), 404)
    return FileResponse(p, media_type=files[what][1], filename=f"{ds_id}_{files[what][0]}")


# ---------------------------------------------------------------- analyses

@app.post("/api/datasets/{ds_id}/analyses/{kind}")
def start_analysis(ds_id: str, kind: str, params: dict = Body(...)):
    meta = _meta_or_404(ds_id)
    if kind not in an.ANALYSES:
        _err(KeyError(kind), 404)
    if meta.get("status") != "ready":
        _err(ValueError("Veri seti hazır değil; önce ön hazırlığı tamamlayın"))
    title, fn = an.ANALYSES[kind]
    job = manager.submit(kind, f"{title}: {meta['name']}", lambda ctx: fn(ds_id, params, ctx), ds_id)
    return job.to_dict()


@app.get("/api/datasets/{ds_id}/results")
def list_results(ds_id: str, analysis: str | None = None):
    meta = _meta_or_404(ds_id)
    res = meta.get("results", [])
    if analysis:
        res = [r for r in res if r["analysis"] == analysis]
    return sorted(res, key=lambda r: r["created"], reverse=True)


@app.get("/api/datasets/{ds_id}/results/{rid}")
def get_result(ds_id: str, rid: str):
    _meta_or_404(ds_id)
    try:
        return dsm.load_result(ds_id, rid)
    except (FileNotFoundError, ValueError) as exc:
        _err(exc, 404)


@app.delete("/api/datasets/{ds_id}/results/{rid}")
def delete_result(ds_id: str, rid: str):
    _meta_or_404(ds_id)
    dsm.delete_result(ds_id, rid)
    return {"ok": True}


@app.get("/api/datasets/{ds_id}/fusion-suggestions")
def fusion_suggestions(ds_id: str):
    """Return up to 4 clean CKA-informed and preset fusion combinations for the dataset."""
    import json as _json
    import rep_similarity as rs

    meta = _meta_or_404(ds_id)
    reps = meta.get("representations") or {}
    sup_reps = {k: v for k, v in reps.items() if v.get("supervised_ok") is not False}
    avail = set(sup_reps.keys())

    # Try latest saved rep_similarity result first, then builtin CKA cache
    sim_data = None
    sim_source = None
    sim_runs = sorted(
        [r for r in meta.get("results", []) if r["analysis"] == "rep_similarity"],
        key=lambda r: r["created"],
        reverse=True,
    )
    if sim_runs:
        try:
            sim_data = dsm.load_result(ds_id, sim_runs[0]["id"]).get("data")
            sim_source = "webapp_result"
        except Exception:
            sim_data = None
    if sim_data is None and ds_id.startswith("builtin_"):
        bkey = ds_id.replace("builtin_", "")
        cache_p = rs.CACHE_DIR / f"sim_{bkey}_cosine_5000_42.json"
        if cache_p.exists():
            try:
                sim_data = _json.loads(cache_p.read_text(encoding="utf-8"))
                sim_source = "builtin_cache"
            except Exception:
                sim_data = None

    suggestions = []
    seen = set()

    def _add(title: str, badge: str, hint: str, models: list[str]):
        clean = [m for m in models if m in avail]
        if len(clean) < 2:
            return
        sig = tuple(sorted(clean))
        if sig in seen:
            return
        seen.add(sig)
        suggestions.append({"title": title, "badge": badge, "hint": hint, "models": clean})

    # 1 & 2. Top 2 complementary pairs directly from Page 6 CKA similarity (no circular fusion lookup)
    if sim_data:
        comp_added = 0
        for p in sim_data.get("top_complementary") or []:
            if p["method_a"] in avail and p["method_b"] in avail:
                comp_added += 1
                lbl = "Birbirini En İyi Tamamlayan Çift" if comp_added == 1 else "2. En Tamamlayıcı Çift"
                _add(
                    lbl,
                    f"CKA {p['cka']:.2f}",
                    f"{p['method_a']} + {p['method_b']} (düşük örtüşme = farklı bilgi)",
                    [p["method_a"], p["method_b"]],
                )
                if comp_added >= 2:
                    break

    # 3. Core 3 Foundation Models preset (or top available FMs)
    fms_pref = ["scGPT", "Geneformer V2 104M", "scFoundation", "CellPLM", "Geneformer V1 10M", "GenePT"]
    avail_fms = [m for m in fms_pref if m in avail]
    if len(avail_fms) >= 3:
        _add("En Güçlü 3 Foundation Model", "3 FM", " + ".join(avail_fms[:3]), avail_fms[:3])
    elif len(avail_fms) == 2:
        _add("Mevcut Foundation Modeller", "2 FM", " + ".join(avail_fms), avail_fms)

    # 4. Hybrid preset (best FM + best baseline/generative)
    base_pref = ["scVI (30D)", "Log1p + SVD (50D)", "HVG + PCA (50D)", "Autoencoder (64D)"]
    avail_base = [m for m in base_pref if m in avail]
    if avail_fms and avail_base:
        hybrid = avail_fms[:2] + [avail_base[0]]
        _add("Hibrit Grup (Foundation + Taban)", "Hibrit", " + ".join(hybrid), hybrid)

    return {"has_cka": sim_data is not None, "source": sim_source, "suggestions": suggestions[:4]}


# ---------------------------------------------------------------- statistical significance (Page 10)

@app.get("/api/significance/meta")
def significance_meta(dataset_id: str | None = None):
    import stat_significance as ss

    builtins = []
    for k in ss.ALL_6_KEYS:
        info = ss.BUILTIN_TAG_MAP[k]
        p = ss.WORK / f"{info['tag']}_oof_probs.npz"
        if p.exists():
            builtins.append({"key": k, "tag": info["tag"], "label": info["label"]})

    active_info = None
    if dataset_id:
        try:
            meta = dsm.load_meta(dataset_id)
            cls_runs = sorted(
                [r for r in meta.get("results", []) if r["analysis"] == "classification"],
                key=lambda r: r["created"],
                reverse=True,
            )
            oof_runs = []
            for r in cls_runs:
                try:
                    full = dsm.load_result(dataset_id, r["id"])
                    oof_file = (full.get("data") or {}).get("oof_preds_file")
                    if oof_file and (dsm.dataset_dir(dataset_id) / "results" / oof_file).exists():
                        oof_runs.append({
                            "id": r["id"],
                            "title": r["title"],
                            "created": r["created"],
                            "classifiers": (full.get("data") or {}).get("classifiers", CLASSIFIERS),
                        })
                except Exception:
                    continue
            builtin_fallback = dataset_id.replace("builtin_", "") if dataset_id.startswith("builtin_") else None
            if builtin_fallback not in ss.BUILTIN_TAG_MAP:
                builtin_fallback = None
            active_info = {
                "id": dataset_id,
                "name": meta["name"],
                "oof_runs": oof_runs,
                "builtin_fallback": builtin_fallback,
            }
        except Exception:
            active_info = None

    return {
        "builtin_datasets": builtins,
        "classifiers": CLASSIFIERS,
        "scopes": [
            {"value": "6xall", "label": "6 Veri Seti × Tüm Modeller"},
            {"value": "3xall", "label": "3 Ana Doku × Tüm Modeller"},
            {"value": "6x6", "label": "6 Veri Seti × 6 Temel Model"},
        ],
        "metrics": [
            {"value": "macro_f1", "label": "Makro F1"},
            {"value": "roc_auc", "label": "Makro OvR ROC-AUC"},
            {"value": "overall_scib", "label": "scIB Overall"},
        ],
        "active_dataset": active_info,
    }


@app.get("/api/significance/friedman")
def significance_friedman(
    scope: str = "6xall",
    metric: str = "macro_f1",
    classifier: str = "best",
    alpha: float = 0.05,
):
    import stat_significance as ss

    try:
        return ss.compute_friedman_nemenyi(scope=scope, metric=metric, classifier=classifier, alpha=alpha, use_cache=True)
    except Exception as exc:  # noqa: BLE001
        _err(exc)


@app.get("/api/significance/mcnemar")
def significance_mcnemar(
    source: str = "builtin",
    dataset: str = "kang",
    classifier: str = "LogReg",
    correction: str = "holm",
    result_id: str | None = None,
):
    import stat_significance as ss

    if correction not in ("holm", "fdr_bh"):
        correction = "holm"
    try:
        if source == "builtin":
            return ss.mcnemar_from_builtin(dataset, classifier=classifier, correction=correction, use_cache=True)

        # Active/custom webapp dataset
        meta = _meta_or_404(dataset)
        cls_runs = sorted(
            [r for r in meta.get("results", []) if r["analysis"] == "classification"],
            key=lambda r: r["created"],
            reverse=True,
        )
        target_run = None
        if result_id:
            target_run = next((r for r in cls_runs if r["id"] == result_id), None)
        else:
            for r in cls_runs:
                full = dsm.load_result(dataset, r["id"])
                oof_file = (full.get("data") or {}).get("oof_preds_file")
                if oof_file and (dsm.dataset_dir(dataset) / "results" / oof_file).exists():
                    target_run = r
                    break

        if target_run is not None:
            full = dsm.load_result(dataset, target_run["id"])
            oof_file = (full.get("data") or {}).get("oof_preds_file")
            if not oof_file:
                raise ValueError("Seçilen sınıflandırma sonucunda OOF tahmin kaydı yok; lütfen Sayfa 3'te sınıflandırmayı yeniden çalıştırın.")
            npz_path = dsm.dataset_dir(dataset) / "results" / oof_file
            labels, preds_by_method, avail_clfs = ss.load_oof_preds_from_npz(npz_path, classifier)
            if classifier not in avail_clfs and avail_clfs:
                classifier = avail_clfs[0]
                labels, preds_by_method, avail_clfs = ss.load_oof_preds_from_npz(npz_path, classifier)
            kinds = {m: (meta.get("representations", {}).get(m) or {}).get("kind") for m in preds_by_method}
            res = ss.compute_mcnemar_matrix(labels, preds_by_method, correction=correction, method_kinds=kinds)
            res["source"] = "dataset_oof"
            res["dataset_id"] = dataset
            res["dataset_label"] = meta["name"]
            res["result_id"] = target_run["id"]
            res["classifier"] = classifier
            res["available_classifiers"] = avail_clfs
            return res

        # Fallback for builtin_* registered datasets if classification hasn't been re-run inside webapp
        if dataset.startswith("builtin_"):
            bkey = dataset.replace("builtin_", "")
            if bkey in ss.BUILTIN_TAG_MAP:
                res = ss.mcnemar_from_builtin(bkey, classifier=classifier, correction=correction, use_cache=True)
                res["note"] = "Aktif veri seti için hazır benchmark OOF olasılıkları kullanıldı."
                return res

        raise ValueError("Bu veri seti için henüz OOF tahmin kaydı bulunmuyor. Lütfen önce Sayfa 3 (Sınıflandırma) analizini çalıştırın.")
    except HTTPException:
        raise
    except Exception as exc:  # noqa: BLE001
        _err(exc)


# ---------------------------------------------------------------- precomputed Harmony study (Page 12)

@app.get("/api/harmony/builtin")
def harmony_builtin_list():
    import stat_significance as ss

    out = []
    for k in ("kang", "pancreas", "lung", "ts_liver", "immune_human"):
        info = ss.BUILTIN_TAG_MAP[k]
        p = ss.WORK / f"{info['tag']}_harmony_study.json"
        if p.exists():
            out.append({"key": k, "tag": info["tag"], "label": info["label"]})
    return {"datasets": out}


@app.get("/api/harmony/builtin/{key}")
def harmony_builtin_get(key: str):
    import json as _json
    import stat_significance as ss

    clean = key.replace("builtin_", "")
    if clean not in ss.BUILTIN_TAG_MAP:
        _err(KeyError(key), 404)
    info = ss.BUILTIN_TAG_MAP[clean]
    p = ss.WORK / f"{info['tag']}_harmony_study.json"
    if not p.exists():
        _err(FileNotFoundError(f"Bu veri seti için hazır Harmony çalışması yok: {info['label']}"), 404)
    raw = _json.loads(p.read_text(encoding="utf-8"))
    rows = []
    for name, entry in (raw.get("methods") or {}).items():
        b_sup = entry.get("before_supervised") or {}
        a_sup = entry.get("after_supervised") or {}
        b_uns = entry.get("before_unsupervised") or {}
        a_uns = entry.get("after_unsupervised") or {}
        if not b_sup or not a_sup or not b_uns or not a_uns:
            continue
        bf1 = max(m["macro_f1"] for m in b_sup.values())
        af1 = max(m["macro_f1"] for m in a_sup.values())
        baucs = [m["roc_auc_macro_ovr"] for m in b_sup.values() if m.get("roc_auc_macro_ovr") is not None]
        aaucs = [m["roc_auc_macro_ovr"] for m in a_sup.values() if m.get("roc_auc_macro_ovr") is not None]
        bauc = max(baucs) if baucs else None
        aauc = max(aaucs) if aaucs else None
        rows.append({
            "method": name,
            "kind": ss.infer_method_kind(name),
            "harmony_prep": entry.get("harmony_prep", ""),
            "best_macro_f1_before": round(float(bf1), 4),
            "best_macro_f1_after": round(float(af1), 4),
            "delta_best_macro_f1": round(float(af1 - bf1), 4),
            "best_auc_before": round(float(bauc), 4) if bauc is not None else None,
            "best_auc_after": round(float(aauc), 4) if aauc is not None else None,
            "delta_best_auc": round(float(aauc - bauc), 4) if (aauc is not None and bauc is not None) else None,
            "avg_bio_before": round(float(b_uns["avg_bio"]), 4),
            "avg_bio_after": round(float(a_uns["avg_bio"]), 4),
            "delta_avg_bio": round(float(a_uns["avg_bio"] - b_uns["avg_bio"]), 4),
            "avg_batch_before": round(float(b_uns["avg_batch"]), 4),
            "avg_batch_after": round(float(a_uns["avg_batch"]), 4),
            "delta_avg_batch": round(float(a_uns["avg_batch"] - b_uns["avg_batch"]), 4),
            "overall_scib_before": round(float(b_uns["overall_scib"]), 4),
            "overall_scib_after": round(float(a_uns["overall_scib"]), 4),
            "delta_overall_scib": round(float(a_uns["overall_scib"] - b_uns["overall_scib"]), 4),
        })
    return {
        "dataset_key": clean,
        "dataset_label": info["label"],
        "n_cells": raw.get("n_cells"),
        "n_batches": raw.get("n_batches"),
        "classifiers": CLASSIFIERS,
        "rows": rows,
        "source": "precomputed",
    }


# ---------------------------------------------------------------- fine-tuning results (Page 4)

@app.get("/api/finetuning/summary")
def finetuning_summary():
    import json as _json
    from .config import WORK

    p = WORK / "finetuning" / "finetuning_summary.json"
    if not p.exists():
        return {"available": False, "datasets": {}, "rows": []}
    data = _json.loads(p.read_text(encoding="utf-8"))
    return {"available": True, **data}


@app.get("/api/finetuning/{dataset}")
def finetuning_dataset(dataset: str):
    import json as _json
    from .config import WORK

    clean = dataset.replace("builtin_", "")
    p = WORK / "finetuning" / "finetuning_summary.json"
    if not p.exists():
        _err(FileNotFoundError("Fine-tuning sonuçları henüz oluşturulmadı."), 404)
    data = _json.loads(p.read_text(encoding="utf-8"))
    ds_map = data.get("datasets") or {}
    if clean not in ds_map:
        _err(KeyError(f"Bu veri seti için fine-tuning sonucu yok: {clean}"), 404)
    return ds_map[clean]


# ---------------------------------------------------------------- jobs

@app.get("/api/jobs")
def list_jobs(dataset_id: str | None = None):
    return [j.to_dict() for j in manager.list(dataset_id)[:50]]


@app.get("/api/jobs/{job_id}")
def get_job(job_id: str, log_from: int = 0):
    job = manager.get(job_id)
    if not job:
        _err(KeyError(job_id), 404)
    return job.to_dict(log_from)


@app.post("/api/jobs/{job_id}/cancel")
def cancel_job(job_id: str):
    return {"ok": manager.cancel(job_id)}


@app.exception_handler(Exception)
async def unhandled(_request, exc):
    return JSONResponse(status_code=500, content={"detail": f"{type(exc).__name__}: {exc}"})


app.mount("/", StaticFiles(directory=STATIC_DIR, html=True), name="static")


def _cleanup_tmp():
    shutil.rmtree(STORAGE / "tmp", ignore_errors=True)


_cleanup_tmp()
