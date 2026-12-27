"""Automatic preparation of an uploaded dataset for every method.

Steps (mirrors what the project did by hand in prepare_*.py / make_*.py and the
start of evaluate_benchmark.py):
 1. read the file and pick the raw count matrix
 2. resolve gene identifiers (symbols for scGPT/scFoundation/scBERT, Ensembl for Geneformer)
 3. standardise metadata (cell_type / batch / condition), drop rare classes
 4. stratified subsample (batch x cell type, largest remainder - same as the project)
 5. log1p(CP10K) normalisation, HVG selection and QC statistics
 6. label-free baseline representations: SVD, HVG+PCA, Autoencoder, Harmony
 7. foundation-model embeddings (project scripts, or the project's ready embeddings)
"""

import time

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from . import datasets as dsm
from . import models as fmm
from .config import FOUNDATION_MODELS, HARMONY_NAME, HGNC_PATH, PCA_NAME, SVD_NAME, ae_name

STEPS = [
    ("read", "Dosyayı okuma ve ham sayım matrisini bulma"),
    ("genes", "Gen kimliklerini çözme (sembol / Ensembl)"),
    ("metadata", "Hücre tipi, batch ve koşul bilgisini standartlaştırma"),
    ("subsample", "Tabakalı alt örnekleme (batch × hücre tipi)"),
    ("normalize", "log1p(CP10K) normalizasyonu, HVG seçimi ve QC"),
    ("baselines", "Taban temsiller: SVD, HVG+PCA, Autoencoder, Harmony"),
    ("foundation", "Foundation model embedding'leri"),
]

DEFAULT_CONFIG = {
    "label_key": None,
    "batch_key": None,
    "condition_key": None,
    "count_source": "auto",
    "max_cells": 2000,
    "min_cells_per_class": 10,
    "n_hvgs": 2000,
    "ae_dim": 64,
    "ae_epochs": 60,
    "seed": 42,
    "run_harmony": True,
    "run_models": list(FOUNDATION_MODELS.keys()),
}

SYMBOL_COLUMNS = ["gene_symbols", "gene_symbol", "feature_name", "symbol", "gene_name", "gene_names", "name"]
ENSEMBL_COLUMNS = ["ensembl_id", "gene_ids", "gene_id", "ensembl", "ensembl_gene_id", "feature_id"]


class StepTracker:
    def __init__(self, ds_id: str, ctx):
        self.ds_id = ds_id
        self.ctx = ctx
        self.started = {}

    def init(self, config):
        def fn(meta):
            meta["status"] = "preparing"
            meta["config"] = config
            meta["prep"] = {
                "started": time.time(),
                "finished": None,
                "steps": [{"key": k, "title": t, "status": "pending", "detail": "", "seconds": None} for k, t in STEPS],
                "warnings": [],
                "summary": {},
                "qc": {},
            }

        dsm.update_meta(self.ds_id, fn)

    def set(self, key, status, detail=""):
        if status == "running":
            self.started[key] = time.perf_counter()
        secs = round(time.perf_counter() - self.started[key], 1) if status in ("done", "error", "skipped") and key in self.started else None

        def fn(meta):
            for s in meta["prep"]["steps"]:
                if s["key"] == key:
                    s["status"] = status
                    if detail:
                        s["detail"] = detail
                    if secs is not None:
                        s["seconds"] = secs

        dsm.update_meta(self.ds_id, fn)
        idx = [k for k, _ in STEPS].index(key)
        title = STEPS[idx][1]
        if status == "running":
            self.ctx.progress(idx / len(STEPS), title)
            self.ctx.log(f"▶ {title}")
        elif detail:
            self.ctx.log(f"  {detail}")

    def warn(self, msg):
        self.ctx.log(f"⚠ {msg}")
        dsm.update_meta(self.ds_id, lambda meta: meta["prep"]["warnings"].append(msg))

    def summary(self, **kwargs):
        dsm.update_meta(self.ds_id, lambda meta: meta["prep"]["summary"].update(kwargs))

    def qc(self, **kwargs):
        dsm.update_meta(self.ds_id, lambda meta: meta["prep"]["qc"].update(kwargs))


# ---------------------------------------------------------------- helpers

def _to_csr(m) -> sparse.csr_matrix:
    if sparse.issparse(m):
        return m.tocsr().astype(np.float32)
    return sparse.csr_matrix(np.asarray(m, dtype=np.float32))


def pick_counts(adata: ad.AnnData, source: str, tracker: StepTracker):
    sources = dsm.detect_count_sources(adata)
    if source == "auto":
        source = dsm.suggest_count_source(sources)
    info = next((s for s in sources if s["key"] == source), None)
    if info is None:
        raise ValueError(f"Sayım kaynağı bulunamadı: {source}")
    if source == "X":
        counts, var_names, var = adata.X, adata.var_names, adata.var
    elif source == "raw":
        counts, var_names, var = adata.raw.X, adata.raw.var_names, adata.raw.var
    else:
        counts, var_names, var = adata.layers[source.split(":", 1)[1]], adata.var_names, adata.var
    if not (info["nonneg"] and info["integer"]):
        tracker.warn(
            f"{info['label']} ham tam sayı sayım gibi görünmüyor. Foundation modeller ham sayım bekler; "
            "sonuçlar resmi ön işleme ile birebir aynı olmayabilir."
        )
    return _to_csr(counts), pd.Index(var_names.astype(str)), var.copy(), info


def _hgnc_map():
    if not HGNC_PATH.exists():
        return None
    hgnc = pd.read_csv(HGNC_PATH, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    return hgnc.drop_duplicates("symbol").set_index("symbol")["ensembl_gene_id"]


def resolve_genes(counts: sparse.csr_matrix, var_names: pd.Index, var: pd.DataFrame, tracker: StepTracker):
    """Return counts with unique gene-symbol columns plus an Ensembl id per column."""
    var = var.copy()
    var.index = var_names
    is_ensembl = np.mean([str(n).startswith("ENS") for n in var_names[:5000]]) > 0.5
    symbols = pd.Series(var_names, index=var_names)
    ensembl = pd.Series([None] * len(var_names), index=var_names, dtype=object)
    how = []

    if is_ensembl:
        ensembl = pd.Series(var_names, index=var_names, dtype=object)
        sym_col = next((c for c in SYMBOL_COLUMNS if c in var.columns), None)
        if sym_col:
            symbols = var[sym_col].astype(str)
            how.append(f"Gen adları Ensembl; semboller var['{sym_col}'] sütunundan alındı")
        else:
            tracker.warn("Gen adları Ensembl kimliği ve sembol sütunu bulunamadı; scGPT/scFoundation/scBERT gen eşleşmesi düşük olacaktır.")
    else:
        ens_col = next((c for c in ENSEMBL_COLUMNS if c in var.columns and var[c].astype(str).str.startswith("ENS").mean() > 0.3), None)
        if ens_col:
            ensembl = var[ens_col].where(var[ens_col].astype(str).str.startswith("ENS"), None)
            how.append(f"Ensembl kimlikleri var['{ens_col}'] sütunundan alındı")
        else:
            mapping = _hgnc_map()
            if mapping is not None:
                ensembl = pd.Series(pd.Index(var_names).map(mapping).to_numpy(), index=var_names, dtype=object)
                how.append("Ensembl kimlikleri HGNC tablosuyla eşlendi")
            else:
                tracker.warn("Ensembl kimliği yok ve data/hgnc_complete_set.txt bulunamadı; Geneformer bu veri için çalıştırılamaz.")

    # Unique symbols: keep the gene with the highest total count (same rule as prepare_tissue_benchmarks.py)
    sym = symbols.astype(str).to_numpy()
    totals = np.asarray(counts.sum(axis=0)).ravel()
    order = np.argsort(-totals, kind="stable")
    seen, keep = set(), []
    for idx in order:
        s = sym[idx]
        if not s or s.lower() == "nan" or s in seen:
            continue
        seen.add(s)
        keep.append(idx)
    keep = np.sort(np.asarray(keep, dtype=np.int64))
    dropped = len(sym) - len(keep)
    if dropped:
        how.append(f"{dropped} yinelenen/boş gen sembolü çıkarıldı (en yüksek toplam sayımlı kopya tutuldu)")
    counts = counts[:, keep]
    ens = ensembl.to_numpy()[keep]
    ens = np.array([e if isinstance(e, str) and e.startswith("ENS") else None for e in ens], dtype=object)
    n_ens = int(sum(e is not None for e in ens))
    how.append(f"{len(keep)} gen; {n_ens} tanesinin Ensembl kimliği var")
    return counts, pd.Index(sym[keep]), ens, how


def stratified_sample(obs: pd.DataFrame, batch_col: str, label_col: str, n_sample: int, seed: int):
    # Same largest-remainder allocation as work/prepare_tissue_benchmarks.py
    from prepare_tissue_benchmarks import stratified_sample as project_sample

    return project_sample(obs, batch_col, label_col, n_sample, seed)


def _hist(values: np.ndarray, bins: int = 30, log: bool = False):
    v = np.asarray(values, dtype=np.float64)
    if log:
        v = np.log10(np.maximum(v, 1))
    counts, edges = np.histogram(v, bins=bins)
    return {"counts": counts.tolist(), "edges": [round(float(e), 4) for e in edges], "log10": log}


# ---------------------------------------------------------------- main job

def prepare_dataset(ds_id: str, config: dict, ctx):
    cfg = {**DEFAULT_CONFIG, **{k: v for k, v in config.items() if v is not None or k in ("batch_key", "condition_key")}}
    meta = dsm.load_meta(ds_id)
    tracker = StepTracker(ds_id, ctx)
    tracker.init(cfg)
    # Clear representations from an earlier preparation of the same dataset.
    for name in list(meta.get("representations", {})):
        dsm.remove_representation(ds_id, name)
    dsm.update_meta(ds_id, lambda m: m.__setitem__("fm_status", {}))

    try:
        _run_steps(ds_id, meta, cfg, tracker, ctx)
    except Exception as exc:
        def fn(m):
            m["status"] = "error"
            m["prep"]["error"] = f"{type(exc).__name__}: {exc}"
            for s in m["prep"]["steps"]:
                if s["status"] == "running":
                    s["status"] = "error"
                    s["detail"] = str(exc)
        dsm.update_meta(ds_id, fn)
        raise
    dsm.update_meta(ds_id, lambda m: (m.__setitem__("status", "ready"), m["prep"].__setitem__("finished", time.time())))
    ctx.progress(1.0, "Ön hazırlık tamamlandı")
    ctx.log("✔ Ön hazırlık tamamlandı. Analiz sekmelerine geçebilirsiniz.")
    return {"dataset_id": ds_id}


def _run_steps(ds_id, meta, cfg, tracker: StepTracker, ctx):
    import evaluate_benchmark as eb
    from sklearn.decomposition import PCA, TruncatedSVD
    from sklearn.model_selection import StratifiedKFold
    from sklearn.preprocessing import StandardScaler

    seed = int(cfg["seed"])
    # 1. read --------------------------------------------------------------
    tracker.set("read", "running")
    adata = ad.read_h5ad(meta["input_path"])
    counts, var_names, var, src = pick_counts(adata, cfg["count_source"], tracker)
    tracker.set("read", "done", f"{adata.n_obs:,} hücre × {counts.shape[1]:,} gen okundu; sayım kaynağı: {src['label']}".replace(",", "."))
    tracker.summary(original_cells=int(adata.n_obs), original_genes=int(counts.shape[1]), count_source=src["label"],
                    count_source_is_raw=bool(src["nonneg"] and src["integer"]))

    # 2. genes ---------------------------------------------------------------
    tracker.set("genes", "running")
    counts, symbols, ensembl, how = resolve_genes(counts, var_names, var, tracker)
    tracker.set("genes", "done", "; ".join(how))
    tracker.summary(n_genes=int(len(symbols)), n_ensembl=int(sum(e is not None for e in ensembl)))

    # 3. metadata ----------------------------------------------------------
    tracker.set("metadata", "running")
    obs = adata.obs.copy()
    obs.index = obs.index.astype(str)
    label_key, batch_key, cond_key = cfg["label_key"], cfg.get("batch_key"), cfg.get("condition_key")
    if not label_key or label_key not in obs:
        raise ValueError("Hücre tipi (etiket) sütunu seçilmeli")
    keep = obs[label_key].notna().to_numpy().copy()  # pandas 3 returns read-only views
    if batch_key:
        if batch_key not in obs:
            raise ValueError(f"Batch sütunu yok: {batch_key}")
        keep &= obs[batch_key].notna().to_numpy()
        if obs[batch_key].nunique() < 2:
            tracker.warn("Batch sütununda tek değer var; donör/batch dışarıda bırakma (LOGO) yapılamaz, 5 katlı tabakalı CV kullanılacak.")
            batch_key = None
    if not obs.index.is_unique:
        tracker.warn("Hücre kimlikleri tekrarlı; benzersiz hale getirildi.")
        obs.index = pd.Index(ad.utils.make_index_unique(obs.index))
    std = pd.DataFrame(index=obs.index)
    std["cell_type"] = obs[label_key].astype(str)
    if batch_key:
        std["batch"] = obs[batch_key].astype(str)
    if cond_key and cond_key in obs:
        std["condition"] = obs[cond_key].astype(str)
        keep &= obs[cond_key].notna().to_numpy()
    for extra in (label_key, batch_key, cond_key):
        if extra and extra in obs and extra not in std:
            std[extra] = obs[extra].astype(str)

    class_counts_full = std.loc[keep, "cell_type"].value_counts()
    min_c = int(cfg.get("min_cells_per_class") or 0)
    excluded = class_counts_full[class_counts_full < min_c].index.tolist() if min_c > 0 else []
    if excluded:
        keep &= ~std["cell_type"].isin(excluded).to_numpy()
        tracker.warn(f"{min_c} hücreden az olan sınıflar çıkarıldı: " + ", ".join(f"{c} ({class_counts_full[c]})" for c in excluded))
    idx_keep = np.where(keep)[0]
    std = std.iloc[idx_keep]
    counts = counts[idx_keep]
    totals_all = np.asarray(counts.sum(axis=1)).ravel()
    nz = totals_all > 0
    if not nz.all():
        tracker.warn(f"{int((~nz).sum())} hücrede hiç sayım yok; çıkarıldı.")
        std, counts = std.iloc[np.where(nz)[0]], counts[np.where(nz)[0]]
    n_classes = std["cell_type"].nunique()
    if n_classes < 2:
        raise ValueError("En az 2 hücre tipi gerekli")
    tracker.set("metadata", "done", f"{n_classes} hücre tipi" + (f", {std['batch'].nunique()} batch/donör" if "batch" in std else "") +
                (f", koşul: {', '.join(sorted(std['condition'].unique())[:6])}" if "condition" in std else ""))
    tracker.summary(excluded_classes=excluded, label_key=label_key, batch_key=batch_key, condition_key=cond_key if "condition" in std else None)

    # 4. subsample -----------------------------------------------------------
    tracker.set("subsample", "running")
    max_cells = int(cfg.get("max_cells") or 0)
    if max_cells and std.shape[0] > max_cells:
        strat_batch = "batch" if "batch" in std else "cell_type"
        names = stratified_sample(std, strat_batch, "cell_type", max_cells, seed)
        pos = std.index.get_indexer(names)
        std, counts = std.iloc[pos], counts[pos]
        tracker.set("subsample", "done", f"{max_cells:,} hücre seçildi (tohum {seed}); sınıf ve batch oranları korundu".replace(",", "."))
    else:
        tracker.set("subsample", "skipped", f"Alt örnekleme gerekmedi ({std.shape[0]:,} hücre)".replace(",", "."))
    if "batch" not in std:
        skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        pseudo = np.empty(std.shape[0], dtype=object)
        for k, (_, te) in enumerate(skf.split(np.zeros(std.shape[0]), std["cell_type"])):
            pseudo[te] = f"fold_{k + 1}"
        std["batch"] = pseudo
        tracker.warn("Batch sütunu seçilmedi: sınıflandırma 5 katlı tabakalı CV ile yapılır; entegrasyon metrikleri anlamlı değildir.")
        dsm.update_meta(ds_id, lambda m: m["prep"]["summary"].__setitem__("pseudo_batch", True))

    std["n_counts"] = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
    var_df = pd.DataFrame(index=symbols)
    var_df["ensembl_id"] = ensembl
    prepared = ad.AnnData(X=counts, obs=std, var=var_df)
    prepared_path = dsm.dataset_dir(ds_id) / "prepared.h5ad"
    prepared.write_h5ad(prepared_path, compression="gzip")
    prepared.obs[["cell_type", "batch"] + (["condition"] if "condition" in std else [])].to_csv(
        dsm.dataset_dir(ds_id) / "manifest.csv", index_label="cell_id"
    )

    # 5. normalize + QC ------------------------------------------------------
    tracker.set("normalize", "running")
    log1p = eb.normalize_log1p(prepared)
    n_hvgs = int(cfg["n_hvgs"])
    all_idx = np.arange(prepared.n_obs)
    hvg = eb.select_hvg_dense(log1p, all_idx, n_hvgs=n_hvgs)
    genes_detected = np.diff(counts.indptr)
    ct = prepared.obs["cell_type"].value_counts()
    bt = prepared.obs["batch"].value_counts()
    cross = pd.crosstab(prepared.obs["batch"], prepared.obs["cell_type"])
    tracker.qc(
        class_counts={str(k): int(v) for k, v in ct.items()},
        batch_counts={str(k): int(v) for k, v in bt.sort_index().items()},
        condition_counts={str(k): int(v) for k, v in prepared.obs["condition"].value_counts().items()} if "condition" in std else None,
        batch_by_class={"batches": [str(b) for b in cross.index], "classes": [str(c) for c in cross.columns], "values": cross.to_numpy().tolist()},
        total_counts_hist=_hist(prepared.obs["n_counts"].to_numpy(), log=True),
        genes_detected_hist=_hist(genes_detected),
        median_counts=float(np.median(prepared.obs["n_counts"])),
        median_genes=float(np.median(genes_detected)),
        sparsity=round(1.0 - counts.nnz / (counts.shape[0] * counts.shape[1]), 4),
    )
    tracker.summary(n_cells=int(prepared.n_obs), n_classes=int(ct.shape[0]), n_batches=int(bt.shape[0]), n_hvgs=int(hvg.shape[1]),
                    has_condition="condition" in std)
    tracker.set("normalize", "done", f"log1p(CP10K) uygulandı, en değişken {hvg.shape[1]} gen seçildi; seyreklik %{round(100 * (1 - counts.nnz / (counts.shape[0] * counts.shape[1])), 1)}")

    # 6. baselines -----------------------------------------------------------
    tracker.set("baselines", "running")
    n_comp = int(min(50, prepared.n_obs - 1, log1p.shape[1] - 1))
    svd = TruncatedSVD(n_components=n_comp, random_state=seed).fit_transform(log1p)
    dsm.register_representation(ds_id, SVD_NAME, svd, "baseline", "Tüm hücreler, etiketsiz", {"fold_refit": True})
    ctx.log(f"  {SVD_NAME} hazır ({svd.shape[1]}D)")
    pca = PCA(n_components=min(n_comp, hvg.shape[1]), random_state=seed).fit_transform(StandardScaler().fit_transform(hvg))
    dsm.register_representation(ds_id, PCA_NAME, pca, "baseline", "Tüm hücreler, etiketsiz", {"fold_refit": True})
    ctx.log(f"  {PCA_NAME} hazır ({pca.shape[1]}D)")
    ctx.progress(5.3 / 7, "Autoencoder eğitiliyor")
    ae_dim, ae_epochs = int(cfg["ae_dim"]), int(cfg["ae_epochs"])
    t0 = time.perf_counter()
    z, _ = eb.fit_transform_autoencoder(hvg, all_idx, None, latent_dim=ae_dim, epochs=ae_epochs, seed=seed)
    dsm.register_representation(ds_id, ae_name(ae_dim), z, "baseline", f"Tüm hücreler, etiketsiz ({ae_epochs} epoch)", {"fold_refit": True})
    ctx.log(f"  {ae_name(ae_dim)} eğitildi ({round(time.perf_counter() - t0, 1)} sn, cihaz: {'CUDA' if fmm.cuda_info()['available'] else 'CPU'})")
    detail = "SVD, HVG+PCA, Autoencoder hazır"
    if cfg.get("run_harmony", True) and not dsm.load_meta(ds_id)["prep"]["summary"].get("pseudo_batch"):
        if eb.HAS_HARMONY:
            import harmonypy as hm

            ho = hm.run_harmony(pca, pd.DataFrame({"batch": prepared.obs["batch"].to_numpy()}), "batch", random_state=seed, verbose=False)
            hz = ho.Z_corr.T if ho.Z_corr.shape[0] == pca.shape[1] else ho.Z_corr
            dsm.register_representation(ds_id, HARMONY_NAME, np.asarray(hz), "harmony", "HVG+PCA üzerinde batch düzeltmesi (batch etiketini kullanır)", {"supervised_ok": False})
            ctx.log(f"  {HARMONY_NAME} hazır")
            detail += ", Harmony hazır"
        else:
            tracker.warn("harmonypy kurulu değil; Harmony atlandı.")
    tracker.set("baselines", "done", detail)

    # 7. foundation models ---------------------------------------------------
    tracker.set("foundation", "running")
    cell_ids = pd.Index(prepared.obs_names)
    fm_status = {}
    overlap = {}
    for key in FOUNDATION_MODELS:
        overlap[key] = fmm.gene_overlap(key, prepared.var_names, prepared.var["ensembl_id"])
    if meta.get("builtin_key") and prepared.n_obs == dsm.load_meta(ds_id)["prep"]["summary"].get("original_cells"):
        fm_status.update(fmm.attach_builtin_embeddings(ds_id, meta["builtin_key"], cell_ids, ctx))
    wanted = [k for k in cfg.get("run_models", []) if k in FOUNDATION_MODELS]
    todo = [k for k in wanted if fm_status.get(k, {}).get("status") != "done"]
    for i, key in enumerate(todo):
        span = (6 / 7 + i / max(len(todo), 1) / 7, 6 / 7 + (i + 1) / max(len(todo), 1) / 7)
        if key == "geneformer" and not any(e is not None for e in prepared.var["ensembl_id"]):
            fm_status[key] = {"status": "skipped", "detail": "Ensembl kimliği olmadığı için çalıştırılamadı"}
            continue
        fm_status[key] = fmm.run_fm(ds_id, key, prepared_path, prepared.n_obs, cell_ids, ctx, span)
    for key in FOUNDATION_MODELS:
        fm_status.setdefault(key, {"status": "not_requested", "detail": "Seçilmedi"})
        fm_status[key]["gene_overlap"] = overlap.get(key)
    dsm.update_meta(ds_id, lambda m: m.__setitem__("fm_status", fm_status))
    n_done = sum(1 for s in fm_status.values() if s["status"] == "done")
    tracker.set("foundation", "done" if n_done else "skipped",
                f"{n_done}/{len(FOUNDATION_MODELS)} model hazır. Eksik modeller için embedding dosyası yükleyebilirsiniz.")


def run_single_model(ds_id: str, key: str, ctx):
    meta = dsm.load_meta(ds_id)
    prepared_path = dsm.dataset_dir(ds_id) / "prepared.h5ad"
    if not prepared_path.exists():
        raise ValueError("Önce ön hazırlık çalıştırılmalı")
    prepared = ad.read_h5ad(prepared_path, backed="r")
    cell_ids = pd.Index(prepared.obs_names.astype(str))
    n = prepared.n_obs
    prepared.file.close()
    status = fmm.run_fm(ds_id, key, prepared_path, n, cell_ids, ctx)
    old = meta.get("fm_status", {}).get(key, {})
    status["gene_overlap"] = old.get("gene_overlap")
    dsm.update_meta(ds_id, lambda m: m["fm_status"].__setitem__(key, status))
    if status["status"] == "error":
        raise RuntimeError(status["detail"])
    return status
