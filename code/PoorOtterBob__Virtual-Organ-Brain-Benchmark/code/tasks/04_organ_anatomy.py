#!/usr/bin/env python3
"""
Full-Cohort Zero-Shot Organ-Level Benchmark #1:
Whole-Organ Anatomical Parcellation & 6-Section Cytoarchitectural Boundary Discovery

Strictly zero-shot, full-cohort, zero-leakage evaluation on BOTH held-out cohorts:
  1. BGI Adult Human Cerebral Cortex Hemisphere (ALL 1,118,177 cells, 57 physical slabs L1-L8A):
     - Native 3-level hierarchical UBERON zero-shot evaluation (Division / Macro-Region / 161-Structure)
     - Rostral-caudal anterior-to-posterior cortical gradient recovery across all 57 slabs
  2. MERFISH+ Intact Multi-Nucleus Basal Ganglia & Thalamus (ALL 200,007 UBERON cells, 6 coronal sections, 8 structures):
     - Part A: Unsupervised spatial-niche embedding parcellation across 29 foundation, spatial-graph & classical models
     - Part B: Zero-shot cytoarchitectural cell-type niche parcellation across ALL 15 zero-shot annotators
               (directly testing cell-level zero-shot annotation empowering organ-level parcellation)
"""
import json, os, time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.cluster import MiniBatchKMeans
from sklearn.decomposition import TruncatedSVD
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, f1_score

os.environ["OPENBLAS_NUM_THREADS"] = "8"
os.environ["OMP_NUM_THREADS"] = "8"

BGI_ROOT = "/data/brainwm/bgi_ood/eval/bgi_H20241213_v3"
MER_ROOT = "/data2/brainwm/berackey/eval_pool/merfish"
MER_XY_ROOT = "/data2/brainwm/berackey/eval_pool/merfish_with_xy"
ZS_DIR = "/data2/brainwm/bench_final/zs"
OUT_JSON = "/data2/brainwm/bench_final/case_study_cache/organ_anatomy_v2.json"
OUT_VIS = "/data2/brainwm/bench_final/case_study_cache/organ_anatomy_v2_vis.npz"


def hungarian_metrics(y_true, y_pred):
    u_t = np.unique(y_true)
    u_p = np.unique(y_pred)
    t2i = {v: i for i, v in enumerate(u_t)}
    p2i = {v: i for i, v in enumerate(u_p)}
    ti = np.array([t2i[v] for v in y_true])
    pi = np.array([p2i[v] for v in y_pred])
    cm = np.zeros((len(u_t), len(u_p)), dtype=np.int64)
    np.add.at(cm, (ti, pi), 1)
    r, c = linear_sum_assignment(-cm)
    acc = cm[r, c].sum() / len(y_true)
    # Map each predicted cluster to its Hungarian-matched GT label (or majority GT if unmatched)
    p2t = {}
    for ri, ci in zip(r, c):
        p2t[u_p[ci]] = u_t[ri]
    for ci, pv in enumerate(u_p):
        if pv not in p2t:
            p2t[pv] = u_t[int(np.argmax(cm[:, ci]))]
    mapped = np.array([p2t[v] for v in y_pred])
    mf1 = float(f1_score(y_true, mapped, labels=u_t, average="macro", zero_division=0))
    ari = float(adjusted_rand_score(y_true, y_pred))
    nmi = float(normalized_mutual_info_score(y_true, y_pred))
    return {"ari": round(ari, 4), "nmi": round(nmi, 4), "hung_acc": round(float(acc), 4), "macro_f1": round(mf1, 4)}, mapped


def boundary_f1_from_nn(y_true_sec, y_pred_sec, nn15_sec):
    # True boundary cell: >= 20% (>=3 of 15) spatial neighbors have a different structure label
    gt_b = (y_true_sec[nn15_sec] != y_true_sec[:, None]).mean(axis=1) >= 0.20
    pr_b = (y_pred_sec[nn15_sec] != y_pred_sec[:, None]).mean(axis=1) >= 0.20
    return float(f1_score(gt_b.astype(int), pr_b.astype(int), zero_division=0))


def l2_norm(X):
    X = np.asarray(X, dtype=np.float32)
    X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
    n = np.linalg.norm(X, axis=1, keepdims=True)
    return X / np.maximum(n, 1e-8)


def load_emb(path):
    if not os.path.exists(path):
        return None
    if path.endswith(".npy"):
        return np.load(path).astype(np.float32)
    d = np.load(path, allow_pickle=True)
    for k in ["mu", "X", "emb", "embeddings", "latent", "z", "Z"]:
        if k in d.files:
            return np.asarray(d[k], dtype=np.float32)
    return None


def load_pred_class(path, is_novabrain=False, cl2idx=None):
    if not os.path.exists(path):
        return None
    d = np.load(path, allow_pickle=True)
    if is_novabrain:
        return d["cell_type_logits_1"].argmax(axis=1).astype(np.int32)
    for k in ["cell_type_logits_1", "cell_type_logits_0", "logits", "probs"]:
        if k in d.files and d[k].ndim == 2:
            return d[k].argmax(axis=1).astype(np.int32)
    if "pred_cell_type_ontology_term_id" in d.files and cl2idx is not None:
        arr = d["pred_cell_type_ontology_term_id"]
        return np.array([cl2idx.get(str(x), -1) for x in arr], dtype=np.int32)
    for k in ["pred_cell_type", "cell_type_pred", "pred", "y_pred"]:
        if k in d.files and d[k].ndim == 1:
            return d[k].astype(np.int32)
    return None


def reduce_if_wide(X, max_dim=64):
    X = l2_norm(X)
    if X.shape[1] > max_dim:
        svd = TruncatedSVD(n_components=max_dim, random_state=42)
        X = l2_norm(svd.fit_transform(X))
    return X


def cluster_eval(Z, y_valid, sec_valid, W_niche, sec_slices, nn15_per_sec, do_raw=True):
    Z_red = reduce_if_wide(Z, max_dim=64)
    res = {}
    if do_raw:
        km_raw = MiniBatchKMeans(n_clusters=8, random_state=42, batch_size=8192, n_init=10).fit_predict(Z_red)
        m_raw, _ = hungarian_metrics(y_valid, km_raw)
        res["raw"] = m_raw
    # Physical k=50 spatial niche pooling (strictly within each section, zero anatomy labels)
    Z_niche = l2_norm(W_niche @ Z_red)
    km_pool = MiniBatchKMeans(n_clusters=8, random_state=42, batch_size=8192, n_init=20).fit_predict(Z_niche)
    m_pool, mapped_pool = hungarian_metrics(y_valid, km_pool)
    res["niche_pooled"] = m_pool

    # Per-section parcellation (6 sections)
    sec_aris, sec_nmis, sec_accs, sec_mf1s, sec_bf1s = [], [], [], [], []
    sec_mapped_dict = {}
    for s, sl in sec_slices.items():
        ys = y_valid[sl]
        ks = len(np.unique(ys))
        Zs = Z_niche[sl]
        preds = MiniBatchKMeans(n_clusters=ks, random_state=42, batch_size=4096, n_init=20).fit_predict(Zs)
        ms, mapped_s = hungarian_metrics(ys, preds)
        bf1 = boundary_f1_from_nn(ys, preds, nn15_per_sec[s])
        sec_aris.append(ms["ari"]); sec_nmis.append(ms["nmi"])
        sec_accs.append(ms["hung_acc"]); sec_mf1s.append(ms["macro_f1"]); sec_bf1s.append(bf1)
        sec_mapped_dict[s] = mapped_s
    res["sec6_mean"] = {
        "ari": round(float(np.mean(sec_aris)), 4),
        "nmi": round(float(np.mean(sec_nmis)), 4),
        "hung_acc": round(float(np.mean(sec_accs)), 4),
        "macro_f1": round(float(np.mean(sec_mf1s)), 4),
        "bound_f1": round(float(np.mean(sec_bf1s)), 4),
        "per_section_ari": [round(float(x), 4) for x in sec_aris],
    }
    return res, mapped_pool, sec_mapped_dict


def main():
    t0 = time.time()
    out = {}

    # =========================================================================
    # PART 1: BGI 1,118,177-cell Native Zero-Shot Hierarchical UBERON & 57-Slab Axis
    # =========================================================================
    print("=== PART 1: BGI 1.12M Native UBERON & 57-Slab Rostral-Caudal Axis ===", flush=True)
    v_tr = json.load(open("/data2/brainwm/hm_1m_ref/anatomy_vocab.json"))
    av_div = [x["name"] if isinstance(x, dict) else str(x) for x in v_tr["division"]]
    av_reg = [x["name"] if isinstance(x, dict) else str(x) for x in v_tr["region"]]
    av_fin = [x["name"] if isinstance(x, dict) else str(x) for x in v_tr["anatomy"]]

    z_bgi = np.load("/data2/brainwm/bench_final/cajal_v4_147k_locked/bgi/pred.npz")
    p0 = z_bgi["anatomy_logits_0"].argmax(1)
    p1 = z_bgi["anatomy_logits_1"].argmax(1)
    p2 = z_bgi["anatomy_logits_2"].argmax(1)
    forebrain_idx = av_div.index("forebrain")
    telenc_idx = av_reg.index("telencephalon")
    cortical_kw = ["cortex", "lobe", "gyrus", "sulcus", "broca", "motor", "visual", "somatosensory",
                   "calcarine", "cuneus", "precuneus", "lingual", "fusiform", "insula", "cingulate",
                   "entorhinal", "parahippocampal", "precentral", "postcentral", "supramarginal", "angular", "operculum"]
    cortical_ids = [i for i, n in enumerate(av_fin) if any(k in n.lower() for k in cortical_kw) and "cerebellar" not in n.lower()]
    frontal_ids = [i for i, n in enumerate(av_fin) if any(k in n.lower() for k in ["frontal", "motor", "broca", "cingulate"])]
    temporal_ids = [i for i, n in enumerate(av_fin) if any(k in n.lower() for k in ["temporal", "entorhinal", "parahippocampal", "fusiform", "insula"])]
    occipital_ids = [i for i, n in enumerate(av_fin) if any(k in n.lower() for k in ["occipital", "visual", "calcarine", "cuneus", "lingual"])]

    areas = np.load(f"{BGI_ROOT}/label_area.npy")
    area_vocab = json.load(open(f"{BGI_ROOT}/label_area_vocab.json"))
    lf = np.load(f"{BGI_ROOT}/label_fine.npy")
    lfv = json.load(open(f"{BGI_ROOT}/label_fine_vocab.json"))
    l4_ids = [i for i, n in enumerate(lfv) if "L4" in str(n)]

    slab_stats = []
    for idx, name in enumerate(area_vocab):
        m = (areas == idx)
        snum = int(name.split("-")[1][1])
        slab_stats.append({
            "slab": name, "snum": snum, "n": int(m.sum()),
            "frontal_frac": round(float(np.isin(p2[m], frontal_ids).mean()), 4),
            "temporal_frac": round(float(np.isin(p2[m], temporal_ids).mean()), 4),
            "occipital_frac": round(float(np.isin(p2[m], occipital_ids).mean()), 4),
            "cortical_frac": round(float(np.isin(p2[m], cortical_ids).mean()), 4),
            "l4_it_frac": round(float(np.isin(lf[m], l4_ids).mean()), 4),
        })
    snums = [s["snum"] for s in slab_stats]
    ofrac = [s["occipital_frac"] for s in slab_stats]
    l4frac = [s["l4_it_frac"] for s in slab_stats]
    rho_ap_occ, p_ap_occ = spearmanr(snums, ofrac)
    rho_l4_occ, p_l4_occ = spearmanr(l4frac, ofrac)
    out["bgi_native_uberon"] = {
        "n_cells": int(len(p0)),
        "division_forebrain_acc": round(float((p0 == forebrain_idx).mean()), 4),
        "region_telencephalon_acc": round(float((p1 == telenc_idx).mean()), 4),
        "fine161_cortical_specificity": round(float(np.isin(p2, cortical_ids).mean()), 4),
        "slab57_ap_vs_occipital_rho": round(float(rho_ap_occ), 4),
        "slab57_ap_vs_occipital_p": float(p_ap_occ),
        "slab57_l4_vs_occipital_rho": round(float(rho_l4_occ), 4),
        "slab57_l4_vs_occipital_p": float(p_l4_occ),
        "slabs": slab_stats,
    }
    print(f"BGI Native UBERON: Div={out['bgi_native_uberon']['division_forebrain_acc']:.4f} "
          f"Reg={out['bgi_native_uberon']['region_telencephalon_acc']:.4f} "
          f"Cortical161={out['bgi_native_uberon']['fine161_cortical_specificity']:.4f} "
          f"| 57-slab A->P vs Occ rho={rho_ap_occ:.4f} (p={p_ap_occ:.2e}) | L4 vs Occ rho={rho_l4_occ:.4f} (p={p_l4_occ:.2e})", flush=True)

    # =========================================================================
    # PART 2: MERFISH+ 6-Section Intact Basal Ganglia & Thalamus Parcellation
    # =========================================================================
    print("\n=== PART 2: Building Shared 6-Section Physical Spatial Graphs (n=200,007) ===", flush=True)
    an_mer = np.load(f"{MER_ROOT}/anatomy.npy")
    ct_mer = np.load(f"{MER_ROOT}/cell_type.npy")
    xy_mer = np.load(f"{MER_XY_ROOT}/spatial.npy")[:, :2]
    sec_mer = np.load(f"{MER_XY_ROOT}/section.npy")
    valid = (an_mer >= 0) & np.isfinite(xy_mer[:, 0]) & np.isfinite(xy_mer[:, 1])
    v_idx = np.flatnonzero(valid)
    y_valid = an_mer[v_idx]
    ct_valid = ct_mer[v_idx]
    xy_valid = xy_mer[v_idx]
    sec_valid = sec_mer[v_idx]
    N = len(v_idx)

    # Also record NovaBrain MERFISH+ native Level-0/Level-1 UBERON accuracy
    z_mer = np.load("/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/pred.npz")
    mer_p0 = z_mer["anatomy_logits_0"][v_idx].argmax(1)
    mer_p1 = z_mer["anatomy_logits_1"][v_idx].argmax(1)
    dienceph_idx = av_reg.index("diencephalon")
    thal_mask = (y_valid == 23) # dorsal plus ventral thalamus
    gt_reg_mer = np.where(thal_mask, dienceph_idx, telenc_idx)
    out["mer_native_uberon"] = {
        "n_cells": int(N),
        "division_forebrain_acc": round(float((mer_p0 == forebrain_idx).mean()), 4),
        "region_8way_acc": round(float((mer_p1 == gt_reg_mer).mean()), 4),
        "thal_diencephalon_enrichment": round(float((mer_p1[thal_mask] == dienceph_idx).mean() / max((mer_p1[~thal_mask] == dienceph_idx).mean(), 1e-6)), 2),
    }
    print("MERFISH+ Native UBERON:", out["mer_native_uberon"], flush=True)

    # Build strictly within-section k=50 physical niche matrix W_niche and k=15 boundary graph
    rows_w, cols_w = [], []
    sec_slices = {}
    nn15_per_sec = {}
    for s in sorted(np.unique(sec_valid)):
        sl = np.flatnonzero(sec_valid == s)
        sec_slices[int(s)] = sl
        tree = cKDTree(xy_valid[sl])
        _, idx50 = tree.query(xy_valid[sl], k=50, workers=8)
        # Global valid-index coordinates for sparse W_niche
        g_src = np.repeat(sl, 50)
        g_dst = sl[idx50.ravel()]
        rows_w.append(g_src); cols_w.append(g_dst)
        nn15_per_sec[int(s)] = idx50[:, 1:16] # exclude self
    rows_w = np.concatenate(rows_w); cols_w = np.concatenate(cols_w)
    W_niche = sp.csr_matrix((np.full(len(rows_w), 1.0 / 50.0, dtype=np.float32), (rows_w, cols_w)), shape=(N, N))
    print(f"Built within-section W_niche (k=50, N={N}) in {time.time()-t0:.1f}s", flush=True)

    # ---- Part 2A: Embedding Spatial-Niche Parcellation (29 models) ----
    print("\n=== PART 2A: Unsupervised Spatial-Niche Embedding Parcellation (29 models) ===", flush=True)
    emb_models = [
        ("PCA", f"{ZS_DIR}/cpca_mer.npy"),
        ("Harmony", f"{ZS_DIR}/charmony_mer.npz"),
        ("scVI", f"{ZS_DIR}/cscvi_mer.npz"),
        ("LDVAE", f"{ZS_DIR}/cldvae_mer.npz"),
        ("Geneformer-V2 (104M)", f"{ZS_DIR}/cgeneformer104m_mer.npz"),
        ("Geneformer-V2 (316M, +H)", f"{ZS_DIR}/h_geneformer_mer.npz"),
        ("scGPT (Human, +H)", f"{ZS_DIR}/h_scgpt_human_mer.npz"),
        ("scFoundation", f"{ZS_DIR}/cscfoundation_mer.npz"),
        ("UCE (33L)", f"{ZS_DIR}/uce_mer.npz"),
        ("BMFM-RNA (BERT-110M)", f"{ZS_DIR}/cbmfm_bert_mer.npz"),
        ("TranscriptFormer", f"{ZS_DIR}/ctranscriptformer_mer.npz"),
        ("scPRINT-2", f"{ZS_DIR}/scprint2_mer.npz"),
        ("scLDM (270M)", f"{ZS_DIR}/cscldm_mer.npz"),
        ("Stack (Large)", f"{ZS_DIR}/cstack_mer.npz"),
        ("scCello", f"{ZS_DIR}/csccello_mer.npz"),
        ("scOntoFM", f"{ZS_DIR}/cscontofm_mer.npz"),
        ("CellGemma (E4B)", f"{ZS_DIR}/ccellgemma_mer.npz"),
        ("State", f"{ZS_DIR}/state_mer.npz"),
        ("Tahoe-x1 (70M)", f"{ZS_DIR}/ctahoex1_70m_mer.npz"),
        ("Tahoe-x1 (1B)", f"{ZS_DIR}/ctahoex1_1b_mer.npz"),
        ("Tahoe-x1 (3B)", f"{ZS_DIR}/ctahoex1_3b_mer.npz"),
        ("scGPT (Brain, +H)", f"{ZS_DIR}/h_scgpt_brain_mer.npz"),
        ("BrainBeacon", f"{ZS_DIR}/cbrainbeacon_mer.npz"),
        ("scGPT-spatial", f"{ZS_DIR}/cscgpt_spatial_mer.npz"),
        ("Nicheformer", f"{ZS_DIR}/cnicheformer_mer.npz"),
        ("SToFM", f"{ZS_DIR}/cstofm_mer.npz"),
        ("Novae (Brain)", f"{ZS_DIR}/cnovae_brain_mer.npz"),
        ("Novae (Human)", f"{ZS_DIR}/cnovae_human_mer.npz"),
        ("HEIST", f"{ZS_DIR}/cheist_mer.npz"),
        ("NovaBrain (Ours, Raw)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/pred.npz"),
        ("NovaBrain (Ours, +H)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/h_l2.npz"),
    ]
    out["embedding_parcellation"] = {}
    vis_save = {"v_idx": v_idx, "y_valid": y_valid, "xy_valid": xy_valid, "sec_valid": sec_valid}
    for name, path in emb_models:
        E = load_emb(path)
        if E is None:
            print(f"  MISSING {name}: {path}", flush=True)
            continue
        E_v = E[v_idx]
        res, mapped_pool, sec_map = cluster_eval(E_v, y_valid, sec_valid, W_niche, sec_slices, nn15_per_sec, do_raw=True)
        out["embedding_parcellation"][name] = res
        print(f"  {name:26s} | Raw ARI={res['raw']['ari']:.3f} | Pool ARI={res['niche_pooled']['ari']:.3f} Acc={res['niche_pooled']['hung_acc']:.3f} | "
              f"6-Sec ARI={res['sec6_mean']['ari']:.3f} NMI={res['sec6_mean']['nmi']:.3f} Acc={res['sec6_mean']['hung_acc']:.3f} "
              f"MF1={res['sec6_mean']['macro_f1']:.3f} BoundF1={res['sec6_mean']['bound_f1']:.3f}", flush=True)
        if name in ("PCA", "scVI", "SToFM", "Novae (Brain)", "HEIST", "scGPT-spatial", "NovaBrain (Ours, Raw)", "NovaBrain (Ours, +H)"):
            tag = name.lower().replace(" ", "_").replace("(", "").replace(")", "").replace(",", "").replace("+", "p").replace("-", "_")
            vis_save[f"emb_pool_{tag}"] = mapped_pool.astype(np.int16)
            sec_all = np.zeros(N, dtype=np.int16)
            for s, sl in sec_slices.items():
                sec_all[sl] = sec_map[s]
            vis_save[f"emb_sec_{tag}"] = sec_all

    # ---- Part 2B: Zero-Shot Cytoarchitectural Cell-Type Niche Parcellation (15 Annotators + Oracle) ----
    print("\n=== PART 2B: Zero-Shot Cytoarchitectural Cell-Type Niche Parcellation (15 Annotators) ===", flush=True)
    ann_models = [
        ("CellTypist (MTG)", f"{ZS_DIR}/ct_Adult_Human_MTG_mer.npz", False),
        ("CellTypist (PFC)", f"{ZS_DIR}/ct_Adult_Human_PrefrontalCortex_mer.npz", False),
        ("CellTypist (Hipp., Aged)", f"{ZS_DIR}/ct_Human_AdultAged_Hippocampus_mer.npz", False),
        ("CellTypist (Hipp., Long.)", f"{ZS_DIR}/ct_Human_Longitudinal_Hippocampus_mer.npz", False),
        ("MapMyCells (SEA-AD)", f"{ZS_DIR}/mmc_seaad_mer.npz", False),
        ("MapMyCells (Whole Brain)", f"{ZS_DIR}/mmc_whb_mer.npz", False),
        ("scType", f"{ZS_DIR}/sctype_mer.npz", False),
        ("scTab", f"{ZS_DIR}/sctab_mer.npz", False),
        ("BMFM-RNA (LLaMA-47M)", f"{ZS_DIR}/ann_bmfm_llama_mer.npz", False),
        ("BMFM-RNA (BERT-110M)", f"{ZS_DIR}/ann_bmfm_bert_mer.npz", False),
        ("scPRINT-2", f"{ZS_DIR}/scprint2_mer_predictions.npz", False),
        ("SCimilarity", f"{ZS_DIR}/scimilarity_mer.npz", False),
        ("scCello", f"{ZS_DIR}/csccello_mer.npz", False),
        ("CellWhisperer", f"{ZS_DIR}/cellwhisperer_mer.npz", False),
        ("NovaBrain (Ours)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/mer/pred_r.npz", True),
    ]
    out["cytoarch_annotator_parcellation"] = {}
    # Oracle upper bound using true cell types
    u_gt_ct = np.unique(ct_valid)
    oh_gt = sp.csr_matrix((np.ones(N, dtype=np.float32), (np.arange(N), np.searchsorted(u_gt_ct, ct_valid))), shape=(N, len(u_gt_ct)))
    res_oracle, _, _ = cluster_eval(oh_gt.toarray(), y_valid, sec_valid, W_niche, sec_slices, nn15_per_sec, do_raw=False)
    out["cytoarch_annotator_parcellation"]["Oracle (GT Cell Types)"] = res_oracle
    print(f"  {'Oracle (GT Cell Types)':26s} | Pool ARI={res_oracle['niche_pooled']['ari']:.3f} Acc={res_oracle['niche_pooled']['hung_acc']:.3f} | "
          f"6-Sec ARI={res_oracle['sec6_mean']['ari']:.3f} NMI={res_oracle['sec6_mean']['nmi']:.3f} Acc={res_oracle['sec6_mean']['hung_acc']:.3f} "
          f"MF1={res_oracle['sec6_mean']['macro_f1']:.3f} BoundF1={res_oracle['sec6_mean']['bound_f1']:.3f}", flush=True)

    ct_vocab_289 = json.load(open("/data2/brainwm/hm_1m_ref/cell_type_vocab.json"))["cell_type"]
    cl2idx = {x["cl_id"]: x["index"] for x in ct_vocab_289}
    for name, path, is_nb in ann_models:
        pred = load_pred_class(path, is_novabrain=is_nb, cl2idx=cl2idx)
        if pred is None:
            print(f"  MISSING pred {name}: {path}", flush=True)
            continue
        pv = pred[v_idx]
        u_c = np.unique(pv)
        if len(u_c) < 2:
            res = {"niche_pooled": {"ari": 0.0, "nmi": 0.0, "hung_acc": 0.0, "macro_f1": 0.0},
                   "sec6_mean": {"ari": 0.0, "nmi": 0.0, "hung_acc": 0.0, "macro_f1": 0.0, "bound_f1": 0.0}}
        else:
            oh = sp.csr_matrix((np.ones(N, dtype=np.float32), (np.arange(N), np.searchsorted(u_c, pv))), shape=(N, len(u_c)))
            # Compute niche composition directly in sparse math -> dense (N, n_pred_classes)
            comp = (W_niche @ oh).toarray()
            res, mapped_pool, sec_map = cluster_eval(comp, y_valid, sec_valid, sp.eye(N, format="csr"), sec_slices, nn15_per_sec, do_raw=False)
            if name in ("BMFM-RNA (BERT-110M)", "scCello", "MapMyCells (SEA-AD)", "NovaBrain (Ours)"):
                tag = name.lower().replace(" ", "_").replace("(", "").replace(")", "").replace("-", "_")
                sec_all = np.zeros(N, dtype=np.int16)
                for s, sl in sec_slices.items():
                    sec_all[sl] = sec_map[s]
                vis_save[f"cyto_sec_{tag}"] = sec_all
        out["cytoarch_annotator_parcellation"][name] = res
        print(f"  {name:26s} | n_cls={len(u_c):3d} | Pool ARI={res['niche_pooled']['ari']:.3f} Acc={res['niche_pooled']['hung_acc']:.3f} | "
              f"6-Sec ARI={res['sec6_mean']['ari']:.3f} NMI={res['sec6_mean']['nmi']:.3f} Acc={res['sec6_mean']['hung_acc']:.3f} "
              f"MF1={res['sec6_mean']['macro_f1']:.3f} BoundF1={res['sec6_mean']['bound_f1']:.3f}", flush=True)

    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(OUT_VIS, **vis_save)
    print(f"\nDONE in {time.time()-t0:.1f}s -> {OUT_JSON} & {OUT_VIS}", flush=True)


if __name__ == "__main__":
    main()
