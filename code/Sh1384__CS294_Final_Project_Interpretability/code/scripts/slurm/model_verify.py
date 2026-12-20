"""End-to-end GPU verification of the model wrappers (scGPT by default).

    python scripts/slurm/model_verify.py --model scgpt --out logs/model_verify_scgpt.json
"""
import argparse
import json
import sys
import time
import warnings

import numpy as np
import scipy.sparse as sp
import torch

warnings.filterwarnings("ignore")
REPO = "/home/sgoudarzi/CS294_Final_Project_Interpretability"
p = argparse.ArgumentParser()
p.add_argument("--model", default="scgpt")
p.add_argument("--out", default=None)
p.add_argument("--max-len", type=int, default=1200)
p.add_argument("--bs", type=int, default=64, help="batch size of the throughput benchmarks")
args = p.parse_args()

import scanpy as sc
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import roc_auc_score, silhouette_score
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.neighbors import KNeighborsClassifier

from scsteer.models import add_vector, load_model

R = {"model": args.model}
FAIL = []


def check(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}", flush=True)
    R.setdefault("checks", {})[name] = bool(ok)
    if not ok:
        FAIL.append(name)


def knn_acc(E, y, k=15):
    clf = KNeighborsClassifier(n_neighbors=k, metric="cosine")
    cv = StratifiedKFold(5, shuffle=True, random_state=0)
    return float(cross_val_score(clf, E, y, cv=cv).mean())


dev = "cuda" if torch.cuda.is_available() else "cpu"
print("device", dev, torch.cuda.get_device_name(0) if dev == "cuda" else "", flush=True)
R["device"] = torch.cuda.get_device_name(0) if dev == "cuda" else "cpu"
t0 = time.time()
m = load_model(args.model, device=dev)
print(f"loaded {args.model} in {time.time() - t0:.1f}s: n_layers={m.n_layers} d_model={m.d_model} "
      f"n_genes={len(m.gene_names)}")
print("load report:", getattr(m, "load_report", None))
R["load_report"] = getattr(m, "load_report", None)
R["n_layers"], R["d_model"], R["n_vocab_genes"] = m.n_layers, m.d_model, len(m.gene_names)
R["has_cell_decoder"] = m.has_cell_decoder

# ---------------- data ----------------
sc.settings.datasetdir = f"{REPO}/models/verify_data"
raw = sc.datasets.pbmc3k()
proc = sc.datasets.pbmc3k_processed()
raw = raw[proc.obs_names].copy()
labels = proc.obs["louvain"].astype(str).values
X = sp.csr_matrix(raw.X)
genes = list(raw.var_names)
in_vocab = (m.gene_ids(genes) >= 0)
print(f"pbmc3k: {X.shape}, genes in vocab {in_vocab.sum()}/{len(genes)}, "
      f"median expressed genes/cell {np.median(np.asarray((X > 0).sum(1)).ravel()):.0f}")
R["pbmc3k"] = {"shape": list(X.shape), "genes_in_vocab": int(in_vocab.sum())}
L = args.max_len
layers = list(range(m.n_layers))

# ---------------- (1) identity steering ----------------
b = m.tokenize(X[:64], genes, max_len=L, seed=0)
print("batch shapes:", {k: tuple(v.shape) for k, v in b.items()})
a = m.forward(b, capture_layers=layers)
a2 = m.forward(b, capture_layers=layers)
ncalls = [0]


def ident(h, pad):
    ncalls[0] += 1
    return h


s = m.forward(b, capture_layers=layers, steer={l: ident for l in layers})
keys = [k for k in ("cell_emb", "expr", "cell_expr") if k in a]
check("1a_repeat_forward_bit_identical",
      all(torch.equal(a[k], a2[k]) for k in keys) and all(torch.equal(a["acts"][l], a2["acts"][l]) for l in layers))
check("1b_identity_steer_bit_identical",
      all(torch.equal(a[k], s[k]) for k in keys) and all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers),
      f"(steer fn executed {ncalls[0]}x for {m.n_layers} layers)")
check("1c_steer_fn_executed_every_layer", ncalls[0] == m.n_layers)

# ---------------- (2) additive steering locality ----------------
k = m.n_layers // 2
g = torch.Generator().manual_seed(0)
vec = torch.randn(m.d_model, generator=g)
vec = vec / vec.norm() * a["acts"][k][~b["padding_mask"]].norm(dim=-1).mean().cpu()  # typical token norm
s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, alpha=1.0)})
same = [bool(torch.equal(a["acts"][l], s["acts"][l])) for l in layers]
delta = [float((a["acts"][l] - s["acts"][l])[~b["padding_mask"]].norm(dim=-1).mean()) for l in layers]
print(f"steer at layer {k}: per-layer identical? {same}")
print("  mean token L2 change per layer:", [round(d, 3) for d in delta])
check("2a_earlier_layers_unchanged", all(same[:k]))
check("2b_layer_k_and_later_changed", not any(same[k:]))
dc = float((a["cell_emb"] - s["cell_emb"]).norm(dim=-1).mean())
cosc = float(torch.nn.functional.cosine_similarity(a["cell_emb"], s["cell_emb"]).mean())
check("2c_cell_emb_changed", dc > 1e-3, f"(mean L2 change {dc:.3f}, cos {cosc:.3f})")
if "expr" in a:
    de = float((a["expr"] - s["expr"])[~b["padding_mask"]].abs().mean())
    check("2d_expr_changed", de > 1e-3, f"(mean |d expr| {de:.3f})")
R["steer"] = {"layer": k, "identical_per_layer": same, "token_l2_change_per_layer": delta,
              "cell_emb_l2_change": dc, "cell_emb_cos": cosc}
# cls-only steering changes only position 0 at layer k
s2 = m.forward(b, capture_layers=[k], steer={k: add_vector(vec, positions="cls")})
d2 = (a["acts"][k] - s2["acts"][k]).abs().amax(-1)
check("2e_cls_only_steer_touches_only_cls", bool((d2[:, 1:] == 0).all() and (d2[:, 0] > 0).all()))

# padding honoured: single-cell batches vs padded batch
errs = []
for i in (0, 13, 40):
    one = m.forward(m.tokenize(X[i:i + 1], genes, max_len=L, seed=0, cell_offset=i))["cell_emb"]
    errs.append(float((one[0] - a["cell_emb"][i]).abs().max()))
check("2f_padding_mask_honoured", max(errs) < 1e-3, f"(max abs diff alone-vs-padded {max(errs):.2e}; "
      f"pad fraction in batch {float(b['padding_mask'].float().mean()):.2f})")
R["padding_invariance_max_abs"] = max(errs)

# ---------------- (4) throughput ----------------
def bench(Xb, name, n_rep=1, **kw):
    if dev == "cuda":
        torch.cuda.synchronize(); torch.cuda.reset_peak_memory_stats()
    t = time.time()
    r = m.extract(Xb, genes, **kw)
    if dev == "cuda":
        torch.cuda.synchronize()
    dt = time.time() - t
    mem = torch.cuda.max_memory_allocated() / 2**30 if dev == "cuda" else float("nan")
    print(f"  {name}: {Xb.shape[0] / dt:.1f} cells/s, peak GPU mem {mem:.2f} GiB, "
          f"mean tokens/cell {r['n_tokens'].mean():.0f}")
    R.setdefault("throughput", {})[name] = {"cells_per_s": Xb.shape[0] / dt, "peak_gib": mem,
                                             "mean_tokens": float(r["n_tokens"].mean())}
    return r


print("throughput (includes CPU tokenisation, 12-layer capture, cls+mean pooling):")
_ = m.extract(X[:128], genes, layers=layers, batch_size=args.bs, max_len=L)  # warm-up
res = bench(X, f"pbmc3k_fp32_bs{args.bs}", layers=layers, batch_size=args.bs, pool="both", max_len=L)
res_amp = bench(X, f"pbmc3k_amp_bs{args.bs}", layers=layers, batch_size=args.bs, pool="both", max_len=L, amp=True)
cos_amp = float(np.mean(np.sum(res["cell_emb"] * res_amp["cell_emb"], 1) /
                        (np.linalg.norm(res["cell_emb"], axis=1) * np.linalg.norm(res_amp["cell_emb"], axis=1))))
print(f"  fp32 vs amp cell_emb cosine: {cos_amp:.6f}")
R["amp_cos"] = cos_amp
# worst case: every cell saturates max_len
rng = np.random.default_rng(0)
vcols = np.nonzero(in_vocab)[0]
rows, cols = [], []
for i in range(512):
    c = rng.choice(vcols, 2500, replace=False)
    rows.append(np.full(len(c), i)); cols.append(c)
Xfull = sp.csr_matrix((rng.integers(1, 30, 512 * 2500).astype(np.float32),
                       (np.concatenate(rows), np.concatenate(cols))), shape=(512, len(genes)))
bench(Xfull, f"saturated_L{L}_fp32_bs{args.bs}", layers=layers, batch_size=args.bs, pool="both", max_len=L)
bench(Xfull, f"saturated_L{L}_amp_bs{args.bs}", layers=layers, batch_size=args.bs, pool="both", max_len=L, amp=True)
if args.model == "scgpt":
    qg = [genes[c] for c in vcols[:200]]
    bench(Xfull, f"saturated_L{L}+200query_flag_fp32_bs64", layers=layers, batch_size=64, pool="both",
          max_len=L, query_genes=qg, query_mode="flag")

# ---------------- (3) biology ----------------
print("cell-type structure on pbmc3k (louvain labels of pbmc3k_processed, 8 types):")
ad = raw.copy()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=2000)
adh = ad[:, ad.var.highly_variable].copy()
sc.pp.scale(adh, max_value=10); sc.tl.pca(adh, n_comps=50)
bio = {"baseline_pca50_hvg2000": {"knn_acc": knn_acc(adh.obsm["X_pca"], labels),
                                  "silhouette_cos": float(silhouette_score(adh.obsm["X_pca"], labels, metric="cosine"))}}
bio["majority_class"] = {"knn_acc": float(np.max(np.unique(labels, return_counts=True)[1]) / len(labels))}
bio["cell_emb"] = {"knn_acc": knn_acc(res["cell_emb"], labels),
                   "silhouette_cos": float(silhouette_score(res["cell_emb"], labels, metric="cosine"))}
for l in layers:
    for pool in ("cls", "mean"):
        E = res[f"acts_{pool}"][l]
        bio[f"layer{l}_{pool}"] = {"knn_acc": knn_acc(E, labels),
                                   "silhouette_cos": float(silhouette_score(E, labels, metric="cosine"))}
for kk, v in bio.items():
    print(f"  {kk:26s} kNN(15) 5-fold acc {v['knn_acc']:.3f}  silhouette(cos) {v.get('silhouette_cos', float('nan')):.3f}")
R["biology"] = bio
check("3_cell_emb_knn_acc>0.85", bio["cell_emb"]["knn_acc"] > 0.85, f"({bio['cell_emb']['knn_acc']:.3f})")

# ---------------- (5) decoder sanity ----------------
print("decoder sanity (unmasked input; prediction vs the binned value of the same input gene), first 640 cells:")
Xs = X[:640]
eg = [genes[j] for j in np.nonzero(in_vocab & (np.asarray((Xs > 0).sum(0)).ravel() > 0))[0]]
r0 = m.extract(Xs, genes, max_len=L, seed=0, expr_genes=eg)
if "expr" in r0 and args.model == "scgpt":
    # scGPT binning breaks ties (most UMI counts are 1) at random -> the sampled bin is noisy.
    # tie-averaged target = mean bin over several tokenisation seeds; ceiling = seed-to-seed agreement.
    tg = [r0["expr_target"]]
    for sd in range(1, 6):
        tg.append(m.extract(Xs, genes, max_len=L, seed=sd, expr_genes=eg)["expr_target"])
    ok = ~np.isnan(np.stack(tg)).any(0)
    t0, t1, tavg = tg[0][ok], tg[1][ok], np.mean(np.stack(tg), 0)[ok]
    dec = {"ceiling_pearson_bin_seed0_vs_seed1": float(pearsonr(t0, t1)[0]),
           "ceiling_pearson_bin_vs_tie_averaged_bin": float(pearsonr(t0, tavg)[0]),
           "frac_tokens_with_count_1": float((Xs.data == 1).mean()),
           "target_mean": float(t0.mean())}
    for head, key in (("gep", "expr"), ("mvc", "expr_cell")):
        pr = r0[key][ok]
        dec[f"{head}_pearson_vs_sampled_bin"] = float(pearsonr(t0, pr)[0])
        dec[f"{head}_spearman_vs_sampled_bin"] = float(spearmanr(t0, pr)[0])
        dec[f"{head}_pearson_vs_tie_averaged_bin"] = float(pearsonr(tavg, pr)[0])
        dec[f"{head}_mae_bins"] = float(np.abs(t0 - pr).mean())
        dec[f"{head}_pred_mean"] = float(pr.mean())
        pc = [pearsonr(tg[0][i][ok[i]], r0[key][i][ok[i]])[0] for i in range(Xs.shape[0]) if ok[i].sum() > 10]
        dec[f"{head}_pearson_per_cell_mean"] = float(np.mean(pc))
    for kk, v in dec.items():
        print(f"  {kk}: {v:.4f}")
    R["decoder"] = dec
    check("5a_gep_token_decoder_pearson_vs_input_bin>0.3", dec["gep_pearson_vs_sampled_bin"] > 0.3,
          f"({dec['gep_pearson_vs_sampled_bin']:.3f}; noise ceiling {dec['ceiling_pearson_bin_seed0_vs_seed1']:.3f})")
    check("5b_mvc_cell_decoder_pearson_vs_input_bin>0.3", dec["mvc_pearson_vs_sampled_bin"] > 0.3,
          f"({dec['mvc_pearson_vs_sampled_bin']:.3f})")
elif "expr" in r0 and args.model == "transcriptformer":
    # autoregressive count head: predicted count of each input gene given the genes before it vs its (clipped) count
    ok = ~np.isnan(r0["expr"])
    dec = {"count_head_pearson_vs_input_count": float(pearsonr(r0["expr_target"][ok], r0["expr"][ok])[0]),
           "count_head_spearman_vs_input_count": float(spearmanr(r0["expr_target"][ok], r0["expr"][ok])[0]),
           "pred_mean": float(r0["expr"][ok].mean()), "target_mean": float(r0["expr_target"][ok].mean())}
    print(" ", dec)
    R["decoder"] = dec
elif "expr" in r0:
    ok = ~np.isnan(r0["expr"])
    dec = {"mean_logprob_of_input_gene_at_its_position": float(r0["expr"][ok].mean()),
           "frac_positions_logprob>log(0.5)": float((r0["expr"][ok] > np.log(0.5)).mean())}
    print(" ", dec)
    R["decoder"] = dec

# ---------------- (6) query panel readout ----------------
if args.model == "scgpt":
    print("query-panel readout on pbmc3k (panel = 15 markers + 200 random genes detected in >=10% of cells):")
    T = ["CD4 T cells", "CD8 T cells"]
    markers = {"CD79A": ["B cells"], "MS4A1": ["B cells"], "LYZ": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
               "CD14": ["CD14+ Monocytes"], "CST3": ["CD14+ Monocytes", "FCGR3A+ Monocytes", "Dendritic cells"],
               "NKG7": ["NK cells", "CD8 T cells"], "GNLY": ["NK cells"], "CD3E": T, "CD3D": T, "IL7R": ["CD4 T cells"],
               "CD8A": ["CD8 T cells"], "FCGR3A": ["FCGR3A+ Monocytes", "NK cells"], "MS4A7": ["FCGR3A+ Monocytes"],
               "FCER1A": ["Dendritic cells"], "PPBP": ["Megakaryocytes"]}
    det = np.asarray((X > 0).mean(0)).ravel()
    cand = [genes[j] for j in np.nonzero((det >= 0.10) & in_vocab)[0] if genes[j] not in markers]
    panel = list(markers) + list(np.random.default_rng(1).choice(cand, 200, replace=False))
    base = m.extract(X, genes, max_len=L)
    Q = {}
    for mode in ("zero", "masked", "flag"):
        r = m.extract(X, genes, max_len=L, query_genes=panel, query_mode=mode)
        tgt = r["query_target"]
        cosb = float(np.mean(np.sum(base["cell_emb"] * r["cell_emb"], 1) /
                             (np.linalg.norm(base["cell_emb"], axis=1) * np.linalg.norm(r["cell_emb"], axis=1))))
        q = {"cell_emb_cos_vs_no_panel": cosb,
             "cell_emb_knn_acc": knn_acc(r["cell_emb"], labels)}
        for head in ("pred_query", "pred_query_cell"):
            pr = r[head]
            ok = ~np.isnan(pr)
            e = (tgt > 0) & ok
            z = (tgt == 0) & ok
            hq = {"pearson_all": float(pearsonr(tgt[ok], pr[ok])[0]),
                  "pearson_expressed_only": float(pearsonr(tgt[e], pr[e])[0]),
                  "auroc_expressed_vs_not_pooled": float(roc_auc_score(tgt[ok] > 0, pr[ok])),
                  "mean_pred_at_unexpressed": float(pr[z].mean()), "mean_pred_at_expressed": float(pr[e].mean()),
                  "mean_target_at_expressed": float(tgt[e].mean())}
            # per-gene across-cell Spearman (does the readout track which cells express the gene?)
            sg = [spearmanr(tgt[:, j], pr[:, j])[0] for j in range(len(panel)) if ok[:, j].all() and tgt[:, j].std() > 0]
            hq["per_gene_spearman_mean"] = float(np.nanmean(sg))
            au = {}
            for j, (gname, pos) in enumerate(markers.items()):
                y = np.isin(labels, pos)
                au[gname] = {"auroc_pred": float(roc_auc_score(y, pr[:, j])),
                             "auroc_true_bin": float(roc_auc_score(y, tgt[:, j])),
                             "mean_pred_pos": float(pr[y, j].mean()), "mean_pred_neg": float(pr[~y, j].mean()),
                             "frac_expr_pos": float((tgt[y, j] > 0).mean()), "frac_expr_neg": float((tgt[~y, j] > 0).mean())}
            hq["markers"] = au
            hq["marker_auroc_mean"] = float(np.mean([v["auroc_pred"] for v in au.values()]))
            hq["marker_auroc_true_bin_mean"] = float(np.mean([v["auroc_true_bin"] for v in au.values()]))
            q[head] = hq
        Q[mode] = q
        print(f"  mode={mode}: cell_emb cos vs no-panel run {cosb:.4f}, cell_emb kNN acc {q['cell_emb_knn_acc']:.3f}")
        for head in ("pred_query", "pred_query_cell"):
            hq = q[head]
            print(f"    {head:16s} pearson(all) {hq['pearson_all']:.3f} | pearson(expressed) {hq['pearson_expressed_only']:.3f} | "
                  f"AUROC expr-vs-not {hq['auroc_expressed_vs_not_pooled']:.3f} | per-gene spearman {hq['per_gene_spearman_mean']:.3f} | "
                  f"mean pred unexpr/expr {hq['mean_pred_at_unexpressed']:.2f}/{hq['mean_pred_at_expressed']:.2f} "
                  f"(true expr mean {hq['mean_target_at_expressed']:.2f}) | marker AUROC {hq['marker_auroc_mean']:.3f} "
                  f"(true-bin ceiling {hq['marker_auroc_true_bin_mean']:.3f})")
    print("  per-marker AUROC of the readout for the marker's cell type(s) vs rest  [GEP token decoder | MVC cell decoder | true bin]:")
    for gname in markers:
        row = f"    {gname:7s}"
        for mode in ("masked", "flag"):
            row += (f"  {mode}: {Q[mode]['pred_query']['markers'][gname]['auroc_pred']:.3f} | "
                    f"{Q[mode]['pred_query_cell']['markers'][gname]['auroc_pred']:.3f}")
        row += f"  | true {Q['flag']['pred_query']['markers'][gname]['auroc_true_bin']:.3f}"
        mk = Q["flag"]["pred_query"]["markers"][gname]
        row += f"  (flag GEP mean pred pos/neg {mk['mean_pred_pos']:.2f}/{mk['mean_pred_neg']:.2f}; frac expr pos/neg {mk['frac_expr_pos']:.2f}/{mk['frac_expr_neg']:.2f})"
        print(row)
    R["query"] = Q

R["failed"] = FAIL
if args.out:
    with open(args.out, "w") as f:
        json.dump(R, f, indent=1)
print("FAILED CHECKS:", FAIL if FAIL else "none")
print("VERIFY_DONE", "FAIL" if FAIL else "PASS")
sys.exit(1 if FAIL else 0)
