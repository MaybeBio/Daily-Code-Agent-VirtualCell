"""GPU verification of the UCE wrapper (the UCE counterpart of model_verify.py + tf_verify_extra.py).

    python scripts/slurm/uce_verify.py --out logs/model_verify_uce.json [--model uce_4l] [--n_upstream 2638]

 1  identity steering bit-identical; additive steering leaves earlier layers untouched, changes cell_emb
 2  padding: alone-vs-batched embedding (pad_mode masked), and how far pad_mode="upstream" is from it
 3  token table: checkpoint pe_embedding rows vs all_tokens.torch, the human protein-embedding file, and the
    chromosome tokens regenerated with upstream's seed
 4  FIDELITY: upstream's own code (models/uce/upstream_src/UCE: AnndataProcessor.preprocess_anndata /
    generate_idxs / run_eval, unmodified, driven through a minimal stand-in for accelerate.Accelerator) embeds
    pbmc3k; compared with (a) this wrapper's forward on upstream's own sampled sentences, (b) the wrapper's
    gene -> token / chromosome / start mapping, (c) the wrapper end to end (its own sampling)
 5  pbmc3k cell-type kNN accuracy / silhouette of cell_emb and of mean-pooled layers
 6  throughput / memory (extraction, and single-layer steering with the prefix cache)
"""
import argparse
import json
import os
import pickle
import shutil
import sys
import time
import warnings

import numpy as np
import scipy.sparse as sp
import torch

warnings.filterwarnings("ignore")
REPO = "/home/sgoudarzi/CS294_Final_Project_Interpretability"
p = argparse.ArgumentParser()
p.add_argument("--model", default="uce")
p.add_argument("--out", default=None)
p.add_argument("--bs", type=int, default=32)
p.add_argument("--n_upstream", type=int, default=2638, help="pbmc3k cells embedded with upstream's code")
p.add_argument("--skip_upstream", action="store_true")
p.add_argument("--skip_bench", action="store_true")
p.add_argument("--debug_cpu", action="store_true", help="tiny CPU dry run of section 4 (a, b) only")
args = p.parse_args()

import scanpy as sc
from sklearn.metrics import silhouette_score
from sklearn.model_selection import StratifiedKFold, cross_val_score
from sklearn.neighbors import KNeighborsClassifier

from scsteer.models import MODELS_ROOT, add_vector, load_model
from scsteer.models import uce_arch as A

R = {"model": args.model}
FAIL = []


def check(name, ok, info=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {info}", flush=True)
    R.setdefault("checks", {})[name] = bool(ok)
    if not ok:
        FAIL.append(name)


def knn_acc(E, y, k=15):
    clf = KNeighborsClassifier(n_neighbors=k, metric="cosine")
    return float(cross_val_score(clf, E, y, cv=StratifiedKFold(5, shuffle=True, random_state=0)).mean())


def rowcos(a, b):
    return np.sum(a * b, 1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))


dev = "cuda" if torch.cuda.is_available() else "cpu"
R["device"] = torch.cuda.get_device_name(0) if dev == "cuda" else "cpu"
print("device", R["device"], "torch", torch.__version__, flush=True)
t0 = time.time()
m = load_model(args.model, device=dev)
print(f"loaded {args.model} in {time.time() - t0:.1f}s: n_layers={m.n_layers} d_model={m.d_model} n_genes={len(m.gene_names)}")
print("load report:", m.load_report)
R["load_report"] = m.load_report
R["n_layers"], R["d_model"], R["n_vocab_genes"] = m.n_layers, m.d_model, len(m.gene_names)
check("0_strict_load_no_missing_no_unexpected", not m.load_report["missing_keys"] and not m.load_report["unexpected_keys"],
      f"({m.load_report['n_tensors']} tensors)")

sc.settings.datasetdir = f"{REPO}/models/verify_data"
raw = sc.datasets.pbmc3k()
proc = sc.datasets.pbmc3k_processed()
raw = raw[proc.obs_names].copy()
labels = proc.obs["louvain"].astype(str).values
X = sp.csr_matrix(raw.X)
genes = list(raw.var_names)
in_vocab = m.gene_ids(genes) >= 0
tot = np.asarray(X.sum(0)).ravel()
R["pbmc3k"] = {"shape": list(X.shape), "genes_in_vocab": int(in_vocab.sum()), "frac_counts_in_vocab": float(tot[in_vocab].sum() / tot.sum())}
print("pbmc3k:", R["pbmc3k"], flush=True)
layers = list(range(m.n_layers))

if args.debug_cpu:
    torch.set_num_threads(2)
# ---------------- (1) steering ----------------
b = m.tokenize(X[:2 if args.debug_cpu else 16], genes, seed=0)
print("batch shapes:", {k: tuple(v.shape) for k, v in b.items()})
a = m.forward(b, capture_layers=layers)
a2 = m.forward(b, capture_layers=layers)
ncalls = [0]


def ident(h, pad):
    ncalls[0] += 1
    return h


s = m.forward(b, capture_layers=layers, steer={l: ident for l in layers})
check("1a_repeat_forward_bit_identical", torch.equal(a["cell_emb"], a2["cell_emb"]) and all(torch.equal(a["acts"][l], a2["acts"][l]) for l in layers))
check("1b_identity_steer_bit_identical", torch.equal(a["cell_emb"], s["cell_emb"]) and all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers),
      f"(steer fn executed {ncalls[0]}x for {m.n_layers} layers)")
check("1c_steer_fn_executed_every_layer", ncalls[0] == m.n_layers)
k = m.n_layers // 2
vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
tok_norm = [float(a["acts"][l][~b["padding_mask"]].norm(dim=-1).mean()) for l in layers]
vec = vec / vec.norm() * tok_norm[k]
s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, alpha=1.0)})
same = [bool(torch.equal(a["acts"][l], s["acts"][l])) for l in layers]
check("2a_earlier_layers_unchanged", all(same[:k]))
check("2b_layer_k_and_later_changed", not any(same[k:]))
dc = float((a["cell_emb"] - s["cell_emb"]).norm(dim=-1).mean())
cosc = float(torch.nn.functional.cosine_similarity(a["cell_emb"], s["cell_emb"]).mean())
check("2c_cell_emb_changed", dc > 1e-3, f"(steer layer {k}, mean L2 change {dc:.3f}, cos {cosc:.3f})")
check("2d_cell_emb_unit_norm_before_and_after", bool(((a["cell_emb"].norm(dim=1) - 1).abs().max() < 1e-5) and ((s["cell_emb"].norm(dim=1) - 1).abs().max() < 1e-5)))
s2 = m.forward(b, capture_layers=[k], steer={k: add_vector(vec, positions="cls")})
d2 = (a["acts"][k] - s2["acts"][k]).abs().amax(-1)
check("2e_cls_only_steer_touches_only_cls", bool((d2[:, 1:] == 0).all() and (d2[:, 0] > 0).all()))
R["steer"] = {"layer": k, "cell_emb_l2_change": dc, "cell_emb_cos": cosc, "mean_token_norm_per_layer": tok_norm}
print("mean token L2 norm per layer:", [round(x, 1) for x in tok_norm])
del a2, s, s2

# ---------------- (2) padding ----------------
errs = []
for i in ((0, 1) if args.debug_cpu else (0, 5, 11)):
    one = m.forward(m.tokenize(X[i:i + 1], genes, seed=0, cell_offset=i))["cell_emb"]
    errs.append(float((one[0] - a["cell_emb"][i]).abs().max()))
npad = b["padding_mask"].sum(1)
check("2f_padding_mask_honoured", max(errs) < 2e-4, f"(max abs diff alone-vs-batched {max(errs):.2e}; pad tokens per row {npad.tolist()})")
m.pad_mode = "upstream"
up = m.forward(b)["cell_emb"]
m.pad_mode = "masked"
cs = torch.nn.functional.cosine_similarity(up, a["cell_emb"]).cpu().numpy()
print("pad_mode upstream vs masked, cosine per row:", np.round(cs, 5).tolist())
R["padding"] = {"alone_vs_batched_max_abs": max(errs), "pad_per_row": npad.tolist(), "cos_upstream_vs_masked": cs.tolist()}
check("2g_pad_modes_agree_when_no_padding", bool(np.all(cs[npad.cpu().numpy() == 0] > 1 - 1e-6)))
del a

# ---------------- (3) token table ----------------
assets = MODELS_ROOT / "uce" / "assets"
W = m.model.pe_embedding.weight
tt = {}
if (assets / "all_tokens.torch").exists():
    allpe = torch.load(assets / "all_tokens.torch", weights_only=True, map_location="cpu", mmap=True)
    tt["all_tokens_shape"] = list(allpe.shape)
    d = 0.0
    for s0 in range(0, allpe.shape[0], 20000):
        d = max(d, float((allpe[s0:s0 + 20000].to(dev) - W[s0:s0 + 20000]).abs().max()))
    tt["max_abs_diff_checkpoint_vs_all_tokens"] = d
    torch.manual_seed(23)
    chrom = torch.normal(mean=0, std=1, size=(A.N_CHROM_TOKENS, 5120))
    tt["max_abs_diff_checkpoint_vs_seed23_chrom_tokens"] = float((chrom.to(dev) - W[A.N_PROTEIN_TOKENS:]).abs().max())
    del allpe, chrom
pe = torch.load(assets / "protein_embeddings" / "Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt", weights_only=True, map_location="cpu")
gi = m.gene_ids(list(pe))
okg = gi >= 0
E = torch.stack([pe[g] for g, o in zip(pe, okg) if o]).to(dev)
tt["human_pe_genes"] = len(pe)
tt["human_pe_genes_in_vocab"] = int(okg.sum())
tt["max_abs_diff_checkpoint_rows_vs_human_pe_file"] = float((E - W[torch.as_tensor(gi[okg], device=dev)]).abs().max())
R["token_table"] = tt
print("token table:", tt)
check("3_token_rows_match_human_protein_embeddings", tt["max_abs_diff_checkpoint_rows_vs_human_pe_file"] < 1e-6)
del pe, E

# ---------------- (4) upstream fidelity ----------------
if not args.skip_upstream:
    UP = str(MODELS_ROOT / "uce" / "upstream_src" / "UCE")
    work = MODELS_ROOT / "uce" / f"fidelity_work_{args.model}"
    shutil.rmtree(work, ignore_errors=True)
    (work / "cwd" / "model_files").mkdir(parents=True)
    (work / "in").mkdir()
    (work / "out").mkdir()
    shutil.copy(f"{UP}/model_files/new_species_protein_embeddings.csv", work / "cwd" / "model_files")
    os.symlink(assets / "protein_embeddings", work / "cwd" / "model_files" / "protein_embeddings")
    n_up = min(args.n_upstream, X.shape[0])
    sub = raw[:n_up].copy()
    sub.write(work / "in" / "pbmc3k.h5ad")
    cwd = os.getcwd()
    os.chdir(work / "cwd")  # upstream reads ./model_files/... relative to the working directory
    sys.path.insert(0, UP)
    import evaluate as up_eval  # upstream evaluate.py (read before use; imports model.py, eval_data.py, data_proc/)
    from eval_data import MultiDatasetSentenceCollator, MultiDatasetSentences
    from torch.utils.data import DataLoader

    class _Loader:
        def __init__(self, dl):
            self.dl = dl

        def __len__(self):
            return len(self.dl)

        def __iter__(self):
            for batch in self.dl:
                yield tuple(t.to(dev) for t in batch)

    class _Accel:  # stand-in for accelerate.Accelerator on one GPU: device placement only
        is_main_process = True
        is_local_main_process = True

        def prepare(self, obj):
            return obj.to(dev) if isinstance(obj, torch.nn.Module) else _Loader(obj)

        def wait_for_everyone(self):
            pass

        def gather_for_metrics(self, x):
            return x

    ua = argparse.Namespace(
        adata_path=str(work / "in" / "pbmc3k.h5ad"), dir=str(work / "out") + "/", species="human", filter=True, skip=True,
        model_loc=m.load_report["weights"], batch_size=25, pad_length=1536, pad_token_idx=0, chrom_token_left_idx=1,
        chrom_token_right_idx=2, cls_token_idx=3, CHROM_TOKEN_OFFSET=143574, sample_size=1024, CXG=True,
        nlayers=m.n_layers, output_dim=1280, d_hid=5120, token_dim=5120, multi_gpu=False,
        spec_chrom_csv_path=str(assets / "species_chrom.csv"), token_file=str(assets / "all_tokens.torch"),
        protein_embeddings_dir=str(assets / "protein_embeddings") + "/", offset_pkl_path=str(assets / "species_offsets.pkl"))
    proc_ = up_eval.AnndataProcessor(ua, _Accel())
    proc_.preprocess_anndata()
    proc_.generate_idxs()
    np.random.seed(0)
    t0 = time.time()
    proc_.run_evaluation()
    t_up = time.time() - t0
    up_ad = sc.read(str(work / "out" / "pbmc3k_uce_adata.h5ad"))
    Eup = np.asarray(up_ad.obsm["X_uce"])
    print(f"upstream embedded {Eup.shape} in {t_up:.0f}s ({Eup.shape[0] / t_up:.1f} cells/s, fp32, bs 25)", flush=True)
    F = {"n_cells": int(Eup.shape[0]), "n_genes_after_upstream_filter": int(up_ad.n_vars), "upstream_cells_per_s": Eup.shape[0] / t_up}
    # (b) gene mapping
    ugenes = list(up_ad.var_names)
    pe_idx = torch.load(proc_.pe_idx_path, weights_only=True)["pbmc3k"].numpy()
    with open(proc_.chroms_path, "rb") as f:
        up_chroms = np.asarray(pickle.load(f)["pbmc3k"])  # written a few lines above by upstream's own code
    with open(proc_.starts_path, "rb") as f:
        up_starts = np.asarray(pickle.load(f)["pbmc3k"])
    mine = m.gene_ids(ugenes)
    F["mapping_token_equal"] = bool(np.array_equal(mine, pe_idx))
    F["mapping_chrom_equal"] = bool(np.array_equal(m._tok_chrom[mine], up_chroms))
    F["mapping_start_equal"] = bool(np.array_equal(m._tok_start[mine], up_starts))
    kept = set(ugenes)
    F["wrapper_vocab_genes_dropped_by_upstream_filter"] = int(sum((g in m.symbol_to_token) and g not in kept for g in map(str.upper, genes)))
    check("4b_gene_token_chrom_start_mapping_equals_upstream", F["mapping_token_equal"] and F["mapping_chrom_equal"] and F["mapping_start_equal"],
          f"({len(ugenes)} genes)")
    # (a) same sentences through the wrapper: regenerate upstream's sentences with the same NumPy seed
    with open(proc_.shapes_dict_path, "rb") as f:
        shapes = pickle.load(f)

    def up_sentences(seed):
        np.random.seed(seed)
        ds = MultiDatasetSentences(sorted_dataset_names=["pbmc3k"], shapes_dict=shapes, args=ua, npzs_dir=ua.dir,
                                   dataset_to_protein_embeddings_path=proc_.pe_idx_path,
                                   datasets_to_chroms_path=proc_.chroms_path, datasets_to_starts_path=proc_.starts_path)
        return [(bt[0].long(), bt[1]) for bt in DataLoader(ds, batch_size=25, shuffle=False, collate_fn=MultiDatasetSentenceCollator(ua), num_workers=0)]

    def through_wrapper(sents, pad_mode, amp=False):
        m.pad_mode = pad_mode
        out = []
        for ids, mask in sents:
            out.append(m.forward({"gene_ids": ids.to(dev), "padding_mask": (mask == 0).to(dev)}, amp=amp)["cell_emb"].cpu().numpy())
        m.pad_mode = "masked"
        return np.concatenate(out)

    s0 = up_sentences(0)
    Ea = through_wrapper(s0, "upstream")
    F["same_sentences_pad_upstream_max_abs_diff"] = float(np.abs(Ea - Eup).max())
    F["same_sentences_pad_upstream_min_cos"] = float(rowcos(Ea, Eup).min())
    check("4a_wrapper_forward_reproduces_upstream_on_upstream_sentences", F["same_sentences_pad_upstream_max_abs_diff"] < 1e-3,
          f"(max abs diff {F['same_sentences_pad_upstream_max_abs_diff']:.2e}, min cos {F['same_sentences_pad_upstream_min_cos']:.7f})")
    if args.debug_cpu:
        print(json.dumps(F, indent=1))
        sys.exit(0)
    Em = through_wrapper(s0, "masked")
    c = rowcos(Em, Eup)
    F["same_sentences_pad_masked_cos"] = {"mean": float(c.mean()), "min": float(c.min())}
    c = rowcos(through_wrapper(s0, "masked", amp=True), Em)
    F["amp_vs_fp32_cos"] = {"mean": float(c.mean()), "min": float(c.min())}
    # upstream's layout satisfies the wrapper's layout assumptions
    ids0, mask0 = s0[0]
    okl = True
    for r in range(ids0.shape[0]):
        t = ids0[r][mask0[r] > 0].numpy()
        opens = np.nonzero(t >= A.CHROM_TOKEN_OFFSET)[0]
        closes = np.nonzero(t == A.CHROM_TOKEN_RIGHT_IDX)[0]
        okl &= t[0] == A.CLS_TOKEN_IDX and len(opens) == len(closes) and len(t) == 1 + 1024 + 2 * len(opens)
        for o, cl in zip(opens, closes):
            g = t[o + 1:cl]
            okl &= bool((m._tok_chrom[g] == t[o] - A.CHROM_TOKEN_OFFSET).all() and (np.diff(m._tok_start[g]) >= 0).all())
    check("4c_upstream_sentence_layout_matches_wrapper_layout", bool(okl))
    # (c) end to end with the wrapper's own sampling vs upstream; resampling noise as the yardstick
    E1 = through_wrapper(up_sentences(1), "upstream")
    c_noise = rowcos(E1, Eup)
    cells = [int(np.where(raw.obs_names == o)[0][0]) for o in up_ad.obs_names]
    Xu = sp.csr_matrix(up_ad.X)
    r_w = m.extract(Xu, ugenes, batch_size=25, amp=False)
    c_w = rowcos(r_w["cell_emb"], Eup)
    r_w2 = m.extract(X[cells], genes, batch_size=25, amp=True)  # unfiltered genes, amp: what the pipeline does
    c_w2 = rowcos(r_w2["cell_emb"], Eup)
    F["cos_upstream_seed0_vs_upstream_seed1"] = {"mean": float(c_noise.mean()), "p05": float(np.quantile(c_noise, 0.05))}
    F["cos_wrapper_vs_upstream_same_genes"] = {"mean": float(c_w.mean()), "p05": float(np.quantile(c_w, 0.05))}
    F["cos_wrapper_pipeline_settings_vs_upstream"] = {"mean": float(c_w2.mean()), "p05": float(np.quantile(c_w2, 0.05))}
    lab_u = labels[cells]
    F["knn_acc_upstream"] = knn_acc(Eup, lab_u)
    F["knn_acc_wrapper_same_cells"] = knn_acc(r_w2["cell_emb"], lab_u)
    F["silhouette_upstream"] = float(silhouette_score(Eup, lab_u, metric="cosine"))
    F["silhouette_wrapper_same_cells"] = float(silhouette_score(r_w2["cell_emb"], lab_u, metric="cosine"))
    check("4d_wrapper_end_to_end_within_resampling_noise_of_upstream",
          F["cos_wrapper_vs_upstream_same_genes"]["mean"] > F["cos_upstream_seed0_vs_upstream_seed1"]["mean"] - 0.01,
          f"(wrapper-vs-upstream cos {F['cos_wrapper_vs_upstream_same_genes']['mean']:.4f}; upstream reseeded {F['cos_upstream_seed0_vs_upstream_seed1']['mean']:.4f})")
    R["fidelity"] = F
    print("fidelity:", json.dumps(F, indent=1), flush=True)
    os.chdir(cwd)
    del proc_
    torch.cuda.empty_cache() if dev == "cuda" else None

# ---------------- (5) biology + (6) throughput ----------------
bio_layers = sorted({0, m.n_layers // 4, m.n_layers // 2, 3 * m.n_layers // 4, m.n_layers - 1})


def bench(Xb, name, **kw):
    if dev == "cuda":
        torch.cuda.synchronize(); torch.cuda.reset_peak_memory_stats()
    t = time.time()
    r = m.extract(Xb, genes, **kw)
    if dev == "cuda":
        torch.cuda.synchronize()
    dt = time.time() - t
    mem = torch.cuda.max_memory_allocated() / 2**30 if dev == "cuda" else float("nan")
    print(f"  {name}: {Xb.shape[0] / dt:.1f} cells/s, peak GPU mem {mem:.2f} GiB, mean tokens/cell {r['n_tokens'].mean():.0f}", flush=True)
    R.setdefault("throughput", {})[name] = {"cells_per_s": Xb.shape[0] / dt, "peak_gib": mem, "mean_tokens": float(r["n_tokens"].mean())}
    return r


_ = m.extract(X[:64], genes, layers=bio_layers, batch_size=args.bs, amp=True)
res = bench(X, f"pbmc3k_amp_bs{args.bs}", layers=bio_layers, batch_size=args.bs, pool="both", amp=True)
if not args.skip_bench:
    bench(X[:256], f"amp_bs{2 * args.bs}", layers=bio_layers, batch_size=2 * args.bs, pool="both", amp=True)
    bench(X[:256], f"amp_bs{4 * args.bs}", layers=bio_layers, batch_size=4 * args.bs, pool="both", amp=True)
    r32 = bench(X[:256], f"fp32_bs{args.bs}", layers=bio_layers, batch_size=args.bs, pool="both")
    R["amp_cos"] = float(rowcos(r32["cell_emb"], res["cell_emb"][:256]).mean())
    print(f"  fp32 vs amp cell_emb cosine: {R['amp_cos']:.6f}")
    # steering cost per (direction, alpha) forward with the prefix cache, as stage 4 runs it
    bb = m.tokenize(X[:2 * args.bs], genes, seed=0)
    v = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
    for kk in sorted({m.n_layers // 8, m.n_layers // 2, m.n_layers - 1 - m.n_layers // 8}):
        m.forward(bb, steer={kk: add_vector(v, 1.0)}, return_expr=False, amp=True)
        torch.cuda.synchronize() if dev == "cuda" else None
        t = time.time()
        for al in range(6):
            m.forward(bb, steer={kk: add_vector(v, float(al))}, return_expr=False, amp=True)
        torch.cuda.synchronize() if dev == "cuda" else None
        cps = 6 * bb["gene_ids"].shape[0] / (time.time() - t)
        print(f"  steered forward at layer {kk} (prefix cache, amp, bs {2 * args.bs}): {cps:.0f} cell-forwards/s", flush=True)
        R["throughput"][f"steer_L{kk}_cell_forwards_per_s"] = cps

print("cell-type structure on pbmc3k (louvain labels of pbmc3k_processed, 8 types):")
ad = raw.copy()
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)
sc.pp.highly_variable_genes(ad, n_top_genes=2000)
adh = ad[:, ad.var.highly_variable].copy()
sc.pp.scale(adh, max_value=10); sc.tl.pca(adh, n_comps=50)
bio = {"baseline_pca50_hvg2000": {"knn_acc": knn_acc(adh.obsm["X_pca"], labels),
                                  "silhouette_cos": float(silhouette_score(adh.obsm["X_pca"], labels, metric="cosine"))},
       "cell_emb": {"knn_acc": knn_acc(res["cell_emb"], labels),
                    "silhouette_cos": float(silhouette_score(res["cell_emb"], labels, metric="cosine"))}}
for l in bio_layers:
    for pool in ("cls", "mean"):
        Ebio = res[f"acts_{pool}"][l]
        bio[f"layer{l}_{pool}"] = {"knn_acc": knn_acc(Ebio, labels), "silhouette_cos": float(silhouette_score(Ebio, labels, metric="cosine"))}
for kk, vv in bio.items():
    print(f"  {kk:26s} kNN(15) 5-fold acc {vv['knn_acc']:.3f}  silhouette(cos) {vv['silhouette_cos']:.3f}")
R["biology"] = bio
check("5_cell_emb_knn_acc>0.85", bio["cell_emb"]["knn_acc"] > 0.85, f"({bio['cell_emb']['knn_acc']:.3f}; scGPT 0.938 / silhouette 0.379)")
# sentence statistics (design point d)
bt = m.tokenize(X[:256], genes, seed=0)
ln = (~bt["padding_mask"]).sum(1).cpu().numpy()
gm = (~bt["padding_mask"] & ~bt["special_mask"]).cpu().numpy()
ids_ = bt["gene_ids"].cpu().numpy()
R["sentence"] = {"len_min": int(ln.min()), "len_median": float(np.median(ln)), "len_max": int(ln.max()),
                 "gene_tokens_per_cell": sorted(set(gm.sum(1).tolist())),
                 "distinct_genes_median": float(np.median([len(set(ids_[i][gm[i]])) for i in range(len(ids_))]))}
print("sentence stats:", R["sentence"])

R["failed"] = FAIL
if args.out:
    with open(args.out, "w") as f:
        json.dump(R, f, indent=1)
print("FAILED CHECKS:", FAIL if FAIL else "none")
print("VERIFY_DONE", "FAIL" if FAIL else "PASS")
sys.exit(1 if FAIL else 0)
