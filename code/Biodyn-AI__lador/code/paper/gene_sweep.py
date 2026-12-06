"""Two experiments the gene-level comparison was missing.

A. LAYER SWEEP ON A GENE TASK. Every published gene-level number in this project reads each model
   at the layer that maximised CELL-TYPE accuracy on the immune dataset, frozen and reused. Nobody
   ever swept layers on a gene task. A gene vector is the hidden state at that gene's own token
   position averaged over cells, which is not a cell vector, so the optimum need not coincide.
   Every model is swept, not just ours, and the layer is chosen LEAVE-ONE-TASK-OUT so no model gets
   a free best-of-N.

B. TOKEN CAP. Our tokenizer keeps a cell's top 512 genes; scGPT keeps 1,200 and Geneformer 2,048.
   Our gene vectors are therefore averaged over fewer observations. The model has no positional
   embedding and is order-invariant, so it accepts a longer sequence without retraining. Does
   raising the cap help?

Selection uses a cheap probe (128 components, 5-fold logistic). The chosen layer is then scored with
the project's own evaluate_with_controls, so the reported number is on the same ruler as the
registered run.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "4")
import argparse, json, pickle, sys, time
import numpy as np
import scipy.sparse as sp
import torch

sys.path.insert(0, "/workspace")
sys.path.insert(0, "/workspace/gen1")
import embedders as E
from run_eval import load
from finetune_lib import evaluate, evaluate_with_controls, gene_expression_features

DEV = "cuda"
LAB = "/workspace/gf_labels/example_input_files/gene_classification"
TASKS = [
    ("dosage_sensitivity", LAB + "/dosage_sensitive_tfs/dosage_sensitivity_TFs.pickle"),
    ("bivalent_genomewide", LAB + "/bivalent_promoters/bivalent_vs_lys4_only_genomewide.pickle"),
    ("n1_network", LAB + "/notch1_network/n1_network.pickle"),
    ("n1_target", LAB + "/notch1_network/n1_target.pickle"),
]
BIG = [t[0] for t in TASKS]


def log(*a):
    print(*a, flush=True)


def ens2sym():
    d = pickle.load(open("/workspace/models/gf30m/geneformer/gene_dictionaries_30m/"
                         "gene_name_id_dict_gc30M.pkl", "rb"))
    inv = {}
    for sym, ens in d.items():
        inv.setdefault(ens, sym)
    return inv


@torch.no_grad()
def all_layer_states(M, G, V, mask):
    """Every layer's hidden states in one forward, for whichever family M belongs to.

    Index 0 is the input embedding before any block; index L is the output of block L. Geneformer is
    a HuggingFace encoder and already returns hidden_states; scGPT and our models are hand-rolled
    block lists, so the loop is written out.
    """
    pad = ~mask
    if hasattr(M, "net") and hasattr(M.net, "encoder"):             # Geneformer (HF BertModel)
        with torch.autocast("cuda", torch.bfloat16):
            out = M.net(input_ids=G, attention_mask=mask.long(), output_hidden_states=True)
        return list(out.hidden_states)
    if hasattr(M, "net") and hasattr(M.net, "blocks"):              # ScratchSCGPT (ours)
        with torch.autocast("cuda", torch.bfloat16):
            x = M.net.gene_emb(G) + M.net.val_emb(V)
            hs = [x]
            for blk in M.net.blocks:
                x = blk(x, pad)
                hs.append(x)
        return hs
    if hasattr(M, "blocks"):                                        # scGPT
        with torch.autocast("cuda", torch.bfloat16):
            x = M.emb(G) + M.val(V.float().unsqueeze(-1)) if hasattr(M, "emb") else None
            if x is None:
                hs = []
                for L in range(len(M.blocks) + 1):
                    hs.append(M._fwd(G, V, mask, upto=L))
                return hs
        return hs
    raise RuntimeError("no layer access for %s" % getattr(M, "name", M))


@torch.no_grad()
def gene_embeddings_all_layers(M, counts, var_names, max_cells, bs=16, maxlen=None):
    """Gene vectors at EVERY layer in one forward pass.

    Same scatter-add as finetune_lib.gene_embeddings, but the accumulator carries a layer axis.
    Returns (symbols, Z of shape (n_layer+1, n_gene, d), n_cells_per_gene).
    Layer 0 is the embedding table before any block, layer L is after block L.
    """
    n = min(max_cells, counts.shape[0])
    rng = np.random.default_rng(0)
    rows = np.sort(rng.choice(counts.shape[0], n, replace=False))
    X = counts[rows]
    cols, ids = M.gene_map(var_names)
    uniq = np.unique(ids)
    vid2pos = np.full(int(uniq.max()) + 1, -1, np.int64)
    vid2pos[uniq] = np.arange(len(uniq))
    vid2pos_t = torch.from_numpy(vid2pos).to(DEV)
    sums = None
    cnts = torch.zeros(len(uniq), dtype=torch.float32, device=DEV)
    tok_rng = np.random.default_rng(0)
    t0 = time.time()
    for i in range(0, n, bs):
        G, V, mask = M.tokens_for_hidden(X[i:i + bs], cols, ids, tok_rng)
        hs = all_layer_states(M, G, V, mask)
        d = hs[0].shape[-1]
        if sums is None:
            sums = torch.zeros(len(hs), len(uniq), d, dtype=torch.float32, device=DEV)
        flat_g = G.reshape(-1)
        keep = mask.reshape(-1) & (flat_g < len(vid2pos_t)) & (flat_g >= 0)
        pos = vid2pos_t[flat_g[keep].clamp(min=0)]
        ok = pos >= 0
        pos = pos[ok]
        for Li, h in enumerate(hs):
            hh = h.reshape(-1, d).float()[keep][ok]
            sums[Li].index_add_(0, pos, hh)
        cnts.index_add_(0, pos, torch.ones(len(pos), device=DEV))
        if i % (bs * 50) == 0:
            log("    cells %d/%d  (%.1f min)" % (i, n, (time.time() - t0) / 60))
    c = cnts.cpu().numpy()
    Z = (sums / cnts.clamp(min=1).view(1, -1, 1)).cpu().numpy()
    good = c >= 25
    sym = np.empty(len(uniq), dtype=object)
    for col, vid in zip(cols, ids):
        sym[vid2pos[vid]] = str(var_names[col])
    log("  gene vectors: %d genes seen in >=25 of %d cells, %d layers" % (good.sum(), n, Z.shape[0]))
    return sym[good], Z[:, good], c[good]


def fast_auroc(Z, y, seed=0, ncomp=128):
    """Cheap selector. Reduce first: a full 2048-feature fit takes minutes and we run thousands,
    while the RANKING across layers is what selection needs."""
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    Zs = StandardScaler().fit_transform(Z)
    k = min(ncomp, Zs.shape[1], Zs.shape[0] - 1)
    Zp = PCA(n_components=k, random_state=seed).fit_transform(Zs)
    r = evaluate(Zp, y, kind="linear", seed=seed, log=lambda *a: None)
    return (r or {}).get("auroc", float("nan"))


def build_tasks(common, e2s):
    out = {}
    for tname, path in TASKS:
        d = pickle.load(open(path, "rb"))
        classes = list(d)
        g2y = {}
        for ci, c in enumerate(classes):
            for ens in d[c]:
                s = e2s.get(str(ens).split(".")[0])
                if s and s in common:
                    g2y[s] = ci
        genes = sorted(g2y)
        y = np.array([g2y[g] for g in genes])
        if min(int((y == 0).sum()), int((y == 1).sum())) < 10:
            continue
        out[tname] = (genes, y)
        log("  %-22s %d genes (%d/%d)" % (tname, len(genes), (y == 0).sum(), (y == 1).sum()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="/workspace/data/lung.h5ad")
    ap.add_argument("--cells", type=int, default=8000)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mode", default="layers", choices=["layers", "cap"])
    ap.add_argument("--caps", default="512,1024,2048")
    args = ap.parse_args()
    t0 = time.time()
    X, ycell, bcell, var = load(args.data, args.cells)
    log("data %s  %d cells x %d genes" % (args.data, X.shape[0], X.shape[1]))

    if args.mode == "layers":
        MODELS = [
            ("gen1_314M", lambda: E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt", "gen1_314M")),
            ("gen2_1p13B", lambda: E.Scratch("/workspace/gen2/scratch_bilinear_1p13B.pt", "gen2_1p13B")),
            ("gen1_RANDOM", lambda: E.Scratch("/workspace/gen1/scratch_bilinear_314M.pt",
                                              "gen1_RANDOM", random_init=True)),
            ("scgpt", lambda: E.ScGPT()),
            ("geneformer", lambda: E.Geneformer()),
        ]
        variants = [(nm, mk, None) for nm, mk in MODELS]
    else:
        caps = [int(c) for c in args.caps.split(",")]
        variants = []
        for cap in caps:
            variants.append((f"gen1_314M_cap{cap}",
                             lambda p="/workspace/gen1/scratch_bilinear_314M.pt", c=cap:
                             E.Scratch(p, f"gen1_314M_cap{c}"), cap))
            variants.append((f"gen2_1p13B_cap{cap}",
                             lambda p="/workspace/gen2/scratch_bilinear_1p13B.pt", c=cap:
                             E.Scratch(p, f"gen2_1p13B_cap{c}"), cap))

    embs = {}
    for nm, mk, cap in variants:
        t = time.time()
        M = mk()
        if cap is not None:
            M.maxlen = cap
            import scale_lib as SL
            SL.MAXLEN = cap                      # tokenize() reads the module constant
            log("  [%s] token cap set to %d" % (nm, cap))
        try:
            sym, Z, c = gene_embeddings_all_layers(M, X, var, args.cells, maxlen=cap)
        except Exception as e:
            log("  [%s] FAILED: %r" % (nm, e))
            del M; torch.cuda.empty_cache(); continue
        embs[nm] = (sym, Z)
        log("  %-18s %d genes x %d layers x %d dims  (%.1f min)"
            % (nm, len(sym), Z.shape[0], Z.shape[2], (time.time() - t) / 60))
        del M
        torch.cuda.empty_cache()

    sym_b, F_b = gene_expression_features(X, var, args.cells)
    embs["expr_baseline"] = (sym_b, F_b[None])

    common = None
    for nm, (s, _) in embs.items():
        ss = set(map(str, s))
        common = ss if common is None else (common & ss)
    log("\ngenes covered by ALL arms: %d" % len(common))
    idx = {nm: {str(g): i for i, g in enumerate(s)} for nm, (s, _) in embs.items()}

    tasks = build_tasks(common, ens2sym())
    grid = {}
    for nm, (s, Z) in embs.items():
        nL = Z.shape[0]
        grid[nm] = {}
        for tname, (genes, y) in tasks.items():
            rows = np.array([idx[nm][g] for g in genes])
            aur = []
            for Li in range(nL):
                aur.append(float(fast_auroc(Z[Li][rows], y)))
            grid[nm][tname] = aur
            log("  %-20s %-22s best L%d = %.4f  (cell-chosen-layer value at the end)"
                % (nm, tname, int(np.nanargmax(aur)), float(np.nanmax(aur))))
        json.dump({"grid": grid, "n_common": len(common),
                   "tasks": {k: len(v[0]) for k, v in tasks.items()}},
                  open(args.out, "w"), indent=1)

    # honest selection: choose the layer on the OTHER tasks, report on the held-out one
    report = {}
    for nm in grid:
        nL = len(grid[nm][list(tasks)[0]])
        per = {}
        for tname in tasks:
            others = [t for t in tasks if t != tname]
            mean_other = np.nanmean([grid[nm][t] for t in others], axis=0)
            Lsel = int(np.nanargmax(mean_other))
            per[tname] = {"layer_selected_on_other_tasks": Lsel,
                          "auroc_fast": float(grid[nm][tname][Lsel])}
        report[nm] = {"n_layers": nL, "leave_one_task_out": per,
                      "loto_mean_auroc": float(np.mean([v["auroc_fast"] for v in per.values()]))}
        log("  %-20s LOTO mean fast-AUROC %.4f" % (nm, report[nm]["loto_mean_auroc"]))

    # the reported number: the project's own head at each layer choice, so it is on the
    # registered ruler rather than on the fast selector used for selection
    CELL = {"gen1_314M": 10, "gen2_1p13B": 4, "gen1_RANDOM": 10, "scgpt": 6,
            "geneformer": 12, "expr_baseline": 0}
    full = {}
    for nm, (s_, Z) in embs.items():
        full[nm] = {}
        for tname, (genes, y) in tasks.items():
            rows = np.array([idx[nm][g] for g in genes])
            picks = {"cell_chosen": min(CELL.get(nm, 0), Z.shape[0] - 1),
                     "gene_chosen": report[nm]["leave_one_task_out"][tname]["layer_selected_on_other_tasks"]}
            full[nm][tname] = {}
            for how, Li in picks.items():
                r = evaluate_with_controls(Z[Li][rows], y, kind="linear", log=lambda *a: None)
                full[nm][tname][how] = {"layer": int(Li),
                                        "auroc": (r or {}).get("auroc"),
                                        "auroc_sd": (r or {}).get("auroc_sd"),
                                        "shuffled_auroc": (r or {}).get("shuffled_auroc")}
            a = full[nm][tname]["cell_chosen"]["auroc"]; b = full[nm][tname]["gene_chosen"]["auroc"]
            log("  FULL %-14s %-22s cell L%-2d %.4f  ->  gene L%-2d %.4f  (%+.4f)"
                % (nm, tname, full[nm][tname]["cell_chosen"]["layer"], a or float("nan"),
                   full[nm][tname]["gene_chosen"]["layer"], b or float("nan"),
                   (b - a) if (a and b) else float("nan")))
    for nm in full:
        for how in ("cell_chosen", "gene_chosen"):
            v = [full[nm][t][how]["auroc"] for t in tasks if full[nm][t][how]["auroc"]]
            log("  FULL MEAN %-14s %-12s %.4f" % (nm, how, float(np.mean(v)) if v else float("nan")))

    json.dump({"grid": grid, "report": report, "full": full, "n_common": len(common),
               "tasks": {k: len(v[0]) for k, v in tasks.items()},
               "dataset": args.data, "n_cells": int(X.shape[0]), "mode": args.mode},
              open(args.out, "w"), indent=1)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))


if __name__ == "__main__":
    main()
