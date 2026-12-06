"""
T141 Phase 0 + Phase 1 -- build everything the geometry battery consumes.

Produces, for every (model, layer, tissue domain), a [n_genes, 20] PCA-reduced per-gene embedding
matrix on ONE SHARED GENE PANEL, plus the regulatory ground truth and per-domain co-expression.

The shared panel matters. This project has already had a verdict flip twice because each model was
scored on its own gene coverage; the fix is to intersect first and score everyone on the same genes.
So the panel is the intersection of: genes seen in at least 25 cells in EVERY domain, genes in
EVERY model's vocabulary, and genes appearing in TRRUST.

A random-weights twin of our model is extracted alongside the trained one. Any geometry that shows
up equally in the twin is a property of the architecture, not of anything learned.
"""
import json, sys, time
import numpy as np

sys.path.insert(0, "/workspace")
from sklearn.decomposition import PCA  # noqa: E402

DOMAINS = ["immune", "lung", "pancreas"]
OURS = "/workspace/gen1/scratch_bilinear_314M.pt"
N_PC = 20
MAX_CELLS = 2000
MIN_CELLS_PER_GENE = 25


def log(*a):
    print(*a, flush=True)


def trrust_edges(path="/workspace/t141_data/trrust_human.tsv"):
    """(TF, target, sign) from TRRUST v2. sign: +1 activation, -1 repression, 0 unknown."""
    out = []
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 3:
            continue
        s = {"Activation": 1, "Repression": -1}.get(p[2], 0)
        out.append((p[0].upper(), p[1].upper(), s))
    return out


def build_models():
    import embedders as E
    m = []
    for L in (4, 10, 16, 24):
        m.append(("ours_314M", L, lambda L=L: E.Scratch(OURS, "o%d" % L, layer=L)))
    m.append(("ours_random", 10, lambda: E.Scratch(OURS, "orand", layer=10, random_init=True)))
    for L in (2, 6, 9, 12):
        m.append(("scgpt", L, lambda L=L: E.ScGPT(layer=L)))
    for L in (2, 6, 9, 12):
        m.append(("geneformer", L, lambda L=L: E.Geneformer(layer=L)))
    return m


if __name__ == "__main__":
    from run_eval import load
    from finetune_lib import gene_embeddings
    t0 = time.time()
    log("=" * 96)
    log("T141 Phase 0 -- per-gene embeddings per (model, layer, domain), one shared gene panel")
    log("=" * 96)

    edges = trrust_edges()
    trr_genes = {g for e in edges for g in e[:2]}
    log("  TRRUST: %d edges, %d distinct genes" % (len(edges), len(trr_genes)))

    data = {}
    for d in DOMAINS:
        X, y, b, var = load("/workspace/data/%s.h5ad" % d, 6000)
        data[d] = (X, var)

    # ---- pass 1: which genes does every model + every domain actually cover -------------
    specs = build_models()
    per_key = {}
    covered = None
    for name, L, mk in specs:
        M = mk()
        for d in DOMAINS:
            X, var = data[d]
            sym, Gv, cnt = gene_embeddings(M, X, var, max_cells=MAX_CELLS, log=lambda *a: None)
            keep = cnt >= MIN_CELLS_PER_GENE
            sym = np.array([s.upper() for s in np.asarray(sym)[keep]])
            per_key[(name, L, d)] = (sym, Gv[keep])
            covered = set(sym) if covered is None else (covered & set(sym))
            log("  %-12s L%-2d %-9s %5d genes (%d over the %d-cell floor)"
                % (name, L, d, len(sym), keep.sum(), MIN_CELLS_PER_GENE))
        del M
        import torch; torch.cuda.empty_cache()

    panel = sorted(covered & trr_genes)
    log("\n  shared panel: %d genes  (in every model, every domain, and TRRUST)" % len(panel))
    if len(panel) < 120:
        log("  WARNING: panel is small, the battery will be underpowered")
    pidx = {g: i for i, g in enumerate(panel)}

    # ---- PCA-reduce each matrix onto the panel ------------------------------------------
    out = {}
    for (name, L, d), (sym, Gv) in per_key.items():
        s2i = {s: i for i, s in enumerate(sym)}
        rows = np.array([s2i[g] for g in panel])
        Efull = Gv[rows].astype(np.float64)
        n_pc = min(N_PC, Efull.shape[0], Efull.shape[1])
        Ep = PCA(n_components=n_pc, random_state=0).fit_transform(Efull)
        out["E__%s__%d__%s" % (name, L, d)] = Ep.astype(np.float32)
        out["Efull__%s__%d__%s" % (name, L, d)] = Efull.astype(np.float32)

    # ---- co-expression per domain, from RAW COUNTS, never from a model -------------------
    for d in DOMAINS:
        X, var = data[d]
        vn = np.array([str(v).upper() for v in var])
        col = {v: i for i, v in enumerate(vn)}
        take = np.array([col[g] for g in panel if g in col])
        have = np.array([g in col for g in panel])
        Xs = np.asarray(X[:, take].todense() if hasattr(X, "todense") else X[:, take], np.float64)
        Xs = np.log1p(Xs / np.maximum(Xs.sum(1, keepdims=True), 1) * 1e4)
        C = np.corrcoef(Xs.T)
        C = np.nan_to_num(C)
        full = np.zeros((len(panel), len(panel)))
        ii = np.where(have)[0]
        full[np.ix_(ii, ii)] = np.abs(C)
        np.fill_diagonal(full, 0.0)
        out["coexpr__%s" % d] = full.astype(np.float32)
        # gene abundance, needed as a confound baseline
        ab = np.zeros(len(panel)); ab[ii] = Xs.mean(0)
        out["abundance__%s" % d] = ab.astype(np.float32)
        log("  %-9s co-expression built on %d/%d panel genes" % (d, have.sum(), len(panel)))

    # ---- regulatory ground truth restricted to the panel --------------------------------
    pos, sign = [], []
    for a, b_, s in edges:
        if a in pidx and b_ in pidx and a != b_:
            pos.append((pidx[a], pidx[b_])); sign.append(s)
    pos = np.array(pos, np.int32); sign = np.array(sign, np.int8)
    _, uq = np.unique(pos[:, 0] * len(panel) + pos[:, 1], return_index=True)
    pos, sign = pos[uq], sign[uq]
    is_tf = np.zeros(len(panel), bool)
    is_tf[np.unique(pos[:, 0])] = True
    motif = np.zeros((len(panel), len(panel)), np.int8)
    motif[pos[:, 0], pos[:, 1]] = sign
    log("\n  regulatory edges inside the panel: %d  (%d distinct TFs, %d distinct targets)"
        % (len(pos), len(np.unique(pos[:, 0])), len(np.unique(pos[:, 1]))))
    log("  sign split: %d activation, %d repression, %d unknown"
        % (int((sign == 1).sum()), int((sign == -1).sum()), int((sign == 0).sum())))

    out["panel"] = np.array(panel, dtype=object)
    out["pos_edges"] = pos
    out["pos_sign"] = sign
    out["is_tf"] = is_tf
    out["motif"] = motif
    np.savez_compressed("/workspace/out/t141_inputs.npz", **out)
    log("\nwrote /workspace/out/t141_inputs.npz  (%.1f min)" % ((time.time() - t0) / 60))
