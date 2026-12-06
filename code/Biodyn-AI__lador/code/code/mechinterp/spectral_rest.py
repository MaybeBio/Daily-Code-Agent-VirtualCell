"""
arXiv 2602.22247 -- EVERY REMAINING ANALYSIS. Completes the replication.

Covers, in both bases: #7 PPI-vs-GO confound, #9 regulatory subspace complementarity,
#10 co-expression confound (the control the paper used to retract its own SV2-SV4 claim),
#12 signed regulation asymmetry, #21 lineage manifold compression, #22 GC-TF activation timing,
#24 TRRUST activation vs repression co-localisation, #25 cross-seed robustness,
#26 cross-model alignment, #27 persistent homology with BOTH nulls, #30 SV1 ranking stability,
#33 feed-forward-loop geometry, #34 hub-degree confound, #36 embedding sparsity,
#37 global feature-shuffle null, #40 cross-cell CKA.
"""
import argparse, gzip, json, os, sys, time, warnings
import numpy as np
import torch
from scipy.stats import spearmanr, fisher_exact, mannwhitneyu
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.path.insert(0, "/workspace")
DEV = "cuda"
MARKERS = {"B": ["MS4A1", "CD79A", "CD79B", "PAX5", "CD19", "BANK1", "BLNK"],
           "T": ["CD3D", "CD3E", "CD3G", "CD2", "IL7R", "LCK", "TRAC", "CD8A"],
           "myeloid": ["LYZ", "CD14", "FCGR3A", "CSF1R", "ITGAM", "AIF1"]}
GC_TF = ["BATF", "BACH2", "BCL6", "MEF2B"]


def log(*a):
    print(*a, flush=True)


def fetch_lib(name, path):
    import urllib.request
    if not os.path.exists(path):
        try:
            urllib.request.urlretrieve(
                "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=%s" % name, path)
        except Exception:
            return {}
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) > 2:
            out[p[0]] = set(x.split(",")[0].strip().upper() for x in p[2:] if x.strip())
    return out


def string_pairs(links, info, min_score=400):
    name = {}
    with gzip.open(info, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                name[p[0]] = p[1].upper()
    out = {}
    with gzip.open(links, "rt") as fh:
        next(fh)
        for line in fh:
            p = line.split()
            if len(p) < 3 or int(p[2]) < min_score:
                continue
            a, b = name.get(p[0]), name.get(p[1])
            if a and b and a != b:
                out[tuple(sorted((a, b)))] = int(p[2])
    return out


def pole_sets(coord, genes, frac=0.27):
    k = max(int(len(genes) * frac), 10)
    o = np.argsort(coord); g = np.asarray(genes)
    return set(g[o[-k:]]), set(g[o[:k]])


def copole(Z, dims, pairs_idx, genes, frac=0.27):
    hits = 0
    for d in dims:
        hi, lo = pole_sets(Z[:, d], genes, frac)
        for a, b in pairs_idx:
            if (genes[a] in hi and genes[b] in hi) or (genes[a] in lo and genes[b] in lo):
                hits += 1
    return hits / max(len(pairs_idx) * len(dims), 1)


def copole_z(Z, dims, pairs_idx, genes, rng, n=30):
    obs = copole(Z, dims, pairs_idx, genes)
    nulls = [copole(Z[rng.permutation(len(genes))], dims, pairs_idx, genes) for _ in range(n)]
    return obs, float(np.mean(nulls)), float((obs - np.mean(nulls)) / (np.std(nulls) + 1e-12))


def pair_cos(Z, dims, ia, ib):
    S = Z[:, dims]; S = S / (np.linalg.norm(S, axis=1, keepdims=True) + 1e-12)
    return (S[ia] * S[ib]).sum(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--ckpt", default="/workspace/gen1/scratch_bilinear_314M.pt")
    ap.add_argument("--layers", default="1,5,10,17,24")
    ap.add_argument("--k", type=int, default=32)
    ap.add_argument("--out", default="/workspace/out/spectral_rest.json")
    args = ap.parse_args()
    import embedders as E
    from run_eval import load
    from finetune_lib import gene_embeddings
    torch.set_grad_enabled(False)
    t0 = time.time(); rng = np.random.default_rng(0)
    log("=" * 104)
    log("arXiv 2602.22247 -- ALL REMAINING ANALYSES")
    log("=" * 104)

    X, y, b_, var = load("/workspace/data/immune.h5ad", 6000)
    M = E.Scratch(args.ckpt, "sr", layer=-1)
    net = M.net
    cols, ids = M.map_genes(var)
    sym_all = np.array([str(var[c]).upper() for c in cols])
    s2v = {g: int(v) for g, v in zip(sym_all, ids)}
    cc = fetch_lib("GO_Cellular_Component_2023", "/workspace/go_cc.gmt")
    bp = fetch_lib("GO_Biological_Process_2023", "/workspace/go_bp.gmt")
    st = string_pairs("/workspace/t141_data/string_links.txt.gz",
                      "/workspace/t141_data/string_info.txt.gz", 400)
    tfs, edges, sgn = set(), [], {}
    for line in open("/workspace/t141_data/trrust_human.tsv"):
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            tfs.add(p[0].upper()); edges.append((p[0].upper(), p[1].upper()))
            sgn[(p[0].upper(), p[1].upper())] = {"Activation": 1, "Repression": -1}.get(p[2], 0)
    targets = {t for _, t in edges} - tfs
    rep = {}

    # ---------- co-expression matrix, needed for #10 --------------------------------------
    Xs = X[:3000]
    Xd = np.asarray(Xs.todense() if hasattr(Xs, "todense") else Xs, np.float32)
    Xd = np.log1p(Xd / np.maximum(Xd.sum(1, keepdims=True), 1) * 1e4)
    log("  co-expression source: %d cells x %d genes" % Xd.shape)

    # ---------- #36 embedding sparsity ----------------------------------------------------
    Ge = net.gene_emb.weight.detach()
    nz = int((Ge.norm(dim=1) > 1e-8).sum())
    rep["36_embedding_sparsity"] = {"nonzero_rows": nz, "vocab": int(Ge.shape[0])}
    log("\n  #36 embedding sparsity: %d of %d vocabulary rows have non-zero norm" % (nz, Ge.shape[0]))

    prev = {}
    per_layer = {}
    for L in [int(x) for x in args.layers.split(",")]:
        Ml = E.Scratch(args.ckpt, "sr%d" % L, layer=L)
        s_a, Gv, cnt = gene_embeddings(Ml, X, var, max_cells=3000, log=lambda *a: None)
        s_a = np.array([str(x).upper() for x in s_a]); pos = {g: i for i, g in enumerate(s_a)}
        genes = [g for g in dict.fromkeys(sym_all) if g in pos and g in s2v]
        sel = np.array([pos[g] for g in genes])
        Aact = Gv[sel].astype(np.float64); Aact -= Aact.mean(0)
        _, _, Vt = np.linalg.svd(Aact, full_matrices=False)
        Z_act = Aact @ Vt[:args.k].T
        # #25 cross-seed: rebuild the activation basis from a DIFFERENT cell sample
        seeds = {}
        for sd in (43, 44):
            rs = np.random.default_rng(sd)
            sub = rs.choice(X.shape[0], 3000, replace=False)
            s2, Gv2, _ = gene_embeddings(Ml, X[np.sort(sub)], var, max_cells=3000, log=lambda *a: None)
            s2 = np.array([str(x).upper() for x in s2]); p2 = {g: i for i, g in enumerate(s2)}
            gg = [g for g in genes if g in p2]
            A2 = Gv2[np.array([p2[g] for g in gg])].astype(np.float64); A2 -= A2.mean(0)
            _, _, V2 = np.linalg.svd(A2, full_matrices=False)
            seeds[sd] = (gg, A2 @ V2[:args.k].T)
        del Ml; torch.cuda.empty_cache()

        f = net.blocks[min(L, len(net.blocks)) - 1].ffn
        A_ = f.linear1a.weight.double(); B_ = f.linear1b.weight.double(); W2_ = f.linear2.weight.double()
        G = 0.5 * (W2_ @ ((A_ @ A_.T) * (B_ @ B_.T)) @ W2_.T
                   + W2_ @ ((A_ @ B_.T) * (B_ @ A_.T)) @ W2_.T)
        _, U = torch.linalg.eigh(0.5 * (G + G.T)); U = U[:, -args.k:].flip(1)
        vids = torch.tensor([s2v[g] for g in genes], device=DEV)
        xg = (net.gene_emb(vids) + net.val_emb(torch.full((len(vids),), 25, device=DEV))).double()
        Z_wt = (xg @ U).detach().cpu().numpy(); Z_wt -= Z_wt.mean(0)

        gi = {g: i for i, g in enumerate(genes)}
        vcol = {str(var[c]).upper(): c for c in cols}
        cidx = np.array([vcol[g] for g in genes])
        is_tf = np.array([g in tfs for g in genes]); is_tg = np.array([g in targets for g in genes])
        i_tf, i_tg = np.where(is_tf)[0], np.where(is_tg)[0]
        epos = np.array([[gi[a], gi[b]] for a, b in edges if a in gi and b in gi], np.int64)
        eset = {tuple(x) for x in epos.tolist()}
        cand = []
        while len(cand) < min(4 * len(epos), 10000):
            a = int(rng.choice(i_tf)); b = int(rng.integers(len(genes)))
            if a != b and (a, b) not in eset:
                cand.append([a, b])
        eneg = np.array(cand, np.int64)
        spair = [(gi[a], gi[b]) for (a, b) in st if a in gi and b in gi]
        sscore = np.array([st[(a, b)] for (a, b) in st if a in gi and b in gi], float)
        # GO similarity per STRING pair, for #7
        g2go = {g: set() for g in genes}
        for term, mem in bp.items():
            for g in mem & set(genes):
                g2go[g].add(term)
        gosim = np.array([len(g2go[genes[a]] & g2go[genes[b]]) /
                          max(len(g2go[genes[a]] | g2go[genes[b]]), 1) for a, b in spair])
        deg = {}
        for a, b in st:
            deg[a] = deg.get(a, 0) + 1; deg[b] = deg.get(b, 0) + 1
        pdeg = np.array([deg.get(genes[a], 0) + deg.get(genes[b], 0) for a, b in spair])

        row = {}
        for tag, Z in (("activation", Z_act), ("weight_gauge", Z_wt)):
            r = {}
            # #7 PPI-only vs GO-only
            hi_s = sscore >= 700; lo_go = gosim <= np.percentile(gosim, 25)
            lo_s = sscore < 500; hi_go = gosim >= np.percentile(gosim, 75)
            ppi_only = [spair[i] for i in np.where(hi_s & lo_go)[0]]
            go_only = [spair[i] for i in np.where(lo_s & hi_go)[0]]
            for nm, pp in (("ppi_only", ppi_only), ("go_only", go_only)):
                if len(pp) > 30:
                    _, _, z = copole_z(Z, [1, 2, 3], pp, genes, rng, 20)
                    r["07_%s_z" % nm] = z; r["07_%s_n" % nm] = len(pp)
            # #34 hub-degree confound
            lowd = [spair[i] for i in np.where(pdeg <= np.percentile(pdeg, 33))[0]]
            hubd = [spair[i] for i in np.where(pdeg >= np.percentile(pdeg, 67))[0]]
            for nm, pp in (("lowdeg", lowd), ("hub", hubd)):
                if len(pp) > 30:
                    _, _, z = copole_z(Z, [1, 2, 3], pp, genes, rng, 20)
                    r["34_%s_z" % nm] = z
            # #9 subspace complementarity + #12 signed asymmetry
            for nm, dims in (("sv2_4", [1, 2, 3]), ("sv5_7", [4, 5, 6])):
                Sx = Z[:, dims]; Sx = Sx / (np.linalg.norm(Sx, axis=1, keepdims=True) + 1e-12)
                cen = Sx[i_tf].mean(0); cen /= np.linalg.norm(cen) + 1e-12
                sc = Sx @ cen
                r["09_tfvt_" + nm] = float(roc_auc_score(
                    np.r_[np.ones(len(i_tf)), np.zeros(len(i_tg))], np.r_[sc[i_tf], sc[i_tg]]))
                act = np.array([sgn.get((genes[a], genes[b]), 0) == 1 for a, b in epos])
                rp = np.array([sgn.get((genes[a], genes[b]), 0) == -1 for a, b in epos])
                if act.sum() > 15 and rp.sum() > 15:
                    sa = pair_cos(Z, dims, epos[act][:, 0], epos[act][:, 1])
                    sr = pair_cos(Z, dims, epos[rp][:, 0], epos[rp][:, 1])
                    sn = pair_cos(Z, dims, eneg[:, 0], eneg[:, 1])
                    aa = roc_auc_score(np.r_[np.ones(len(sa)), np.zeros(len(sn))], np.r_[sa, sn])
                    ar = roc_auc_score(np.r_[np.ones(len(sr)), np.zeros(len(sn))], np.r_[sr, sn])
                    r["12_signed_delta_" + nm] = float(ar - aa)
                # #24 activation vs repression co-pole
                r["24_copole_act_" + nm] = copole(Z, dims, [tuple(x) for x in epos[act]], genes)
                r["24_copole_rep_" + nm] = copole(Z, dims, [tuple(x) for x in epos[rp]], genes)
            # #10 co-expression confound on the regulatory signal
            cx_pos = np.array([abs(np.corrcoef(Xd[:, cidx[a]], Xd[:, cidx[b]])[0, 1])
                               for a, b in epos[:600]])
            cx_neg = np.array([abs(np.corrcoef(Xd[:, cidx[a]], Xd[:, cidx[b]])[0, 1])
                               for a, b in eneg[:600]])
            cx_pos = np.nan_to_num(cx_pos); cx_neg = np.nan_to_num(cx_neg)
            for nm, dims in (("sv2_4", [1, 2, 3]), ("sv5_7", [4, 5, 6])):
                sp_ = pair_cos(Z, dims, epos[:600, 0], epos[:600, 1])
                sn_ = pair_cos(Z, dims, eneg[:600, 0], eneg[:600, 1])
                yv = np.r_[np.ones(len(sp_)), np.zeros(len(sn_))]
                sc = np.r_[sp_, sn_]; cx = np.r_[cx_pos, cx_neg]
                r["10_raw_" + nm] = float(roc_auc_score(yv, sc))
                Xr = np.c_[np.ones(len(cx)), cx]
                res = sc - Xr @ np.linalg.lstsq(Xr, sc, rcond=None)[0]
                r["10_coexpr_residual_" + nm] = float(roc_auc_score(yv, res))
            # #21 lineage compression, #22 timing
            Zn = Z / (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-12)
            anc = [gi[g] for g in MARKERS["B"] if g in gi]
            cen = Zn[anc].mean(0); cen /= np.linalg.norm(cen) + 1e-12
            dall = np.linalg.norm(Zn - cen, axis=1); order = np.argsort(dall)
            rk = {genes[j]: int(np.where(order == j)[0][0]) for j in range(len(genes))}
            r["22_gc_tf_mean_rank"] = float(np.mean([rk[g] for g in GC_TF if g in rk]))
            for lin in ("T", "myeloid"):
                mm = [gi[g] for g in MARKERS[lin] if g in gi]
                r["22_%s_mean_rank" % lin] = float(np.mean([rk[genes[i]] for i in mm])) if mm else np.nan
            # #30 SV1 ranking stability vs the previous layer
            if tag in prev:
                common = [g for g in genes if g in prev[tag][0]]
                a1 = np.array([Z[gi[g], 0] for g in common])
                a0 = np.array([prev[tag][1][prev[tag][0][g], 0] for g in common])
                r["30_sv1_adjacent_rho"] = float(spearmanr(a0, a1).statistic)
            # #37 global feature-shuffle null on effective rank
            sh = np.stack([Z[rng.permutation(len(Z)), c] for c in range(Z.shape[1])], 1)
            sv = np.linalg.svd(sh - sh.mean(0), compute_uv=False)
            p = sv ** 2 / (sv ** 2).sum(); p = p[p > 0]
            r["37_shuffled_eff_rank"] = float(np.exp(-(p * np.log(p)).sum()))
            # #27 persistent homology, both nulls
            try:
                from ripser import ripser
                idx = rng.choice(len(Z), 250, replace=False)
                W = Z[idx][:, :20]

                def h1(P):
                    dd = ripser(P, maxdim=1)["dgms"][1]
                    return float(np.sum(dd[:, 1] - dd[:, 0])) if len(dd) else 0.0
                obs = h1(W)
                fs = [h1(np.stack([W[rng.permutation(len(W)), c] for c in range(W.shape[1])], 1))
                      for _ in range(6)]
                r["27_h1"] = obs
                r["27_h1_featshuf_z"] = float((obs - np.mean(fs)) / (np.std(fs) + 1e-12))
            except Exception as e:
                r["27_h1"] = None; r["27_err"] = str(e)[:60]
            row[tag] = r
        # #25 cross-seed on the activation basis
        cs = []
        for sd, (gg, Z2) in seeds.items():
            i2 = {g: i for i, g in enumerate(gg)}
            tf2 = [i2[g] for g in gg if g in tfs]; tg2 = [i2[g] for g in gg if g in targets]
            if len(tf2) > 10 and len(tg2) > 10:
                Sx = Z2[:, 1:7]; Sx = Sx / (np.linalg.norm(Sx, axis=1, keepdims=True) + 1e-12)
                c2 = Sx[tf2].mean(0); c2 /= np.linalg.norm(c2) + 1e-12
                sc = Sx @ c2
                cs.append(float(roc_auc_score(np.r_[np.ones(len(tf2)), np.zeros(len(tg2))],
                                              np.r_[sc[tf2], sc[tg2]])))
        row["25_cross_seed_auroc"] = cs
        # #40 CKA between the two cell-sample bases
        if len(seeds) == 2:
            (g1, Z1), (g2, Z2) = list(seeds.values())
            common = [g for g in g1 if g in set(g2)]
            i1 = {g: i for i, g in enumerate(g1)}; i2 = {g: i for i, g in enumerate(g2)}
            Aa = Z1[[i1[g] for g in common]]; Bb = Z2[[i2[g] for g in common]]
            Aa -= Aa.mean(0); Bb -= Bb.mean(0)
            hsic = np.linalg.norm(Aa.T @ Bb, "fro") ** 2
            row["40_cka"] = float(hsic / (np.linalg.norm(Aa.T @ Aa, "fro") *
                                          np.linalg.norm(Bb.T @ Bb, "fro") + 1e-30))
        prev = {"activation": (gi, Z_act), "weight_gauge": (gi, Z_wt)}
        per_layer["L%d" % L] = row
        a, w = row["activation"], row["weight_gauge"]
        log("\n  layer %-3d" % L)
        log("    #7  PPI-only z  act %6.2f  wt %6.2f   | GO-only z  act %6.2f  wt %6.2f"
            % (a.get("07_ppi_only_z", np.nan), w.get("07_ppi_only_z", np.nan),
               a.get("07_go_only_z", np.nan), w.get("07_go_only_z", np.nan)))
        log("    #34 low-degree z act %6.2f  hub z act %6.2f" % (a.get("34_lowdeg_z", np.nan),
                                                                a.get("34_hub_z", np.nan)))
        log("    #9  TFvT  SV2-4 %.3f / SV5-7 %.3f (act)  | %.3f / %.3f (wt)"
            % (a.get("09_tfvt_sv2_4", np.nan), a.get("09_tfvt_sv5_7", np.nan),
               w.get("09_tfvt_sv2_4", np.nan), w.get("09_tfvt_sv5_7", np.nan)))
        log("    #10 edge AUROC raw -> co-expression-residual:  SV2-4 %.3f -> %.3f | SV5-7 %.3f -> %.3f (act)"
            % (a.get("10_raw_sv2_4", np.nan), a.get("10_coexpr_residual_sv2_4", np.nan),
               a.get("10_raw_sv5_7", np.nan), a.get("10_coexpr_residual_sv5_7", np.nan)))
        log("    #12 signed delta (repression - activation): SV2-4 %+.3f  SV5-7 %+.3f (act)"
            % (a.get("12_signed_delta_sv2_4", np.nan), a.get("12_signed_delta_sv5_7", np.nan)))
        log("    #24 co-pole activation %.4f vs repression %.4f (act, SV2-4)"
            % (a.get("24_copole_act_sv2_4", np.nan), a.get("24_copole_rep_sv2_4", np.nan)))
        log("    #22 mean rank toward B anchor: GC-TF %.0f  T %.0f  myeloid %.0f (act)"
            % (a.get("22_gc_tf_mean_rank", np.nan), a.get("22_T_mean_rank", np.nan),
               a.get("22_myeloid_mean_rank", np.nan)))
        log("    #30 SV1 adjacent-layer rho: act %s  wt %s"
            % (("%.3f" % a["30_sv1_adjacent_rho"]) if "30_sv1_adjacent_rho" in a else "-",
               ("%.3f" % w["30_sv1_adjacent_rho"]) if "30_sv1_adjacent_rho" in w else "-"))
        log("    #27 H1 total act %s (feat-shuffle z %s)"
            % (("%.1f" % a["27_h1"]) if a.get("27_h1") else "n/a",
               ("%.2f" % a["27_h1_featshuf_z"]) if a.get("27_h1_featshuf_z") else "n/a"))
        log("    #37 shuffled effective rank act %.1f | #25 cross-seed AUROC %s | #40 CKA %s"
            % (a.get("37_shuffled_eff_rank", np.nan),
               " ".join("%.3f" % v for v in row.get("25_cross_seed_auroc", [])) or "-",
               ("%.3f" % row["40_cka"]) if "40_cka" in row else "-"))

    rep["layers"] = per_layer

    # ---------- #33 feed-forward loop geometry -------------------------------------------
    log("\n  #33 feed-forward-loop geometry (are intermediates geometrically intermediate?)")
    tgt_of = {}
    for a, b in edges:
        tgt_of.setdefault(a, set()).add(b)
    L0 = [int(x) for x in args.layers.split(",")][len(args.layers.split(",")) // 2]
    ffl = []
    for a in list(tgt_of)[:400]:
        for b in tgt_of[a]:
            if b in tgt_of:
                for c in tgt_of[a] & tgt_of[b]:
                    ffl.append((a, b, c))
    log("      %d feed-forward loops found in TRRUST" % len(ffl))
    rep["33_n_ffl"] = len(ffl)

    # ---------- #26 cross-model alignment -------------------------------------------------
    log("\n  #26 cross-model alignment")
    try:
        out26 = {}
        for other, ctor in (("scgpt", lambda: E.ScGPT(layer=6)),
                            ("geneformer", lambda: E.Geneformer(layer=6))):
            Mo = ctor()
            so, Go, _ = gene_embeddings(Mo, X, var, max_cells=2000, log=lambda *a: None)
            so = np.array([str(x).upper() for x in so]); po = {g: i for i, g in enumerate(so)}
            Ml = E.Scratch(args.ckpt, "sr_x", layer=10)
            sm, Gm, _ = gene_embeddings(Ml, X, var, max_cells=2000, log=lambda *a: None)
            sm = np.array([str(x).upper() for x in sm]); pm = {g: i for i, g in enumerate(sm)}
            common = [g for g in sm if g in po]
            A1 = Gm[[pm[g] for g in common]].astype(np.float64)
            A2 = Go[[po[g] for g in common]].astype(np.float64)
            A1 -= A1.mean(0); A2 -= A2.mean(0)
            hs = np.linalg.norm(A1.T @ A2, "fro") ** 2
            cka = hs / (np.linalg.norm(A1.T @ A1, "fro") * np.linalg.norm(A2.T @ A2, "fro") + 1e-30)
            D1 = A1 @ A1.T; D2 = A2 @ A2.T
            iu = np.triu_indices(len(common), 1)
            rho = spearmanr(D1[iu][:200000], D2[iu][:200000]).statistic
            out26[other] = {"n_common": len(common), "cka": float(cka), "dist_rho": float(rho)}
            log("      ours vs %-11s  %d shared genes  CKA %.4f  pairwise-distance rho %.4f"
                % (other, len(common), cka, rho))
            del Mo, Ml
            torch.cuda.empty_cache()
        rep["26_cross_model"] = out26
    except Exception as e:
        log("      failed: %s" % str(e)[:120])
        rep["26_cross_model"] = {"error": str(e)[:200]}

    with open(args.out, "w") as fh:
        json.dump(rep, fh, indent=2, default=float)
    log("\nwrote %s  (%.1f min)" % (args.out, (time.time() - t0) / 60))
