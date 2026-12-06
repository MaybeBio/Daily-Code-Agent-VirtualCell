"""
Stage 19 -- is an L1000 knockdown signature usable as a stand-in Perturb-seq profile?

LINCS L1000 covers 12 of the 31 challenge targets that nothing else measures,
but it is shRNA, not CRISPRi; a bead-array of 978 landmark genes with the rest
inferred; and other cell lines. One number decides whether to use it: on the
targets measured by BOTH L1000 and the K562 gwps screen, how well does the
L1000 consensus signature correlate with the Perturb-seq profile?

Uses GSE70138 (Phase 2) Level 5 MODZ signatures; landmark genes only, since
inferred genes are a model's output, not a measurement.

Run: python -m src.stage19_l1000_check
"""
import gzip, json
from pathlib import Path
import h5py, numpy as np, pandas as pd

RAW = Path("data/raw/lincs"); PROC = Path("data/proc"); REPORTS = Path("reports")


def main():
    sig = pd.read_csv(RAW / "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz", sep="\t", low_memory=False)
    gi = pd.read_csv(RAW / "GSE70138_gene_info.txt.gz", sep="\t")
    kd = sig[sig.pert_type.isin(["trt_sh", "trt_sh.cgs", "trt_xpr"])]
    print(f"Phase 2: {len(sig)} signatures, {len(kd)} knockdown, {kd.pert_iname.nunique()} genes, "
          f"lines: {kd.cell_id.value_counts().head(6).to_dict()}")
    g = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    gperts, ggenes, GL = g["perts"].astype(str), g["genes"].astype(str), g["logfc"].astype(np.float64)
    targets = set(pd.read_csv("data/raw/pert_counts.csv")["target_gene"].astype(str))
    shared_t = sorted(set(kd.pert_iname.astype(str)) & set(gperts))
    print(f"knockdown targets shared with gwps: {len(shared_t)}; of the 300 challenge targets in Phase 2 knockdowns: "
          f"{len(set(kd.pert_iname.astype(str)) & targets)}")
    lm = gi[gi.pr_is_lm == 1] if "pr_is_lm" in gi.columns else gi
    lm_ids = set(lm.pr_gene_id.astype(str)); id2sym = dict(zip(gi.pr_gene_id.astype(str), gi.pr_gene_symbol.astype(str)))
    import gzip as gz, shutil, os
    gctx_gz = RAW / "GSE70138_Level5.gctx.gz"; gctx = RAW / "GSE70138_Level5.gctx"
    if not gctx.exists():
        with gz.open(gctx_gz, "rb") as fi, open(gctx, "wb") as fo:
            shutil.copyfileobj(fi, fo, 1 << 24)
    with h5py.File(gctx, "r") as h:
        rid = h["0/META/ROW/id"][:].astype(str); cid = h["0/META/COL/id"][:].astype(str)
        rows = np.where(np.isin(rid, list(lm_ids)))[0]
        syms = np.array([id2sym.get(r, r) for r in rid[rows]])
        cpos = {c: i for i, c in enumerate(cid)}
        gpos = {p: i for i, p in enumerate(gperts)}; ggpos = {s: i for i, s in enumerate(ggenes)}
        common_genes = [s for s in syms if s in ggpos]
        li = np.array([i for i, s in enumerate(syms) if s in ggpos]); gj = np.array([ggpos[s] for s in common_genes])
        print(f"landmark genes: {len(rows)}, of which in the gwps readout: {len(common_genes)}")
        M = h["0/DATA/0/matrix"]
        out = []
        for t in shared_t:
            sids = [s for s in kd[kd.pert_iname == t].sig_id.astype(str) if s in cpos]
            if not sids: continue
            cols = sorted(cpos[s] for s in sids)
            block = np.stack([M[c, :][rows] for c in cols]).mean(0)      # consensus over lines/signatures
            r = np.corrcoef(block[li], GL[gpos[t], gj])[0, 1]
            out.append({"target": t, "n_sigs": len(cols), "r": r})
    df = pd.DataFrame(out)
    null = []
    rng = np.random.default_rng(0)
    for _ in range(200):
        a, b = rng.choice(len(df), 2, replace=False)
        null.append(np.corrcoef(GL[gpos[df.target[a]], gj], GL[gpos[df.target[b]], gj])[0, 1])
    res = {"targets_compared": int(len(df)), "median_r": round(float(df.r.median()), 4),
           "frac_r_above_0.2": round(float((df.r > 0.2).mean()), 3),
           "null_median_r_unrelated_gwps_pairs": round(float(np.median(null)), 4)}
    print(json.dumps(res, indent=1)); df.to_csv(REPORTS / "stage19_l1000_check.csv", index=False)
    json.dump(res, open(REPORTS / "stage19_l1000_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()
