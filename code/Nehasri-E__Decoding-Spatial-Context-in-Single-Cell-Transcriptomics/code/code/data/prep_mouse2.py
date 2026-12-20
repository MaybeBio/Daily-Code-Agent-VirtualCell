"""Second, independent mouse (Zhuang-ABCA-3) for the two-mouse replication.

Picks the ABCA-3 sections whose cell-class mix is closest (JS divergence) to each of the 3 ABCA-4 sections,
one distinct section per ABCA-4 section, and packages them exactly like prep_merfish.py
(raw counts, class/subclass/supertype labels, x/y in micrometres).

Usage: python data/prep_mouse2.py --raw ABCA-3-raw.h5ad --meta ABCA-3-meta.csv --ref data/merfish_Zhuang-ABCA-4.h5ad --out data/merfish_Zhuang-ABCA-3_matched.h5ad
"""
import argparse
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp

ap = argparse.ArgumentParser()
ap.add_argument("--raw", required=True); ap.add_argument("--meta", required=True)
ap.add_argument("--ref", required=True); ap.add_argument("--out", required=True)
args = ap.parse_args()

meta = pd.read_csv(args.meta, index_col="cell_label", dtype={"cell_label": str},
                   usecols=["cell_label", "brain_section_label", "class", "subclass", "supertype", "x", "y", "high_quality_transfer"])
meta = meta.dropna(subset=["class", "x", "y"])
ref = ad.read_h5ad(args.ref, backed="r")
classes = sorted(set(meta["class"]) | set(ref.obs["class"].astype(str)))


def mix(lab):
    v = pd.Series(lab).value_counts().reindex(classes, fill_value=0).to_numpy(float)
    return v / v.sum()


def js(p, q):
    m = (p + q) / 2
    f = lambda a, b: np.sum(np.where(a > 0, a * np.log2(np.where(a > 0, a, 1) / np.where(b > 0, b, 1)), 0))
    return 0.5 * f(p, m) + 0.5 * f(q, m)


ref_secs = sorted(ref.obs["section"].astype(str).unique())
cand = meta.groupby("brain_section_label")["class"].apply(list)
cand = cand[cand.apply(len) >= 20000]                      # skip small edge sections
chosen = []
for s in ref_secs:
    p = mix(ref.obs["class"].astype(str)[ref.obs["section"].astype(str) == s])
    d = {c: js(p, mix(l)) for c, l in cand.items() if c not in chosen}
    best = min(d, key=d.get); chosen.append(best)
    print(f"ABCA-4 {s} -> ABCA-3 {best}: class-mix JS {d[best]:.3f}, {len(cand[best])} cells")

meta = meta[meta["brain_section_label"].isin(chosen)]
expr = ad.read_h5ad(args.raw, backed="r")
names = pd.Index(expr.obs_names.astype(str))
pos = names.get_indexer(meta.index)
meta = meta[pos >= 0]; pos = np.sort(pos[pos >= 0])
a = expr[pos].to_memory()
a.obs_names = a.obs_names.astype(str)
m = meta.loc[a.obs_names]
a.X = sp.csr_matrix(a.X, dtype=np.float32)
a.var["gene_identifier"] = a.var_names.astype(str)
a.var_names = a.var["gene_symbol"].astype(str).to_numpy(); a.var_names_make_unique()
a.obs = pd.DataFrame({"section": m["brain_section_label"].astype("category"), "class": m["class"].astype("category"),
                      "subclass": m["subclass"].astype("category"), "supertype": m["supertype"].astype("category"),
                      "high_quality_transfer": m["high_quality_transfer"].astype(bool)}, index=a.obs_names)
a.obsm["spatial"] = m[["x", "y"]].to_numpy(float) * 1000.0
assert np.allclose(a.X.data, np.round(a.X.data)), "expected raw integer counts"
a.uns["matched_to"] = dict(zip(chosen, ref_secs))
a.write_h5ad(args.out, compression="gzip")
print("wrote", args.out, a.shape); print(a.obs.section.value_counts().to_string())
