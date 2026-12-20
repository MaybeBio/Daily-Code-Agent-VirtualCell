"""ChIP-seq reference, step A1 (CPU, light): TF -> target-gene sets from ChIP-Atlas "Target Genes" tables.

Input (downloaded with curl into data/raw/chipseq/, untrusted, read with pandas only):
  <TF>.1.tsv                       https://chip-atlas.dbcls.jp/data/hg38/target/<TF>.1.tsv
                                   rows = genes; `<TF>|Average` + one column per experiment `<SRX>|<cell type>` =
                                   MACS2 binding score (-10 log10 Q of the peaks within TSS +/- 1 kb); last column STRING
  experimentList_hg38_TFs.tsv      columns 1-6 of https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab
                                   restricted to genome hg38, track class "TFs and others"
Per TF: experiments of cell-type class "Blood" if >= --min_exp of them, otherwise all experiments (recorded);
score = mean binding score over the selected experiments; universe = genes of the ChIP-Atlas table that are in the
primary dataset's gene list (tcell_activation.h5ad var_names); target set = top --top genes by score, requiring
binding (score > 0) in >= --min_exp selected experiments; if that leaves < --top genes the requirement is relaxed
stepwise (to >= 2, then >= 1) and the value used is recorded (this only affects NFATC1, 4 blood experiments).
Writes data/genesets/chipseq_targets.json, chipseq_targets_meta.json and results/chipseq/{set_overlap.csv,
set_pairwise_jaccard.csv}.   Run:  python -I scripts/13_chipseq_build.py
"""
import argparse
import json
import os

import h5py
import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--raw", default="data/raw/chipseq")
p.add_argument("--top", type=int, default=300)
p.add_argument("--min_exp", type=int, default=3)
p.add_argument("--dist_kb", type=int, default=1)
p.add_argument("--ct_regex", default=None, help="secondary variant: among Blood experiments keep only cell types matching this regex "
               "(e.g. primary T cells); TFs with < --min_exp such experiments are dropped")
p.add_argument("--tag", default="", help="suffix of the output files (variant name)")
a = p.parse_args()

GROUPS = dict(
    activation=["RELA", "NFKB1", "JUN", "FOS", "JUNB", "BATF", "NFATC1", "NFATC2", "MYC", "STAT5A", "STAT5B", "IRF4"],
    resting=["FOXO1", "KLF2", "TCF7", "LEF1"],
    control=["CTCF", "REST", "GATA1", "HNF4A"])
# pre-specified comparison sets (CollecTRI regulon(s), Hallmark set)
COMPARE = dict(RELA=(["RELA", "NFKB"], "HALLMARK_TNFA_SIGNALING_VIA_NFKB"), NFKB1=(["NFKB1", "NFKB"], "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
               JUN=(["JUN", "AP1"], "HALLMARK_TNFA_SIGNALING_VIA_NFKB"), FOS=(["FOS", "AP1"], "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
               JUNB=(["JUNB", "AP1"], "HALLMARK_TNFA_SIGNALING_VIA_NFKB"), BATF=(["BATF"], None),
               NFATC1=(["NFATC1"], None), NFATC2=(["NFATC2"], None), MYC=(["MYC"], "HALLMARK_MYC_TARGETS_V1"),
               STAT5A=(["STAT5A"], "HALLMARK_IL2_STAT5_SIGNALING"), STAT5B=(["STAT5B"], "HALLMARK_IL2_STAT5_SIGNALING"),
               IRF4=(["IRF4"], None), FOXO1=(["FOXO1"], None), KLF2=(["KLF2"], None), TCF7=(["TCF7"], None),
               LEF1=(["LEF1"], None), CTCF=(["CTCF"], None), REST=(["REST"], None), GATA1=(["GATA1"], "HALLMARK_HEME_METABOLISM"),
               HNF4A=(["HNF4A"], None))

with h5py.File("data/processed/tcell_activation.h5ad", "r") as f:
    idx = f["var"].attrs["_index"]
    universe = set(x.decode() if isinstance(x, bytes) else str(x) for x in f["var"][idx][:])
print("gene universe (primary dataset var_names):", len(universe))

ex = pd.read_csv(f"{a.raw}/experimentList_hg38_TFs.tsv", sep="\t", header=None, quoting=3,
                 names=["srx", "genome", "track_class", "antigen", "ct_class", "cell_type"]).drop_duplicates("srx").set_index("srx")
hall = {}
for line in open("data/genesets/h.all.symbols.gmt"):
    f = line.rstrip("\n").split("\t")
    hall[f[0]] = set(g for g in f[2:] if g)
net = pd.read_parquet("data/genesets/collectri_human.parquet")
reg_all = {k: set(g["target"]) for k, g in net.groupby("source")}
reg_pos = {k: set(g.loc[g.weight > 0, "target"]) for k, g in net.groupby("source")}


def jac(x, y):
    return len(x & y) / max(len(x | y), 1)


sets, meta, ovl = {}, {}, []
for grp, tfs in GROUPS.items():
    for tf in tfs:
        fn = f"{a.raw}/{tf}.{a.dist_kb}.tsv"
        if not os.path.exists(fn):
            meta[tf] = dict(group=grp, available=False, note="no ChIP-Atlas hg38 target table (HTTP 404; no experiments listed)")
            print(tf, "NOT AVAILABLE")
            continue
        t = pd.read_csv(fn, sep="\t", index_col=0, quoting=3)
        ecols = [c for c in t.columns if "|" in c and not c.endswith("|Average")]
        srx = [c.split("|")[0] for c in ecols]
        cls = ex["ct_class"].reindex(srx).fillna("unknown").values
        blood = [c for c, k in zip(ecols, cls) if k == "Blood"]
        use, scope = (blood, "Blood") if len(blood) >= a.min_exp else (ecols, "all cell-type classes")
        if a.ct_regex:
            import re
            use, scope = [c for c in blood if re.search(a.ct_regex, c.split("|", 1)[1])], f"Blood, cell type ~ /{a.ct_regex}/"
            if len(use) < a.min_exp:
                print(tf, "dropped in this variant:", len(use), "matching experiments")
                continue
        M = t[use].apply(pd.to_numeric, errors="coerce").fillna(0.0)
        M = M[M.index.isin(universe)]
        M = M[~M.index.duplicated()]
        score, nb = M.mean(1), (M > 0).sum(1)
        need = min(a.min_exp, len(use))
        cand = score[(nb >= need) & (score > 0)].sort_values(ascending=False, kind="stable")
        while len(cand) < a.top and need > 1:  # too few experiments for the >= min_exp rule: relax it (recorded in meta)
            need -= 1
            cand = score[(nb >= need) & (score > 0)].sort_values(ascending=False, kind="stable")
        top = cand.head(a.top)
        sets[tf] = list(top.index)
        cts = pd.Series([c.split("|", 1)[1] for c in use]).value_counts()
        meta[tf] = dict(group=grp, available=True, source=f"ChIP-Atlas hg38 target genes, TSS +/- {a.dist_kb} kb",
                        n_experiments_total=len(ecols), n_experiments_blood=len(blood), n_experiments_used=len(use),
                        scope=scope, cell_types_used=cts.to_dict(), cell_type_classes_all=pd.Series(cls).value_counts().to_dict(),
                        n_genes_in_table=int(t.shape[0]), n_genes_in_universe=int(M.shape[0]),
                        n_candidates=int(len(cand)), min_experiments_bound=int(need), n_targets=len(top),
                        score_threshold=float(top.min()) if len(top) else None, score_max=float(top.max()) if len(top) else None,
                        median_frac_experiments_bound=float((nb[top.index] / len(use)).median()) if len(top) else None)
        S = set(top.index)
        regs, hk = COMPARE[tf]
        row = dict(tf=tf, group=grp, n_exp_used=len(use), scope=scope, n_targets=len(S))
        ra = set().union(*[reg_all.get(r, set()) for r in regs]) & universe
        rp = set().union(*[reg_pos.get(r, set()) for r in regs]) & universe
        row.update(collectri_regulons="+".join(r for r in regs if r in reg_all), collectri_n=len(ra), collectri_overlap=len(S & ra),
                   collectri_jaccard=jac(S, ra), collectri_pos_n=len(rp), collectri_pos_jaccard=jac(S, rp),
                   collectri_frac_of_chip=len(S & ra) / max(len(S), 1))
        if hk:
            H = hall[hk] & universe
            row.update(hallmark=hk, hallmark_n=len(H), hallmark_overlap=len(S & H), hallmark_jaccard=jac(S, H))
        # most-overlapping Hallmark set (post hoc, for information)
        bj = max(hall, key=lambda k: jac(S, hall[k] & universe))
        row.update(best_hallmark=bj, best_hallmark_jaccard=jac(S, hall[bj] & universe), best_hallmark_overlap=len(S & hall[bj]))
        ovl.append(row)
        print(f"{tf:7s} {grp:10s} exp total {len(ecols):4d} blood {len(blood):4d} used {len(use):4d} ({scope}) targets {len(top)} "
              f"thr {meta[tf]['score_threshold']:.0f}  J(CollecTRI)={row['collectri_jaccard']:.3f} "
              f"J({hk})={row.get('hallmark_jaccard', float('nan')):.3f}  top: {','.join(sets[tf][:8])}")

os.makedirs("results/chipseq", exist_ok=True)
sfx = f"_{a.tag}" if a.tag else ""
json.dump(sets, open(f"data/genesets/chipseq_targets{sfx}.json", "w"), indent=0)
json.dump(dict(params=vars(a), groups=GROUPS, n_universe=len(universe), tfs=meta), open(f"data/genesets/chipseq_targets{sfx}_meta.json", "w"), indent=1)
pd.DataFrame(ovl).to_csv(f"results/chipseq/set_overlap{sfx}.csv", index=False)
names = list(sets)
J = pd.DataFrame([[jac(set(sets[x]), set(sets[y])) for y in names] for x in names], index=names, columns=names)
J.to_csv(f"results/chipseq/set_pairwise_jaccard{sfx}.csv")
pd.set_option("display.width", 250)
print(J.round(2).to_string())
off = J.values[~np.eye(len(names), dtype=bool)]
print("pairwise Jaccard between ChIP sets: median %.3f max %.3f" % (np.median(off), off.max()))
