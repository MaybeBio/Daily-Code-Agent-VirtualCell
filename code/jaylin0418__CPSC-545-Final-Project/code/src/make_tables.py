"""Tables of the report, written as LaTeX from the stored result tables (no data, embeddings or GPU needed).

Writes report/tables/<name>.tex (the tabular of each table, read by report.tex with \\input) and prints the bootstrap
interval extents quoted in the captions of Tables 1 and 3. With --check, nothing is written and the script fails if a
stored table file differs from what the results give.
"""
import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--check", action="store_true", help="compare with report/tables/ instead of writing")
args = p.parse_args()

MODELS = {"scgpt": ("scGPT", 12), "geneformer": ("Geneformer", 12), "uce33": ("UCE", 33)}
ROOTS = {"results": "Blood", "results_bmmc": "Bone marrow"}
TARGETS = [("celltype_l2", "macro_f1"), ("protein_resid", "pearson"), ("log_ncounts", "r2")]
SEEDS = ["_random", "_random_s1", "_random_s2"]


def num(v, d=3, sign=False):
    """.630, $-.068$, $+.132$; exact zero has no sign."""
    v = float(v) + 0.0  # no negative zero
    s = f"{v:{'+' if sign and v != 0 else ''}.{d}f}".replace("0.", ".", 1)
    return f"${s}$" if sign or s[0] == "-" else s


def tabular(cols, header, rows):
    return "\n".join([f"\\begin{{tabular}}{{{cols}}}", "\\toprule", *header, "\\midrule", *rows, "\\bottomrule",
                      "\\end{tabular}%", ""])  # % : no space after the table, as when it was typed into report.tex


def ceil3(x):
    return math.ceil(round(x * 1000, 6)) / 1000


def extent(v, b):
    return max(v - np.percentile(b, 2.5), np.percentile(b, 97.5) - v)


TABLES, CAPTION = {}, {}

# ---- Table 1: probe scores on the fixed split ----
pr = {r: pd.read_csv(f"{r}/probe_results.csv") for r in ROOTS}
val = {r: d.set_index(["rep", "task", "split", "metric"]).value for r, d in pr.items()}
score = lambda r, rep, t, m, s="test_ood": val[r][(rep, t, s, m)]
boot = lambda r, rep, t, m: np.load(f"{r}/boot/{rep}.npz")[f"{t}|test_ood|{m}"]
sb = {r: pd.read_csv(f"{r}/strong_baselines.csv").set_index(["rep", "probe", "metric"]) for r in ROOTS}
cells, ext = {}, {t: 0.0 for t, _ in TARGETS}  # (row, root, target) -> value; largest interval extent per target


def put(row, r, t, v, b=None):
    cells[(row, r, t)] = v
    if b is not None:
        ext[t] = max(ext[t], extent(v, b))


layers = {}
for r in ROOTS:
    for m, (lab, L) in MODELS.items():
        q = pr[r][(pr[r].model == m) & (pr[r].pooling == "mean")]
        for t, me in TARGETS:
            for row, l in [("layer 0", 0), ("last", L)]:
                put((m, row), r, t, score(r, f"{m}_mean_L{l}", t, me), boot(r, f"{m}_mean_L{l}", t, me))
            v = q[(q.task == t) & (q.metric == me)]
            best = v[v.split == "val"].set_index("layer").value.idxmax()  # layer chosen on validation cells
            layers[(m, r, t)] = best
            put((m, "best"), r, t, score(r, f"{m}_mean_L{best}", t, me), boot(r, f"{m}_mean_L{best}", t, me))
            put((m, "untrained"), r, t, np.mean([score(r, f"{m}{s}_mean_L{L}", t, me) for s in SEEDS]))
    for rep in ["pca50", "hvg2000", "scvi30", "scvi30_donor"]:
        for t, me in TARGETS:
            put(rep, r, t, score(r, f"base_{rep}", t, me), boot(r, f"base_{rep}", t, me))
    for (t, _), k in zip(TARGETS, ["celltype_f1", "protein_resid_r", "depth_r2"]):
        s = sb[r].loc[("pca768_all", "linear", k)]
        put("pca768", r, t, s.value)
        ext[t] = max(ext[t], s.value - s.ci_lo, s.ci_hi - s.value)
COLS = [(r, t) for r in ROOTS for t, _ in TARGETS]
top = {c: max(round(v, 3) for (row, r, t), v in cells.items() if (r, t) == c) for c in COLS}
fmt = lambda row: " & ".join(f"\\textbf{{{num(cells[(row, *c)])}}}" if round(cells[(row, *c)], 3) == top[c]
                             else num(cells[(row, *c)]) for c in COLS)
rows = []
for m, (lab, L) in MODELS.items():
    rows += [f"{lab} & layer 0 & {fmt((m, 'layer 0'))} \\\\", f" & last & {fmt((m, 'last'))} \\\\",
             f" & best & {fmt((m, 'best'))} \\\\[-2pt]", " & & " + " & ".join(f"({layers[(m, *c)]})" for c in COLS) + " \\\\",
             f" & untrained & {fmt((m, 'untrained'))} \\\\"]
rows.append("\\midrule")
for rep, lab in [("pca50", "PCA-50"), ("hvg2000", "HVG-2000"), ("scvi30", "scVI-30"), ("scvi30_donor", "scVI-30, donor as batch"),
                 ("pca768", "PCA-768, common genes")]:
    rows.append(f"\\multicolumn{{2}}{{l}}{{{lab}}} & {fmt(rep)} \\\\")
TABLES["probe_scores"] = tabular("llcccccc", [" & & \\multicolumn{3}{c}{Blood} & \\multicolumn{3}{c}{Bone marrow} \\\\",
                                      "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
                                      " & & F1 & $r$ & $R^2$ & F1 & $r$ & $R^2$ \\\\"], rows)
CAPTION["probe_scores"] = (f"Bootstrap 95\\% intervals extend at most {ceil3(ext['celltype_l2'])} (F1), {ceil3(ext['protein_resid'])} "
                   f"($r$) and {ceil3(ext['log_ncounts'])} ($R^2$) from the estimate.")

# ---- Table 2: leave-one-donor-out cross-validation ----
lt = pd.read_csv("results/lodo_layers_tests.csv").set_index(["model", "metric", "comparison"])
pl = pd.read_csv("results/lodo_protein_tests.csv")
pl = pl[pl.target == "resid_l2"].set_index(["model", "versus"])
rows = []
for m, (lab, L) in MODELS.items():
    c = [lt.loc[(m, "f1", "last layer - layer 0")], lt.loc[(m, "f1", "best layer - last layer")],
         lt.loc[(m, "f1", "last layer - PCA-50")], lt.loc[(m, "protein_resid_r", "best layer - last layer")],
         pl.loc[(m, "pca50")], pl.loc[(m, "pca768_all+rnacov")]]
    c = [(-x.mean_diff, -x.ci_hi, -x.ci_lo) if j in (1, 3) else (x.mean_diff, x.ci_lo, x.ci_hi) for j, x in enumerate(c)]  # last - best
    rows.append(f"{lab} & " + " & ".join(num(mu, sign=True) for mu, _, _ in c) + " \\\\[-1pt]")
    rows.append(" & " + " & ".join(f"$[{num(lo).strip('$')},{num(hi).strip('$')}]$" for _, lo, hi in c)
                + (" \\\\[3pt]" if m != "uce33" else " \\\\"))
TABLES["lodo"] = tabular("lcccccc", [" & \\multicolumn{3}{c}{Cell type F1} & \\multicolumn{3}{c}{Within-type protein $r$} \\\\",
                                     "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}",
                                     " & $-$ layer 0 & $-$ best & $-$ PCA-50 & $-$ best & $-$ PCA-50 & $-$ PCA-768+D \\\\"], rows)

# ---- Table 3: stronger references, linear and MLP probes ----
REPS3 = [("geneformer", "Geneformer, last layer", "768"), ("uce33", "UCE, last layer", "1280"), ("scgpt", "scGPT, last layer", "512"),
         None, ("pca50", "PCA-50 (2{,}000 HVGs)", "50"), ("hvg2000", "HVG-2000", "2000"), ("pca768_all", "PCA-768, common genes", "768"),
         ("pca768_all+D", "PCA-768+D", "770"), ("allgenes", "Common genes", "13k")]
rows, ext3 = [], {"celltype_f1": 0.0, "protein_resid_r": 0.0}
for x in REPS3:
    if x is None:
        rows.append("\\midrule")
        continue
    v = []
    for r in ROOTS:
        for k in ext3:
            for probe in ["linear", "mlp"]:
                s = sb[r].loc[(x[0], probe, k)]
                v.append(num(s.value))
                ext3[k] = max(ext3[k], s.value - s.ci_lo, s.ci_hi - s.value)
    rows.append(f"{x[1]} & {x[2]} & " + " & ".join(v) + " \\\\")
TABLES["strong_baselines"] = tabular("lrcccccccc", [" & & \\multicolumn{4}{c}{Blood} & \\multicolumn{4}{c}{Bone marrow} \\\\",
                                          "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}",
                                          " & & \\multicolumn{2}{c}{Cell type F1} & \\multicolumn{2}{c}{Protein $r$} & "
                                          "\\multicolumn{2}{c}{Cell type F1} & \\multicolumn{2}{c}{Protein $r$} \\\\",
                                          "Representation & Width & linear & MLP & linear & MLP & linear & MLP & linear & MLP \\\\"], rows)
CAPTION["strong_baselines"] = (f"Bootstrap 95\\% intervals extend at most {ceil3(ext3['celltype_f1'])} (F1) and "
                     f"{ceil3(ext3['protein_resid_r'])} ($r$) from the estimate.")

# ---- Table S1: fidelity of the re-implemented pipelines ----
fi = pd.read_csv("results/fidelity.csv").set_index("check")
uce = fi.loc[[c for c in fi.index if c.startswith("UCE")], "max_abs_diff"].max()
sg = fi.loc["scGPT forward: released TransformerModel._encode vs ours, same tokens (500 cells)", "max_abs_diff"]
mant, expo = f"{sg:.0e}".split("e")
cos = lambda k: f"{fi.loc[f'scGPT input pipeline: mean-pooled, {k}', 'mean_centred_cosine']:.3f}"
gf = fi.loc["Geneformer rank tokens vs released rank_genes (500 cells)", "exact_match_fraction"]
TABLES["fidelity"] = tabular(
    "@{}>{\\raggedright\\arraybackslash}p{8.6cm}>{\\raggedright\\arraybackslash}p{3.1cm}>{\\raggedright\\arraybackslash}p{5.2cm}@{}",
    ["Check & Inputs & Result \\\\"],
    [f"UCE forward pass, 4 and 33 blocks, against reference \\texttt{{model.py}} & 8 random token sequences & max.\\ abs.\\ difference {uce:g} \\\\",
     "Geneformer rank tokens against released \\texttt{rank\\_genes} & 500 cells & "
     + ("identical for all cells" if gf == 1 else f"identical for {100 * gf:.1f}\\% of cells") + " \\\\",
     f"scGPT forward pass against released \\texttt{{TransformerModel}} (v0.2.4) & 500 cells & max.\\ abs.\\ difference ${int(mant)}\\times10^{{{int(expo)}}}$ \\\\",
     f"scGPT input pipeline, ours against released order & 500 cells & mean centred cosine {cos('ours vs released order')} \\\\",
     f"scGPT input pipeline, two samplings in one order & 500 cells & mean centred cosine {cos('two samplings, our order')} and "
     f"{cos('two samplings, released order')} \\\\"])

# ---- Table S3: saturation layer per annotation level ----
h = pd.read_csv("results/hierarchy_saturation.csv").set_index(["model", "level"]).saturation_layer
TABLES["hierarchy"] = tabular("lcccc", ["Model & Blocks & 8 types & 31 types & 58 types \\\\"],
                              [f"{lab} & {L} & " + " & ".join(str(h[(m, lv)]) for lv in ["l1", "l2", "l3"]) + " \\\\"
                               for m, (lab, L) in MODELS.items()])

# ---- Table S4: attention knockout ----
ab = pd.read_csv("results/ablation_probes.csv")
ab = ab[ab.split == "test_ood"].set_index(["rep", "task", "metric"]).value
rows = []
for m, (lab, L) in MODELS.items():
    ks = [2, 4, 8] if L == 12 else [4, 11, 22]
    reps = [f"{m}_nocontext_mean_L{L}"] + [f"{m}_ctx{k}_mean_L{L}" for k in ks]
    f1 = [ab[(x, "celltype_l2", "macro_f1")] for x in reps] + [score("results", f"{m}_mean_L{L}", "celltype_l2", "macro_f1")]
    r = [ab[(x, "protein_resid", "pearson")] for x in reps] + [score("results", f"{m}_mean_L{L}", "protein_resid", "pearson")]
    rows += [f"{lab} & $K$ & " + " & ".join(str(k) for k in [0, *ks, L]) + " \\\\",
             " & F1 & " + " & ".join(num(v) for v in f1) + " \\\\", " & $r$ & " + " & ".join(num(v) for v in r) + " \\\\", "\\midrule"]
TABLES["knockout"] = tabular("llccccc", ["Model & & \\multicolumn{5}{c}{Blocks with attention} \\\\"], rows[:-1])

# ---- Table S5: reliability of the protein target (two antibody clones) ----
cr = pd.read_csv("results/protein_clone_reliability.csv").sort_values("clone_clone_r", ascending=False)
c5 = ["clone_clone_r", "pca50", "scgpt_last", "geneformer_last", "uce33_last"]
rows = [f"{x.protein} & " + " & ".join(num(x[c], 2) for c in c5) + " \\\\" for _, x in cr.iterrows()]
rows += ["\\midrule", "Mean & " + " & ".join(num(cr[c].mean(), 2) for c in c5) + " \\\\"]
TABLES["clone_reliability"] = tabular("lccccc", ["Protein & Clone--clone & PCA-50 & scGPT & Geneformer & UCE \\\\"], rows)

# ---- Table S6: calibrated early exit ----
ex = pd.read_csv("results/exit_risk_control.csv").set_index(["model", "eval_set"])
rows = []
for m, (lab, L) in MODELS.items():
    o, t = ex.loc[(m, "test_ood")], ex.loc[(m, "depth_010")]
    rows.append(f"{lab} & {o.tau:.3f} & {o.mean_exit_layer:.1f} & {L} & {num(o.accuracy)} & {num(o.accuracy_full_depth)} & "
                f"{100 * o.realised_risk:.1f}\\% & {100 * t.realised_risk:.1f}\\% \\\\")
TABLES["early_exit"] = tabular("lccccccc", [" & & \\multicolumn{2}{c}{Blocks run} & \\multicolumn{2}{c}{Accuracy} & "
                                      "\\multicolumn{2}{c}{Disagreement} \\\\",
                                      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}",
                                      "Model & $\\tau$ & exit & all & exit & all blocks & unthinned & thinned \\\\"], rows)

# ---- Table S7: Geneformer with a shorter input ----
il = pd.read_csv("results/input_length_probes.csv")
il = il[il.split == "test_ood"].set_index(["rep", "task", "metric"]).value
sp = pd.read_csv("results/speed.csv").set_index("tokens").speedup_vs_full
rows = [f"{k:,}".replace(",", "{,}") + f" & {num(il[(f'geneformer_k{k}_mean_L12', 'celltype_l2', 'macro_f1')])} & "
        f"{num(il[(f'geneformer_k{k}_mean_L12', 'protein_resid', 'pearson')])} & {sp[k]:.1f}$\\times$ \\\\"
        for k in [256, 512, 1024, 2048]]
rows.append(f"4{{,}}096 (default) & {num(score('results', 'geneformer_mean_L12', 'celltype_l2', 'macro_f1'))} & "
            f"{num(score('results', 'geneformer_mean_L12', 'protein_resid', 'pearson'))} & {sp[4096]:.1f}$\\times$ \\\\")
TABLES["input_length"] = tabular("rccc", ["Input tokens $k$ & Cell type F1 & Within-type protein $r$ & Speed-up \\\\"], rows)

# ---- write or check ----
out, bad = Path("report/tables"), []
out.mkdir(exist_ok=True)
for name, tex in TABLES.items():
    f = out / f"{name}.tex"
    if args.check:
        if not f.exists() or f.read_text() != tex:
            bad.append(name)
    else:
        f.write_text(tex)
report = Path("report/report.tex").read_text()
for name, cap in CAPTION.items():
    print(f"caption of {name}: {cap}")
    if cap not in report:
        bad.append(f"caption of {name}")
if bad:
    sys.exit(f"differs from the results: {', '.join(bad)}")
print("checked" if args.check else "wrote", ", ".join(f"report/tables/{n}.tex" for n in TABLES))
