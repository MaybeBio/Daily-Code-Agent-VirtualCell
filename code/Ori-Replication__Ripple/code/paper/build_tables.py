"""LaTeX tables for the paper, generated from paper_arxiv/paper_numbers.json. Scores are reported x100."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "paper/tables"
N = json.loads((ROOT / "paper/paper_numbers.json").read_text())
S = N["by_suite"]

TEST_TRACKS = [
    ("test_hct116_160", "HCT116"),
    ("ood_rpe1_full_903", "RPE1"),
    ("ood_jurkat_full_878", "Jurkat"),
    ("drug_unseen_full_400", "Unseen drugs"),
    ("drug_ood_cl_full_584", "Unseen cell lines"),
]
NAMES = {
    "random_k22": "Random",
    "global_freq_k22": "Global frequency",
    "scvi_k22": "scVI-Latent",
    "prompt_ridge_k22": "Ridge",
    "prompt_idf_ridge_k22": "IDF-Ridge",
    "qwen3_4b": "Qwen3-4B-Instruct",
    "qwen35_9b": "Qwen3.5-9B",
    "ours_sft": "\\method-9B (SFT)",
    "ours": "\\method-9B",
    "astra": "GPT-6.2-Astra",
}


def f100(v, nd=2):
    return "--" if v is None else f"{100 * v:.{nd}f}"


def write(name: str, body: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(body)
    print("wrote", name)


def tab_benchmark() -> None:
    body = r"""\begin{table}[t]
\centering
\caption{Test tracks. Targets are genes for CRISPRi screens and compounds for Tahoe-100M screens. Groups: ID-S and ID-U are seen and unseen targets in a training cell line, OOD-CL a seen target in a new cell line, and D-OOD both new.}
\label{tab:benchmark}
\small
\setlength{\tabcolsep}{5pt}
\begin{tabular}{lllrrl}
\toprule
Track & Modality & Cell lines & $N$ & Median DEGs & Groups \\
\midrule
HCT116-Val & CRISPRi & HCT116 & 120 & 34 & ID-S 40, ID-U 80 \\
HCT116-Test & CRISPRi & HCT116 & 160 & 32 & ID-S 60, ID-U 100 \\
RPE1 & CRISPRi & RPE1 & 903 & 439 & OOD-CL 544, D-OOD 359 \\
Jurkat & CRISPRi & Jurkat & 878 & 173 & OOD-CL 625, D-OOD 253 \\
Unseen drugs & Drug & 8 training lines & 400 & 710 & ID-U 400 (50 drugs) \\
Unseen cell lines & Drug & A549, HT-29 & 584 & 802 & OOD-CL 484, D-OOD 100 \\
\midrule
Total & & 13 & 3{,}045 & & \\
\bottomrule
\end{tabular}
\end{table}
"""
    write("tab_benchmark.tex", body)


def _best(keys, suite, metric):
    vals = [S[suite][k][metric] for k in keys if k in S[suite] and S[suite][k][metric] is not None]
    return max(vals) if vals else None


def tab_main() -> None:
    base = ["random_k22", "global_freq_k22", "scvi_k22", "prompt_ridge_k22"]
    llm = ["qwen3_4b", "qwen35_9b", "ours_sft", "ours"]
    metrics = [("dir_idf_f1", "IDF"), ("spec_dir_f1", "Spec"), ("precision_at20", "P@20")]
    sections = [
        (r"\multicolumn{16}{l}{\textit{Non-LLM baselines (prompt-aligned inputs, matched budget $K=22$)}} \\", base),
        (r"\multicolumn{16}{l}{\textit{Closed-book language models (no training DEG table at inference)}} \\", llm),
    ]
    lines = []
    for header, group in sections:
        lines.append(header)
        for k in group:
            cells = [NAMES[k]]
            for suite, _ in TEST_TRACKS:
                e = S[suite].get(k)
                for m, _ in metrics:
                    if e is None:
                        cells.append("--")
                        continue
                    v = e[m]
                    if k == "qwen35_9b":
                        cells.append("\\textcolor{gray}{0.00}")
                        continue
                    s = f100(v)
                    if v is not None and abs(v - _best(base + llm, suite, m)) < 1e-9:
                        s = f"\\textbf{{{s}}}"
                    if k in llm and v is not None and abs(v - _best(llm, suite, m)) < 1e-9:
                        s = f"\\underline{{{s}}}"
                    cells.append(s)
            lines.append(" & ".join(cells) + r" \\")
        lines.append(r"\midrule")
    lines = lines[:-1]
    head_tracks = " & ".join(f"\\multicolumn{{3}}{{c}}{{{t}}}" for _, t in TEST_TRACKS)
    cmid = " ".join(f"\\cmidrule(lr){{{2 + 3 * i}-{4 + 3 * i}}}" for i in range(len(TEST_TRACKS)))
    sub = " & ".join(["IDF", "Spec", "P@20"] * len(TEST_TRACKS))
    body = rf"""\begin{{table*}}[t]
\centering
\caption{{Results on the five test tracks (scores $\times 100$). All non-LLM baselines use strictly the inference-time prompt fields (without querying external databases at test time) and match \method-9B's median output budget ($K=22$: 11 up, 11 down); Ridge includes a standard intercept term so every method answers 100\% of perturbations. IDF: Dir-IDF-F1; Spec: SpecF1 on genes with training frequency $<0.1$; P@20: directional precision of the top-20 interleaved predictions. Bold: best overall; underlined: best language model. Zero-shot Qwen3.5-9B exhausts its budget inside \texttt{{<think>}} and parses on fewer than 1\% of inputs.}}
\label{{tab:main}}
\small
\setlength{{\tabcolsep}}{{3.2pt}}
\resizebox{{\textwidth}}{{!}}{{%
\begin{{tabular}}{{l{"rrr" * len(TEST_TRACKS)}}}
\toprule
& \multicolumn{{9}}{{c}}{{Genetic (CRISPRi)}} & \multicolumn{{6}}{{c}}{{Chemical (Tahoe-100M)}} \\
\cmidrule(lr){{2-10}} \cmidrule(lr){{11-16}}
& {head_tracks} \\
{cmid}
Method & {sub} \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""
    write("tab_main.tex", body)


def tab_astra() -> None:
    A = N["aligned_astra"]
    sig = N["paired_significance"]
    subsets = [("val_hct116_120", "HCT116-Val"), ("test_hct116_160", "HCT116-Test"),
               ("ood_rpe1_full_903", "RPE1"), ("drug_unseen_full_400", "Unseen drugs")]
    metrics = [("dir_idf_f1", "IDF"), ("spec_dir_f1", "Spec"), ("precision_at20", "P@20"), ("dir_ndcg_at20", "NDCG")]
    rows = [("astra", "GPT-6.2-Astra"), ("ours_sft", "\\method-9B (SFT)"), ("ours", "\\method-9B")]
    lines = []
    for key, name in rows:
        cells = [name]
        for s, _ in subsets:
            e = A[s]["models"].get(key)
            for m, _ in metrics:
                v = None if e is None else e[m]
                txt = f100(v)
                if key == "ours":
                    p = sig.get(s, {}).get("ours__astra", {}).get(m, {}).get("holm_p")
                    if p is not None and p < 0.05:
                        txt += "$^{\\ast}$"
                cells.append(txt)
        lines.append(" & ".join(cells) + r" \\")
    size_cells = ["Mean list size"]
    for s, _ in subsets:
        size_cells.append(f"\\multicolumn{{4}}{{c}}{{{A[s]['models']['astra']['pred_size']:.1f} / {A[s]['models']['ours']['pred_size']:.1f}}}")
    head = " & ".join(f"\\multicolumn{{4}}{{c}}{{{t} ($n={A[s]['n']}$)}}" for s, t in subsets)
    cmid = " ".join(f"\\cmidrule(lr){{{2 + 4 * i}-{5 + 4 * i}}}" for i in range(len(subsets)))
    sub = " & ".join([m[1] for m in metrics] * len(subsets))
    body = rf"""\begin{{table*}}[t]
\centering
\caption{{Paired comparison with GPT-6.2-Astra on identical perturbations (scores $\times 100$). $^{{\ast}}$: \method-9B differs from GPT-6.2-Astra at Holm-adjusted $p<0.05$ (two-sided Wilcoxon signed-rank); in all such cases GPT-6.2-Astra is higher. The last row gives mean predicted list size (GPT-6.2-Astra / \method-9B).}}
\label{{tab:astra}}
\small
\setlength{{\tabcolsep}}{{2.6pt}}
\resizebox{{\textwidth}}{{!}}{{%
\begin{{tabular}}{{l{"rrrr" * len(subsets)}}}
\toprule
& {head} \\
{cmid}
Model & {sub} \\
\midrule
{chr(10).join(lines)}
\midrule
{" & ".join(size_cells)} \\
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""
    write("tab_astra.tex", body)


def tab_ablation() -> None:
    tracks = [("test_hct116_160", "HCT116"), ("ood_rpe1_full_903", "RPE1"),
              ("drug_unseen_full_400", "Unseen drugs"), ("drug_ood_cl_full_584", "Unseen CL")]
    rows = [
        ("(a)", "Perturbation traces only", "demo_sft"),
        ("(b)", "Entity cards + traces", "card_sft"),
        ("(c)", "Relational knowledge + dual-modality traces", "ours_sft"),
        ("(d)", "(b) + DAPO, set-overlap reward", "card_rl"),
        ("(e)", "(c) + DAPO, specificity-aware reward", "ours"),
    ]
    all_tracks = [t for t, _ in tracks]
    lines = []
    for tag, desc, key in rows:
        cells = [tag, desc]
        for s, _ in tracks:
            e = S[s][key]
            cells += [f100(e["precision_at20"]), f100(e["dir_idf_f1"])]
        es = [S[s][key] for s in all_tracks]
        cells.append(f"{sum(e['pred_size'] for e in es) / len(es):.1f}")
        cells.append(f"{100 * sum(e['dir_acc'] for e in es) / len(es):.1f}")
        lines.append(" & ".join(cells) + r" \\")
        if tag == "(c)":
            lines.append(r"\midrule")
    head = " & ".join(f"\\multicolumn{{2}}{{c}}{{{t}}}" for _, t in tracks)
    cmid = " ".join(f"\\cmidrule(lr){{{3 + 2 * i}-{4 + 2 * i}}}" for i in range(len(tracks)))
    body = rf"""\begin{{table*}}[t]
\centering
\caption{{Ablation of the training data and reward (scores $\times 100$). All variants start from Qwen3.5-9B; RL variants report their final step-60 checkpoint. $|\hat{{Y}}|$ and direction accuracy (DirAcc: fraction of overlapping genes placed in the correct direction) are averaged over the four tracks. The card variant (b, d) is our earlier pipeline: per-entity knowledge cards, gene-only reasoning traces, and a reward built from set overlap and top-20 precision.}}
\label{{tab:ablation}}
\small
\setlength{{\tabcolsep}}{{3.8pt}}
\resizebox{{\textwidth}}{{!}}{{%
\begin{{tabular}}{{ll{"rr" * len(tracks)}rr}}
\toprule
& & {head} & & \\
{cmid}
& Training & {" & ".join(["P@20", "IDF"] * len(tracks))} & $|\hat{{Y}}|$ & DirAcc \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""
    write("tab_ablation.tex", body)


def tab_go() -> None:
    G = N["go_ora"]
    suites = [("val_hct116_120", "HCT116-Val"), ("test_hct116_160", "HCT116-Test"),
              ("ood_rpe1_120", "RPE1"), ("drug_unseen_150", "Unseen drugs")]
    rows = [("card_rl", "Card variant (d)"), ("ours_sft", "\\method-9B (SFT)"), ("ours", "\\method-9B"), ("astra", "GPT-6.2-Astra")]
    lines = []
    for key, name in rows:
        cells = [name]
        for s, _ in suites:
            e = G[s].get(key, {}).get("all")
            for m in ("go_f1", "go_wf1"):
                if e is None:
                    cells.append("--")
                    continue
                v = e[m]
                best = max(G[s][k]["all"][m] for k, _ in rows if k in G[s] and "all" in G[s][k])
                txt = f100(v, 1)
                if abs(v - best) < 1e-12:
                    txt = f"\\textbf{{{txt}}}"
                if key == "astra" and e["n"] != G[s]["ours"]["all"]["n"]:
                    txt += "$^{\\dagger}$"
                cells.append(txt)
        lines.append(" & ".join(cells) + r" \\")
    ns = {s: G[s]["ours"]["all"]["n"] for s, _ in suites}
    head = " & ".join(f"\\multicolumn{{2}}{{c}}{{{t}}}" for s, t in suites)
    n_note = ", ".join(f"{t} {ns[s]}" for s, t in suites)
    cmid = " ".join(f"\\cmidrule(lr){{{2 + 2 * i}-{3 + 2 * i}}}" for i in range(len(suites)))
    body = rf"""\begin{{table}}[t]
\centering
\caption{{Pathway-level agreement among language models (GO over-representation, BH-FDR $<0.05$; scores $\times 100$). GO-F1 compares enriched terms of predicted and observed DEG sets; wF1 weights terms by inverse size. Perturbations per track: {n_note}. $^{{\dagger}}$: GPT-6.2-Astra was queried on a 60-perturbation subset of this track.}}
\label{{tab:go}}
\small
\setlength{{\tabcolsep}}{{6pt}}
\begin{{tabular}}{{l{"rr" * len(suites)}}}
\toprule
& {head} \\
{cmid}
Model & {" & ".join(["F1", "wF1"] * len(suites))} \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}
\end{{table}}
"""
    write("tab_go.tex", body)


def tab_appendix() -> None:
    # Decoding stability
    st = N["stability_ours"]
    lines = []
    for s, name in [("test_hct116_160", "HCT116-Test"), ("drug_unseen_full_400", "Unseen drugs")]:
        ms = st[s]["sampling_mean_std"]
        g = st[s]["runs"]["greedy"]
        cells = [name, f"$T{{=}}0.6$, 3 seeds"] + [
            f"{100 * ms[m]['mean']:.2f} $\\pm$ {100 * ms[m]['std']:.2f}" for m in ("dir_idf_f1", "spec_dir_f1", "precision_at20", "dir_ndcg_at20")
        ]
        lines.append(" & ".join(cells) + r" \\")
        cells = ["", "greedy"] + [f100(g[m]) for m in ("dir_idf_f1", "spec_dir_f1", "precision_at20", "dir_ndcg_at20")]
        lines.append(" & ".join(cells) + r" \\")
    stab = rf"""\begin{{table}}[h]
\centering
\caption{{Decoding stability of \method-9B (scores $\times 100$; mean $\pm$ s.d.\ over three sampling seeds).}}
\label{{tab:stability}}
\small
\begin{{tabular}}{{llrrrr}}
\toprule
Track & Decoding & IDF & Spec & P@20 & NDCG@20 \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}
\end{{table}}
"""
    # Regimes (main text, Section 5.1)
    QG, QD = N["quadrant_gene"], N["quadrant_drug"]
    base_keys = ["global_freq_k22", "scvi_k22", "prompt_ridge_k22"]
    llm_keys = ["ours_sft", "ours"]
    keys = base_keys + llm_keys
    gene_regs = ["id_seen", "id_unseen", "ood_cl_seen", "double_ood"]
    drug_regs = ["id_unseen", "ood_cl_seen", "double_ood"]
    def _fmt_reg(Q, k, r, m):
        v = Q[k][r][m]
        s = f100(v)
        best_all = max(Q[kk][r][m] for kk in keys)
        best_llm = max(Q[kk][r][m] for kk in llm_keys)
        if abs(v - best_all) < 1e-9:
            s = f"\\textbf{{{s}}}"
        if k in llm_keys and abs(v - best_llm) < 1e-9:
            s = f"\\underline{{{s}}}"
        return s
    lines = []
    for k in keys:
        cells = [NAMES[k]]
        for r in gene_regs:
            cells += [_fmt_reg(QG, k, r, "dir_idf_f1"), _fmt_reg(QG, k, r, "spec_dir_f1")]
        for r in drug_regs:
            cells += [_fmt_reg(QD, k, r, "dir_idf_f1"), _fmt_reg(QD, k, r, "spec_dir_f1")]
        lines.append(" & ".join(cells) + r" \\")
        if k == "prompt_ridge_k22":
            lines.append(r"\midrule")
    ng = [QG["ours"][r]["n"] for r in gene_regs]
    nd = [QD["ours"][r]["n"] for r in drug_regs]
    def _fmt_n(v: int) -> str:
        return f"{v:,}".replace(",", "{,}")
    # Symmetric spacer columns between every group pair so \multicolumn and \cmidrule center to the pixel:
    # Cols: 1=Method, (2,3)=ID-S, 4=sp, (5,6)=ID-U, 7=sp, (8,9)=OOD-CL, 10=sp, (11,12)=D-OOD,
    #       13=wide-sp, (14,15)=ID-U, 16=sp, (17,18)=OOD-CL, 19=sp, (20,21)=D-OOD
    grp_names = ["ID-S", "ID-U", "OOD-CL", "D-OOD", "ID-U", "OOD-CL", "D-OOD"]
    grp_ns = ng + nd
    grp_head = " & & ".join(f"\\multicolumn{{2}}{{c}}{{{g}}}" for g in grp_names)
    n_head = " & & ".join(f"\\multicolumn{{2}}{{c}}{{\\scriptsize ($n={_fmt_n(v)}$)}}" for v in grp_ns)
    cmid_reg = " ".join(f"\\cmidrule(lr){{{c}-{c+1}}}" for c in (2, 5, 8, 11, 14, 17, 20))
    sub_reg = " & & ".join(["IDF & Spec"] * 7)
    lines_sep = []
    for ln in lines:
        if ln == r"\midrule":
            lines_sep.append(ln)
        else:
            parts = ln[:-3].split(" & ")  # [method, g1a, g1b, ..., g7a, g7b]
            out = [parts[0]]
            for gi in range(7):
                if gi > 0:
                    out.append("")
                out.extend(parts[1 + 2 * gi : 3 + 2 * gi])
            lines_sep.append(" & ".join(out) + r" \\")
    col_spec = (
        r"@{}l@{\hspace{10pt}}"
        r"rr c rr c rr c rr "
        r"@{\hspace{3pt}}p{4pt}@{\hspace{3pt}} "
        r"rr c rr c rr@{}"
    )
    reg = rf"""\begin{{table*}}[t]
\centering
\caption{{Results by generalization group on the test tracks (IDF-F1 / SpecF1, $\times 100$). All non-LLM baselines use inference-time prompt fields and budget $K=22$, with 100\% coverage across all groups. Bold: best overall; underlined: best language model. On double-out-of-distribution perturbations (D-OOD, where both target and cell line are new), Ridge falls back to the shared mean response and scores 0.00 on genetic and 0.01 on chemical SpecF1, whereas \method\ achieves the highest SpecF1 overall in both modalities.}}
\label{{tab:regimes}}
\small
\setlength{{\tabcolsep}}{{2.4pt}}
\resizebox{{\textwidth}}{{!}}{{%
\begin{{tabular}}{{{col_spec}}}
\toprule
& \multicolumn{{11}}{{c}}{{Genetic (CRISPRi)}} & & \multicolumn{{8}}{{c}}{{Chemical (Tahoe-100M)}} \\
\cmidrule(lr){{2-12}} \cmidrule(lr){{14-21}}
& {grp_head} \\[-2pt]
& {n_head} \\
{cmid_reg}
Method & {sub_reg} \\
\midrule
{chr(10).join(lines_sep)}
\bottomrule
\end{{tabular}}}}
\end{{table*}}
"""
    # Knowledge-held-out controls
    K = N["kd_control"]
    tracks = [("ood_rpe1_full_903", "RPE1"), ("ood_jurkat_full_878", "Jurkat"), ("drug_unseen_full_400", "Unseen drugs")]
    lines = []
    for k, name in [("demo_sft", "Traces only (a)"), ("ours_sft", "\\method-9B (SFT)"), ("ours", "\\method-9B")]:
        cells = [name]
        for s, _ in tracks:
            cells += [f100(K[s][k]["kd_covered"]["precision_at20"]), f100(K[s][k]["no_kd_control"]["precision_at20"])]
        lines.append(" & ".join(cells) + r" \\")
    head = " & ".join(
        f"\\multicolumn{{2}}{{c}}{{{t} ({K[s]['ours']['kd_covered']['n']} / {K[s]['ours']['no_kd_control']['n']})}}" for s, t in tracks)
    kd = rf"""\begin{{table}}[h]
\centering
\caption{{Precision@20 ($\times 100$) on targets covered by the knowledge corpus versus targets held out from it. Counts are covered / held out.}}
\label{{tab:kdcontrol}}
\small
\setlength{{\tabcolsep}}{{3.5pt}}
\begin{{tabular}}{{lrrrrrr}}
\toprule
& {head} \\
& covered & held out & covered & held out & covered & held out \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}
\end{{table}}
"""
    # Final checkpoint (step 60) versus step 40
    sig = N["paired_significance"]
    lines = []
    for s, name in [("val_hct116_120", "HCT116-Val"), ("test_hct116_160", "HCT116-Test"), ("ood_rpe1_full_903", "RPE1"),
                    ("ood_jurkat_full_878", "Jurkat"), ("drug_unseen_full_400", "Unseen drugs"), ("drug_ood_cl_full_584", "Unseen CL")]:
        cells = [name]
        for m in ("dir_idf_f1", "spec_dir_f1", "precision_at20", "dir_ndcg_at20"):
            cells.append(f"{f100(S[s]['ours_s40'][m])} / {f100(S[s]['ours'][m])}")
        ps = [v["holm_p"] for v in sig.get(s, {}).get("ours__ours_s40", {}).values()]
        cells.append(f"{min(ps):.2f}" if ps else "--")
        lines.append(" & ".join(cells) + r" \\")
    steps = rf"""\begin{{table}}[h]
\centering
\caption{{Step-40 versus final step-60 checkpoint of \method-9B (scores $\times 100$, step 40 / step 60). The last column gives the smallest Holm-adjusted $p$ over the six paired metrics.}}
\label{{tab:steps}}
\small
\setlength{{\tabcolsep}}{{4pt}}
\begin{{tabular}}{{lrrrrr}}
\toprule
Track & IDF & Spec & P@20 & NDCG@20 & min $p_{{\text{{Holm}}}}$ \\
\midrule
{chr(10).join(lines)}
\bottomrule
\end{{tabular}}
\end{{table}}
"""
    return stab, reg, kd, steps


def main() -> None:
    tab_benchmark()
    tab_main()
    tab_astra()
    tab_ablation()
    tab_go()
    stab, reg, kd, steps = tab_appendix()
    write("tab_steps.tex", steps)
    write("tab_stability.tex", stab)
    write("tab_regimes.tex", reg)
    write("tab_kdcontrol.tex", kd)


if __name__ == "__main__":
    main()
