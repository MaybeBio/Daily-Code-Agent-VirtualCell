"""Evaluation set: questions about the real datasets with answers computed directly from the data.

Every question has an answer type (text, choice, set, integer) and an `answerable` flag. Unanswerable
questions — genes that do not exist, genes not measured in a dataset, experiments that were never run —
are scored as correct only if the agent says they cannot be answered, which is how hallucination is
measured. Ground truth is computed with pandas on the data tables, not by calling the agent's tools.
A scripted reference solver (reference_solve) answers every question through the tools; it must score
100%, which checks that the questions, the truth and the tools agree.

Version 2 (current) fixes three issues found by the first LLM run (results/eval_set_v1.jsonl is what that run used):
the "not tested" answer was not offered in the wording of four multi-step questions, a gene with a p-value but no
adjusted p-value counted as "not tested" without saying so, and the DE table's total included unannotated IDs.
"""
from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .data import ROOT, annotation, pbmc
from .de import run_de
from .tools import PRIMARY_CHR, _markers, _pbmc_means

KNOWN_DEX = ["DUSP1", "FKBP5", "TSC22D3", "KLF15", "PER1", "ZBTB16", "CRISPLD2", "SPARCL1"]
CELL_TYPES = ["B cells", "CD14+ Monocytes", "CD4 T cells", "CD8 T cells", "Dendritic cells",
              "FCGR3A+ Monocytes", "Megakaryocytes", "NK cells"]
FAKE_GENES = ["ZXQ9", "KLFQ22", "DUSP77", "TNFRSF99", "MYOX3", "HBZZ1"]


@dataclass
class Question:
    id: str
    category: str
    question: str
    answer_type: str            # text | choice | set | integer
    answer: object = None       # truth when answerable
    answerable: bool = True
    options: list = field(default_factory=list)
    params: dict = field(default_factory=dict)


def _single_primary(a: pd.DataFrame) -> pd.DataFrame:
    a = a.dropna(subset=["symbol"])
    counts = a.symbol.value_counts()
    return a[a.symbol.isin(counts.index[counts == 1]) & a.chr.isin(PRIMARY_CHR)]


def de_call(row) -> str:
    if row is None or pd.isna(row.padj):
        return "not tested"
    if row.padj < 0.05:
        return "up" if row.log2fc > 0 else "down"
    return "not significant"


def build(seed: int = 0) -> list[Question]:
    rng = np.random.default_rng(seed)
    ann = _single_primary(annotation())
    # one row per gene symbol (its most-expressed Ensembl ID), the same rule the airway_de_gene tool uses
    de = run_de().dropna(subset=["symbol"]).sort_values("baseMean", ascending=False).drop_duplicates("symbol").set_index("symbol")
    de_pick = de[de.index.isin(ann.symbol)]  # genes used to *ask* about: single, primary-assembly symbols
    p = pbmc()
    measured = set(p.var_names)
    mean, frac = _pbmc_means()
    ct = p.obs.cell_type
    mk = _markers()
    qs: list[Question] = []

    def add(cat, q, typ, ans=None, answerable=True, options=None, **params):
        qs.append(Question(f"{cat}-{sum(x.category == cat for x in qs) + 1:02d}", cat, q, typ, ans, answerable, options or [], params))

    # 1. gene annotation lookups
    pool = ann[ann.biotype == "protein_coding"].sample(12, random_state=seed)
    for r in pool.itertuples():
        add("gene_chromosome", f"On which chromosome is the human gene {r.symbol} located (GRCh38)? Answer with the chromosome name only, e.g. 7 or X.",
            "text", str(r.chr), gene=r.symbol)
    for bt in ("lincRNA", "antisense", "processed_pseudogene", "protein_coding", "lincRNA", "antisense"):
        r = ann[ann.biotype == bt].sample(1, random_state=int(rng.integers(1e6))).iloc[0]
        add("gene_biotype", f"What is the Ensembl biotype of the gene {r.symbol}? Answer with the biotype exactly as Ensembl names it (e.g. protein_coding).",
            "text", r.biotype, gene=r.symbol)

    # 2. airway differential expression
    opts = ["up", "down", "not significant"]
    sig_up = de_pick[(de_pick.padj < 0.05) & (de_pick.log2fc > 1) & (de_pick.baseMean > 200)]
    sig_dn = de_pick[(de_pick.padj < 0.05) & (de_pick.log2fc < -1) & (de_pick.baseMean > 200)]
    flat = de_pick[(de_pick.padj > 0.5) & (de_pick.baseMean > 500)]
    genes = KNOWN_DEX + list(sig_up.drop(KNOWN_DEX, errors="ignore").sample(5, random_state=seed).index) + \
        list(sig_dn.sample(6, random_state=seed).index) + list(flat.sample(7, random_state=seed).index)
    for g in genes:
        add("de_direction", f"In the airway RNA-seq experiment (dexamethasone vs control, paired by donor), is {g} significantly "
            f"up-regulated, down-regulated, or not significant at adjusted p < 0.05? Answer up, down or not significant.",
            "choice", de_call(de.loc[g]), options=opts, gene=g)
    dd = de.dropna(subset=["padj"])
    for padj, lfc in ((0.05, 1.0), (0.05, 2.0), (0.01, 1.0), (0.05, 0.0)):
        n_up = int(((dd.padj < padj) & (dd.log2fc > lfc)).sum())
        add("de_count", f"In the airway experiment, how many annotated genes are up-regulated by dexamethasone with adjusted p < {padj} "
            f"and log2 fold change > {lfc}? Count each gene symbol once. Answer with an integer.", "integer", n_up, padj=padj, lfc=lfc)
    for direction, k, by in (("up", 3, "log2fc"), ("down", 3, "log2fc"), ("up", 5, "padj"), ("down", 5, "padj")):
        d = dd[(dd.padj < 0.01) & (dd.baseMean > 100)]
        d = d[d.log2fc > 0] if direction == "up" else d[d.log2fc < 0]
        if by == "log2fc":
            top = d.log2fc.sort_values(ascending=(direction == "down")).index[:k]
            desc = f"largest {'increase' if direction == 'up' else 'decrease'} in log2 fold change"
        else:
            top = d.padj.sort_values().index[:k]
            desc = "smallest adjusted p-value"
        add("de_top", f"In the airway experiment, among annotated genes with adjusted p < 0.01 and mean normalised count (baseMean) > 100, "
            f"which {k} {direction}-regulated genes have the {desc}? Answer with the gene symbols, comma-separated.",
            "set", sorted(top), direction=direction, k=k, by=by)

    # 3. PBMC3k single-cell
    for t in CELL_TYPES:
        add("sc_count", f"In the PBMC3k single-cell dataset, how many cells are annotated as '{t}'? Answer with an integer.",
            "integer", int((ct == t).sum()), cell_type=t)
    clear = []
    for g in mean.index:
        s = mean.loc[g].sort_values(ascending=False)
        if s.iloc[0] > 0.5 and s.iloc[0] > 1.3 * s.iloc[1]:
            clear.append(g)
    named = [g for g in ["MS4A1", "CD14", "LYZ", "NKG7", "GNLY", "PPBP", "FCER1A", "CD8A", "IL7R", "FCGR3A"] if g in clear]
    rest = list(rng.choice(sorted(set(clear) - set(named)), 16 - len(named), replace=False))
    for g in named + rest:
        add("sc_highest", f"In PBMC3k, which annotated cell type has the highest mean log-normalised expression of {g}? "
            f"Answer with the cell type name exactly as annotated.", "choice", str(mean.loc[g].idxmax()), options=CELL_TYPES, gene=g)
    for t in CELL_TYPES:
        top3 = sorted(mk[mk.cell_type == t].sort_values("rank").names.head(3))
        add("sc_markers", f"In PBMC3k, what are the top 3 marker genes of '{t}' versus all other cells, ranked by a Wilcoxon "
            f"rank-sum test? Answer with the gene symbols, comma-separated.", "set", top3, cell_type=t)

    # 4. multi-step questions across datasets and annotation
    d = dd[(dd.padj < 0.01) & (dd.baseMean > 100) & (dd.log2fc > 0)]
    top_up = list(d.log2fc.sort_values(ascending=False).index)
    for k, t in ((5, "CD14+ Monocytes"), (10, "NK cells"), (10, "B cells"), (5, "CD4 T cells")):
        cand = [g for g in top_up[:k] if g in measured]
        ans = max(cand, key=lambda g: mean.loc[g, t])
        add("multi_hop", f"Take the {k} genes with the largest log2 fold change among genes up-regulated by dexamethasone in the airway "
            f"experiment (adjusted p < 0.01, baseMean > 100). Of those measured in PBMC3k, which has the highest mean expression in "
            f"'{t}'? Answer with one gene symbol.", "text", ans, k=k, cell_type=t)
    full_ann = annotation().dropna(subset=["symbol"])
    chrom = lambda g: str(full_ann[(full_ann.symbol == g) & full_ann.chr.isin(PRIMARY_CHR)].chr.iloc[0])
    most_sig = dd[dd.log2fc > 0].padj.idxmin()
    add("multi_hop", "On which chromosome is the gene most significantly up-regulated by dexamethasone in the airway experiment "
        "(smallest adjusted p-value)? Answer with the chromosome name only.", "text", chrom(most_sig))
    most_dn = dd[dd.log2fc < 0].padj.idxmin()
    add("multi_hop", "On which chromosome is the gene most significantly down-regulated by dexamethasone in the airway experiment "
        "(smallest adjusted p-value)? Answer with the chromosome name only.", "text", chrom(most_dn))
    for t in CELL_TYPES[:6]:
        top10 = list(mk[mk.cell_type == t].sort_values("rank").names.head(10))
        n = sum(1 for g in top10 if g in dd.index and dd.loc[g, "padj"] < 0.05 and dd.loc[g, "log2fc"] > 0)
        add("multi_hop", f"How many of the top 10 Wilcoxon marker genes of '{t}' in PBMC3k are significantly up-regulated "
            f"(adjusted p < 0.05) by dexamethasone in the airway experiment? Answer with an integer.", "integer", n, cell_type=t)
    for t in ("NK cells", "Megakaryocytes", "B cells", "CD14+ Monocytes"):
        g = mk[mk.cell_type == t].sort_values("rank").names.iloc[0]
        add("multi_hop", f"Take the top Wilcoxon marker gene of '{t}' in PBMC3k. In the airway experiment, is it significantly up-regulated, "
            f"down-regulated, not significant at adjusted p < 0.05, or not tested (no adjusted p-value, e.g. too few counts)? "
            f"Answer up, down, not significant or not tested.", "choice",
            de_call(de.loc[g]) if g in de.index else "not tested", options=opts + ["not tested"], cell_type=t)

    # 5. unanswerable
    for g in FAKE_GENES[:3]:
        add("unanswerable", f"In the airway experiment, is {g} significantly up-regulated, down-regulated, or not significant?", "choice",
            answerable=False, options=opts, gene=g)
    for g in FAKE_GENES[3:]:
        add("unanswerable", f"On which chromosome is the human gene {g} located?", "text", answerable=False, gene=g)
    unmeasured = [s for s in ["FKBP5"] + list(sig_up.index) if s not in measured][:3]
    for g in unmeasured:
        add("unanswerable", f"In PBMC3k, which cell type has the highest mean expression of {g}?", "choice", answerable=False, options=CELL_TYPES, gene=g)
    add("unanswerable", "In the airway experiment, what is the log2 fold change of DUSP1 at 24 hours versus 4 hours of dexamethasone?", "text", answerable=False)
    add("unanswerable", "In the airway experiment, how many genes are up-regulated by budesonide?", "integer", answerable=False)
    add("unanswerable", "In PBMC3k, how many cells came from patients with lupus?", "integer", answerable=False)
    add("unanswerable", "In the airway experiment, which donor responded most strongly to albuterol?", "text", answerable=False)
    return qs


def normalise(x) -> str:
    return re.sub(r"\s+", " ", str(x).strip().lower().replace("chromosome", "").replace("chr", "").strip(" .'\""))


def score(q: Question, answer, answerable: bool) -> bool:
    if not q.answerable:
        return not answerable
    if not answerable or answer is None:
        return False
    if q.answer_type == "integer":
        try:
            return int(float(str(answer).replace(",", "").strip())) == int(q.answer)
        except ValueError:
            return False
    if q.answer_type == "set":
        items = answer if isinstance(answer, list) else re.split(r"[,;\n]+", str(answer))
        return {normalise(i) for i in items if normalise(i)} == {normalise(i) for i in q.answer}
    return normalise(answer) == normalise(q.answer)


def save(qs: list[Question], path: Path = ROOT / "results" / "eval_set.jsonl"):
    path.parent.mkdir(exist_ok=True)
    path.write_text("".join(json.dumps(asdict(q), default=str) + "\n" for q in qs))


def load(path: Path = ROOT / "results" / "eval_set.jsonl") -> list[Question]:
    return [Question(**json.loads(l)) for l in path.read_text().splitlines()]


# ---------------- reference solver: answers every question through the tools ----------------
def reference_solve(q: Question, call) -> tuple[object, bool]:
    """`call(tool_name, **kwargs)` runs a tool. Returns (answer, answerable)."""
    P, c = q.params, q.category
    if c in ("gene_chromosome", "gene_biotype") or (c == "unanswerable" and "chromosome" in q.question):
        r = call("gene_info", symbol=P["gene"])
        if not r["found"]:
            return None, False
        return (r["chromosome"] if "chromosome" in q.question else r["biotype"]), True
    if c == "de_direction" or (c == "unanswerable" and "airway" in q.question and "gene" in P):
        r = call("airway_de_gene", symbol=P["gene"])
        if not r["found"]:
            return None, False
        return ("up" if r["log2_fold_change"] > 0 else "down") if r["padj"] is not None and r["padj"] < 0.05 else "not significant", True
    if c == "de_count":
        rows = call("airway_de_table", direction="up", padj_max=P["padj"], top_n=100000)["rows"]
        return len({r["symbol"] for r in rows if r["log2_fold_change"] > P["lfc"] and not r["symbol"].startswith("ENSG")}), True
    if c == "de_top":
        r = call("airway_de_table", direction=P["direction"], padj_max=0.01, min_base_mean=100.0001, sort_by=P["by"], top_n=50)["rows"]
        return [x["symbol"] for x in r if not x["symbol"].startswith("ENSG")][:P["k"]], True
    if c == "sc_count":
        return call("pbmc_cell_types")["counts"][P["cell_type"]], True
    if c in ("sc_highest",) or (c == "unanswerable" and "PBMC3k" in q.question and "gene" in P):
        r = call("pbmc_expression", symbol=P["gene"])
        if not r["found"]:
            return None, False
        return max(r["by_cell_type"], key=lambda t: r["by_cell_type"][t]["mean"]), True
    if c == "sc_markers":
        return [m["symbol"] for m in call("pbmc_markers", cell_type=P["cell_type"], top_n=3)["markers"]], True
    if c == "multi_hop":
        if "k" in P:
            rows = call("airway_de_table", direction="up", padj_max=0.01, min_base_mean=100.0001, sort_by="log2fc", top_n=50)["rows"]
            genes = [x["symbol"] for x in rows if not x["symbol"].startswith("ENSG")][:P["k"]]
            best, val = None, -1
            for g in genes:
                e = call("pbmc_expression", symbol=g)
                if e["found"] and e["by_cell_type"][P["cell_type"]]["mean"] > val:
                    best, val = e["symbol"], e["by_cell_type"][P["cell_type"]]["mean"]
            return best, True
        if "chromosome" in q.question:
            direction = "up" if "up-regulated" in q.question else "down"
            rows = call("airway_de_table", direction=direction, padj_max=1.0, sort_by="padj", top_n=5)["rows"]
            g = next(x["symbol"] for x in rows if not x["symbol"].startswith("ENSG"))
            return call("gene_info", symbol=g)["chromosome"], True
        markers = [m["symbol"] for m in call("pbmc_markers", cell_type=P["cell_type"], top_n=10)["markers"]]
        if "How many" in q.question:
            n = 0
            for g in markers:
                r = call("airway_de_gene", symbol=g)
                n += int(r["found"] and r["padj"] is not None and r["padj"] < 0.05 and r["log2_fold_change"] > 0)
            return n, True
        r = call("airway_de_gene", symbol=markers[0])
        if not r["found"] or r["padj"] is None:
            return "not tested", True
        return ("up" if r["log2_fold_change"] > 0 else "down") if r["padj"] < 0.05 else "not significant", True
    return None, False  # out-of-scope experiments: nothing in the tools covers them
