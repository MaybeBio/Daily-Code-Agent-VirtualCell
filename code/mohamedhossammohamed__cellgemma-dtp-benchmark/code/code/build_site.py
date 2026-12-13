"""Regenerate docs/*.html from data/. Run from repo root."""
import json, html
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
D, W = ROOT / "data", ROOT / "docs"
audit = json.load(open(D / "trimetazidine_gene_audit.json"))
s1, s2, ood = (pd.read_csv(D / f) for f in ["stage1_summary.csv", "stage2_summary.csv", "panel_ood_metadata.csv"])

def table(df, cols=None, wrap=()):
    df = df[cols] if cols else df
    w = lambda k: ' class="wrap"' if k in wrap else ""
    h = "".join(f"<th{w(c)}>{html.escape(str(c))}</th>" for c in df.columns)
    rows = "".join("<tr>" + "".join(f"<td{w(c)}>{html.escape(str(v))}</td>" for c, v in zip(df.columns, r)) + "</tr>" for r in df.itertuples(index=False))
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{rows}</tbody></table></div>'

TITLE_FULL = "Auditing CellGemma (google/cellgemma-e4b) for Cross-Field Cancer Persister Pre-Sensitization: OOD Generalization Limits, SMILES Name-Blinding, and Trimetazidine Profiling"

BODIES = {}

def page(fname, title, body):
    BODIES[fname] = body
    tabs = [("index.html", "Overview"), ("methodology.html", "Methodology"), ("results.html", "Full Data &amp; Audit"), ("reproducibility.html", "Reproducibility")]
    nav = '<a class="brand" href="index.html"><img src="assets/favicon.svg" alt="" width="22" height="22" style="vertical-align:middle;margin-right:8px;border-radius:5px;">CellGemma DTP</a>' + "".join(f'<a href="{h}"{" class=on" if h == fname else ""}>{t}</a>' for h, t in tabs) + '<a href="assets/Zahran_2026_CellGemma_DTP_Benchmark.pdf" download class="pdf no-print">Download PDF</a>'
    base = "https://mohamedhossammohamed.github.io/cellgemma-dtp-benchmark/"
    img = base + "assets/og-preview.png"
    url = base if fname == "index.html" else base + fname
    pg = {"index.html": ("Auditing CellGemma (E4B) on Cancer Persister Pre-Sensitization", "108 controlled A549 runs: Belinostat vs. Vorinostat OOD cliff, SMILES-only name-blinding on trimetazidine (0.563 Jaccard), PK/gene-level audit & open JSONL data."),
          "methodology.html": ("Methodology: CellGemma DTP Benchmark", "Pre-registered two-stage funnel, A549 control cells, salt-stripped OOD tagging, Hallmark pathway scoring, and generation settings for the CellGemma (E4B) audit."),
          "results.html": ("Full Data & Audit: CellGemma DTP Benchmark", "All 28 Stage 1 compound-dose pairs, 21-compound OOD table, and four audited case studies including trimetazidine gene-level consensus."),
          "reproducibility.html": ("Reproducibility: CellGemma DTP Benchmark", "Compute ledger, downloadable CSV and JSONL checkpoints, scripts, and BibTeX for the CellGemma (E4B) audit. DOI 10.5281/zenodo.25075424.")}[fname]
    desc = "Pre-registered in silico audit of CellGemma (google/cellgemma-e4b) across 108 A549 runs: paired HDACi OOD cliff (+6.21 vs +0.05), SMILES-only name-blinding on trimetazidine (+4.18, 0.563 Jaccard), and open JSONL checkpoints."
    alt = "CellGemma E4B cancer persister pre-sensitization audit showing Stage 2 multi-seed forest plot with Niclosamide, Belinostat, blindfolded and named Trimetazidine, Aspirin, and Trametinib, plus DOI 10.5281/zenodo.25075424."
    q = lambda t: html.escape(t, quote=True)
    meta = f"""<link rel="canonical" href="{url}">
<meta name="description" content="{q(desc)}">
<meta name="author" content="Mohamed Hossam Zahran">
<link rel="icon" type="image/svg+xml" href="assets/favicon.svg">
<meta name="theme-color" content="#1B2A4A">
<meta name="citation_pdf_url" content="{base}assets/Zahran_2026_CellGemma_DTP_Benchmark.pdf">
<meta property="og:type" content="article">
<meta property="og:site_name" content="CellGemma DTP Benchmark">
<meta property="og:locale" content="en_US">
<meta property="og:url" content="{url}">
<meta property="og:title" content="{q(pg[0])}">
<meta property="og:description" content="{q(pg[1])}">
<meta property="og:image" content="{img}">
<meta property="og:image:secure_url" content="{img}">
<meta property="og:image:type" content="image/png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta property="og:image:alt" content="{q(alt)}">
<meta property="article:published_time" content="2026-12-11T00:00:00Z">
<meta property="article:author" content="https://orcid.org/0009-0008-2561-8858">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="{q(pg[0])}">
<meta name="twitter:description" content="{q(pg[1])}">
<meta name="twitter:image" content="{img}">
<meta name="twitter:image:alt" content="{q(alt)}">
<meta name="citation_title" content="{q(TITLE_FULL)}">
<meta name="citation_author" content="Zahran, Mohamed Hossam">
<meta name="citation_author_orcid" content="0009-0008-2561-8858">
<meta name="citation_publication_date" content="2026/12/11">
<meta name="citation_doi" content="10.5281/zenodo.25075424">
<meta name="citation_public_url" content="{base}">"""
    (W / fname).write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
{meta}
<title>{title}</title>
<link rel="stylesheet" href="style.css"></head><body><nav>{nav}</nav><main>{body}</main>
<footer>Mohamed Hossam Zahran · Code Apache-2.0 · Data &amp; report CC BY 4.0 · <a href="https://github.com/mohamedhossammohamed/cellgemma-dtp-benchmark">GitHub</a></footer></body></html>""", encoding="utf-8")

TITLE = "Auditing CellGemma (google/cellgemma-e4b) for Cancer Persister Pre-Sensitization: OOD Generalization Limits, SMILES Name-Blinding, and Trimetazidine Profiling"
H1_TITLE = TITLE.replace("google/cellgemma-e4b", '<span class="nw">google/cellgemma-e4b</span>')
p = audit["welch_p"]; ptxt = f"{p:.1e}"
s2t = s2.copy(); s2t["Welch p vs Aspirin"] = ["%s (d=%.2f)" % (ptxt, audit["cohens_d"]) if c == "Trimetazidine" else "" for c in s2t.Compound]

# ---------- index
page("index.html", "CellGemma DTP benchmark", f"""
<div class="kicker">PRE-REGISTERED IN SILICO BENCHMARK &amp; REPURPOSING AUDIT · DECEMBER 11, 2026</div>
<h1>{H1_TITLE}</h1>
<p class="byline">Mohamed Hossam Zahran · <a href="https://orcid.org/0009-0008-2561-8858">ORCID 0009-0008-2561-8858</a> · Permanent archive: Zenodo DOI <a href="https://doi.org/10.5281/zenodo.25075424">10.5281/zenodo.25075424</a> (v1.0.0) · <span class="no-print"><a href="assets/Zahran_2026_CellGemma_DTP_Benchmark.pdf" download>Download PDF</a> · </span>Code: Apache-2.0 | Data &amp; report: CC BY 4.0</p>
<div class="callout">
<p>In a pre-registered 21-drug screen on A549 Tahoe control cells (<code>google/cellgemma-e4b</code>, 108 inference runs), CellGemma separated in-distribution controls across a 13.7-point gradient (Belinostat +4.60, Aspirin +0.39, <span style="white-space:nowrap">Trametinib &minus;4.23</span>), but failed out of distribution: it collapsed on TRUE_UNSEEN pan-HDAC inhibitor Vorinostat (+0.05 vs IN_TAHOE Belinostat +6.21) and produced a deep pro-hypoxic persister shift for the CNS drug Trazodone (&minus;5.14).</p>
<p>Among 16 unseen compounds, only the anti-anginal FAO modulator <b>trimetazidine</b> (5.0 &micro;M) separated cleanly above inert controls (+3.24, 95% CI [2.78, 3.78], UPR &minus;1.68; Welch p = {ptxt}, Cohen's d = {audit['cohens_d']}, n=9 vs 9) and survived SMILES-only name-blinding (Compound_X: +4.18, 3/3, Top-100 Jaccard 0.563), indicating structure-driven inference rather than drug-name recall.</p>
<p>Gene-level and literature auditing tempers this lead: the score is carried by glycolysis/hypoxia genes (GAPDH, ALDOA, IGFBP3) plus immediate-early stress genes (FOS, JUN, IER3, ZFP36, BTG1, PNRC1) rather than broad OXPHOS collapse, and the 5 &micro;M screen sits well below the 50&ndash;100 &micro;M used in wet-lab NSCLC/DTP work, so this is a multi-log testable hypothesis.</p></div>
<div class="cards">
<div class="card"><b>13.7-pt</b><span>Control gradient (Niclosamide +9.43 to <span style="white-space:nowrap">Trametinib &minus;4.23</span>), Gate 1 PASS</span></div>
<div class="card"><b>+6.21 vs +0.05</b><span>HDACi OOD cliff: IN_TAHOE Belinostat vs TRUE_UNSEEN Vorinostat</span></div>
<div class="card"><b>0.563</b><span>Blindfold Jaccard: Compound_X trimetazidine +4.18, 3/3</span></div>
<div class="card"><b>50&ndash;100 &micro;M</b><span>Wet-lab gap: 5 &micro;M screen vs ~0.3 &micro;M human Cmax and 50&ndash;100 &micro;M A549/DTP assays</span></div></div>
<figure><img src="assets/fig1_stage2_forest.svg" alt="Stage 2 forest plot"><figcaption><b>Figure 1.</b> Stage 2 mean Delta vs inert-negative baseline with 95% bootstrap CIs (9 runs per compound, 3 for the blinded arm). Shaded band: Aspirin 95% CI. Dashed line: negative-control mean + 2 SD.</figcaption></figure>
<h2>Stage 2 summary</h2>{table(s2t.rename(columns={"Compound":"Compound","Dose_uM":"Dose (µM)","N_Runs":"N","Mean_Delta":"Mean Δ","SD":"SD","CI_95":"95% CI","Consistency_gt_Neg2SD":"> Neg+2SD","Mean_UPR":"UPR","Welch p vs Aspirin":"Welch p (vs Aspirin)"}))}
<h2>Field Notes: What This Early Run Offers Builders &amp; Practitioners</h2>
<p><i>These notes reflect empirical observations from one controlled A549 screen (108 Stage 1&ndash;2 runs, ~4.6 Colab L4 compute units) rather than universal guidelines. All raw gene-list checkpoints are archived so builders and researchers can inspect or re-score every observation independently.</i></p>
<div class="fn"><div><h3>For virtual-cell model builders &amp; evaluators</h3><ul>
<li><b>Accessible, high-signal baseline:</b> Running native <code>bfloat16</code> inference (17.07 GB peak VRAM, left-padded <code>batch_size=4</code>) made a 108-run controlled screen feasible on a single consumer-accessible L4 GPU, cleanly separating in-distribution controls across a 13.7-point biological gradient (Belinostat +4.60 vs. Aspirin +0.39 vs. <span style="white-space:nowrap">Trametinib &minus;4.23</span>).</li>
<li><b>Evidence of structure-level generalization:</b> In our <code>Compound_X</code> name-blinding check on unseen trimetazidine, removing the drug name preserved 0.563 Top-100 Jaccard overlap and tightened consistency (+4.18, 3/3), suggesting the chemical encoder can drive coherent transcriptional shifts without relying solely on text-name priors.</li>
<li><b>Two clean stress-test cases for OOD evaluation:</b> Our checkpoints provide drug-class-controlled edge cases for future benchmarking, specifically the paired pan-HDACi split (IN_TAHOE belinostat +6.21 vs. TRUE_UNSEEN vorinostat +0.05) and an apparent OOD chemical-embedding outlier (trazodone &minus;5.14, Hypoxia +10.56).</li></ul></div>
<div><h3>For independent researchers &amp; early users</h3><ul>
<li><b>A reproducible low-budget blueprint:</b> Every script, salt-stripped chemical similarity check, multi-seed loop, and raw output list is open-sourced here as a working example of how a dry-lab screen can be run, audited, and archived with permanent attribution on minimal compute.</li>
<li><b>Two practical measurement pitfalls we hit (and fixed):</b> Scoring 22 hand-picked single marker genes initially left 13/22 genes frozen at the global mean residual despite 72&ndash;100% baseline expression, and inert aspirin showed 10.7% ribosomal drift (17&times; higher than belinostat) that artificially inflated <code>MYC_V1</code>. Moving to broad Hallmark foot-soldier pathways, stripping ribosomal genes (<code>MYC_noRibo</code>), and saving full raw gene lists for 0-CU offline re-scoring resolved both issues cleanly.</li></ul></div></div>
<div class="limits"><h3>Scope &amp; honest limitations</h3><ul>
<li>Strictly in silico, single-cell A549 transcriptomics with a 2048-token output cap; mRNA shifts do not prove protein remodeling or cell death.</li>
<li>Named trimetazidine cleared the pre-registered Neg + 2 SD per-run bar in 4/9 runs, below the pre-registered 7/9 bar (Aspirin SD 1.30), though 3/3 blinded runs cleared it and the 9-run CI does not overlap Aspirin.</li>
<li>Trimetazidine Max_Tan = 0.2459 (below the pre-registered 0.30 chemical-neighborhood cutoff), is anti-ferroptotic in non-malignant tissue (caution against GPX4-inhibitor combinations), and needs a multi-log wet-lab ladder (0.5, 5, 25, 50, 100 &micro;M).</li></ul></div>""")

# ---------- methodology
page("methodology.html", "Methodology", f"""<h1>Methodology</h1>
<h2>Pre-registered funnel</h2>
<p><code>CALIBRATE</code> &rarr; 0-CU CPU audit &rarr; <code>CALIBRATE_V2</code> &rarr; <code>STAGE1</code> (56 runs) &rarr; Gate 1 &rarr; <code>STAGE2</code> (63 runs, 14 reused from Stage 1) + 3 <code>Compound_X</code> blindfold runs.</p>
<ul><li>A549 control cells: <code>95_006_105-lib_1873</code>, <code>96_177_108-lib_1873</code>, <code>96_165_083-lib_1882</code>.</li>
<li>Matched Tahoe doses: 5.0 &micro;M and 0.5 &micro;M.</li>
<li>OOD tagging: RDKit <code>LargestFragmentChooser</code> desalting; IN_TAHOE if InChIKey-14 connectivity matches, desalted Max_Tan &ge; 0.95, or base name matches; otherwise TRUE_UNSEEN.</li>
<li>Scoring: full deduplicated <code>raw_up</code>/<code>raw_down</code> lists tested against MSigDB Hallmark 2020 sets (Fisher exact, signed log10 p). Delta_vs_Neg is relative to the mean of Acetaminophen and Aspirin (5 &micro;M, Stage 1).</li>
<li>Generation: NVIDIA L4, bfloat16, SDPA, dynamic KV cache, batch 4, 2048 new tokens, temperature 0.7, sampling on.</li></ul>
<div class="callout"><h3>Lesson: commander vs foot-soldier, and ribosomal drift</h3>
<p>13 of 22 bulk DTP marker genes stayed frozen at <code>mean_delta_global</code> despite 72&ndash;100% baseline expression, because the model never emitted them among its roughly 700 output genes. That forced a pivot from single-gene markers to broad Hallmark foot-soldier enrichment. Separately, Aspirin showed 10.7% ribosomal-gene output (17x Belinostat), which inflated MYC_V1; the fix was a <code>MYC_noRibo</code> set and normalization against inert negatives.</p></div>
<h2>Provenance and AI-assisted workflow</h2>
<p>Experimental design, OOD guardrails, pre-registered gates, and biological audit were human-directed. Language models were used as scouting and orchestration assistants. All primary predictions were generated directly by <code>google/cellgemma-e4b</code>.</p>""")

# ---------- results
s1d = s1.copy()
for c in ["Max_Tan","Metab_Hypox_Supp","Hypoxia","EMT","Prolif_Clean","E2F","UPR","Ribo_Frac","Raw_Composite","Delta_vs_Neg","Cell01_Jaccard"]:
    s1d[c] = s1d[c].map(lambda v: f"{v:.2f}")
s1d["Tahoe_Tag"] = s1d["Tahoe_Tag"].replace({"TRUE_UNSEEN":"UNSEEN","IN_TAHOE":"TAHOE"})
s1d = s1d.rename(columns={"Compound":"Compound","Arm":"Arm","Dose_uM":"µM","Tahoe_Tag":"Tag","Max_Tan":"Tan","Metab_Hypox_Supp":"Metab","Hypoxia":"Hypox","EMT":"EMT","Prolif_Clean":"Prolif","E2F":"E2F","UPR":"UPR","Ribo_Frac":"Ribo","Raw_Composite":"Raw","Delta_vs_Neg":"Δ vs Neg","Cell_Agree":"Agree","Cell01_Jaccard":"Jacc"})
def genes(h, k):
    g = audit["genes"][h][k]; return ", ".join(g["named_ge6of9_and_blind_3of3"] + g["named_only"]) or "none"
grows = "".join(f"<tr><td>{h}</td><td>{genes(h,'raw_down')}</td><td>{genes(h,'raw_up')}</td></tr>" for h in audit["genes"])
ood_d = ood[["compound","arm","cid","doses","in_tahoe_exact","max_tanimoto_tahoe","nearest_tahoe_drug"]].rename(columns={"compound":"Compound","arm":"Arm","cid":"CID","doses":"Doses (µM)","in_tahoe_exact":"Tahoe Status","max_tanimoto_tahoe":"Max Tan","nearest_tahoe_drug":"Nearest Tahoe Drug"})
page("results.html", "Full data and audit", f"""<h1>Full Data &amp; Audit</h1>
<figure><img src="assets/fig2_stage1_quadrant.svg" alt="Stage 1 quadrant"><figcaption><b>Figure 2.</b> Stage 1: Delta_vs_Neg vs UPR across all 28 compound-dose pairs, colored by arm.</figcaption></figure>
<div class="wide-table"><h2>Stage 1 (28 compound-dose pairs)</h2>{table(s1d, wrap=("Arm",))}</div>
<h2>OOD metadata (21 compounds)</h2>{table(ood_d, wrap=("Arm", "Nearest Tahoe Drug"))}
<h2>Case studies</h2>
<h3>1. Trimetazidine (TRUE_UNSEEN, 5.0 &micro;M)</h3>
<p>Named runs (n={audit['n_named']}) vs Aspirin (n={audit['n_aspirin']}): Welch t = {audit['welch_t']}, p = {ptxt}, Cohen's d = {audit['cohens_d']}. Blinded (Compound_X): +4.18 vs +2.65 for the matched named seed-42 runs, Top-100 Jaccard 0.563. Consensus genes (named &ge;6/9; blinded runs shown in <code>trimetazidine_gene_audit.json</code>):</p>
<div class="tw"><table><thead><tr><th>Hallmark</th><th>Down</th><th>Up</th></tr></thead><tbody>{grows}</tbody></table></div>
<p>Glycolysis/hypoxia genes: GAPDH, ALDOA, IGFBP3. Immediate-early stress genes: FOS, JUN, IER3, ZFP36, BTG1, PNRC1. OXPHOS contributes almost nothing (UQCRB, COX6A1 down; MDH1 up).</p>
<p>LINCS L1000 neighbors: MK-2206 (AKT), CYT387 (JAK1/2), NU-7441. Key literature context: Riganti et al., <i>Drug Resist Updat</i> 2026 (PMID 42556029); <i>J Adv Res</i> 2025 (PMID 40107354); Amoedo et al., <i>JCI</i> 2021 (PMID 33393495); epidemiology PMID 39490205 / 41430330; anti-ferroptotic caveat PMID 41540216.</p>
<table><thead><tr><th>Context</th><th>Concentration</th></tr></thead><tbody><tr><td>Human plasma</td><td>0.20&ndash;0.62 &micro;M</td></tr><tr><td>This screen</td><td>5.0 &micro;M</td></tr><tr><td>Wet-lab NSCLC/DTP</td><td>50&ndash;100 &micro;M</td></tr></tbody></table>
<h3>2. Belinostat (+6.21) vs Vorinostat (+0.05)</h3><p>Belinostat is IN_TAHOE; Vorinostat is TRUE_UNSEEN (Max_Tan 0.2745, nearest neighbor Belinostat). Two pan-HDAC inhibitors expected to behave alike in A549 diverge sharply, which marks an OOD generalization cliff.</p>
<h3>3. Trazodone (&minus;5.14, Hypoxia +10.56)</h3><p>TRUE_UNSEEN CNS drug; CellGemma predicts a strong pro-hypoxic shift (&minus;5.14, Hypoxia +10.56) in the same direction as Trametinib-induced DTP arrest, opposite to trazodone's known wet-lab PERK/eIF2&alpha; ISR-inhibitory biology, consistent with an OOD chemical-embedding artifact.</p>
<h3>4. Niclosamide dose flip and Doxycycline</h3><p>Niclosamide is +10.16 at 5.0 &micro;M (UPR 8.09) but &minus;3.60 at 0.5 &micro;M (UPR 12.39, Hypoxia +16.49: acute stress dominates, not a dormancy-breaking signal). Doxycycline scores +3.01 with low UPR, consistent with mitoribosome-targeting biology (Vendramin et al., PMC8424468).</p>""")

# ---------- reproducibility
files = sorted(p.name for p in (D).glob("*") if p.is_file()); code = sorted(p.name for p in (ROOT / "code").glob("*.py"))
li = lambda base, fs: "".join(f'<li><a href="../{base}/{f}">{base}/{f}</a></li>' for f in fs)
page("reproducibility.html", "Reproducibility", f"""<h1>Reproducibility</h1>
<h2>Compute ledger</h2><ul><li>NVIDIA L4, 17.07 GB peak VRAM (calibration run)</li><li>batch_size=4, MAX_NEW_TOKENS=2048, temperature=0.7, do_sample=True</li><li>Total compute: about 4.6 CU</li></ul>
<h2>Data</h2><ul>{li('data', files)}</ul><h2>Code</h2><ul>{li('code', code)}</ul>
<h2>Cite</h2><pre>@software{{zahran2026cellgemma,
  author  = {{Zahran, Mohamed Hossam}},
  title   = {{{TITLE}}},
  year    = {{2026}},
  version = {{1.0.0}},
  orcid   = {{0009-0008-2561-8858}},
  doi     = {{10.5281/zenodo.25075424}},
  url     = {{https://github.com/mohamedhossammohamed/cellgemma-dtp-benchmark}}
}}</pre>""")
print("built")

if __import__("os").environ.get("BUILD_PRINT"):
    secs = "".join(f"<section>{BODIES[f]}</section>" for f in ["index.html", "methodology.html", "results.html", "reproducibility.html"])
    (W / "print.html").write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><title>{TITLE_FULL}</title><link rel="stylesheet" href="style.css"></head><body><main>
<p class="byline">Mohamed Hossam Zahran · ORCID 0009-0008-2561-8858 · DOI 10.5281/zenodo.25075424 · https://mohamedhossammohamed.github.io/cellgemma-dtp-benchmark/</p>{secs}</main></body></html>""", encoding="utf-8")
