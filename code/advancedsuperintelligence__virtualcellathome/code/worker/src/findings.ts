/**
 * VirtualCellAtHome — Interactive `/findings` ("What We Learned") Page Content
 * Loads `/assets/data/cohort_findings.json` client-side ($0 egress, 0 D1 queries).
 * Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)
 */

export function renderFindingsContent(): string {
  return `
    <section class="hero" style="padding-bottom:14px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
        <div class="eyebrow" style="margin:0;">COHORT ANALYSIS &middot; WHAT WE LEARNED &middot; REPRODUCIBLE EVIDENCE WORKBENCH</div>
        <span class="badge badge-consensus mono">Last updated: 2026-12-06</span>
      </div>
      <h1>What We Learned From the Published Atlas.</h1>
      <p class="lead">
        Every finding below is dated, computed deterministically from published CellGemma receipts (<strong>5,613+ multi-line fast screens</strong> across 5 cancer lines &times; 3 doses, plus <strong>178 full 8K decoder runs</strong>), and paired with honest limitations and direct links to raw receipts.
      </p>
      <div class="btn-row">
        <a class="btn btn-primary" href="/studio">Open Cell Studio &rarr;</a>
        <a class="btn" href="/map">Live Co-op Map</a>
        <a class="btn" href="/atlas">Open Interactive Atlas</a>
        <button type="button" class="btn" id="btn-recompute-locally" style="border-color:var(--cyan);color:var(--cyan);">Download &ldquo;Recompute Locally&rdquo; Packet (.json)</button>
        <a class="btn" href="/api/findings" target="_blank" rel="noopener">GET /api/findings &#8599;</a>
      </div>
    </section>

    <!-- DATED MULTI-COHORT FINDINGS LOG (LATEST FIRST) -->
    <div class="section-title" style="margin-top:4px;">
      <span>Dated Research Findings Log (Latest First)</span>
      <span class="mono muted" style="font-size:0.78rem;">Audit snapshot: 2026-12-06 &middot; 5,642 fast screens &middot; 35 A549 gene-level wet-lab diffs &middot; 275 PRISM checks &middot; 195 full 8K runs</span>
    </div>

    <section style="display:grid;gap:14px;margin-bottom:22px;">
      <!-- 2026-12-06: 35-Drug A549 Real Wet-Lab vs AI Gene-by-Gene Template-Collapse Audit & Default GPU Queue Pivot -->
      <article class="card" style="border-color:rgba(217,119,6,0.52);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-baseline mono">2026-12-06</span>
            <span class="badge badge-wetlab">35-DRUG A549 GENE-BY-GENE WET-LAB AUDIT &middot; DEFAULT QUEUE PIVOT</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">Tahoe-100M A549 (n = 35 drugs, 84-114 shared genes/drug) + Default GPU Policy v2</span>
        </div>
        <h2 style="margin:0 0 8px;font-size:1.16rem;">
          Subtracting shared A549 cell stress collapses gene-level correlation from r = +0.244 to r = +0.031, leaving real signal mainly in canonical cancer kinases. Default GPUs now run calibration &amp; kinases only.
        </h2>
        <div class="grid grid-2" style="gap:12px;margin-top:8px;">
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.88rem;display:block;margin-bottom:6px;">1. Exact 35-Drug A549 Real Wet-Lab vs. AI Breakdown</strong>
            <ul style="margin:0;padding-left:18px;font-size:0.82rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Template collapse (~85% of raw signal):</strong> Across all <code>35</code> matched A549 Tahoe-100M drugs, raw AI vs. real lab averaged <code>49.7%</code> directional agreement (<code>r = +0.244</code>, median <code>+0.220</code>). Subtracting the shared A549 background template dropped correlation to <strong><code>r = +0.031</code></strong> (median <code>+0.026</code>, <code>52.7%</code> direction).</li>
              <li><strong>Where real drug-specific signal appeared (canonical cancer kinases):</strong> <code>OTS514</code> (<code>65%</code>, bg-sub <code>r = +0.52</code>), <code>Infigratinib</code> (<code>62%</code>, <code>+0.31</code>), <code>Anastrozole</code> (<code>62%</code>, <code>+0.27</code>), <code>Erdafitinib</code> (<code>63%</code>, <code>+0.23</code>), <code>Lapatinib</code> (<code>61%</code>, <code>+0.22</code>), <code>NVP-BHG712</code> (exact <code>0.05 &micro;M</code> match: <code>61%</code>, <code>+0.20</code>), and <code>Binimetinib</code> (<code>60%</code>, <code>+0.15</code>).</li>
              <li><strong>Unreliable or inverted classes:</strong> Proteasome (<code>Ixazomib r = -0.28</code>), ATR/DNA-repair (<code>Elimusertib -0.21</code>, <code>AZD-7648 -0.17</code>, <code>Oxaliplatin -0.13</code>), mTOR (<code>Everolimus -0.19</code>), SOS1 (<code>BI-3406 -0.20</code>), and COX-2 (<a href="/atlas?task=tahoe-celecoxib-a549&amp;compare=wetlab-tahoe-celecoxib-a549-0p05-um"><code>Celecoxib</code></a>: <code>-0.14</code> Speedrun; <code>54.5%</code> / <code>+0.117</code> on full Deep AI 8K even with aromatic SMILES).</li>
            </ul>
          </div>
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.88rem;display:block;margin-bottom:6px;">2. Concrete Engineering Action: Evidence-Prioritized Default GPU Queue</strong>
            <ul style="margin:0;padding-left:18px;font-size:0.82rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Priority 1 (Exact Wet-Lab Calibration, 35 tasks):</strong> Queued all <code>35</code> Tahoe-100M A549 wet-lab drugs at exact <code>0.05 &micro;M</code> with salt-stripped RDKit canonical aromatic SMILES (<code>wetlab-calibration-a549-v2</code> + Tier-1 block <code>WETLAB-CAL-007</code>) to close the Wave-1 SMILES/dose confounder cleanly.</li>
              <li><strong>Priority 2 (High-Signal Cancer Kinases, 18 tasks):</strong> Routed default unmeasured compute strictly to <code>18</code> in-distribution A549 FDA cancer kinase inhibitors (<code>kinase-signal-a549-v2</code>: ALK, EGFR, FGFR, VEGFR, MET, RET, KIT, JAK, PI3K, CDK4/6) upgraded to RDKit aromatic SMILES.</li>
              <li><strong>Opt-in only for low-signal queues:</strong> Moved <code>458</code> <code>dual-crispr-k562</code> knockdowns (where v1 trailed simple average baselines), PARP/COX/statin/mTOR non-kinase tasks, and legacy unversioned K562 blocks out of default auto-lease. Model-agnostic pipeline stays ready for <strong>CellGemma v2</strong>, <strong>STATE</strong>, and <strong>Tahoe-x1</strong>.</li>
            </ul>
          </div>
        </div>
      </article>

      <!-- 2026-12-05: Gamow Labs IMR-90 Primary-Cell Audit (GRETA, n = 2,124) & Explicit Scope Boundary -->
      <article class="card" style="border-color:rgba(225,29,72,0.42);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge mono" style="border-color:rgba(225,29,72,0.45);color:var(--rose);">2026-12-05</span>
            <span class="badge badge-baseline">PRIMARY-CELL OOD AUDIT &middot; GAMOW LABS GRETA (IMR-90, n = 2,124)</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">Scope boundary: cancer cell lines only &mdash; NOT validated on healthy primary tissue</span>
        </div>
        <h2 style="margin:0 0 8px;font-size:1.15rem;">
          Independent benchmark in non-cancerous primary human fibroblasts (Gamow Labs IMR-90, 2,124 drugs) confirms CellGemma does not generalize to healthy primary cells.
        </h2>
        <div class="grid grid-2" style="gap:12px;margin-top:8px;">
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.88rem;display:block;margin-bottom:6px;">Key Empirical Findings (<a href="https://gamowlabs.com/cellgemma-does-not-reproduce-real-drug-responses" target="_blank" rel="noopener">Gamow Labs, Dec 3, 2026 &#8599;</a>)</strong>
            <ul style="margin:0;padding-left:18px;font-size:0.82rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Control inversion in IMR-90 lung fibroblasts:</strong> Real GRETA RNA-seq ranked ferroptosis control <code>RSL3</code> <strong>#24 / 2,152</strong> vs. CellGemma <strong>#1,414</strong>, while non-ferroptotic <code>staurosporine</code> ranked <strong>#237</strong> in CellGemma vs. ~1,450&ndash;2,150 measured.</li>
              <li><strong>Near-random OOD drug clustering &amp; triage:</strong> Across <code>393</code> active compounds, top-50 genes captured <strong>~4%</strong> of real shift (vs. <code>40%</code> lab replicate), 49 Hallmark sets hit Spearman <strong>0.14</strong> (vs. <code>0.63</code>), drug-family clustering scored <strong>0.52 pooled AUROC</strong> (chance <code>0.50</code>, vs. <code>0.82&ndash;0.94</code> in GRETA), and active vs. inactive separation was <strong>54%</strong>.</li>
              <li><strong>Constitutive template collapse:</strong> CellGemma called <code>967</code> UP and <code>1,405</code> DOWN genes across &ge;25% of all compounds (<code>2.7&times;</code> real overlap), and missed all 9 lipophilic statins on an IPF signature (<code>#1,403</code> avg vs. <code>#18&ndash;59</code> real; rank correlation <code>0.019</code>).</li>
            </ul>
          </div>
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.88rem;display:block;margin-bottom:6px;">What This Means for VirtualCellAtHome (Honest Scope Boundary)</strong>
            <ul style="margin:0;padding-left:18px;font-size:0.82rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Strict domain fence:</strong> VirtualCellAtHome treats CellGemma strictly as an <strong>in-distribution single-cell cancer-line hypothesis engine</strong> (<code>A549</code>, <code>PANC-1</code>, <code>MIA PaCa-2</code>, <code>AsPC-1</code>, <code>A-427</code>, <code>K562</code>) &mdash; <em>not</em> a validated predictor for healthy primary organs, fibrosis, or primary immune cells.</li>
              <li><strong>Real clinical safety instead of predicted organ stress:</strong> For human organ toxicity, rely on our integrated FDA/ChEMBL <a href="/results">OrganTox-NAM (MIT, 2,120 drugs)</a> guardrails rather than unvalidated healthy-cell AI predictions.</li>
              <li><strong>Methodological fairness &amp; Wave-2 test:</strong> Gamow Labs fed bulk polyA+ RNA-seq baselines into a scRNA-seq model without cell-template subtraction or documented RDKit SMILES checks. Still, their findings align with our own PRISM <code>r = +0.018</code> global check &mdash; reinforcing why open wet-lab cross-checks and model-agnostic benchmarking matter.</li>
            </ul>
          </div>
        </div>
      </article>

      <!-- 2026-12-05: SMILES Format Audit (PubChem Kekule vs RDKit Aromatic) + Stage-2 Sign Inversion -->
      <article class="card" style="border-color:rgba(217,119,6,0.48);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-baseline mono">2026-12-05</span>
            <span class="badge badge-wetlab">PROMPT &amp; DECODER HYGIENE AUDIT &middot; HF DISCUSSION #9</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">Audit of 448-drug manifest + 26 curated FDA drugs vs. official CellGemma README</span>
        </div>
        <h2 style="margin:0 0 8px;font-size:1.14rem;">
          402/448 compounds in our first Tahoe-derived Speedrun wave used uppercase PubChem Kekul&eacute; SMILES &mdash; upgraded our catalog &amp; clients to RDKit canonical aromatic SMILES.
        </h2>
        <p class="muted" style="margin:0 0 10px;font-size:0.85rem;">
          Independent 900-run <code>bf16</code> calibration by <a href="https://huggingface.co/google/cellgemma-e4b/discussions/9" target="_blank" rel="noopener">Apparro (<code>dsugurtuna/cellgemma-chemistry-bench</code>, HF #9 &#8599;)</a> &mdash; acknowledged directly by Google&rsquo;s model maintainers &mdash; showed that feeding uppercase PubChem / EmeraldBay Kekul&eacute; SMILES (<code>C1=CC=CC=C1</code>) instead of lowercase RDKit canonical aromatic SMILES (<code>c1ccccc1</code>, matching Google&rsquo;s official <code>README.md</code> Panobinostat example) drops cross-format cosine from <strong>+0.726</strong> to <strong>+0.276</strong> (<code>p = 0.0078</code>; e.g., <code>Panobinostat +0.297</code>, <code>Sotorasib +0.065</code>). Auditing our own manifests confirmed that <strong>402/448 (89.7%)</strong> of our initial Tahoe-metadata panel carried uppercase Kekul&eacute; SMILES (and <strong>98/448</strong> carried multi-fragment salt strings), whereas our bundled <code>@TheMemeticist</code> CC BY 4.0 cohort used RDKit aromatic SMILES (<code>2,237</code> aromatic compounds).
        </p>
        <ul style="margin:0;padding-left:18px;font-size:0.83rem;line-height:1.5;color:var(--text-2);">
          <li><strong>Fixed going forward:</strong> Upgraded all <code>CURATED_FDA_DRUGS</code> in <code>worker/src/validation.ts</code> and <code>COMMON_FDA_SMILES</code> / canary prompts in <code>client/virtualcell_worker.py</code> &amp; <code>client/speedrun_portable.py</code> to exact RDKit canonical isomeric aromatic SMILES, and added automatic <code>canonicalize_smiles_rdkit()</code> normalization + <code>rdkit</code> in <code>client/requirements.txt</code>.</li>
          <li><strong>Clean Wave-2 manifest ready (<a href="/assets/data/pdac_wave2_rdkit_clean_448.json" target="_blank" rel="noopener"><code>pdac_wave2_rdkit_clean_448.json</code> &#8599;</a>):</strong> Stripped all <strong>98/98</strong> counterion/hydrate salts (<code>0</code> remaining dot fragments), converted all <strong>392/392</strong> aromatic molecules from Kekul&eacute; to RDKit canonical aromatic SMILES (<code>445/448</code> updated, <code>0</code> parse errors), and tagged <strong>308</strong> PRISM-matched compounds for paired Wave-2 re-scoring while preserving Wave-1 receipts intact.</li>
          <li><strong>Stage-2 Decoder note:</strong> Both HF #9 and independent Apache-2.0 audit <a href="https://github.com/antoine-olivier/cellgemma-xray" target="_blank" rel="noopener"><code>antoine-olivier/cellgemma-xray</code> &#8599;</a> also documented tail sign inversion across all 12 single-cell Stage-2 <code>ExpressionDecoder</code>s (<code>50.8%</code> of tail <code>+GENE</code> tokens decode <code>&lt; 0</code>). VirtualCellAtHome preserves official README parity by default and surfaces raw Stage-1 direction cleanly alongside decoded shifts.</li>
        </ul>
      </article>

      <!-- 2026-12-05: DepMap PRISM 19Q4 Wet-Lab Viability Cross-Check + MCF-7 HLTH-20515 Benchmark -->
      <article class="card" style="border-color:rgba(5,150,105,0.45);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-consensus mono">2026-12-05</span>
            <span class="badge badge-wetlab">WET-LAB CELL-KILLING CHECK &middot; DEPMAP PRISM 19Q4 (CC-BY-4.0)</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">275/448 drugs matched in PANC-1, MIA PaCa-2, AsPC-1 &amp; A549 (2.5 &micro;M)</span>
        </div>
        <h2 style="margin:0 0 8px;font-size:1.18rem;">
          Real DepMap PRISM viability confirmed top PDAC hits (Trametinib, Homoharringtonine, Cobimetinib) &mdash; while proving global RNA-vs-killing correlation is near zero (r = +0.018).
        </h2>
        <div class="grid grid-2" style="gap:12px;margin-top:10px;">
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.90rem;display:block;margin-bottom:6px;">1. Honest Global Signal vs. Extreme-Tail Enrichment (n = 275 Matched Drugs)</strong>
            <ul style="margin:0 0 8px;padding-left:18px;font-size:0.83rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Global correlation is flat:</strong> Across all 275 matched compounds, <code>0.5 &micro;M</code> CellGemma fast anti-prolif residuals vs. real <code>2.5 &micro;M</code> PRISM cell killing (<code>-LFC</code>) yielded <strong>PDAC 3-line Pearson r = +0.018</strong> (Spearman &rho; = -0.018), MIA PaCa-2 <code>r = +0.081</code>, and A549 <code>r = -0.008</code>. Transcriptional shift alone does not predict cell death across an unfiltered library.</li>
              <li><strong>Modest Top-20 tail enrichment:</strong> In <strong>MIA PaCa-2</strong>, <strong>6/20 (30%)</strong> of our Top-20 hits were real PRISM killers (<code>LFC &le; -1.0</code>) vs. <code>17.1%</code> base rate and <code>2/20</code> in the Bottom-20. In <strong>PANC-1</strong>, <strong>4/20 (20%)</strong> vs. <code>9.5%</code> base rate and <code>1/20</code> in Bottom-20.</li>
              <li><strong>Broad Repurposing Hub clinical-phase audit (346/448 matched, CC-BY-4.0):</strong> <code>297</code> Launched, <code>32</code> Phase 1&ndash;3, <code>10</code> Preclinical, <strong><code>7</code> Withdrawn</strong>, and <code>102</code> post-2020/unmatched compounds.</li>
            </ul>
          </div>
          <div class="card" style="padding:12px 14px;background:var(--surface-2);overflow-x:auto;">
            <strong style="font-size:0.90rem;display:block;margin-bottom:6px;">2. Per-Drug PRISM 19Q4 Wet-Lab Verification (Negative LFC = Real Cell Killing)</strong>
            <table style="font-size:0.78rem;margin:0;">
              <thead>
                <tr><th>Drug</th><th>CG PDAC</th><th>PRISM PDAC</th><th>PANC-1 / MIA / AsPC-1</th><th>Status</th></tr>
              </thead>
              <tbody>
                <tr><td><strong>Trametinib</strong></td><td class="mono">+9.64</td><td class="mono" style="color:var(--emerald);font-weight:700;">-1.45</td><td class="mono">+0.56 / -2.21 / -2.71</td><td>Confirmed killer (PANC-1 resistant)</td></tr>
                <tr><td><strong>Homoharringtonine</strong></td><td class="mono">+9.18</td><td class="mono" style="color:var(--emerald);font-weight:700;">-4.69</td><td class="mono">-3.00 / -4.46 / -6.60</td><td>Potent pan-cancer killer (-4.14 med)</td></tr>
                <tr><td><strong>Cobimetinib</strong></td><td class="mono">+8.18</td><td class="mono" style="color:var(--emerald);font-weight:700;">-1.69</td><td class="mono">+0.51 / -2.34 / -3.24</td><td>Confirmed MEK killer (A549 -5.32)</td></tr>
                <tr><td><strong>Berberine</strong></td><td class="mono">+4.94</td><td class="mono">-0.54</td><td class="mono">-0.58 / -0.86 / -0.20</td><td>Modest inhibition (A549 -0.38)</td></tr>
                <tr><td><strong>Crizotinib / Busulfan</strong></td><td class="mono">+8.10 / +7.81</td><td class="mono">-0.09 / -0.22</td><td class="mono">near 0 across PDAC</td><td>Inert in PRISM at 2.5 &micro;M</td></tr>
                <tr><td><strong>Furosemide / Bumetanide</strong></td><td class="mono">+0.68 / +2.19</td><td class="mono">+0.13 / -0.05</td><td class="mono">near 0 across PDAC</td><td>Inert in PRISM (RNA &ne; cell death)</td></tr>
              </tbody>
            </table>
          </div>
        </div>
      </article>

      <article class="card" style="border-color:rgba(217,119,6,0.42);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-baseline mono">2026-12-05</span>
            <span class="badge">COMMUNITY BENCHMARK CITATION &middot; MCF-7 L1000 &amp; OOD COLLAPSE (CC-BY-4.0)</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">Garibaldi 2026 (<a href="https://zenodo.org/records/24869680" target="_blank" rel="noopener">Zenodo 24869680 &#8599;</a> &middot; <a href="https://github.com/ifeigen/hlth-20515-cellgemma" target="_blank" rel="noopener">GitHub &#8599;</a>)</span>
        </div>
        <h3 style="margin:0 0 6px;font-size:1.05rem;">External Audit on Exact Same Model Revision (6212145e): 78.5% Single-Gene Sparsity &amp; 52% OOD Heart Collapse &rarr; Automated &lt;500-Token Gate Now Live</h3>
        <p style="margin:0;font-size:0.84rem;line-height:1.54;">
          Across <strong>3,369 A100 runs</strong> in <code>MCF-7</code> breast cancer (<code>2,251</code> launched drugs @ <code>10 &micro;M</code>), healthy cardiomyocytes, and lung <code>AT1/AT2</code> (<a href="https://github.com/Okidoki9903/unsolved-science/pull/4568" target="_blank" rel="noopener">Unsolved Science HLTH-20515</a>), CellGemma skipped target gene <code>ERBB2</code> <strong>78.5%</strong> of the time on a 400-drug scaffold-disjoint LINCS L1000 benchmark (Stage 2 AUROC <code>0.557</code> vs. ECFP4 Ridge <code>0.661</code>), though conditional on emission (<code>n=86</code>) Stage 1 tracked wet-lab data (<code>partial &rho; = 0.280, p = 0.0095</code>). Critically, <strong>36.7%</strong> of pooled tokens were duplicate gene tokens, cross-seed <code>T=0.7</code> Jaccard was <code>0.25&ndash;0.36</code>, and <strong>52.0% (92/177) of out-of-distribution cardiomyocyte runs collapsed under 50 tokens</strong> (median <code>22</code>, confounding doxorubicin cardiotoxicity at <code>&rho; = 0.812</code>). In direct response, VirtualCellAtHome now runs an automated <strong><code>&lt;500</code>-token OOD Collapse Gate</strong> on <code>/api/atlas/:id</code> and <code>/atlas</code> so short collapsed runs are explicitly flagged <strong>UNASSESSED</strong> instead of appearing &ldquo;safe.&rdquo;
        </p>
      </article>

      <article class="card" style="border-color:rgba(190,18,60,0.36);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-baseline mono">2026-12-05</span>
            <span class="badge">CLINICAL ORGAN-SAFETY GUARDRAILS &middot; ORGANTOX-NAM (MIT)</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">Shams Ur Rehman, MBBS (<a href="https://github.com/shamsburki/organtox-nam/tree/25c8c9f41dcfe6a34a3b53dd0e7361ca77539f59" target="_blank" rel="noopener">shamsburki/organtox-nam @ 25c8c9f4 &#8599;</a> &middot; MIT License)</span>
        </div>
        <h3 style="margin:0 0 6px;font-size:1.05rem;">2,120 FDA/ChEMBL Organ-Safety Profiles Integrated Live: 301/448 of Our Screened Drugs Flagged for Known Boxed Warnings, Withdrawals &amp; 5-Organ Risk</h3>
        <p style="margin:0;font-size:0.84rem;line-height:1.54;">
          <strong>OrganTox-NAM</strong> evaluated <code>2,178</code> deterministic <code>bf16</code> CellGemma runs across 19 primary human lineages (6 organs) and 891 organic drugs harmonized from <strong>FDA NCTR DILIrank 2.0</strong> (liver), <strong>FDA DICTrank</strong> (heart), <strong>ChEMBL v34</strong> drug withdrawals, and <strong>OpenFDA</strong> boxed warnings &mdash; finding zero-shot CellGemma trailed chemistry baselines on clinical liver (AUROC <code>0.554</code> vs <code>0.740</code>) and heart toxicity (AUROC <code>0.456</code> vs <code>0.767</code>, with <code>26.1%</code> collapse &amp; <code>25.4%</code> plus-only collapse in cardiomyocytes). Using OrganTox-NAM&rsquo;s <strong>MIT-licensed</strong> master safety table (<a href="/assets/data/organ_tox_guardrails.json" target="_blank" rel="noopener">2,120 drugs bundled with verbatim MIT notice</a>), cross-checking our own 448-drug PDAC/lung panel matched <strong>301/448 drugs</strong> &mdash; flagging <strong>97 FDA Boxed Warnings</strong>, <strong>12 ChEMBL Withdrawals</strong> (including <code>Berberine</code>, <code>Valdecoxib</code>, <code>Rimonabant</code>, <code>Terfenadine</code>, <code>Tolcapone</code>), and <strong>149 severe 5-organ FDA tox flags</strong> (e.g., <code>DICTrank most</code> heart risk on <code>Trametinib</code>, <code>Encorafenib</code>, <code>Cobimetinib</code>, <code>Panobinostat</code>). All flags now display live on <code>/atlas</code> and Cell Studio.
        </p>
      </article>

      <!-- 2026-12-04: Multi-Line Cancer Screen Audit -->
      <article class="card" style="border-color:rgba(2,132,199,0.42);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
            <span class="badge badge-wetlab mono">2026-12-04</span>
            <span class="badge badge-consensus">MULTI-LINE SCREEN AUDIT &middot; 5,613 SCREENS (5 LINES &times; 3 DOSES)</span>
          </div>
          <span class="mono muted" style="font-size:0.74rem;">12/14 campaign panels complete &middot; model SHA <code>6212145e0131</code></span>
        </div>
        <h2 style="margin:0 0 8px;font-size:1.18rem;">
          In 448 matched drugs across 3 pancreatic cancer lines (0.5 &micro;M), KRAS/MAPK inhibitors surfaced in the Top 10 &mdash; while our self-audit exposed 80.6% summary-gauge saturation.
        </h2>
        <div class="grid grid-2" style="gap:12px;margin-top:10px;">
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.90rem;display:block;margin-bottom:6px;">1. Biological Sanity Signal: KRAS/MAPK Inhibitors &amp; Salt-Form Consistency in PDAC</strong>
            <p style="margin:0 0 8px;font-size:0.84rem;line-height:1.5;">
              Ranking all <strong>448 matched compounds</strong> at <code>0.5 &micro;M</code> across <strong>PANC-1</strong>, <strong>MIA PaCa-2</strong>, and <strong>AsPC-1</strong> using unsaturated mean-centered gene residuals placed established KRAS/MAPK-pathway inhibitors right at the top:
            </p>
            <ul style="margin:0 0 8px;padding-left:18px;font-size:0.83rem;line-height:1.5;color:var(--text-2);">
              <li><strong>#1 Trametinib</strong> (<code>+9.64</code> mean PDAC; <code>+20.54</code> MIA PaCa-2) &mdash; FDA MEK1/2 inhibitor (<a href="/studio?cell=MIA%20PaCa-2&amp;drug=Trametinib&amp;dose=0.5">Studio</a>)</li>
              <li><strong>#4 Encorafenib</strong> (<code>+9.15</code>, BRAF), <strong>#6 BI-3406</strong> (<code>+8.40</code>, SOS1::KRAS), <strong>#9 Cobimetinib</strong> (<code>+8.18</code>, MEK1/2)</li>
              <li><strong>Internal chemical consistency:</strong> <strong>Belumosudil</strong> (#5, <code>+9.03</code>) &amp; <strong>Belumosudil (mesylate)</strong> (#7, <code>+8.26</code>) and <strong>(S)-Crizotinib</strong> (#8, <code>+8.23</code>) &amp; <strong>crizotinib</strong> (#10, <code>+8.10</code>) clustered right beside each other.</li>
            </ul>
            <p class="muted" style="margin:0;font-size:0.78rem;">
              <strong>Most PDAC-selective surprise leads (PDAC &minus; Lung residual at 0.5 &micro;M):</strong> <strong>Roxadustat</strong> (<code>+7.54</code> PDAC vs <code>+0.79</code> Lung, &Delta;<code>+6.75</code>), plus structurally related isoquinoline alkaloids <strong>Palmatine (chloride)</strong> (&Delta;<code>+6.73</code>) and <strong>Berberine (chloride hydrate)</strong> (&Delta;<code>+5.68</code>). <em>In silico leads only &mdash; unvalidated in wet lab.</em>
            </p>
          </div>
          <div class="card" style="padding:12px 14px;background:var(--surface-2);">
            <strong style="font-size:0.90rem;display:block;margin-bottom:6px;">2. Honest Methodological Findings: Gauge Saturation, Line Echoes &amp; Dose Decay</strong>
            <ul style="margin:0 0 8px;padding-left:18px;font-size:0.83rem;line-height:1.5;color:var(--text-2);">
              <li><strong>Summary gauge saturation (80.6%):</strong> Across <code>67,356</code> <code>pathway_12</code> scores in Tier 1 Speedrun, <strong>54,310 (80.6%)</strong> hit <code>|val| &ge; 99</code> due to <code>100&middot;tanh(...)</code> compression. Rigorous ranking must always use the unsaturated <code>compact_genes</code> log-odds, not the summary gauge.</li>
              <li><strong>Line-specific recurring background genes (0.5 &micro;M, n=448/line):</strong> Every baseline produces recurring movers across unrelated drugs: <code>-GNB1</code> (79%) &amp; <code>-MT-CO3</code> (71%) in MIA PaCa-2; <code>-RAP1B</code> (63%) in A-427; <code>-UBB</code> (60%) in AsPC-1; <code>-VCL</code> (58%) in PANC-1; <code>+HSP90AA1</code> (45%) in A549.</li>
              <li><strong>Cross-line &amp; 100&times; dose patterns:</strong> On distinct SHA-256 baselines at <code>0.5 &micro;M</code>, <code>PANC-1</code> vs <code>A549</code> showed the highest drug-centered marker correlation (<code>r = 0.760</code> vs <code>0.316&ndash;0.444</code> for other pairs). Across <code>0.05 &rarr; 0.5 &rarr; 5 &micro;M</code>, within-line residual correlation decays cleanly (<code>r = 0.40&ndash;0.46</code> across 10&times;; <code>r = 0.32&ndash;0.39</code> across 100&times;), with mean shift amplitude rising from <code>0.05 &rarr; 0.5 &micro;M</code> in all 5 lines and plateauing at <code>5 &micro;M</code>.</li>
            </ul>
          </div>
        </div>
      </article>

      <!-- 2026-12-03: PDAC Loop-Diuretic Rank Reversal & di-omics K562 Wet-Lab Calibration -->
      <div class="grid grid-2" style="gap:14px;">
        <article class="card" style="border-color:rgba(217,119,6,0.40);">
          <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:6px;">
            <span class="badge badge-baseline mono">2026-12-03</span>
            <a href="/pdac" style="font-size:0.80rem;font-weight:600;">Open /pdac benchmark &rarr;</a>
          </div>
          <h3 style="margin:0 0 6px;font-size:1.02rem;">PDAC 3-Drug Loop-Diuretic Rank Reversal (Fast vs Full 8K)</h3>
          <p style="margin:0;font-size:0.84rem;line-height:1.52;">
            <strong>Furosemide</strong> ranked <strong>#1</strong> on the published DepMap bulk-RNA fast screen (<code>16.014</code> vs Piretanide <code>8.469</code>, Bumetanide <code>-0.133</code>), yet dropped to <strong>Rank #3</strong> in <em>both</em> pre-registered full 8,192-token decoder protocols on pinned Tahoe single-cell baselines (<strong>v1:</strong> <code>0.0075</code> vs <code>0.0510</code> / <code>0.0431</code>; <strong>v2:</strong> <code>0.0047</code> vs <code>0.0082</code> / <code>0.0273</code>). Fast screens are triage leads, not verdicts.
          </p>
        </article>

        <article class="card" style="border-color:rgba(14,165,233,0.40);">
          <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:6px;">
            <span class="badge badge-wetlab mono">2026-12-03</span>
            <a href="/di-omics" style="font-size:0.80rem;font-weight:600;">Open /di-omics benchmark &rarr;</a>
          </div>
          <h3 style="margin:0 0 6px;font-size:1.02rem;">K562 Wet-Lab Perturb-seq Calibration Check (20 Knockdowns)</h3>
          <p style="margin:0;font-size:0.84rem;line-height:1.52;">
            Independent CPU rescoring against real Replogle et al. K562 Perturb-seq measurements showed CellGemma (mean <code>r = 0.110</code>) outperformed the wrong-gene negative control (<code>0.083</code>), <strong>but trailed the leave-one-out K562 perturbation mean (<code>0.170</code>) and shipped mean-shift baseline (<code>0.152</code>)</strong> &mdash; confirming why real wet-lab validation remains mandatory.
          </p>
        </article>
      </div>
    </section>

    <section class="card" style="margin-bottom:20px;border-color:rgba(2,132,199,0.42);background:var(--surface-1);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <span class="badge badge-wetlab mono">2026-12-02</span>
          <span class="badge badge-consensus">FEATURED COHORT FINDING &middot; STAGE-1 SIGNED RESIDUAL TOKENS (CELLGEMMA FIXED)</span>
        </div>
        <span id="findings-generated-at" class="mono muted" style="font-size:0.76rem;">Loading /assets/data/cohort_findings.json...</span>
      </div>
      <h2 id="featured-headline" style="margin:0 0 10px;font-size:1.22rem;">
        In 64 A549 5 uM runs (2,016 pairs), Memantine &amp; Baclofen share 25/40 signed genes (24/40 filtered), while Oxcarbazepine &amp; Carbamazepine lead at K=40 (49/80).
      </h2>
      <p id="featured-claim" style="margin:0 0 12px;color:var(--text-2);font-size:0.93rem;line-height:1.58;">
        Loading verified A549 cohort summary...
      </p>
      <div id="featured-active-note" class="mono" style="font-size:0.80rem;color:var(--cyan);padding:9px 12px;border-radius:9px;background:rgba(2,132,199,0.08);border:1px solid rgba(2,132,199,0.24);">
        Loading active cohort sensitivity summary...
      </div>
    </section>

    <section class="grid grid-3" style="margin-bottom:20px;">
      <div class="card" style="border-color:rgba(2,132,199,0.38);">
        <span class="badge" style="margin-bottom:8px;border-color:rgba(2,132,199,0.45);color:var(--cyan);">199-PANEL CURVEBALL NULL (K=20)</span>
        <h3 style="margin:0 0 8px;font-size:1.00rem;">Exceeds Degree-Preserving Chance</h3>
        <div id="curveball-summary" class="mono" style="font-size:0.80rem;color:var(--text-2);line-height:1.6;margin-bottom:8px;">
          Loading 199-panel Curveball null...
        </div>
        <p id="curveball-caveat" style="margin:0;color:var(--muted);font-size:0.80rem;line-height:1.45;">
          Curveball holds row/column degrees fixed but breaks correlated gene modules; it is NOT biological significance.
        </p>
      </div>

      <div class="card" style="border-color:rgba(217,119,6,0.40);">
        <span class="badge badge-baseline" style="margin-bottom:8px;">STRONGEST ALTERNATIVE EXPLANATION</span>
        <h3 style="margin:0 0 8px;font-size:1.00rem;">8,192-Token Cap, Winner&rsquo;s Curse &amp; Shared Stress</h3>
        <p id="confounder-summary" style="margin:0 0 8px;color:var(--text-2);font-size:0.84rem;line-height:1.52;">
          Scanning <strong>2,016 drug pairs</strong> creates winner&rsquo;s curse, single <code>T=0.7</code> draws carry sampling variance,
          and both <strong>Baclofen</strong> and <strong>Memantine</strong> hit the <code>8,192</code>-token generation cap (vs. cohort median <code>1,636</code>).
          Use the <strong>Exclude 8,192-cap runs</strong> toggle below to test this confounder live.
        </p>
        <p style="margin:0;color:var(--amber);font-size:0.82rem;font-weight:600;">
          Predictions alone establish neither a shared mechanism nor a therapeutic effect.
        </p>
      </div>

      <div class="card" style="border-color:rgba(5,150,105,0.40);display:flex;flex-direction:column;justify-content:space-between;">
        <div>
          <span class="badge badge-consensus" style="margin-bottom:8px;">REVISIT WITH NEW DATA (FIXED MODEL)</span>
          <h3 style="margin:0 0 8px;font-size:1.00rem;">Replicate Test &amp; Local Reproduction</h3>
          <p style="margin:0 0 10px;color:var(--text-2);font-size:0.84rem;line-height:1.52;">
            Keep CellGemma fixed and revisit findings as new runs land (~4&ndash;6 min on 1 RTX 4090 for independent
            <code>T=0.7</code> repeats of candidate + median control pairs). Reproduce on CPU in &lt;3s:
          </p>
          <pre style="margin:0 0 10px;padding:8px 10px;font-size:0.75rem;background:var(--surface-2);border:1px solid var(--border);border-radius:8px;overflow-x:auto;"><code>python tools/verify_a549_curveball.py</code></pre>
        </div>
        <div class="btn-row">
          <a class="btn btn-sm btn-primary" href="/run">Queue Repeats &rarr;</a>
          <a class="btn btn-sm" href="/atlas?task=custom-tahoe-a549-memantine-5-um&amp;compare=custom-tahoe-a549-baclofen-5-um">Compare #1 Pair</a>
        </div>
      </div>
    </section>

    <div class="card" style="margin-bottom:22px;padding:12px 16px;border-color:var(--border-strong);background:var(--surface-2);display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:10px;">
      <div>
        <strong style="color:var(--text);font-size:0.88rem;">Honest Null-Cycle Rule:</strong>
        <span class="muted" style="font-size:0.86rem;">
          An analysis cycle is explicitly allowed to conclude: <em>&ldquo;No new finding survived the checks.&rdquo;</em>
        </span>
      </div>
      <span class="mono muted" style="font-size:0.75rem;">Pre-registered skepticism &middot; CC0-1.0</span>
    </div>

    <div class="section-title">
      <span>Interactive Sensitivity &amp; Local Challenge Workbench (A549 Full 8K Cohort &middot; 2026-12-02)</span>
      <span id="workbench-cohort-meta" class="mono muted" style="font-size:0.80rem;">Loading cohorts...</span>
    </div>

    <section class="card" style="margin-bottom:22px;">
      <div style="display:flex;flex-wrap:wrap;gap:14px;align-items:center;justify-content:space-between;margin-bottom:16px;padding-bottom:14px;border-bottom:1px solid var(--border);">
        <div style="display:flex;flex-wrap:wrap;gap:10px;align-items:center;">
          <span class="muted mono" style="font-size:0.78rem;">COHORT</span>
          <div class="btn-row" id="cohort-selector" style="margin:0;">
            <button type="button" class="btn btn-sm btn-primary" data-cohort="a549-5um">A549 &middot; 5 uM</button>
            <button type="button" class="btn btn-sm" data-cohort="a549-all">A549 &middot; All Doses</button>
          </div>
        </div>

        <div style="display:flex;flex-wrap:wrap;gap:10px;align-items:center;">
          <span class="muted mono" style="font-size:0.78rem;">RANKING DEPTH</span>
          <div class="btn-row" id="k-selector" style="margin:0;">
            <button type="button" class="btn btn-sm" data-k="10">K = 10</button>
            <button type="button" class="btn btn-sm btn-primary" data-k="20">K = 20</button>
            <button type="button" class="btn btn-sm" data-k="40">K = 40</button>
          </div>
        </div>

        <div style="display:flex;flex-wrap:wrap;gap:14px;align-items:center;">
          <label style="display:inline-flex;align-items:center;gap:8px;cursor:pointer;font-size:0.85rem;color:var(--text);user-select:none;margin:0;">
            <input id="bg-filter-toggle" type="checkbox" checked style="width:16px;height:16px;accent-color:var(--emerald);cursor:pointer;" />
            <span>Exclude &ge;50% BG genes</span>
          </label>
          <label style="display:inline-flex;align-items:center;gap:8px;cursor:pointer;font-size:0.85rem;color:var(--amber);user-select:none;margin:0;" title="Try Another Explanation: remove runs that hit the 8,192-token generation cap and recompute all pairwise overlaps live in-browser">
            <input id="exclude-cap-toggle" type="checkbox" style="width:16px;height:16px;accent-color:var(--amber);cursor:pointer;" />
            <span>Exclude 8,192-cap truncated runs</span>
          </label>
        </div>
      </div>

      <div id="cap-challenge-banner" style="display:none;margin-bottom:14px;padding:10px 14px;border-radius:10px;border:1px solid rgba(217,119,6,0.45);background:rgba(251,191,36,0.12);font-size:0.84rem;color:var(--amber);"></div>

      <div class="grid" style="grid-template-columns:repeat(auto-fit,minmax(125px,1fr));gap:10px;margin-bottom:18px;">
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">Runs / Pairs</div>
          <div class="stat-val" id="stat-runs-pairs" style="font-size:1.08rem;">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">Median</div>
          <div class="stat-val" id="stat-median" style="font-size:1.18rem;">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">Mean</div>
          <div class="stat-val" id="stat-mean" style="font-size:1.18rem;">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">p90</div>
          <div class="stat-val" id="stat-p90" style="font-size:1.18rem;color:var(--cyan);">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">p99</div>
          <div class="stat-val" id="stat-p99" style="font-size:1.18rem;color:var(--amber);">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">Max</div>
          <div class="stat-val" id="stat-max" style="font-size:1.18rem;color:var(--emerald);">&mdash;</div>
        </div>
        <div class="card" style="padding:10px 12px;background:var(--surface-2);">
          <div class="stat-label">BG Removed</div>
          <div class="stat-val" id="stat-bg-removed" style="font-size:1.18rem;color:var(--rose);">&mdash;</div>
        </div>
      </div>

      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <h3 style="margin:0;font-size:1.02rem;">Top 15 Distinctive Pairs</h3>
        <span class="muted" style="font-size:0.80rem;">Click any pair row to inspect its exact shared <code>+UP</code> and <code>-DOWN</code> signed residual genes.</span>
      </div>

      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>#</th>
              <th>Drug A</th>
              <th>Drug B</th>
              <th>Shared Signed Genes</th>
              <th>vs. Median</th>
              <th>Up / Down Split</th>
              <th>Action</th>
            </tr>
          </thead>
          <tbody id="top-pairs-tbody">
            <tr><td colspan="7" class="muted mono" style="text-align:center;">Loading cohort findings...</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <div class="section-title">
      <span>Panel-Wide Background Frequency Table (K=20)</span>
      <span class="muted" style="font-size:0.80rem;">Distinguish recurring panel background from drug-specific movers</span>
    </div>

    <section class="card" style="margin-bottom:24px;">
      <p class="muted" style="margin:0 0 12px;font-size:0.86rem;">
        Signed residual genes appearing in top-20 up or top-20 down lists across a high fraction of runs in the selected cohort.
        Genes at <strong>&ge; 50%</strong> (such as <code>-FTH1</code> at 60.9% in A549 5 uM) are removed when the background filter toggle is enabled.
      </p>
      <div style="overflow-x:auto;max-height:420px;overflow-y:auto;">
        <table>
          <thead>
            <tr>
              <th>Signed Token</th>
              <th>Gene</th>
              <th>Dir</th>
              <th>Runs</th>
              <th style="min-width:180px;">Panel Frequency</th>
              <th>Status</th>
            </tr>
          </thead>
          <tbody id="bg-freq-tbody">
            <tr><td colspan="6" class="muted mono" style="text-align:center;">Loading background frequencies...</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <div class="section-title" id="contributing-runs">
      <span>Contributing Runs Traceability</span>
      <span id="runs-trace-meta" class="mono muted" style="font-size:0.80rem;">Every receipt in the cohort denominator</span>
    </div>

    <section class="card" style="margin-bottom:24px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:12px;">
        <p class="muted" style="margin:0;font-size:0.85rem;">
          Every published run included in the active cohort denominator. Click any receipt ID to inspect its full decoded profile in <code>/atlas</code>.
        </p>
        <input id="runs-filter-input" type="search" placeholder="Filter runs by drug or receipt ID..." style="max-width:280px;padding:7px 11px;font-size:0.84rem;" />
      </div>
      <div style="overflow-x:auto;max-height:420px;overflow-y:auto;">
        <table>
          <thead>
            <tr>
              <th>Drug</th>
              <th>Dose</th>
              <th>Receipt ID</th>
              <th>Signed Genes (+Up / -Dn)</th>
              <th>Emitted Tokens</th>
              <th>Cap Status</th>
            </tr>
          </thead>
          <tbody id="contributing-runs-tbody">
            <tr><td colspan="6" class="muted mono" style="text-align:center;">Loading contributing runs...</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <script>
      (function () {
        let findingsData = null;
        let activeCohortId = "a549-5um";
        let activeK = 20;
        let activeFiltered = true;
        let excludeCapped = false;
        let expandedPairIdx = 0;
        let runsQuery = "";

        function el(id) { return document.getElementById(id); }
        function esc(s) {
          return String(s == null ? "" : s)
            .replace(/&/g, "&amp;")
            .replace(/</g, "&lt;")
            .replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;")
            .replace(/'/g, "&#39;");
        }

        function getActiveCohort() {
          if (!findingsData || !Array.isArray(findingsData.cohorts)) return null;
          return findingsData.cohorts.find(function (c) { return c.cohort_id === activeCohortId; }) || findingsData.cohorts[0] || null;
        }

        function getCutoffKey() {
          return "k" + activeK + "_" + (activeFiltered ? "filtered" : "raw");
        }

        function computeLiveSubsetCutoff(cohort, k, filtered, dropCapped) {
          const allRuns = Array.isArray(cohort.runs) ? cohort.runs : [];
          const runs = dropCapped ? allRuns.filter(function (r) { return !r.hit_8192_cap; }) : allRuns;
          const n = runs.length;
          if (n < 2) {
            return {
              n_runs: n,
              n_pairs: 0,
              k_per_direction: k,
              filtered_bg_50pct: filtered,
              bg_genes_removed: 0,
              median: 0,
              mean: 0,
              p90: 0,
              p99: 0,
              max: 0,
              top_pairs: [],
            };
          }

          const counts = Object.create(null);
          const rawSets = runs.map(function (r) {
            const up = (r.top40_up || []).slice(0, k);
            const dn = (r.top40_dn || []).slice(0, k);
            const s = new Set();
            for (let i = 0; i < up.length; i++) {
              const sg = "+" + up[i];
              if (!s.has(sg)) { s.add(sg); counts[sg] = (counts[sg] || 0) + 1; }
            }
            for (let i = 0; i < dn.length; i++) {
              const sg = "-" + dn[i];
              if (!s.has(sg)) { s.add(sg); counts[sg] = (counts[sg] || 0) + 1; }
            }
            return s;
          });

          const bgSet = new Set();
          Object.keys(counts).forEach(function (sg) {
            if (counts[sg] / n >= 0.5) bgSet.add(sg);
          });

          const sets = filtered
            ? rawSets.map(function (s) {
                const out = new Set();
                s.forEach(function (sg) { if (!bgSet.has(sg)) out.add(sg); });
                return out;
              })
            : rawSets;

          const overlaps = [];
          const pairRows = [];
          for (let i = 0; i < n; i++) {
            const si = sets[i];
            for (let j = i + 1; j < n; j++) {
              const sj = sets[j];
              let cnt = 0;
              const sharedUp = [];
              const sharedDn = [];
              si.forEach(function (sg) {
                if (sj.has(sg)) {
                  cnt++;
                  if (sg.charAt(0) === "+") sharedUp.push(sg.slice(1));
                  else sharedDn.push(sg.slice(1));
                }
              });
              overlaps.push(cnt);
              pairRows.push({ cnt: cnt, i: i, j: j, sharedUp: sharedUp, sharedDn: sharedDn });
            }
          }

          overlaps.sort(function (a, b) { return a - b; });
          const m = overlaps.length;
          const mid = Math.floor(m / 2);
          const med = m % 2 === 1 ? overlaps[mid] : (overlaps[mid - 1] + overlaps[mid]) / 2;
          const sum = overlaps.reduce(function (acc, v) { return acc + v; }, 0);
          const meanVal = Math.round((sum / m) * 100) / 100;
          const p90 = overlaps[Math.floor(0.90 * (m - 1))];
          const p99 = overlaps[Math.floor(0.99 * (m - 1))];
          const maxVal = overlaps[m - 1];

          pairRows.sort(function (a, b) {
            if (b.cnt !== a.cnt) return b.cnt - a.cnt;
            return runs[a.i].label.localeCompare(runs[b.i].label);
          });

          const topPairs = pairRows.slice(0, 15).map(function (pr) {
            const ra = runs[pr.i];
            const rb = runs[pr.j];
            return {
              task_a: ra.id,
              label_a: ra.label,
              drug_a: ra.drug,
              total_tokens_a: ra.total_tokens,
              hit_8192_cap_a: ra.hit_8192_cap,
              task_b: rb.id,
              label_b: rb.label,
              drug_b: rb.drug,
              total_tokens_b: rb.total_tokens,
              hit_8192_cap_b: rb.hit_8192_cap,
              shared_count: pr.cnt,
              possible_max: 2 * k,
              ratio_vs_median: Math.round((pr.cnt / Math.max(med, 0.5)) * 100) / 100,
              shared_up: pr.sharedUp,
              shared_down: pr.sharedDn,
            };
          });

          return {
            n_runs: n,
            n_pairs: m,
            k_per_direction: k,
            filtered_bg_50pct: filtered,
            bg_genes_removed: filtered ? bgSet.size : 0,
            median: med,
            mean: meanVal,
            p90: p90,
            p99: p99,
            max: maxVal,
            top_pairs: topPairs,
          };
        }

        function updateButtons() {
          document.querySelectorAll("#cohort-selector button").forEach(function (btn) {
            const isSel = btn.getAttribute("data-cohort") === activeCohortId;
            btn.classList.toggle("btn-primary", isSel);
            btn.style.color = isSel ? "#04101c" : "";
          });
          document.querySelectorAll("#k-selector button").forEach(function (btn) {
            const isSel = Number(btn.getAttribute("data-k")) === activeK;
            btn.classList.toggle("btn-primary", isSel);
            btn.style.color = isSel ? "#04101c" : "";
          });
          const cb = el("bg-filter-toggle");
          if (cb) cb.checked = activeFiltered;
          const capCb = el("exclude-cap-toggle");
          if (capCb) capCb.checked = excludeCapped;
        }

        function renderFeaturedSummary(cohort, cutoff, activeRunsCount, activePairsCount) {
          if (!cohort || !cutoff) return;
          const top = Array.isArray(cutoff.top_pairs) && cutoff.top_pairs.length ? cutoff.top_pairs[0] : null;
          const k20Raw = cohort.cutoffs && cohort.cutoffs.k20_raw;
          const k20Filt = cohort.cutoffs && cohort.cutoffs.k20_filtered;
          const k40Filt = cohort.cutoffs && cohort.cutoffs.k40_filtered;
          const rawTop = k20Raw && k20Raw.top_pairs && k20Raw.top_pairs[0];
          const filt20Top = k20Filt && k20Filt.top_pairs && k20Filt.top_pairs[0];
          const filt40Top = k40Filt && k40Filt.top_pairs && k40Filt.top_pairs[0];

          const cohortShort = cohort.cohort_id === "a549-5um" ? "A549 5 uM" : "A549 All-Doses";
          if (rawTop && filt20Top && filt40Top) {
            el("featured-headline").textContent =
              "In " + cohort.n_runs + " " + cohortShort + " runs (" + Number(cohort.n_pairs).toLocaleString() + " pairs), " +
              filt20Top.drug_a + " & " + filt20Top.drug_b + " lead at K=20 (" + rawTop.shared_count + "/40 raw, " + filt20Top.shared_count + "/40 filtered), " +
              "while " + filt40Top.drug_a + " & " + filt40Top.drug_b + " lead at K=40 (" + filt40Top.shared_count + "/80).";
            el("featured-claim").innerHTML =
              "In <strong>" + cohort.n_runs + " " + esc(cohortShort) + " runs</strong> (" + Number(cohort.n_pairs).toLocaleString() + " pairs, " +
              (cohort.n_capped_runs || 0) + " hitting the 8,192-token cap), " +
              "<strong>" + esc(rawTop.drug_a) + " &amp; " + esc(rawTop.drug_b) + "</strong> share <strong>" + rawTop.shared_count + " of " + rawTop.possible_max + "</strong> top signed residual genes " +
              "(median <strong>" + k20Raw.median + "</strong>) and <strong>" + filt20Top.shared_count + "/" + filt20Top.possible_max + "</strong> after removing &ge;50% background genes (median <strong>" + k20Filt.median + "</strong>). " +
              "At K=40 filtered, structural analogs <strong>" + esc(filt40Top.drug_a) + " &amp; " + esc(filt40Top.drug_b) + "</strong> rank #1 (" + filt40Top.shared_count + "/" + filt40Top.possible_max + " vs median " + k40Filt.median + ").";
          }

          const cb = cohort.curveball_k20;
          if (cb && cb.raw && cb.filtered_50pct) {
            el("curveball-summary").innerHTML =
              "<div>Raw max <strong>" + cb.raw.observed_max + "</strong> vs null median <strong>" + cb.raw.null_median_max + "</strong> (largest " + cb.raw.null_largest_max + ", " + cb.raw.exceedances + "/" + cb.n_panels + ", p&plusmn;1=" + cb.raw.plus_one_p + ")</div>" +
              "<div>&ge;50% Filtered max <strong>" + cb.filtered_50pct.observed_max + "</strong> vs null median <strong>" + cb.filtered_50pct.null_median_max + "</strong> (largest " + cb.filtered_50pct.null_largest_max + ", " + cb.filtered_50pct.exceedances + "/" + cb.n_panels + ", p&plusmn;1=" + cb.filtered_50pct.plus_one_p + ")</div>" +
              "<div class='muted' style='font-size:0.74rem;margin-top:4px;'>Seed " + cb.seed + " &middot; " + cb.n_panels + " panels &middot; " + cb.elapsed_ms + " ms CPU</div>";
            if (cb.caveat) el("curveball-caveat").textContent = cb.caveat;
          }

          if (top) {
            const modeLabel = activeFiltered ? "BG-Filtered (>=50% removed)" : "Raw Unfiltered";
            const capLabel = excludeCapped ? " · 8,192-cap runs EXCLUDED" : " · All runs included";
            el("featured-active-note").textContent =
              "Active view [" + cohortShort + " · " + activeRunsCount + " runs (" + Number(activePairsCount).toLocaleString() + " pairs) · K=" + activeK + " · " + modeLabel + capLabel + "]: #1 pair is " +
              top.drug_a + " + " + top.drug_b + " (" + top.shared_count + "/" + top.possible_max + " shared signed genes, " +
              Number(top.ratio_vs_median).toFixed(2) + "x median " + cutoff.median + ", " + cutoff.bg_genes_removed + " BG removed).";
          }
        }

        function renderWorkbench() {
          const cohort = getActiveCohort();
          if (!cohort) return;

          let cutoff;
          let activeRunsCount = cohort.n_runs;
          let activePairsCount = cohort.n_pairs;
          const capBanner = el("cap-challenge-banner");

          if (excludeCapped && Array.isArray(cohort.runs) && cohort.runs.length) {
            cutoff = computeLiveSubsetCutoff(cohort, activeK, activeFiltered, true);
            activeRunsCount = cutoff.n_runs;
            activePairsCount = cutoff.n_pairs;
            const dropped = cohort.n_runs - activeRunsCount;
            const top = cutoff.top_pairs && cutoff.top_pairs[0];
            capBanner.style.display = "block";
            capBanner.innerHTML =
              "<strong>Local Confounder Challenge Active:</strong> Excluded <strong>" + dropped + "</strong> run(s) that hit the <code>8,192</code>-token generation cap " +
              "(recomputed live in-browser across <strong>" + activeRunsCount + "</strong> uncapped runs / <strong>" + Number(activePairsCount).toLocaleString() + "</strong> pairs). " +
              (top
                ? "New #1 pair is <strong>" + esc(top.drug_a) + " + " + esc(top.drug_b) + "</strong> (" + top.shared_count + "/" + top.possible_max + " vs median " + cutoff.median + ")."
                : "Not enough uncapped runs remain.");
          } else {
            cutoff = cohort.cutoffs && cohort.cutoffs[getCutoffKey()];
            capBanner.style.display = "none";
          }
          if (!cutoff) return;

          updateButtons();
          renderFeaturedSummary(cohort, cutoff, activeRunsCount, activePairsCount);

          el("workbench-cohort-meta").textContent =
            cohort.title + " · " + Number(activePairsCount).toLocaleString() + " active pairs";
          el("stat-runs-pairs").textContent = activeRunsCount + " / " + Number(activePairsCount).toLocaleString();
          el("stat-median").textContent = String(cutoff.median);
          el("stat-mean").textContent = Number(cutoff.mean).toFixed(2);
          el("stat-p90").textContent = String(cutoff.p90);
          el("stat-p99").textContent = String(cutoff.p99);
          el("stat-max").textContent = String(cutoff.max);
          el("stat-bg-removed").textContent = String(cutoff.bg_genes_removed);

          const pairs = Array.isArray(cutoff.top_pairs) ? cutoff.top_pairs.slice(0, 15) : [];
          if (expandedPairIdx >= pairs.length) expandedPairIdx = -1;

          const tbody = el("top-pairs-tbody");
          if (!pairs.length) {
            tbody.innerHTML = '<tr><td colspan="7" class="muted mono" style="text-align:center;">No pairs available for this cutoff.</td></tr>';
          } else {
            tbody.innerHTML = pairs.map(function (p, idx) {
              const isOpen = idx === expandedPairIdx;
              const cmpUrl = "/atlas?task=" + encodeURIComponent(p.task_a) + "&compare=" + encodeURIComponent(p.task_b);
              const upGenes = Array.isArray(p.shared_up) ? p.shared_up : [];
              const dnGenes = Array.isArray(p.shared_down) ? p.shared_down : [];
              const capPillA = p.hit_8192_cap_a ? ' <span class="badge" style="font-size:0.66rem;border-color:rgba(251,191,36,0.5);color:var(--amber);">8192-cap</span>' : '';
              const capPillB = p.hit_8192_cap_b ? ' <span class="badge" style="font-size:0.66rem;border-color:rgba(251,191,36,0.5);color:var(--amber);">8192-cap</span>' : '';
              const rowHtml =
                '<tr class="clickable-row pair-row" data-pair-idx="' + idx + '" style="' + (isOpen ? 'background:rgba(56,189,248,0.09);' : '') + '">' +
                  '<td class="mono">' + (idx + 1) + '</td>' +
                  '<td><strong>' + esc(p.drug_a) + '</strong>' + capPillA + '<div class="muted mono" style="font-size:0.72rem;">' + esc(p.label_a) + '</div></td>' +
                  '<td><strong>' + esc(p.drug_b) + '</strong>' + capPillB + '<div class="muted mono" style="font-size:0.72rem;">' + esc(p.label_b) + '</div></td>' +
                  '<td class="mono"><strong style="color:var(--emerald);">' + p.shared_count + '</strong> / ' + p.possible_max + '</td>' +
                  '<td class="mono" style="color:var(--cyan);">' + Number(p.ratio_vs_median).toFixed(2) + '&times;</td>' +
                  '<td class="mono"><span style="color:var(--emerald);">+' + upGenes.length + '</span> / <span style="color:var(--rose);">-' + dnGenes.length + '</span></td>' +
                  '<td><a class="btn btn-sm btn-primary" href="' + cmpUrl + '" onclick="event.stopPropagation();">Compare Side-by-Side &rarr;</a></td>' +
                '</tr>';

              if (!isOpen) return rowHtml;

              const upLinks = upGenes.length
                ? upGenes.map(function (g) {
                    return '<a class="badge badge-consensus mono" style="text-decoration:none;font-size:0.74rem;" href="/gene/' + encodeURIComponent(g) + '">+' + esc(g) + '</a>';
                  }).join(" ")
                : '<span class="muted">None</span>';
              const dnLinks = dnGenes.length
                ? dnGenes.map(function (g) {
                    return '<a class="badge badge-down mono" style="text-decoration:none;font-size:0.74rem;" href="/gene/' + encodeURIComponent(g) + '">-' + esc(g) + '</a>';
                  }).join(" ")
                : '<span class="muted">None</span>';

              const detailHtml =
                '<tr style="background:var(--surface-2);">' +
                  '<td colspan="7" style="padding:14px 16px;">' +
                    '<div style="display:grid;gap:10px;">' +
                      '<div class="mono muted" style="font-size:0.75rem;">' +
                        'Receipts: <a href="/atlas?task=' + encodeURIComponent(p.task_a) + '">' + esc(p.task_a) + '</a>' +
                        (p.total_tokens_a ? ' (' + p.total_tokens_a + ' tok)' : '') +
                        ' &middot; <a href="/atlas?task=' + encodeURIComponent(p.task_b) + '">' + esc(p.task_b) + '</a>' +
                        (p.total_tokens_b ? ' (' + p.total_tokens_b + ' tok)' : '') +
                      '</div>' +
                      '<div>' +
                        '<div class="mono" style="font-size:0.75rem;color:var(--emerald);margin-bottom:6px;">CONTRIBUTING SHARED UP GENES (' + upGenes.length + ')</div>' +
                        '<div style="display:flex;flex-wrap:wrap;gap:6px;">' + upLinks + '</div>' +
                      '</div>' +
                      '<div>' +
                        '<div class="mono" style="font-size:0.75rem;color:var(--rose);margin-bottom:6px;">CONTRIBUTING SHARED DOWN GENES (' + dnGenes.length + ')</div>' +
                        '<div style="display:flex;flex-wrap:wrap;gap:6px;">' + dnLinks + '</div>' +
                      '</div>' +
                    '</div>' +
                  '</td>' +
                '</tr>';
              return rowHtml + detailHtml;
            }).join("");

            tbody.querySelectorAll("tr.pair-row").forEach(function (tr) {
              tr.addEventListener("click", function () {
                const idx = Number(tr.getAttribute("data-pair-idx"));
                expandedPairIdx = (expandedPairIdx === idx) ? -1 : idx;
                renderWorkbench();
              });
            });
          }

          renderBackgroundTable(cohort);
          renderContributingRuns(cohort);
        }

        function renderBackgroundTable(cohort) {
          const rows = Array.isArray(cohort.background_k20) ? cohort.background_k20 : [];
          const tbody = el("bg-freq-tbody");
          if (!rows.length) {
            tbody.innerHTML = '<tr><td colspan="6" class="muted mono" style="text-align:center;">No background frequency data found.</td></tr>';
            return;
          }
          tbody.innerHTML = rows.map(function (r) {
            const pct = Number(r.pct || 0);
            const barColor = r.is_high_bg ? "var(--amber)" : (r.direction === "up" ? "var(--emerald)" : "var(--cyan)");
            const statusHtml = r.is_high_bg
              ? '<span class="badge" style="border-color:rgba(251,191,36,0.5);color:var(--amber);background:rgba(251,191,36,0.10);">Filtered at &ge;50%</span>'
              : (pct >= 35
                  ? '<span class="badge" style="border-color:rgba(56,189,248,0.4);color:var(--cyan);">Common (&ge;35%)</span>'
                  : '<span class="muted mono" style="font-size:0.76rem;">Background</span>');
            return (
              '<tr>' +
                '<td class="mono"><strong>' + esc(r.signed_gene) + '</strong></td>' +
                '<td><a class="mono" href="/gene/' + encodeURIComponent(r.gene) + '"><strong>' + esc(r.gene) + '</strong></a></td>' +
                '<td><span class="badge ' + (r.direction === "up" ? "badge-consensus" : "badge-down") + '">' + esc(String(r.direction || "").toUpperCase()) + '</span></td>' +
                '<td class="mono">' + r.count + ' / ' + r.total + '</td>' +
                '<td>' +
                  '<div style="display:flex;align-items:center;gap:8px;">' +
                    '<div style="flex:1;height:8px;border-radius:999px;background:rgba(148,163,184,0.16);overflow:hidden;">' +
                      '<div style="width:' + Math.min(100, pct).toFixed(1) + '%;height:100%;background:' + barColor + ';"></div>' +
                    '</div>' +
                    '<span class="mono" style="min-width:46px;text-align:right;font-size:0.80rem;">' + pct.toFixed(1) + '%</span>' +
                  '</div>' +
                '</td>' +
                '<td>' + statusHtml + '</td>' +
              '</tr>'
            );
          }).join("");
        }

        function renderContributingRuns(cohort) {
          const allRuns = Array.isArray(cohort.runs) ? cohort.runs : [];
          const q = runsQuery.trim().toLowerCase();
          const shown = allRuns.filter(function (r) {
            if (excludeCapped && r.hit_8192_cap) return false;
            if (!q) return true;
            return (String(r.drug || "") + " " + String(r.id || "") + " " + String(r.dose || "")).toLowerCase().includes(q);
          });
          el("runs-trace-meta").textContent =
            shown.length + " of " + allRuns.length + " cohort runs shown" + (excludeCapped ? " (8,192-cap excluded)" : "");
          const tbody = el("contributing-runs-tbody");
          if (!shown.length) {
            tbody.innerHTML = '<tr><td colspan="6" class="muted mono" style="text-align:center;">No matching runs.</td></tr>';
            return;
          }
          tbody.innerHTML = shown.map(function (r) {
            const capBadge = r.hit_8192_cap
              ? '<span class="badge" style="border-color:rgba(251,191,36,0.55);color:var(--amber);">8,192-cap</span>'
              : '<span class="badge badge-consensus">Uncapped</span>';
            return (
              '<tr>' +
                '<td><strong>' + esc(r.drug) + '</strong></td>' +
                '<td class="mono">' + esc(r.dose) + '</td>' +
                '<td class="mono" style="font-size:0.78rem;"><a href="/atlas?task=' + encodeURIComponent(r.id) + '">' + esc(r.id) + '</a></td>' +
                '<td class="mono"><span style="color:var(--emerald);">+' + r.n_up + '</span> / <span style="color:var(--rose);">-' + r.n_down + '</span></td>' +
                '<td class="mono">' + Number(r.total_tokens || 0).toLocaleString() + '</td>' +
                '<td>' + capBadge + '</td>' +
              '</tr>'
            );
          }).join("");
        }

        function downloadRecomputePacket() {
          const cohort = getActiveCohort();
          if (!cohort || !findingsData) return;
          const packet = {
            schema: "vcah-finding-packet-v1",
            generated_at: findingsData.generated_at,
            source_api: findingsData.source_api,
            reproduce_command: findingsData.reproduce_command || "python tools/verify_a549_curveball.py",
            active_view: {
              cohort_id: cohort.cohort_id,
              k_per_direction: activeK,
              filtered_bg_50pct: activeFiltered,
              exclude_8192_cap_runs: excludeCapped,
            },
            cohort_summary: {
              title: cohort.title,
              n_runs: cohort.n_runs,
              n_pairs: cohort.n_pairs,
              n_capped_runs: cohort.n_capped_runs,
              median_total_tokens: cohort.median_total_tokens,
            },
            curveball_k20: cohort.curveball_k20,
            receipt_ids: cohort.receipt_ids,
            runs: cohort.runs,
          };
          const blob = new Blob([JSON.stringify(packet, null, 2)], { type: "application/json" });
          const url = URL.createObjectURL(blob);
          const a = document.createElement("a");
          a.href = url;
          a.download = "vcah-finding-packet-" + cohort.cohort_id + ".json";
          document.body.appendChild(a);
          a.click();
          document.body.removeChild(a);
          URL.revokeObjectURL(url);
        }

        document.querySelectorAll("#cohort-selector button").forEach(function (btn) {
          btn.addEventListener("click", function () {
            activeCohortId = btn.getAttribute("data-cohort") || "a549-5um";
            expandedPairIdx = 0;
            renderWorkbench();
          });
        });

        document.querySelectorAll("#k-selector button").forEach(function (btn) {
          btn.addEventListener("click", function () {
            activeK = Number(btn.getAttribute("data-k") || 20);
            expandedPairIdx = 0;
            renderWorkbench();
          });
        });

        const bgToggle = el("bg-filter-toggle");
        if (bgToggle) {
          bgToggle.addEventListener("change", function () {
            activeFiltered = Boolean(bgToggle.checked);
            expandedPairIdx = 0;
            renderWorkbench();
          });
        }

        const capToggle = el("exclude-cap-toggle");
        if (capToggle) {
          capToggle.addEventListener("change", function () {
            excludeCapped = Boolean(capToggle.checked);
            expandedPairIdx = 0;
            renderWorkbench();
          });
        }

        const runsFilter = el("runs-filter-input");
        if (runsFilter) {
          runsFilter.addEventListener("input", function () {
            runsQuery = runsFilter.value || "";
            const cohort = getActiveCohort();
            if (cohort) renderContributingRuns(cohort);
          });
        }

        const dlBtn = el("btn-recompute-locally");
        if (dlBtn) {
          dlBtn.addEventListener("click", downloadRecomputePacket);
        }

        fetch("/assets/data/cohort_findings.json")
          .then(function (resp) {
            if (!resp.ok) throw new Error("HTTP " + resp.status);
            return resp.json();
          })
          .then(function (data) {
            findingsData = data;
            if (data && data.generated_at) {
              el("findings-generated-at").textContent = "Snapshot: " + data.generated_at + " · " + (data.schema || "vcah-cohort-findings-v1");
            }
            renderWorkbench();
          })
          .catch(function (err) {
            el("findings-generated-at").textContent = "Failed to load cohort_findings.json: " + String(err);
            el("top-pairs-tbody").innerHTML = '<tr><td colspan="7" class="muted mono" style="text-align:center;">Unable to load /assets/data/cohort_findings.json.</td></tr>';
            el("bg-freq-tbody").innerHTML = '<tr><td colspan="6" class="muted mono" style="text-align:center;">Unable to load /assets/data/cohort_findings.json.</td></tr>';
            el("contributing-runs-tbody").innerHTML = '<tr><td colspan="6" class="muted mono" style="text-align:center;">Unable to load /assets/data/cohort_findings.json.</td></tr>';
          });
      })();
    </script>
  `;
}
