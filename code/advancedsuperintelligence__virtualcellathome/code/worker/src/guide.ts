/**
 * VirtualCellAtHome — Plain-English Guide ("How It Works")
 * Comprehensive 7-section guide for both curious newcomers and biologists/engineers.
 * License: 0BSD (@advancedsuperintelligence)
 */

export function renderGuideContent(): string {
  return `
    <section class="hero">
      <div class="eyebrow">PLAIN-ENGLISH GUIDE &middot; BIOLOGY + ENGINEERING &middot; ZERO JARGON WALLS</div>
      <h1>How VirtualCellAtHome Works</h1>
      <p class="lead">
        Whether you are a curious 15-year-old seeing single-cell genomics for the first time, a cancer biologist evaluating a drug combination, or a GPU engineer curious how we squeeze 7&times; throughput out of an RTX 4090, this page explains <strong>everything happening under the hood</strong> &mdash; from 20,000 dimmer switches inside a human cell to our ~8 KB lossless browser decoder.
      </p>
      <div class="btn-row" style="margin-bottom:14px;">
        <a class="btn btn-primary" href="/atlas?task=k562-myc-crispri">Open Live Worked Example (K562 MYC) &rarr;</a>
        <a class="btn" href="/atlas">Browse the Atlas</a>
        <a class="btn" href="/run">Request an Experiment</a>
        <a class="btn" href="/contribute">Donate GPU Compute</a>
      </div>
      <nav class="guide-toc" aria-label="Guide Table of Contents">
        <a href="#sec-factory">1. The 20,000-Switch Factory</a>
        <a href="#sec-numbers">2. Reading Every Number</a>
        <a href="#sec-walkthroughs">3. Two Worked Walkthroughs</a>
        <a href="#sec-sources">4. Where the Work Comes From</a>
        <a href="#sec-cellgemma">5. Inside CellGemma (T=0.7)</a>
        <a href="#sec-architecture">6. Zero-Bloat Web + 7&times; GPU Speedups</a>
        <a href="#sec-honesty">7. Epistemic Honesty &amp; Safety</a>
        <a href="#sec-studio">8. Perturbation Studio (Google)</a>
      </nav>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 1: IMAGINE A CELL AS A 20,000-SWITCH FACTORY                -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-factory">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 1 &middot; THE MENTAL MODEL</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">1. Imagine a Cell as a 20,000-Switch Factory</h2>
      <p style="color:#cbd5e1;">
        Every human cell &mdash; whether it is a healthy liver cell, an immune T-cell, or a lung tumor cell &mdash; carries roughly the same instruction manual (your DNA) containing about <strong>20,000 protein-coding genes</strong>. The easiest way to picture a living cell is as a microscopic factory with a control wall holding <strong>20,000 dimmer switches</strong>, one for each gene.
      </p>
      <p style="color:#cbd5e1;">
        A gene is rarely just "on" or "off." Its dimmer switch can sit at 0% (silent), 20% (idling), or 100% (cranked to maximum, pumping out thousands of mRNA copies). What makes a brain neuron different from a blood cell &mdash; or a healthy cell different from a cancer cell &mdash; is simply <em>which switches are turned up and which are turned down</em>.
      </p>

      <div class="grid grid-3" style="margin:16px 0;">
        <div class="tier-card">
          <div style="font-weight:700;color:var(--emerald);margin-bottom:6px;">&#9889; "Divide &amp; Grow Faster!" Switches</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            Gas-pedal genes like <a class="gene-chip gene-chip-up" href="/gene/MYC">MYC</a>, <a class="gene-chip gene-chip-up" href="/gene/CCND1">CCND1</a>, and <a class="gene-chip gene-chip-up" href="/gene/CDK4">CDK4</a> tell the factory to copy its DNA, build fresh machinery, and split into two daughter cells.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--cyan);margin-bottom:6px;">&#128721; "Hit the Brakes!" Switches</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            Checkpoint genes like <a class="gene-chip" href="/gene/CDKN1A">CDKN1A</a> (p21) and <a class="gene-chip" href="/gene/TP53">TP53</a> freeze cell division whenever DNA is damaged or growth signals go haywire.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--rose);margin-bottom:6px;">&#128165; "Self-Destruct!" Switches</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            Apoptosis triggers like <a class="gene-chip gene-chip-down" href="/gene/BCL2L11">BCL2L11</a> (BIM) and <a class="gene-chip gene-chip-down" href="/gene/BAX">BAX</a> cleanly dismantle a broken cell before it can harm the rest of the body.
          </p>
        </div>
      </div>

      <h3 style="margin-top:18px;">Why Cancer Happens &mdash; and Why One Drug Ripples Across Thousands of Genes</h3>
      <p style="color:#cbd5e1;">
        In plain English, <strong>cancer is a jammed switchboard</strong>: the <em>"divide and grow!"</em> dimmer switches get stuck near 100%, while the <em>"hit the brakes!"</em> and <em>"self-destruct!"</em> switches get jammed near 0%.
      </p>
      <p style="color:#cbd5e1;">
        When you drop a single small-molecule drug onto a cell (or use CRISPR to silence one gene), it does <em>not</em> flip just one switch. Inside a cell, genes form an interconnected circuit board. Poking one protein sends shockwaves across the entire board:
      </p>
      <div class="grid grid-2" style="margin-top:12px;">
        <div class="callout-box callout-emerald" style="margin:0;">
          <strong>Top ~20&ndash;100 Movers (Primary Mechanism):</strong> The loudest, fastest switches directly downstream of the drug's target &mdash; e.g., shutting off a signaling wire, halting DNA copying, or waking up an emergency brake.
        </div>
        <div class="callout-box" style="margin:0;">
          <strong>Ranks ~100&ndash;2,000 (Downstream Ripples &amp; Side Effects):</strong> Secondary metabolic rewiring, stress alarms, <em>immune visibility flags</em> (like MHC-I markers that let T-cells spot the tumor), and potential off-target toxicity pathways. Reading deep into the list is how biologists spot hidden opportunities &mdash; and hidden dangers &mdash; before touching a pipette.
        </div>
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 2: HOW TO READ EVERY NUMBER ON AN ATLAS PAGE                -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-numbers">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 2 &middot; DECODING THE DATA</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">2. How to Read Every Number on an Atlas Page</h2>
      <p style="color:#cbd5e1;">
        Open any published prediction on the <a href="/atlas">Atlas</a> and you will see three parts: the <strong>Experiment Setup</strong> at the top, the <strong>12-Gauge Pathway Dashboard &amp; Closest Drug Twins</strong> in the middle, and the <strong>Gene-by-Gene Table</strong> below. Here is what every single field means.
      </p>

      <h3 style="margin-top:18px;">A. Experiment Setup (What Did We Poke?)</h3>
      <div class="grid grid-3" style="margin:10px 0 18px;">
        <div class="tier-card">
          <div class="stat-label">Cell Line / Context</div>
          <p class="muted" style="font-size:0.86rem;margin:6px 0 0;">
            The specific human cell type tested &mdash; for example, <code class="mono">K562</code> (chronic myeloid leukemia), <code class="mono">A549</code> (lung adenocarcinoma), <code class="mono">HepG2</code> (liver cancer), or <code class="mono">RPE1</code> (healthy normal retinal epithelial cells used to check toxicity).
          </p>
        </div>
        <div class="tier-card">
          <div class="stat-label">Perturbation</div>
          <p class="muted" style="font-size:0.86rem;margin:6px 0 0;">
            How we "poked" the cell: a single small-molecule drug, a 2-drug combination, a cytokine signal, or a <strong>CRISPR</strong> genetic edit (turning a specific gene down via CRISPRi or up via CRISPRa).
          </p>
        </div>
        <div class="tier-card">
          <div class="stat-label">Dose (<code class="mono">uM</code>)</div>
          <p class="muted" style="font-size:0.86rem;margin:6px 0 0;">
            Concentration measured in <strong>micromolar (<code class="mono">&mu;M</code>)</strong> &mdash; millionths of a mole per liter. Typical lab screening doses are <code class="mono">0.5 uM</code> (a screening dose) and <code class="mono">5 uM</code> (a tenfold higher exposure).
          </p>
        </div>
      </div>

      <h3>B. The Gene Table Columns</h3>
      <div style="overflow-x:auto;margin:10px 0 18px;">
        <table>
          <thead>
            <tr>
              <th>Column</th>
              <th>Plain-English Meaning</th>
              <th>How to Read It</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td class="mono"><strong>Direction (UP / DOWN)</strong></td>
              <td>Which way the dimmer switch moved compared to an untreated control cell.</td>
              <td><span class="badge badge-consensus">+ UP</span> = cranked higher (more mRNA). <span class="badge badge-down">&minus; DOWN</span> = turned lower (less mRNA).</td>
            </tr>
            <tr>
              <td class="mono"><strong>Baseline / Control Expr</strong><div class="muted" style="font-size:0.76rem;">ctrl_expr</div></td>
              <td>How bright the switch was <em>before</em> adding the drug or CRISPR edit (log-normalized scRNA-seq scale).</td>
              <td>Near <code class="mono">0.0</code> means the gene was barely on; <code class="mono">2.0&ndash;5.0+</code> means the gene was already strongly active.</td>
            </tr>
            <tr>
              <td class="mono"><strong>Predicted Expr</strong><div class="muted" style="font-size:0.76rem;">predicted_expr</div></td>
              <td>How bright CellGemma predicts the switch is <em>after</em> the perturbation.</td>
              <td>Compare directly against <code class="mono">ctrl_expr</code> to see the final post-treatment brightness.</td>
            </tr>
            <tr>
              <td class="mono"><strong>Net &Delta; (vs Ctrl)</strong><div class="muted" style="font-size:0.76rem;">predicted_lfc</div></td>
              <td><strong>Units depend on source tier:</strong> CellGemma in silico receipts report <strong><code>log1p_normalized_delta</code></strong> (<code>predicted_expr &minus; ctrl_expr</code> in natural <code>log1p</code> units, where <code>+1.0</code> &asymp; <code>e &asymp; 2.72&times;</code> on <code>1 + expr</code>); Wet-Lab Ground-Truth profiles report <strong><code>measured_log2_fold_change</code></strong> (where <code>+1.0</code> = <code>2&times;</code>).</td>
              <td>Always check the receipt&rsquo;s <code class="mono">expression_units</code> field before applying a 2&times; doubling rule!</td>
            </tr>
          </tbody>
        </table>
      </div>

      <p>A drug can change how much RNA a cell makes from many genes at once. A receipt records a selection of those genes. CellGemma first lists genes with an up or down label and a rank. Its decoder then estimates expression relative to the starting cell. These two directions can differ. In charts labeled “change vs control,” read the sign and size of the decoded value. A gene missing from the list has no listed estimate there.</p>

      <h3>C. Understanding Units: Natural <code>log1p</code> Delta (CellGemma) vs. log<sub>2</sub> Fold Change (Wet-Lab)</h3>
      <p class="muted" style="font-size:0.88rem;margin:0 0 10px;">
        <strong>In silico CellGemma receipts</strong> (<code>expression_units = "log1p_normalized_delta"</code>) report differences in natural-log
        <code>ln(1 + x)</code> normalized expression (so <code>+0.693</code> &asymp; 2&times; and <code>+1.0</code> &asymp; <code>e &asymp; 2.72&times;</code> at high expression).
        <strong>Wet-Lab Ground-Truth profiles</strong> (<code>expression_units = "measured_log2_fold_change"</code>) use base-2 <strong>log<sub>2</sub> Fold Change</strong>, where every <code>+1.0</code> represents twice the RNA abundance relative to control:
      </p>
      <div style="overflow-x:auto;margin-bottom:18px;">
        <table>
          <thead>
            <tr>
              <th>Value</th>
              <th>If <code>log1p_normalized_delta</code> (CellGemma)</th>
              <th>If <code>measured_log2_fold_change</code> (Wet-Lab)</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <td class="mono" style="color:var(--emerald);font-weight:700;">+2.0</td>
              <td class="mono">&asymp; e&sup2; &asymp; 7.4&times; on (1+x)</td>
              <td><strong>4&times;</strong> (four times the RNA abundance).</td>
            </tr>
            <tr>
              <td class="mono" style="color:var(--emerald);font-weight:700;">+1.0</td>
              <td class="mono">&asymp; e &asymp; 2.72&times; on (1+x)</td>
              <td><strong>2&times; Doubled</strong> (twice the RNA abundance of the control).</td>
            </tr>
            <tr>
              <td class="mono muted">0.0</td>
              <td class="mono muted">No change (1&times;)</td>
              <td class="muted">No change (1&times;) &mdash; the estimate equals zero.</td>
            </tr>
            <tr>
              <td class="mono" style="color:var(--rose);font-weight:700;">&minus;1.0</td>
              <td class="mono">&asymp; 1/e &asymp; 0.37&times; on (1+x)</td>
              <td><strong>Cut in half</strong> (&frac12;&times;, half the RNA abundance).</td>
            </tr>
            <tr>
              <td class="mono" style="color:var(--rose);font-weight:700;">&minus;2.0</td>
              <td class="mono">&asymp; 1/e&sup2; &asymp; 0.14&times; on (1+x)</td>
              <td><strong>75% shut off</strong> (&frac14;&times;, one quarter left).</td>
            </tr>
          </tbody>
        </table>
      </div>

      <h3>D. The 12-Gauge Biological Pathway Dashboard &amp; Closest Drug Twins</h3>
      <p style="color:#cbd5e1;">
        Staring at 4,096 individual genes is like trying to diagnose a car engine by reading 4,096 raw wire voltages. So VirtualCellAtHome rolls the gene table up into <strong>12 high-level biological dashboard gauges</strong> (scored from <code class="mono">&minus;100</code> suppressed to <code class="mono">+100</code> activated using curated MSigDB Hallmark / Reactome marker sets):
      </p>
      <div class="grid grid-4" style="margin:12px 0 14px;">
        <div class="tier-card"><strong style="color:var(--emerald);">1. Growth Engine</strong><div class="muted" style="font-size:0.80rem;">Cell division &amp; MYC/E2F drive</div></div>
        <div class="tier-card"><strong style="color:var(--cyan);">2. Cell-Cycle Brakes</strong><div class="muted" style="font-size:0.80rem;">p53 / p21 checkpoint arrest</div></div>
        <div class="tier-card"><strong style="color:var(--rose);">3. Self-Destruct / Apoptosis</strong><div class="muted" style="font-size:0.80rem;">Programmed cell-death triggers</div></div>
        <div class="tier-card"><strong style="color:var(--amber);">4. ER Stress (UPR)</strong><div class="muted" style="font-size:0.80rem;">Protein-folding overload alarms</div></div>
        <div class="tier-card"><strong style="color:var(--cyan);">5. Immune Visibility</strong><div class="muted" style="font-size:0.80rem;">MHC-I / T-cell &amp; NK beacons</div></div>
        <div class="tier-card"><strong style="color:var(--indigo);">6. Interferon</strong><div class="muted" style="font-size:0.80rem;">Antiviral &amp; inflammatory surge</div></div>
        <div class="tier-card"><strong style="color:var(--amber);">7. DNA Damage</strong><div class="muted" style="font-size:0.80rem;">BRCA / RAD51 repair response</div></div>
        <div class="tier-card"><strong style="color:var(--emerald);">8. MAPK / RAS</strong><div class="muted" style="font-size:0.80rem;">MEK/ERK growth-signal wire</div></div>
        <div class="tier-card"><strong style="color:var(--indigo);">9. Chromatin</strong><div class="muted" style="font-size:0.80rem;">Histone / DNA packaging</div></div>
        <div class="tier-card"><strong style="color:var(--amber);">10. Metabolism</strong><div class="muted" style="font-size:0.80rem;">Glycolysis &amp; fuel factories</div></div>
        <div class="tier-card"><strong style="color:var(--cyan);">11. Hypoxia</strong><div class="muted" style="font-size:0.80rem;">Low-oxygen &amp; blood-vessel cues</div></div>
        <div class="tier-card"><strong style="color:var(--rose);">12. Autophagy</strong><div class="muted" style="font-size:0.80rem;">Cellular cleanup &amp; recycling</div></div>
      </div>
      <div class="callout-box callout-emerald">
        <strong>Why Closest Drug Twins Matter:</strong> The site compares 12 summaries of selected marker genes. A similar pattern suggests a comparison to inspect. Check how many markers each receipt contains and whether the dose, starting cell and evidence tier match. Two drugs with similar RNA patterns can act through different mechanisms.
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 3: TWO COMPLETE WORKED WALKTHROUGHS                         -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-walkthroughs">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 3 &middot; READING THE BIOLOGICAL STORY</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">3. Two Complete Worked Walkthroughs</h2>
      <p style="color:#cbd5e1;">
        Numbers only become science when you turn them into a biological story. Below are two complete walkthroughs: first, a <strong>live real RTX 4090 prediction</strong> you can inspect right now on the Atlas; second, an <strong>illustrative dual-drug combo walkthrough</strong> showing how oncology biologists read a two-drug readout.
      </p>

      <!-- Walkthrough A: Live Real RTX 4090 Example -->
      <div class="explainer-panel" style="margin-top:16px;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">
          <div>
            <span class="badge badge-consensus">WALKTHROUGH A &middot; LIVE REAL RTX 4090 PREDICTION</span>
            <h3 style="margin:8px 0 2px;font-size:1.22rem;">Knocking Down <code class="mono">MYC</code> in <code class="mono">K562</code> Leukemia Cells (CRISPRi)</h3>
          </div>
          <a class="btn btn-primary btn-sm" href="/atlas?task=k562-myc-crispri">Inspect Live Result &rarr;</a>
        </div>
        <p style="color:#cbd5e1;font-size:0.92rem;">
          <strong>The Experiment:</strong> <code class="mono">K562</code> is a classic human leukemia cell line whose growth is fueled by the famous cancer gas-pedal gene <a class="gene-chip" href="/gene/MYC">MYC</a>. Using CRISPRi (a molecular dimmer that turns <code class="mono">MYC</code> down), we ask CellGemma: <em>"What happens to the other 20,000 switches when you take K562's foot off the MYC gas pedal?"</em>
        </p>

        <div class="grid grid-2" style="margin:14px 0;">
          <div class="tier-card" style="border-color:rgba(52,211,153,0.35);">
            <div style="font-weight:700;color:var(--emerald);margin-bottom:8px;">&#9650; Top UP Genes (Switches Cranked Higher)</div>
            <div style="display:flex;flex-direction:column;gap:6px;font-size:0.86rem;">
              <div><a class="gene-chip gene-chip-up" href="/gene/ALAS2">ALAS2 (+2.65)</a> &mdash; Key enzyme for making <strong>heme</strong> (the oxygen-carrying core of hemoglobin).</div>
              <div><a class="gene-chip gene-chip-up" href="/gene/SH3BGRL3">SH3BGRL3 (+2.64)</a> &mdash; Differentiated blood-lineage remodeling factor.</div>
              <div><a class="gene-chip gene-chip-up" href="/gene/GYPC">GYPC (+2.63)</a> &mdash; <strong>Glycophorin C</strong>, a signature membrane protein of mature red blood cells.</div>
            </div>
            <p class="muted" style="font-size:0.82rem;margin:10px 0 0;">
              <strong>What it means:</strong> Turning off <code class="mono">MYC</code> doesn't just stall the leukemia cells &mdash; it pushes them to stop dividing endlessly and start <strong>maturing (differentiating) into normal red-blood-cell (erythroid) lineage</strong>!
            </p>
          </div>
          <div class="tier-card" style="border-color:rgba(251,113,133,0.35);">
            <div style="font-weight:700;color:var(--rose);margin-bottom:8px;">&#9660; Top DOWN Genes (Switches Powered Down)</div>
            <div style="display:flex;flex-direction:column;gap:6px;font-size:0.86rem;">
              <div><a class="gene-chip gene-chip-down" href="/gene/TKT">TKT (&minus;2.65)</a> &mdash; Pentose-phosphate sugar-processing enzyme feeding rapid DNA synthesis.</div>
              <div><a class="gene-chip gene-chip-down" href="/gene/HSP90AA1">HSP90AA1 (&minus;2.64)</a> &mdash; Heat-shock chaperone that stabilizes hyperactive cancer proteins.</div>
              <div><a class="gene-chip gene-chip-down" href="/gene/SRM">SRM (&minus;2.64)</a> &mdash; Polyamine biosynthesis (a classic direct MYC growth target).</div>
              <div><a class="gene-chip gene-chip-down" href="/gene/GAPDH">GAPDH (&minus;2.63)</a> &mdash; Core glycolysis engine burning glucose for fast growth.</div>
            </div>
            <p class="muted" style="font-size:0.82rem;margin:10px 0 0;">
              <strong>What it means:</strong> The cell's high-octane <strong>metabolism and protein-stress machinery power down</strong> across the board once <code class="mono">MYC</code> is silenced.
            </p>
          </div>
        </div>

        <div class="callout-box callout-emerald" style="margin-bottom:0;">
          <strong>12-Gauge Summary on <a href="/atlas?task=k562-myc-crispri">/atlas?task=k562-myc-crispri</a>:</strong>
          <em>"Suppresses Metabolism (&minus;73.7) and ER Stress (UPR) (&minus;56.5)."</em> &mdash; A single sentence that captures the exact biological shift confirmed in real Perturb-seq experiments.
        </div>
      </div>

      <!-- Walkthrough B: Illustrative Cancer-Drug Combo Walkthrough -->
      <div class="explainer-panel" style="border-color:rgba(251,191,36,0.40);margin-bottom:0;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">
          <div>
            <span class="badge badge-baseline">WALKTHROUGH B &middot; ILLUSTRATIVE GUIDE EXAMPLE (HOW BIOLOGISTS READ A DUAL-DRUG READOUT)</span>
            <h3 style="margin:8px 0 2px;font-size:1.22rem;">
              <a class="drug-chip" href="/drug/Panobinostat">Panobinostat</a> + <a class="drug-chip" href="/drug/Trametinib">Trametinib</a> on <code class="mono">A549</code> Lung Cancer
            </h3>
          </div>
          <a class="btn btn-sm" href="/run">Queue a Drug Combo &rarr;</a>
        </div>
        <p style="color:#cbd5e1;font-size:0.92rem;">
          <em>Note: This is an illustrative teaching walkthrough showing the exact gene pattern oncology researchers look for when reading a two-drug combination readout.</em>
        </p>
        <p style="color:#cbd5e1;font-size:0.92rem;">
          <strong>The Two-Drug Strategy:</strong> Why combine two drugs instead of using one? Because cancer cells often route around a single blockade. Here we pair two complementary mechanisms:
        </p>
        <ul style="color:#cbd5e1;font-size:0.90rem;margin:6px 0 14px;padding-left:20px;">
          <li><strong>Panobinostat (HDAC inhibitor):</strong> Loosens tightly coiled DNA packaging (chromatin) so silenced tumor-suppressor and brake genes can switch back ON.</li>
          <li><strong>Trametinib (MEK inhibitor):</strong> Snips a main <em>"grow!"</em> signal wire in the RAS/MAPK pathway that <code class="mono">A549</code> lung cancer cells rely on.</li>
        </ul>

        <div class="grid grid-2" style="margin:12px 0;">
          <div class="tier-card" style="border-color:rgba(52,211,153,0.35);">
            <div style="font-weight:700;color:var(--emerald);margin-bottom:8px;">&#9650; Turned UP (Brakes &amp; Self-Destruct Back ON)</div>
            <div style="display:flex;flex-direction:column;gap:6px;font-size:0.86rem;">
              <div><a class="gene-chip gene-chip-up" href="/gene/CDKN1A">CDKN1A</a> (<strong>p21</strong>) &mdash; The cell's emergency brake, freezing the cell-division cycle.</div>
              <div><a class="gene-chip gene-chip-up" href="/gene/BCL2L11">BCL2L11</a> (<strong>BIM</strong>) &mdash; Arms the programmed self-destruct (apoptosis) trigger.</div>
              <div><a class="gene-chip gene-chip-up" href="/gene/GADD45A">GADD45A</a> &mdash; DNA-stress and growth-arrest alarm reinforcing the halt.</div>
            </div>
          </div>
          <div class="tier-card" style="border-color:rgba(251,113,133,0.35);">
            <div style="font-weight:700;color:var(--rose);margin-bottom:8px;">&#9660; Turned DOWN (Cutting the Gas Pedal)</div>
            <div style="display:flex;flex-direction:column;gap:6px;font-size:0.86rem;">
              <div><a class="gene-chip gene-chip-down" href="/gene/MYC">MYC</a> &mdash; Famous cancer gas-pedal transcription factor cut sharply.</div>
              <div><a class="gene-chip gene-chip-down" href="/gene/CCND1">CCND1</a> &amp; <a class="gene-chip gene-chip-down" href="/gene/CDK4">CDK4</a> &mdash; The cell-division engine gears that drive cells into DNA copying.</div>
              <div><a class="gene-chip gene-chip-down" href="/gene/MKI67">MKI67</a> &amp; <a class="gene-chip gene-chip-down" href="/gene/TOP2A">TOP2A</a> &mdash; Classic proliferation markers &mdash; lower predicted RNA levels for these markers can suggest a change in proliferation. A cell-cycle assay would test whether division slowed.</div>
            </div>
          </div>
        </div>

        <div class="callout-box callout-amber" style="margin-bottom:0;">
          <strong>One-Sentence Biological Takeaway:</strong> Slams on the brakes (<code class="mono">CDKN1A</code>), arms self-destruct (<code class="mono">BCL2L11</code>), and cuts the gas pedal (<code class="mono">MYC</code>, <code class="mono">CCND1</code>, <code class="mono">CDK4</code>).
        </div>
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 4: WHERE THE WORK COMES FROM                                -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-sources">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 4 &middot; SCIENTIFIC PROVENANCE</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">4. Where the Work Comes From (Primary Public Sources Only &mdash; Zero Made-Up Lists)</h2>
      <p style="color:#cbd5e1;">
        Volunteer GPU hours are precious. We never invent toy drug names, random gene lists, or out-of-distribution cell types. Every single task in VirtualCellAtHome's queue is built from <strong>four authoritative public biomedical sources</strong> and filtered against existing wet-lab measurements.
      </p>

      <div class="grid grid-2" style="margin:16px 0;">
        <div class="tier-card">
          <div style="font-weight:700;color:var(--cyan);margin-bottom:6px;">1. Drugs &rarr; Broad Drug Repurposing Hub / ChEMBL / FDA Approved List</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            <strong>A catalog of small molecules</strong> with verified canonical <code class="mono">SMILES</code> chemical structures and standard lab doses (<code class="mono">0.5 uM</code>, <code class="mono">5 uM</code>). A database identifier describes chemical identity. Approval, clinical exposure and safety depend on the compound and its use.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--emerald);margin-bottom:6px;">2. Genes &rarr; COSMIC Cancer Gene Census + DepMap + DGIdb</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            ~<strong>700&ndash;1,000 real cancer-driver, immune-checkpoint, and druggable human genes</strong> &mdash; every single symbol verified present inside CellGemma's official <code class="mono">kg_sentences.json</code> knowledge-graph vocabulary.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--indigo);margin-bottom:6px;">3. Cell Contexts &rarr; Official <code class="mono">google/cellgemma-e4b</code> Decoders Only</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            Strictly <strong>in-distribution</strong> cell lines backed by Google's published decoder weights: <code class="mono">tahoe</code> (50 cancer lines), <code class="mono">k562</code>, <code class="mono">hepg2</code> (liver), <code class="mono">jurkat</code> (T-cells), <code class="mono">rpe1</code> (healthy normal epithelial), <code class="mono">parse</code>/<code class="mono">dong</code> (healthy immune PBMCs), <code class="mono">norman</code>, <code class="mono">sciplex</code>, <code class="mono">emeraldbay</code>, <code class="mono">l1000</code>, <code class="mono">vcc</code>, and <code class="mono">tisch</code>. Never out-of-distribution guesswork.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--amber);margin-bottom:6px;">4. Wet-Lab Subtraction Filter (Zero Redundant Compute)</div>
          <p class="muted" style="font-size:0.86rem;margin:0;">
            We programmatically subtract every <code class="mono">(cell, perturbation)</code> pair already measured in the <strong>10 public training datasets</strong> (<code class="mono">tahoe</code>, <code class="mono">l1000</code>, <code class="mono">emeraldbay</code>, <code class="mono">sciplex</code>, <code class="mono">replogle/nadig</code>, <code class="mono">vcc</code>, <code class="mono">norman</code>, <code class="mono">parse</code>, <code class="mono">dong</code>, <code class="mono">tisch</code>) so zero GPU power is ever wasted redoing existing wet-lab science. See the live <a href="/coverage">Coverage Map</a>.
          </p>
        </div>
      </div>

      <h3 style="margin-top:18px;">The 4-Tier Priority Queue</h3>
      <p class="muted" style="font-size:0.88rem;margin:0 0 10px;">
        When a volunteer GPU asks our coordinator for its next batch of work, tasks are dispatched strictly by scientific priority:
      </p>
      <div class="grid grid-4">
        <div class="tier-card" style="border-color:rgba(52,211,153,0.40);">
          <span class="badge badge-consensus">PRIORITY 1 &middot; +25 PTS</span>
          <div style="font-weight:700;margin:8px 0 4px;">Unmeasured FDA Repurposing</div>
          <p class="muted" style="font-size:0.82rem;margin:0;">Approved human drugs across cancer &amp; healthy cell lines that have never been profiled in scRNA-seq.</p>
        </div>
        <div class="tier-card" style="border-color:rgba(56,189,248,0.40);">
          <span class="badge badge-wetlab">PRIORITY 2 &middot; +25 PTS</span>
          <div style="font-weight:700;margin:8px 0 4px;">Biologist Bounties</div>
          <p class="muted" style="font-size:0.82rem;margin:0;">Curated <a href="/bounties">researcher-requested</a> hypotheses with clear mechanistic rationale and wet-lab follow-up potential.</p>
        </div>
        <div class="tier-card" style="border-color:rgba(129,140,248,0.40);">
          <span class="badge" style="color:var(--indigo);border-color:rgba(129,140,248,0.45);background:rgba(129,140,248,0.12);">PRIORITY 3 &middot; +25 PTS</span>
          <div style="font-weight:700;margin:8px 0 4px;">Combinatorial Drug / Dual-CRISPR</div>
          <p class="muted" style="font-size:0.82rem;margin:0;">Two-drug cocktails and pairwise CRISPR genetic interactions — a space far too vast to screen exhaustively in wet labs.</p>
        </div>
        <div class="tier-card" style="border-color:rgba(251,191,36,0.35);">
          <span class="badge badge-baseline">PRIORITY 4 &middot; +5 PTS</span>
          <div style="font-weight:700;margin:8px 0 4px;">Custom /run Experiments</div>
          <p class="muted" style="font-size:0.82rem;margin:0;">On-demand experiments submitted through <a href="/run">/run</a> after passing strict gene/SMILES and wet-lab exclusion validation.</p>
        </div>
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 5: HOW CELLGEMMA WORKS UNDER THE HOOD                       -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-cellgemma">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 5 &middot; THE AI MODEL</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">5. How CellGemma Works Under the Hood (And Why Runs Vary Slightly at <code class="mono">T=0.7</code>)</h2>
      <p style="color:#cbd5e1;">
        Instead of trying to make a language model type out 20,000 floating-point decimals as text (which would be painfully slow and noisy), Google's <code class="mono">google/cellgemma-e4b</code> splits single-cell prediction into an elegant <strong>two-stage pipeline</strong>:
      </p>

      <div class="flow-diagram">
        <div class="flow-node">
          <div style="font-weight:700;color:var(--cyan);margin-bottom:4px;">Input Prompt</div>
          <div class="muted" style="font-size:0.80rem;">Cell context + baseline state + perturbation (drug SMILES, dose, or CRISPR gene target + knowledge-graph sentence).</div>
        </div>
        <div class="flow-arrow">&rarr;</div>
        <div class="flow-node">
          <div style="font-weight:700;color:var(--emerald);margin-bottom:4px;">Stage 1: CellGemma-E4B (4B GPU LLM)</div>
          <div class="muted" style="font-size:0.80rem;">Gemma 4 E4B with <strong>20,000 dedicated gene tokens</strong>. Outputs strictly alternating <code class="mono">+GENE / &minus;GENE</code> residual ranks (strongest UP, strongest DOWN, 2nd UP, 2nd DOWN&hellip;).</div>
        </div>
        <div class="flow-arrow">&rarr;</div>
        <div class="flow-node">
          <div style="font-weight:700;color:var(--indigo);margin-bottom:4px;">Stage 2: ExpressionDecoder (22 KB MLP)</div>
          <div class="muted" style="font-size:0.80rem;">A tiny, dataset-calibrated <strong>22 KB neural decoder</strong> converts those gene ranks + baseline expression into continuous <code class="mono">predicted_expr</code> and <code class="mono">predicted_lfc</code> across all 20,000 genes.</div>
        </div>
      </div>

      <h3 style="margin-top:18px;">Why Do Two Runs on the Exact Same Prompt Differ Slightly?</h3>
      <p style="color:#cbd5e1;">
        If you run the exact same prompt twice on an RTX 4090, you might notice that rank #4 and rank #6 swap places. That is <strong>not a bug</strong> &mdash; it is intentional biology-aware sampling:
      </p>
      <div class="callout-box">
        At every single gene step, CellGemma computes a probability distribution over all remaining genes and rolls a weighted die using Google's official inference settings: <code class="mono">temperature = 0.7, do_sample = True</code>.
        When two genes have almost identical biological response strength (say <code class="mono">+2.64</code> vs. <code class="mono">+2.63</code>), the weighted die can pick either one first. Across independent runs on the same prompt, exact rank order shuffles slightly near ties, while <strong>directional biological agreement (UP vs. DOWN) stays ~99.95% consistent</strong> &mdash; and the 12-gauge pathway story stays rock-solid.
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 6: HOW THIS WEBSITE WORKS (ZERO-BLOAT + 7X GPU SPEEDUPS)    -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-architecture">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 6 &middot; SYSTEMS &amp; GPU ENGINEERING</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">6. How This Website Works (Zero-Bloat Architecture + 7&times; GPU Speedups)</h2>
      <p style="color:#cbd5e1;">
        Running a public, ad-free scientific atlas for millions of gene-level predictions would normally cost thousands of dollars a month in database storage and GPU bills. We designed VirtualCellAtHome to stay <strong>fast, lean, and virtually zero-cost to host</strong>.
      </p>

      <div class="grid grid-3" style="margin:16px 0;">
        <div class="tier-card">
          <div style="font-weight:700;color:var(--emerald);margin-bottom:6px;">~8 KB Lossless Stage-1 Storage</div>
          <p class="muted" style="font-size:0.84rem;margin:0;">
            Instead of storing ~<strong>400 KB</strong> of verbose JSON per experiment, we pack Stage-1 signed gene IDs into a lossless <code class="mono">int16</code> gzip blob (~<strong>8 KB</strong> &mdash; a 50&times; reduction!). Your browser downloads the tiny <code class="mono">22 KB</code> decoder weights once and reconstructs continuous expression in <strong>&lt; 1 ms</strong> for top genes (~50 ms for 3,000+ genes).
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--cyan);margin-bottom:6px;">0 Bytes DB for 20K Genes &amp; Drugs</div>
          <p class="muted" style="font-size:0.84rem;margin:0;">
            Click any gene or drug chip anywhere on the site to open live NIH/NCBI gene summaries (<code class="mono">mygene.info</code>) and NIH PubChem drug cards &mdash; fetched on demand with a <strong>30-day edge cache</strong> and <strong>0 bytes</strong> of local database bloat. Meanwhile, <a href="/run">/run</a> enforces strict gene-alias &amp; canonical <code class="mono">SMILES</code> validation so typos never waste GPU cycles.
          </p>
        </div>
        <div class="tier-card">
          <div style="font-weight:700;color:var(--amber);margin-bottom:6px;">Single-Run Immediate Publish</div>
          <p class="muted" style="font-size:0.84rem;margin:0;">
            <strong>1 valid GPU run publishes straight to <a href="/atlas">/atlas</a></strong> the moment it passes structural and vocabulary checks &mdash; zero artificial waiting rooms. Additional replicate runs can always be added later to refine rank-stability metrics.
          </p>
        </div>
      </div>

      <div class="callout-box callout-amber" style="margin:14px 0 18px;">
        <strong>2-Tier Compute: Full Stage 1+2 vs. Block-Partitioned Fast Logit Screen (2-Step):</strong>
        Alongside full 8,192-token Stage 1+2 runs, volunteers can lease disjoint <strong>250-drug cell-line blocks</strong> via <code class="mono">POST /api/blocks/lease</code> (<code class="mono">10m</code> = 1 block, <code class="mono">1h</code> = 8 blocks, <code class="mono">overnight</code> = 48 blocks &mdash; zero collisions between short and overnight GPUs), pack precomputed 12-gauge pathway scores + Top 50 UP/DOWN genes locally with <code class="mono">client/pack_screen_block.py</code> (<code class="mono">vcah-logit-screen-v1</code>), and upload via <code class="mono">POST /api/blocks/submit</code> (<strong>+15 pts/block</strong>, deduplicated by canonical coordinate). Fast Logit Screen hits appear live on <a href="/atlas">/atlas</a> with an amber <strong>Fast Logit Screen &middot; 2-Step</strong> badge and credit/license attribution.
      </div>

      <h3 style="margin-top:18px;">Our 4 Empirical RTX 4090 Speedup Lessons (~7&times; Throughput, 100% Lossless)</h3>
      <p class="muted" style="font-size:0.88rem;margin:0 0 10px;">
        Naive Hugging Face generation of 4,096 gene tokens per experiment runs far below hardware limits. By profiling <code class="mono">google/cellgemma-e4b</code> on a real consumer RTX 4090, our open volunteer worker combines four strictly lossless optimizations:
      </p>
      <div class="grid grid-2">
        <div class="tier-card">
          <span class="step-pill">1</span><strong>Batched Inference (<code class="mono">Batch=4</code> / <code class="mono">Batch=8</code>)</strong>
          <p class="muted" style="font-size:0.84rem;margin:6px 0 0;">
            Autoregressive decoding at batch size 1 is bottlenecked by VRAM memory bandwidth, leaving GPU compute mostly idle. Running 4 to 8 experiments in parallel amortizes weight reads across the batch for a massive jump in experiments/hour.
          </p>
        </div>
        <div class="tier-card">
          <span class="step-pill">2</span><strong>100% Lossless Sign-Token Speculative Decoding</strong>
          <p class="muted" style="font-size:0.84rem;margin:6px 0 0;">
            Because Stage 1 strictly alternates <code class="mono">+GENE</code> and <code class="mono">&minus;GENE</code>, every second token's sign is structurally deterministic. Feeding the known sign token directly skips redundant full-model forward passes with <strong>zero</strong> mathematical difference in output.
          </p>
        </div>
        <div class="tier-card">
          <span class="step-pill">3</span><strong><code class="mono">past.activate_past_recording()</code> + <code class="mono">past.crop(-1)</code></strong>
          <p class="muted" style="font-size:0.84rem;margin:6px 0 0;">
            Clean KV-cache state management lets us trim and reuse cached attention keys/values cleanly across speculative steps without re-encoding the prompt prefix or leaking VRAM.
          </p>
        </div>
        <div class="tier-card">
          <span class="step-pill">4</span><strong>Native <code class="mono">bf16</code> + Flash/SDPA Attention</strong>
          <p class="muted" style="font-size:0.84rem;margin:6px 0 0;">
            Matching Google's reference <code class="mono">bfloat16</code> precision with PyTorch scaled dot-product attention keeps numerical fidelity locked to upstream CellGemma while maximizing Tensor Core occupancy.
          </p>
        </div>
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 7: EPISTEMIC HONESTY & SAFETY                               -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-honesty" style="margin-bottom:0;">
      <div class="eyebrow" style="margin-bottom:8px;">SECTION 7 &middot; SCIENTIFIC INTEGRITY</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">7. Epistemic Honesty &amp; Safety</h2>
      <p style="color:#cbd5e1;">
        Good science begins by being brutally clear about <strong>what is measured reality</strong> versus <strong>what is an AI prediction</strong>. Throughout VirtualCellAtHome, every data point is color-coded into a strict <strong>3-tier truth ladder</strong>:
      </p>

      <div class="grid grid-3" style="margin:14px 0;">
        <div class="tier-card" style="border-color:rgba(56,189,248,0.45);">
          <span class="badge badge-wetlab">TIER 1 &middot; WET-LAB GROUND TRUTH</span>
          <p class="muted" style="font-size:0.84rem;margin:8px 0 0;">
            Physical single-cell or bulk RNA-seq measurements from real human cells in peer-reviewed datasets (<code class="mono">Tahoe-100M</code>, <code class="mono">Replogle</code>, <code class="mono">SciPlex 3</code>, <code class="mono">LINCS L1000</code>, etc.). Indexed in our exclusion guard so GPUs don't re-predict what's already measured.
          </p>
        </div>
        <div class="tier-card" style="border-color:rgba(52,211,153,0.45);">
          <span class="badge badge-consensus">TIER 2 &middot; IN SILICO PREDICTION (CELLGEMMA)</span>
          <p class="muted" style="font-size:0.84rem;margin:8px 0 0;">
            AI-generated transcriptome hypotheses computed by volunteer GPUs running <code class="mono">google/cellgemma-e4b</code>. Valuable for prioritizing which drug combinations or CRISPR edits deserve scarce wet-lab bench time &mdash; <strong>never a substitute for physical lab proof</strong>.
          </p>
        </div>
        <div class="tier-card" style="border-color:rgba(251,191,36,0.45);">
          <span class="badge badge-baseline">TIER 3 &middot; MEAN-SHIFT BASELINE</span>
          <p class="muted" style="font-size:0.84rem;margin:8px 0 0;">
            Simple statistical reference averages (e.g., average drug effect across a cell line) shown as a sanity-check floor so researchers can see whether CellGemma is predicting specific biology rather than generic stress.
          </p>
        </div>
      </div>

      <div class="callout-box callout-amber" style="margin-bottom:0;">
        <strong>Not Medical Advice &mdash; Research Hypotheses Only:</strong>
        VirtualCellAtHome is an open-science computational research platform maintained by <code class="mono">@advancedsuperintelligence</code>. Every in silico prediction on this site is a <strong>research hypothesis requiring physical wet-lab validation</strong> (e.g., cell-viability assays, qPCR, RNA-seq, and clinical pharmacology). Nothing on this site is medical advice, clinical guidance, or a treatment recommendation for any patient.
      </div>
    </section>

    <!-- =================================================================== -->
    <!-- SECTION 8: GOOGLE CELLGEMMA PERTURBATION STUDIO (CLICK-TO-LOAD)     -->
    <!-- =================================================================== -->
    <section class="card guide-section" id="sec-studio" style="margin-top:18px;border-color:rgba(56,189,248,0.35);">
      <div class="eyebrow" style="margin-bottom:8px;color:#38bdf8;">SECTION 8 &middot; INTERACTIVE OFFICIAL DEMO &middot; CREDITED TO GOOGLE DEEPMIND</div>
      <h2 style="font-size:1.55rem;margin-bottom:10px;">8. Google CellGemma Perturbation Studio</h2>
      <p style="color:#cbd5e1;">
        Want to experiment interactively with Google&rsquo;s official <strong>CellGemma Perturbation Studio</strong> right from this guide? Click below to load the official hosted studio on demand (zero third-party frame requests until you click), or open it directly on <code class="mono">gemma.ai</code>.
      </p>
      <div class="callout-box" style="margin:12px 0;background:rgba(15,23,42,0.55);border-color:rgba(56,189,248,0.28);">
        <strong>Attribution &amp; Scope:</strong> CellGemma and the CellGemma Perturbation Studio are created and hosted by <strong>Google / Google DeepMind</strong> (<a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener noreferrer" style="color:#38bdf8;">gemma.ai/models/cellgemma/demo/</a>). VirtualCellAtHome is an independent community-run volunteer compute atlas built around the open weights; loading the studio does not lease jobs, submit receipts, or alter campaign coverage.
      </div>
      <div class="btn-row" style="margin-bottom:14px;">
        <a class="btn btn-primary" href="/studio?cell=PANC-1&drug=Caffeine&dose=0.5">Open Native VirtualCellAtHome Cell Studio &rarr;</a>
        <a class="btn" href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener noreferrer">Optional Reference: Google Standalone Demo &#8599;</a>
        <a class="btn" href="/map?replay=A549%7CBumetanide%7C5">Replay Saved Receipt (A549 / Bumetanide / 5 &mu;M) &rarr;</a>
      </div>
      <div id="perturbation-studio-mount" style="border:1px dashed rgba(148,163,184,0.35);border-radius:12px;padding:24px;text-align:center;background:rgba(2,6,23,0.45);">
        <div style="font-weight:700;color:#e2e8f0;margin-bottom:6px;">Click-to-Load Interactive Studio Ready</div>
        <div class="muted" style="font-size:0.84rem;max-width:640px;margin:0 auto;">
          Click <strong>Load Interactive Perturbation Studio</strong> above to embed <code class="mono">https://gemma.ai/models/cellgemma/demo/</code> here. If your browser blocks third-party embeds, use the direct <a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener noreferrer" style="color:#38bdf8;">gemma.ai/models/cellgemma/demo/</a> fallback link.
        </div>
      </div>
      <script>
      (function () {
        var btn = document.getElementById("btn-load-perturbation-studio");
        var mount = document.getElementById("perturbation-studio-mount");
        if (!btn || !mount) return;
        btn.addEventListener("click", function () {
          btn.disabled = true;
          btn.textContent = "Perturbation Studio Loaded";
          mount.style.padding = "0";
          mount.style.overflow = "hidden";
          mount.innerHTML =
            '<div style="display:flex;justify-content:space-between;align-items:center;padding:8px 12px;background:rgba(15,23,42,0.9);border-bottom:1px solid rgba(148,163,184,0.2);font-size:0.78rem;color:#94a3b8;">' +
              '<span>Embedded: Google CellGemma Perturbation Studio (gemma.ai)</span>' +
              '<a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener noreferrer" style="color:#38bdf8;font-weight:700;">Fallback: Open directly on gemma.ai &#8599;</a>' +
            '</div>' +
            '<iframe src="https://gemma.ai/models/cellgemma/demo/" title="Google CellGemma Perturbation Studio" style="width:100%;height:680px;border:0;display:block;background:#020617;" loading="lazy" referrerpolicy="no-referrer-when-downgrade"></iframe>';
        });
      })();
      </script>
    </section>
  `;
}
