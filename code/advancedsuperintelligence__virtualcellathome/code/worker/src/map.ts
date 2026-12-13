/**
 * VirtualCellAtHome — Truthful 3-Tier Live Co-op Campaign Map (`/map`)
 * The segmented progress bar IS the navigation: Campaign -> Cell-Line Segment -> Condition -> Live Receipts.
 * External @TheMemeticist leads are kept separately inspectable and NEVER light up exact-condition tiles.
 * Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (VCAH data)
 */

export const CAMPAIGN_LINES = [
  { cell: "A549", depmap: "ACH-000681", dataset: "tahoe" },
  { cell: "K562", depmap: "ACH-000551", dataset: "k562" },
  { cell: "PANC-1", depmap: "ACH-000164", dataset: "tahoe" },
  { cell: "MIA PaCa-2", depmap: "ACH-000601", dataset: "tahoe" },
  { cell: "AsPC-1", depmap: "ACH-000222", dataset: "tahoe" },
];
export const CAMPAIGN_DRUGS = [
  "Furosemide", "Piretanide", "Bumetanide", "Panobinostat", "Trametinib",
  "Metformin", "Sirolimus", "Disulfiram", "Niclosamide", "Vorinostat",
  "Venetoclax", "Osimertinib", "Baclofen", "Memantine", "Oxcarbazepine",
  "Carbamazepine", "Bupropion", "Lamotrigine", "Acetaminophen", "Caffeine"
];

export function renderCoopMapContent(topBannerHtml = ""): string {
  return `
    <style>
      .seg-bar-wrap {
        display: grid;
        grid-template-columns: repeat(5, minmax(0, 1fr));
        gap: 8px;
        margin: 14px 0 12px;
      }
      @media (max-width: 780px) {
        .seg-bar-wrap { grid-template-columns: 1fr; }
      }
      .seg-btn {
        text-align: left;
        background: var(--surface-1);
        border: 1px solid var(--border-strong);
        border-radius: 10px;
        padding: 10px 12px;
        color: var(--text);
        cursor: pointer;
        transition: border-color 0.14s ease, transform 0.12s ease, box-shadow 0.14s ease;
      }
      .seg-btn:hover {
        border-color: var(--cyan);
        transform: translateY(-1px);
      }
      .seg-btn.seg-active {
        border-color: var(--emerald);
        box-shadow: 0 0 0 2px rgba(5, 150, 105, 0.25);
        background: rgba(16, 185, 129, 0.10);
      }
      .seg-track {
        height: 10px;
        border-radius: 999px;
        background: rgba(148, 163, 184, 0.22);
        overflow: hidden;
        margin-top: 7px;
      }
      .seg-fill {
        height: 100%;
        border-radius: 999px;
        transition: width 0.35s ease;
      }
      .coop-tile {
        position: relative;
        border-radius: 8px;
        padding: 9px 10px;
        min-height: 62px;
        border: 1px solid var(--border-strong);
        background: var(--surface-1);
        cursor: pointer;
        transition: transform 0.12s ease, border-color 0.12s ease, box-shadow 0.12s ease;
        display: flex;
        flex-direction: column;
        justify-content: space-between;
        text-align: left;
        color: var(--text);
        width: 100%;
      }
      .coop-tile:hover {
        transform: translateY(-1px);
        border-color: var(--cyan);
      }
      .coop-tile.tile-selected {
        box-shadow: 0 0 0 2px var(--cyan);
      }
      .tier-empty {
        border-style: dashed;
        border-color: var(--border-strong);
        background: var(--surface-2);
      }
      .tier-fast {
        background-image: radial-gradient(rgba(217, 119, 6, 0.22) 1.3px, transparent 1.3px);
        background-size: 7px 7px;
        background-color: rgba(251, 191, 36, 0.12);
        border-color: rgba(217, 119, 6, 0.55);
      }
      .tier-full {
        background-image: repeating-linear-gradient(
          -45deg,
          rgba(16, 185, 129, 0.18),
          rgba(16, 185, 129, 0.18) 5px,
          rgba(236, 253, 245, 0.92) 5px,
          rgba(236, 253, 245, 0.92) 10px
        );
        border-color: rgba(5, 150, 105, 0.65);
      }
      html[data-theme="dark"] .tier-full {
        background-image: repeating-linear-gradient(
          -45deg,
          rgba(52, 211, 153, 0.18),
          rgba(52, 211, 153, 0.18) 5px,
          rgba(6, 18, 30, 0.78) 5px,
          rgba(6, 18, 30, 0.78) 10px
        );
      }
      .tier-wetlab {
        background: linear-gradient(135deg, rgba(14, 165, 233, 0.22), rgba(56, 189, 248, 0.10));
        border-color: rgba(2, 132, 199, 0.70);
      }
      .legend-swatch {
        display: inline-block;
        width: 16px;
        height: 16px;
        border-radius: 4px;
        vertical-align: middle;
        margin-right: 5px;
      }
      .map-tab-active {
        background: linear-gradient(135deg, #34d399, #38bdf8) !important;
        color: #03111c !important;
        border-color: transparent !important;
        font-weight: 700 !important;
      }
      @keyframes vcahTilePulse {
        0%, 100% { box-shadow: 0 0 0 2px rgba(2, 132, 199, 0.55); border-color: var(--cyan); }
        50% { box-shadow: 0 0 0 4px rgba(16, 185, 129, 0.35); border-color: var(--emerald); }
      }
      .coop-tile.tile-running {
        background: linear-gradient(135deg, rgba(14, 165, 233, 0.16), rgba(16, 185, 129, 0.14));
        border-style: solid;
        border-color: var(--cyan);
        animation: vcahTilePulse 1.6s ease-in-out infinite;
      }
      @media (prefers-reduced-motion: reduce) {
        .coop-tile.tile-running { animation: none; }
        .map-hover-box.map-pulse, .map-hover-box.map-pulse .map-hover-body { animation: none; }
      }
      .map-hover-box {
        padding: 9px 13px;
        border-radius: 10px;
        border: 1px solid var(--border-strong);
        border-left: 3px solid var(--cyan);
        background: var(--surface-2);
        color: var(--text-2);
        font-size: 0.83rem;
        line-height: 1.45;
        min-height: 44px;
        transition: border-color 0.25s ease;
      }
      .map-hover-box strong { color: var(--text); }
      @keyframes mapPulseLight {
        0% { background: var(--surface-2); border-left-color: transparent; }
        22% { background: #dbeafe; border-left-color: #0284c7; }
        100% { background: var(--surface-2); border-left-color: #0284c7; }
      }
      @keyframes mapPulseDark {
        0% { background: var(--surface-2); border-left-color: transparent; }
        22% { background: rgba(56, 189, 248, 0.18); border-left-color: #38bdf8; }
        100% { background: var(--surface-2); border-left-color: #38bdf8; }
      }
      @keyframes mapFadeIn { 0% { opacity: 0.42; } 100% { opacity: 1; } }
      .map-hover-box.map-pulse { animation: mapPulseLight 1.35s cubic-bezier(0.22, 1, 0.36, 1) forwards; }
      html[data-theme="dark"] .map-hover-box.map-pulse { animation: mapPulseDark 1.35s cubic-bezier(0.22, 1, 0.36, 1) forwards; }
      .map-hover-box.map-pulse .map-hover-body { animation: mapFadeIn 0.55s ease-out; }
    </style>

    <section class="hero" style="padding-bottom:16px;">
      <div class="eyebrow">VERSIONED CO-OP CAMPAIGN &middot; VCAH-COOP-CAMPAIGN-V1 &middot; EXACT-CONDITION COVERAGE</div>
      <h1>Click the Progress Bar to Zoom Into the Perturbation Map.</h1>
      <p class="lead">
        Only committed, exact-condition receipts (matching compound, cell line, and verified baseline) fill campaign tiles.
        External <code>@TheMemeticist</code> 12-cancer fast-screen leads (<code>CC BY 4.0</code>) stay separately inspectable and never inflate exact-condition coverage.
        Replays earn visible replication credit without double-counting unique conditions.
      </p>
    </section>

    ${topBannerHtml}

    <section class="card" style="margin-bottom:20px;border-color:rgba(52,211,153,0.42);background:var(--surface-1);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">
        <div>
          <span class="badge badge-consensus">CAMPAIGN: VCAH-COOP-CAMPAIGN-V1</span>
          <span id="map-next-milestone" class="mono" style="font-size:0.78rem;color:var(--cyan);margin-left:8px;">Loading milestone...</span>
        </div>
        <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
          <input id="map-handle-filter" type="search" placeholder="Your handle (own vs community)..." style="max-width:210px;padding:6px 10px;font-size:0.80rem;" />
          <label style="display:inline-flex;align-items:center;gap:6px;font-size:0.80rem;color:var(--text-2);cursor:pointer;user-select:none;">
            <input id="map-watch-toggle" type="checkbox" checked style="accent-color:var(--emerald);" />
            <span>Watch this batch (live 8s)</span>
          </label>
        </div>
      </div>

      <div style="display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap;gap:8px;margin-top:12px;">
        <div>
          <strong style="font-size:1.12rem;" id="campaign-headline">Loading exact-condition progress...</strong>
          <span id="map-refresh-status" role="status"></span>
          <span id="campaign-own-split" class="mono muted" style="font-size:0.78rem;margin-left:10px;"></span>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap;" id="map-tier-tabs">
          <button type="button" class="btn btn-sm map-tab-active" data-tier="full">Tier 2: Full Check</button>
          <button type="button" class="btn btn-sm" data-tier="fast">Tier 1: Fast Screen</button>
          <button type="button" class="btn btn-sm" data-tier="wetlab">Tier 3: Wet-Lab</button>
          <button type="button" class="btn btn-sm" data-tier="all">Layered (All 3)</button>
        </div>
      </div>

      <!-- INTERACTIVE SEGMENTED PROGRESS BAR = PRIMARY NAVIGATION -->
      <div class="seg-bar-wrap" id="campaign-seg-bar" role="navigation" aria-label="Campaign Cell-Line Segments"></div>
      <div id="map-cell-explainer" class="map-hover-box" role="status" aria-live="polite" style="margin:0 0 12px;">
        <span class="map-hover-body"><strong>Hover any cancer cell box above (like A549 or PANC-1) or any Tier button</strong> to see in plain English what those cells are, why scientists study them, and what happens when you click it.</span>
      </div>

      <!-- ACTIVE BREADTH CAMPAIGNS: PDAC-BREADTH-001 (1,344) & A549-BREADTH-002 (448) KEPT SEPARATE -->
      <div id="pdac-breadth-banner" style="margin:10px 0;padding:10px 12px;border-radius:10px;background:var(--surface-2);border:1px solid rgba(2,132,199,0.28);font-size:0.80rem;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
          <div>
            <span class="badge badge-consensus">PDAC-BREADTH-001</span>
            <strong id="pdac-breadth-headline" style="margin-left:8px;">Loading published coverage</strong>
          </div>
          <span id="pdac-breadth-lines" class="mono muted" style="font-size:0.74rem;">PANC-1 0/448 &middot; MIA PaCa-2 0/448 &middot; AsPC-1 0/448</span>
        </div>
        <div class="seg-track" style="height:8px;margin-bottom:10px;"><div id="pdac-breadth-fill" class="seg-fill" style="width:0%;background:var(--emerald);"></div></div>
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
          <div>
            <span class="badge" style="border-color:rgba(56,189,248,0.5);color:var(--cyan);">A549-BREADTH-002 (Request #6)</span>
            <strong id="a549-breadth-headline" style="margin-left:8px;">Loading published coverage &middot; 0.05 &mu;M</strong>
          </div>
          <span id="a549-breadth-meta" class="mono muted" style="font-size:0.74rem;">A549 (#6): 0/448 &middot; tahoe-default-a549-v1</span>
        </div>
        <div class="seg-track" style="height:8px;"><div id="a549-breadth-fill" class="seg-fill" style="width:0%;background:var(--cyan);"></div></div>
      </div>

      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;padding-top:8px;border-top:1px solid rgba(148,163,184,0.16);font-size:0.78rem;">
        <div style="display:flex;gap:12px;flex-wrap:wrap;">
          <span><span class="legend-swatch tier-empty"></span>Untouched</span>
          <span><span class="legend-swatch tier-fast"></span>Dotted: Fast Screen</span>
          <span><span class="legend-swatch tier-full"></span>Striped: Full 8,192-Tok</span>
          <span><span class="legend-swatch tier-wetlab"></span>Solid: Wet-Lab</span>
        </div>
        <div id="map-last-event" class="mono muted">Last updated: loading...</div>
      </div>
    </section>

    <section class="card" style="margin-bottom:20px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:14px;">
        <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
          <h2 id="panel-title" style="margin:0;font-size:1.10rem;">Selected Panel: A549 (ACH-000681)</h2>
          <button type="button" class="btn btn-sm" id="btn-show-all-lines">Show All 5 Lines</button>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap;">
          <button type="button" class="btn btn-sm map-tab-active" id="btn-board-coop">Exact-Condition Campaign</button>
          <button type="button" class="btn btn-sm" id="btn-board-ext">@TheMemeticist External Screen (2,440 Drugs, CC BY 4.0)</button>
          <a class="btn btn-sm btn-primary" href="#claim-batch-box">Claim next Speedrun &darr;</a>
        </div>
      </div>

      <div id="map-tile-explainer" class="map-hover-box" role="status" aria-live="polite" style="margin:0 0 12px;">
        <span class="map-hover-body"><strong>Hover any medicine tile or subpanel button</strong> to learn in plain English what that medicine does, why it&rsquo;s on this board, and what will happen when you click it.</span>
      </div>

      <div id="board-coop-wrap">
        <div id="map-inflight-banner" role="status" aria-live="polite" style="display:none;margin-bottom:12px;padding:10px 14px;border-radius:10px;border:1px solid rgba(2,132,199,0.45);background:var(--surface-2);font-size:0.83rem;"></div>
        <div id="panel-grid" style="display:grid;grid-template-columns:repeat(auto-fill,minmax(165px,1fr));gap:8px;margin-bottom:16px;">
          <div class="muted mono" style="padding:20px;">Loading exact-condition tiles...</div>
        </div>

        <div id="condition-drawer" class="card" style="display:none;background:var(--surface-1);border-color:rgba(2,132,199,0.45);"></div>
        <div id="replay-drawer" class="card" style="display:none;margin-top:14px;background:var(--surface-1);border-color:rgba(5,150,105,0.50);"></div>
      </div>

      <div id="board-external-wrap" style="display:none;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">
          <div>
            <span class="badge" style="border-color:rgba(251,191,36,0.55);color:var(--amber);">SEPARATELY INSPECTABLE EXTERNAL COHORT RANKINGS &middot; @TheMemeticist &middot; CC BY 4.0 &middot; rev 63f1c1b</span>
            <p class="muted" style="margin:6px 0 0;font-size:0.83rem;">
              Source-complete external cohort rankings and reference panels credited to <strong>@TheMemeticist</strong> (<a href="https://github.com/TheMemeticist/cellgemma-open-repurposing/tree/63f1c1b78f7f6f78c90555f1f775d4a259d18f04" target="_blank" rel="noopener noreferrer" style="color:var(--cyan);">commit 63f1c1b</a>, <a href="https://creativecommons.org/licenses/by/4.0/" target="_blank" rel="noopener noreferrer" style="color:var(--cyan);">CC BY 4.0</a>).
              Counted strictly as <strong>cohort rankings / reference panels</strong> &mdash; <strong>NOT</strong> exact-condition cell-line coverage.
            </p>
          </div>
          <div style="display:flex;gap:8px;flex-wrap:wrap;">
            <input id="ext-search" type="search" placeholder="Search current collection..." style="max-width:210px;padding:7px 10px;font-size:0.84rem;" />
            <select id="ext-program" style="max-width:190px;padding:7px 10px;font-size:0.84rem;">
              <option value="all">Sort by Best Overall</option>
            </select>
          </div>
        </div>
        <div id="ext-collection-tabs" style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:10px;">
          <button type="button" class="btn btn-sm map-tab-active" data-col="offpatent">Off-Patent 12-Cancer (2,440)</button>
          <button type="button" class="btn btn-sm" data-col="subtypes">192-Subtype Rankings (957)</button>
          <button type="button" class="btn btn-sm" data-col="dimensions">18-Dimension Rankings (177)</button>
          <button type="button" class="btn btn-sm" data-col="longcovid">Long-COVID Endotypes (108 &middot; OOD Primary)</button>
          <button type="button" class="btn btn-sm" data-col="finalists">12-Cancer Cohort Finalists (60)</button>
          <button type="button" class="btn btn-sm" data-col="cell_lines_36">36-Cell-Line Reference (36)</button>
        </div>
        <div id="ext-ood-caution" class="callout-box callout-amber" style="display:none;margin:0 0 10px;font-size:0.81rem;"></div>
        <div id="ext-pager-bar" style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;font-size:0.78rem;">
          <span id="ext-pager-info" class="mono muted">Showing Off-Patent 12-Cancer (2,440)</span>
          <div style="display:flex;gap:6px;align-items:center;">
            <a id="ext-api-link" class="btn btn-sm" href="/api/external/memeticist" target="_blank" rel="noopener">JSON API &#8599;</a>
            <button type="button" class="btn btn-sm" id="ext-prev-btn" disabled>&larr; Prev</button>
            <button type="button" class="btn btn-sm" id="ext-next-btn" disabled>Next &rarr;</button>
          </div>
        </div>
        <div style="overflow-x:auto;max-height:500px;overflow-y:auto;">
          <table>
            <thead id="ext-table-thead">
              <tr>
                <th>#</th>
                <th>Compound</th>
                <th>Program</th>
                <th>External Score</th>
                <th>Top Programs</th>
                <th>Promote</th>
              </tr>
            </thead>
            <tbody id="ext-table-tbody">
              <tr><td colspan="6" class="muted mono" style="text-align:center;">Loading external CC BY 4.0 table...</td></tr>
            </tbody>
          </table>
        </div>
      </div>
    </section>

    <section class="card" id="claim-batch-box" style="margin-bottom:24px;border-color:rgba(52,211,153,0.42);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">
        <span class="badge badge-consensus">GENERAL QUEUE &middot; CLAIM NEXT UNFINISHED BATCH AUTOMATICALLY</span>
        <span id="map-block-telemetry" class="mono muted" style="font-size:0.76rem;">Loading block telemetry...</span>
      </div>
      <p class="muted" style="font-size:0.80rem;margin:0 0 10px;">
        Want to fill one <em>specific</em> tile (like <strong>Piretanide in A549</strong>)? Click that tile above and use <strong>Fill THIS Exact Tile</strong> inside its drawer. Use the buttons below to pull the next unfinished drugs automatically from the shared queue.
      </p>
      <div style="display:flex;gap:8px;flex-wrap:wrap;margin-bottom:8px;" id="batch-preset-btns">
        <button type="button" class="btn btn-sm map-tab-active" data-mode="logit-screen" data-dur="10m">Speedrun &middot; 10m (1 block)</button>
        <button type="button" class="btn btn-sm" data-mode="logit-screen" data-dur="1h">Speedrun &middot; 1h (8 blocks)</button>
        <button type="button" class="btn btn-sm" data-mode="logit-screen" data-dur="overnight">Speedrun &middot; Overnight</button>
        <button type="button" class="btn btn-sm" data-mode="full" data-dur="1h">Full 8,192-Token Verification</button>
      </div>
      <div id="batch-preset-explainer" class="map-hover-box" role="status" aria-live="polite" style="margin:0 0 10px;">
        <span class="map-hover-body"><strong>Hover any run preset above</strong> to see how long it takes, how many medicines it tests, and what your computer will do if you select it.</span>
      </div>
      <div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;justify-content:space-between;margin-bottom:8px;">
        <div style="display:flex;gap:6px;flex-wrap:wrap;" id="batch-os-btns" role="group" aria-label="Target terminal platform">
          <button type="button" class="btn btn-sm map-tab-active" data-os="windows">Windows 1-Paste (CMD / PowerShell)</button>
          <button type="button" class="btn btn-sm" data-os="unix">macOS / Linux 1-Paste</button>
          <button type="button" class="btn btn-sm" data-os="raw">Already Cloned (Raw Python)</button>
        </div>
        <div style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;">
          <label for="batch-handle-input" class="mono muted" style="font-size:0.74rem;margin:0;white-space:nowrap;">Public handle (optional):</label>
          <input id="batch-handle-input" type="text" maxlength="39" placeholder="prompts if blank" style="width:170px;padding:4px 8px;font-size:0.80rem;" />
        </div>
      </div>
      <div id="batch-cmd-note" class="muted" style="font-size:0.80rem;margin-bottom:8px;">
        Works from <strong>any</strong> Windows Command Prompt or PowerShell folder (even <code>C:\Windows\System32</code>): downloads VirtualCellAtHome to <code>%USERPROFILE%\virtualcellathome</code>, checks your GPU, prepares Python 3.12 + CUDA PyTorch, and starts your run. <a href="/install.ps1" target="_blank" rel="noopener">Inspect install.ps1 &#8599;</a>
      </div>
      <pre id="batch-cmd-pre" class="code-block" style="margin:0 0 10px;padding:12px 14px;font-size:0.80rem;border-radius:10px;overflow-x:auto;white-space:pre-wrap;word-break:break-all;"><code>powershell -NoProfile -ExecutionPolicy Bypass -Command "&amp; ([scriptblock]::Create((irm https://virtualcellathome.advancedsuperintelligence.workers.dev/install.ps1))) -Mode logit-screen -Duration 10m -BatchSize 4"</code></pre>
      <div class="btn-row">
        <button type="button" class="btn btn-primary" id="btn-copy-batch-cmd">Copy 1-Paste GPU Command</button>
        <a class="btn" href="/contribute">Full Worker Setup &amp; AI Agent Prompt &rarr;</a>
        <a class="btn" href="/api/blocks" target="_blank" rel="noopener">Live Block Queue &#8599;</a>
        <a class="btn" href="/di-omics">Worked Benchmark: di-omics K562 (20 Genes) &rarr;</a>
      </div>
    </section>

    <!-- SECONDARY TEACHING EXAMPLE: VIT-SEEDS-001 (5 Seeds x 8 Conditions, CPU Verified) -->
    <section class="card" id="vit-seeds-teaching" style="margin-bottom:24px;border-color:rgba(148,163,184,0.28);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
        <div>
          <span class="badge" style="border-color:rgba(148,163,184,0.45);color:#cbd5e1;">SECONDARY TEACHING EXAMPLE &middot; VIT-SEEDS-001 &middot; EXISTING PUBLIC DATA (0 GPU)</span>
          <h2 style="margin:6px 0 0;font-size:1.05rem;">Why Seed Variance Matters: 5-Seed Directional Consistency vs. Run Completion</h2>
        </div>
        <span class="mono muted" style="font-size:0.74rem;">Credit: The Vitiligo Initiative @ 8eba54ef (40 runs &middot; 8 arms &times; 5 seeds)</span>
      </div>
      <p class="muted" style="font-size:0.83rem;margin:0 0 10px;">
        At seed 42 alone, all 7 arms scored lower on IFN/JAK than <code class="mono">IFNG+IL15</code> &mdash; yet every single comparison reversed at least once across seeds 101, 202, 303, and 404 (e.g. <code class="mono">IFNG+IL15+IL22</code> was lower in only <strong>1/5</strong> seeds). Click any arm to reveal all 5 seed-matched paired differences; directional consistency is displayed separately from 5/5 run completion.
      </p>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Arm (vs. IFNG+IL15)</th>
              <th>Run Completion</th>
              <th>Directional Consistency (Lower / Higher)</th>
              <th>Seed 42 &Delta;</th>
              <th>Click to Inspect 5 Seeds</th>
            </tr>
          </thead>
          <tbody id="vit-seeds-tbody">
            <tr><td colspan="5" class="muted mono" style="text-align:center;">Loading VIT-SEEDS-001 teaching table...</td></tr>
          </tbody>
        </table>
      </div>
      <div id="vit-seeds-detail" class="mono" style="display:none;margin-top:10px;padding:10px 12px;border-radius:8px;background:rgba(2,6,23,0.85);border:1px solid rgba(56,189,248,0.3);font-size:0.78rem;"></div>
    </section>

    <script>
      (function () {
        const CAMPAIGN_LINES = ${JSON.stringify(CAMPAIGN_LINES)};
        const CAMPAIGN_DRUGS = ${JSON.stringify(CAMPAIGN_DRUGS)};

        const CELL_LINE_GUIDES = {
          "A549": {
            short: "Lung cancer",
            title: "A549 — Human Lung Cancer Cells (Lab Workhorse)",
            what: "Grown from a human lung tumor in 1972, A549 is biology\u2019s favorite test-track cell line. We test medicines here first because there is tons of real lab data to double-check the AI.",
            action: "Click to view all 20 medicine tiles for A549 lung cancer cells — plus A549 tiles can run right in your browser on Google\u2019s free Cloud GPU."
          },
          "K562": {
            short: "Blood cancer (leukemia)",
            title: "K562 — Human Leukemia (Blood Cancer) Cells",
            what: "Floating blood cancer cells (chronic myeloid leukemia) that behave very differently from solid tumors like lung or pancreas cancer. Great for seeing if a medicine only hits blood cancers or works broadly.",
            action: "Click to switch the 20 tiles below to K562 blood cancer cells and inspect or queue a run."
          },
          "PANC-1": {
            short: "Pancreatic cancer #1",
            title: "PANC-1 — Tough Pancreatic Cancer Cells (KRAS Mutant)",
            what: "A notoriously drug-resistant pancreatic ductal cancer line driven by a KRAS growth mutation. One of our 3 pancreatic lines we compare side-by-side to spot real, repeatable hits.",
            action: "Click to view the 20 medicine tiles for PANC-1 pancreatic cancer cells and compare them against the other two pancreatic lines."
          },
          "MIA PaCa-2": {
            short: "Pancreatic cancer #2",
            title: "MIA PaCa-2 — Fast-Growing Pancreatic Cancer Cells",
            what: "A second pancreatic cancer line from a different patient (different KRAS mutation than PANC-1). If a medicine slows down BOTH PANC-1 and MIA PaCa-2, it\u2019s much less likely to be a fluke.",
            action: "Click to switch the 20 tiles below to MIA PaCa-2 pancreatic cancer cells."
          },
          "AsPC-1": {
            short: "Pancreatic cancer #3",
            title: "AsPC-1 — Metastatic Pancreatic Cancer Cells",
            what: "A third pancreatic cancer line taken from cancer cells that had already spread (metastasized). Testing all 3 pancreatic lines together helps catch medicines that actually work across hard-to-treat tumors.",
            action: "Click to switch the 20 tiles below to AsPC-1 pancreatic cancer cells."
          }
        };

        const TIER_GUIDES = {
          "full": {
            title: "Tier 2: Full Check (Deep 8,192-Token AI Run)",
            what: "Shows which tiles have a complete, slow, gene-by-gene AI checkup (~1 minute per medicine on a gaming GPU) that estimates how strongly thousands of individual genes turn up or down.",
            action: "Click to highlight only tiles that have finished a Deep AI Checkup."
          },
          "fast": {
            title: "Tier 1: Fast Screen (Quick 1-Second AI Speedrun)",
            what: "Shows tiles covered by our rapid 2-step AI scanner (~200x faster than a full check) that scans 19,881 genes per drug to spot promising leads quickly.",
            action: "Click to highlight tiles covered by Quick AI Speedruns."
          },
          "wetlab": {
            title: "Tier 3: Wet-Lab (Real Laboratory Proof)",
            what: "Shows tiles where scientists already physically tested this exact medicine on living cancer cells in a real laboratory (Tahoe-100M). Highest certainty — we never waste GPUs re-running these.",
            action: "Click to highlight only tiles with real-world laboratory measurements."
          },
          "all": {
            title: "Layered (All 3 Certainty Levels Combined)",
            what: "Shows every tile colored by its strongest available proof: Solid Blue (Real Lab) > Striped Green (Full Deep AI) > Dotted Amber (Fast Speedrun) > Dashed (Untouched).",
            action: "Click to see the full combined picture across all 3 levels at once."
          }
        };

        const DRUG_GUIDES = {
          "Furosemide": "A common everyday water pill (for blood pressure & swelling). Included because an earlier AI scan flagged it as a surprise pancreatic cancer candidate we want to test honestly.",
          "Piretanide": "A close chemical cousin of Furosemide (another water pill). Testing cousins side-by-side checks whether the AI reacts to the shared chemical family or just memorized one drug\u2019s name.",
          "Bumetanide": "A third water-pill cousin in the same family, used as a built-in negative control because it scored low in earlier screens.",
          "Panobinostat": "A powerful FDA-approved cancer drug that unlocks silenced DNA switches (HDAC inhibitor). Acts as our gold-standard \u2018known strong responder\u2019 check.",
          "Trametinib": "An FDA-approved melanoma/lung cancer medicine that flips OFF the stuck \u2018grow nonstop!\u2019 switch (MEK/MAPK pathway). Confirmed killer in real DepMap lab viability data.",
          "Metformin": "The world\u2019s most common diabetes pill. Tweaks how cells burn sugar and energy; widely studied for gentle metabolic anti-cancer effects.",
          "Sirolimus": "Also called Rapamycin — an FDA-approved transplant & longevity medicine that slows down the cell\u2019s protein-building growth factory (mTOR).",
          "Disulfiram": "An old off-patent alcohol-aversion medicine being studied for repurposing because it jams cancer cells\u2019 trash-disposal machinery.",
          "Niclosamide": "An inexpensive off-patent antiparasitic pill that disrupts cancer energy factories and growth signals in lab dishes.",
          "Vorinostat": "An FDA-approved lymphoma drug (HDAC inhibitor, cousin of Panobinostat) that turns cell-cycle brake genes back ON.",
          "Venetoclax": "An FDA-approved leukemia medicine that removes cancer cells\u2019 survival shield (BCL-2) so damaged cells self-destruct normally.",
          "Osimertinib": "A modern targeted lung cancer pill that blocks mutant EGFR growth antennas on tumor surfaces.",
          "Baclofen": "A common muscle-relaxant pill included as a calm everyday medicine baseline so we can tell strong cancer drugs apart from gentle non-cancer drugs.",
          "Memantine": "A gentle brain/memory medicine included in our broad off-patent library to test whether the AI predicts calm or active cell responses.",
          "Oxcarbazepine": "A common seizure-prevention medicine tested as part of our off-patent nervous-system control set.",
          "Carbamazepine": "A classic off-patent nerve/seizure medicine included to check structural cousins against Oxcarbazepine.",
          "Bupropion": "A widely used off-patent antidepressant included as a non-oncology comparison medicine.",
          "Lamotrigine": "Another common off-patent nerve/mood stabilizer tested to verify specificity across non-cancer drugs.",
          "Acetaminophen": "Everyday Tylenol (pain & fever reliever) — a crucial \u2018quiet control\u2019 that should NOT trigger dramatic cancer-killing programs at normal lab doses.",
          "Caffeine": "Everyday coffee/tea stimulant — another \u2018quiet baseline\u2019 anchor so anyone can see how an ordinary substance compares to potent cancer drugs."
        };

        const SUBPANEL_GUIDES = {
          "btn-show-all-lines": {
            title: "Show All 5 Cell Lines at Once (100 Boxes)",
            what: "Zooms out from one single cancer cell line to display all 5 cell lines \u00d7 20 medicines = 100 boxes together on one board.",
            action: "Click to toggle between zooming into one cell line (20 boxes) and seeing all 100 boxes side-by-side."
          },
          "btn-board-coop": {
            title: "Exact-Condition Campaign (Our Core 100-Box Board)",
            what: "Our main shared co-op map where every box represents one exact medicine tested on one exact cancer cell line with verified receipts.",
            action: "Click to return to the 20-tile interactive grid for the selected cancer cell line."
          },
          "btn-board-ext": {
            title: "@TheMemeticist External Screen (2,440 Off-Patent Drugs, CC BY 4.0)",
            what: "A separate, attributed library of 2,440 off-patent drugs ranked across 12 cancer programs by outside researcher @TheMemeticist. Kept cleanly separate so it never inflates our own map.",
            action: "Click to open the searchable 2,440-drug community ranking tables and promote any interesting lead to our queue."
          },
          "ext-offpatent": {
            title: "Off-Patent 12-Cancer Library (2,440 Drugs)",
            what: "Every off-patent FDA/clinical medicine ranked by predicted score across 12 adult and pediatric cancer programs (including pancreatic cancer, brain tumors, and lung cancer).",
            action: "Click to browse, search, and sort all 2,440 off-patent drugs by any cancer program."
          },
          "ext-subtypes": {
            title: "192-Subtype Rankings (957 Top Rows)",
            what: "Top off-patent drug leads broken down into 192 specific rare and common cancer subtypes (like cholangiocarcinoma or Ewing sarcoma). Note: healthy-organ stress columns are unvalidated AI estimates — check FDA OrganTox-NAM on /results for real safety.",
            action: "Click to inspect subtype-by-subtype rankings and promote any lead to a real verification run."
          },
          "ext-dimensions": {
            title: "18-Dimension Rankings (177 Top Rows)",
            what: "Ranks medicines by 18 biological goals (such as turning \u2018cold\u2019 invisible tumors \u2018hot\u2019 so the immune system can spot them).",
            action: "Click to filter drugs by biological mechanism rather than tumor name."
          },
          "ext-longcovid": {
            title: "Long-COVID Endotypes (108 Rows \u00b7 Exploratory Primary-Cell OOD)",
            what: "External exploratory predictions on primary immune cells (monocytes, macrophages). Caution: Gamow Labs\u2019 independent IMR-90 lab test showed CellGemma does not reliably generalize to non-cancerous primary cells yet.",
            action: "Click to view these exploratory external hypotheses (with a clear OOD caution banner)."
          },
          "ext-finalists": {
            title: "12-Cancer Cohort Finalists (60 Top Picks)",
            what: "The top 5 highest-scoring off-patent candidates shortlisted for each of the 12 cancer programs in @TheMemeticist\u2019s external screen.",
            action: "Click to jump straight to the 60 highest-scoring community shortlist leads."
          },
          "ext-cell_lines_36": {
            title: "36-Cell-Line Reference Table",
            what: "Lists the 36 cancer cell lines used as reference panels in @TheMemeticist\u2019s 12-cancer cohort.",
            action: "Click to inspect which specific tumor cell lines backed each cancer program."
          }
        };

        let lastCellExplainKey = "";
        function showMapExplain(boxId, key, title, body, action) {
          const box = el(boxId);
          if (!box) return;
          if (box.__lastKey === key) return;
          box.__lastKey = key;
          box.innerHTML =
            '<span class="map-hover-body"><strong>' + esc(title) + ':</strong> ' + esc(body) +
            (action ? (' <span style="color:var(--cyan);font-weight:550;">' + esc(action) + '</span>') : '') +
            '</span>';
          box.classList.remove("map-pulse");
          void box.offsetWidth;
          box.classList.add("map-pulse");
        }

        let activeTier = "full";
        let selectedLine = "A549"; // or "ALL"
        let selectedTileKey = null;
        let activeBoard = "coop";
        let myHandle = "";
        let coverageReady = false;
        let refreshing = false;
        let wetlabReady = false;
        let replayRequest = 0;
        let atlasTasks = [];
        let screenEntries = [];
        let blockSummary = {};
        let wetlabProfiles = [];
        let extData = null;
        let lastUpdatedIso = null;
        const inFlightHostedRuns = new Map(); // tileKey -> { drug, cell, dose, startedAt, status: "running"|"done"|"error", msgHtml }
        let inFlightTicker = null;

        function ensureInFlightTicker() {
          const hasRunning = Array.from(inFlightHostedRuns.values()).some(function (j) { return j.status === "running"; });
          if (hasRunning && !inFlightTicker) {
            inFlightTicker = setInterval(syncInFlightUi, 1000);
          } else if (!hasRunning && inFlightTicker) {
            clearInterval(inFlightTicker);
            inFlightTicker = null;
          }
        }

        function syncInFlightUi() {
          const banner = el("map-inflight-banner");
          const running = [];
          const recentDone = [];
          const now = Date.now();
          inFlightHostedRuns.forEach(function (job, key) {
            if (job.status === "running") {
              const sec = Math.max(1, Math.round((now - job.startedAt) / 1000));
              running.push({ key: key, job: job, sec: sec });
              const subEl = document.querySelector('[data-tile-running-sec="' + key + '"]');
              if (subEl) subEl.textContent = sec + "s elapsed · Cloud GPU";
            } else if (job.status === "done" && (now - (job.finishedAt || now)) < 45000) {
              recentDone.push({ key: key, job: job });
            }
          });
          if (banner) {
            if (running.length) {
              banner.style.display = "block";
              banner.style.borderColor = "rgba(2,132,199,0.50)";
              banner.innerHTML =
                '<strong style="color:var(--cyan);">&#9203; ' + running.length + ' Cloud GPU run' + (running.length === 1 ? '' : 's') + ' in progress:</strong> ' +
                running.map(function (r) {
                  return '<code>' + esc(r.job.drug) + '</code> (' + esc(r.job.dose) + ' &micro;M in ' + esc(r.job.cell) + ' &middot; <strong>' + r.sec + 's</strong>)';
                }).join(", ") +
                ' <span class="muted">&mdash; clicking other tiles won&rsquo;t interrupt it; the tile updates automatically when finished.</span>';
            } else if (recentDone.length) {
              const last = recentDone[recentDone.length - 1];
              banner.style.display = "block";
              banner.style.borderColor = "rgba(5,150,105,0.50)";
              banner.innerHTML = '<strong style="color:var(--emerald);">&#10003; Cloud GPU run finished:</strong> ' + last.job.msgHtml;
            } else {
              banner.style.display = "none";
              banner.innerHTML = "";
            }
          }
          // Keep currently open drawer synced if viewing a running tile
          if (selectedTileKey && inFlightHostedRuns.has(selectedTileKey)) {
            const activeJob = inFlightHostedRuns.get(selectedTileKey);
            const out = el("tile-fill-output");
            const btn = el("btn-tile-hosted-now");
            if (activeJob.status === "running") {
              const sec = Math.max(1, Math.round((now - activeJob.startedAt) / 1000));
              if (btn) { btn.disabled = true; btn.textContent = "Running on Cloud GPU (" + sec + "s)..."; }
              if (out) {
                out.style.display = "block";
                out.innerHTML = '<span class="mono" style="font-size:0.78rem;color:var(--cyan);">&#9203; Running on Google CellGemma Space for <strong>' + esc(activeJob.drug) + '</strong> (' + esc(activeJob.dose) + ' &micro;M in ' + esc(activeJob.cell) + ') &middot; <strong>' + sec + 's elapsed</strong> (~10&ndash;25s typical)...</span>';
              }
            } else if (activeJob.status === "done" || activeJob.status === "error") {
              if (btn) { btn.disabled = false; btn.textContent = "Run Now on Free Google Cloud GPU (~15s)"; }
              if (out && activeJob.msgHtml) {
                out.style.display = "block";
                out.innerHTML = activeJob.msgHtml;
              }
            }
          }
          ensureInFlightTicker();
        }

        function el(id) { return document.getElementById(id); }
        function esc(s) {
          return String(s == null ? "" : s)
            .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
        }
        function normName(s) { return String(s || "").trim().toLowerCase(); }

        function extractExactDrug(task) {
          if (task.perturbation_type && String(task.perturbation_type).toLowerCase() === "combo") return null;
          let p = task.perturbation;
          if (!p && task.perturbation_json) {
            try { p = JSON.parse(task.perturbation_json); } catch (_) { p = null; }
          }
          if (p && Array.isArray(p.drugs)) {
            if (p.drugs.length !== 1) return null;
            return normName(p.drugs[0]);
          }
          if (p && typeof p.drug === "string") return normName(p.drug);
          const lbl = String(task.label || "").trim();
          if (lbl.includes("+")) return null; // preserve combos separately
          const m = lbl.match(/^([^()]+?)(?:\\s*\\(|$)/);
          return m ? normName(m[1]) : null;
        }

        function buildIndex() {
          const fullByKey = new Map();
          const fastByKey = new Map();
          const wetByKey = new Map();

          for (const t of atlasTasks) {
            const d = extractExactDrug(t);
            const c = String(t.cell_context || "").trim().toUpperCase();
            if (!d || !c) continue;
            const k = d + "|" + c;
            if (!fullByKey.has(k)) fullByKey.set(k, []);
            fullByKey.get(k).push(t);
          }

          for (const s of screenEntries) {
            const d = normName(s.drug_name);
            const c = String(s.cell_name || "").trim().toUpperCase();
            if (!d || !c) continue;
            const k = d + "|" + c;
            if (!fastByKey.has(k)) fastByKey.set(k, []);
            fastByKey.get(k).push(s);
          }

          for (const p of wetlabProfiles) {
            const d = normName(p.drug);
            const c = String(p.cell_context || "").trim().toUpperCase();
            if (!d || !c) continue;
            const k = d + "|" + c;
            if (!wetByKey.has(k)) wetByKey.set(k, []);
            wetByKey.get(k).push(p);
          }
          return { fullByKey, fastByKey, wetByKey };
        }

        function isCoveredForTier(tier, fullList, fastList, wetList) {
          if (tier === "full") return fullList.length > 0;
          if (tier === "fast") return fastList.length > 0;
          if (tier === "wetlab") return wetList.length > 0;
          return fullList.length > 0 || fastList.length > 0 || wetList.length > 0;
        }

        function renderCampaign() {
          if (!coverageReady || (!wetlabReady && ["wetlab", "all"].includes(activeTier))) {
            el("campaign-headline").textContent = "Waiting for coverage data";
            el("panel-grid").replaceChildren();
            return;
          }
          const idx = buildIndex();
          const totalTarget = CAMPAIGN_LINES.length * CAMPAIGN_DRUGS.length;
          let totalUnique = 0;
          let totalReplications = 0;
          let ownCount = 0;
          const handleLow = normName(myHandle);

          const segStats = CAMPAIGN_LINES.map(function (ln) {
            let lineUnique = 0;
            let lineReps = 0;
            for (const drug of CAMPAIGN_DRUGS) {
              const k = normName(drug) + "|" + ln.cell.toUpperCase();
              const fullList = idx.fullByKey.get(k) || [];
              const fastList = idx.fastByKey.get(k) || [];
              const wetList = idx.wetByKey.get(k) || [];
              if (isCoveredForTier(activeTier, fullList, fastList, wetList)) {
                lineUnique++;
                if (handleLow) {
                  const mine =
                    fastList.some(function (s) { return normName(s.worker_handle) === handleLow; }) ||
                    fullList.some(function (t) { return normName(t.worker_handle) === handleLow; });
                  if (mine) ownCount++;
                }
              }
              for (const s of fastList) {
                const rc = Number(s.repeat_count || 1);
                if (rc > 1) lineReps += (rc - 1);
              }
              if (fullList.length > 1) lineReps += (fullList.length - 1);
            }
            totalUnique += lineUnique;
            totalReplications += lineReps;
            return { line: ln, unique: lineUnique, target: CAMPAIGN_DRUGS.length, reps: lineReps };
          });

          const pctTotal = Math.round((100 * totalUnique) / totalTarget);
          const tierName = activeTier === "full" ? "Tier 2 Full Checks" : (activeTier === "fast" ? "Tier 1 Volunteer Fast Screens" : (activeTier === "wetlab" ? "Tier 3 Wet-Lab Measured" : "Any evidence tier"));
          el("campaign-headline").textContent =
            totalUnique + " / " + totalTarget + " drug and cell-line pairs covered (" + pctTotal + "%) — " + tierName;
          el("campaign-own-split").textContent =
            "Additional records across doses and tiers: +" + totalReplications + (handleLow ? (" · Your handle @" + myHandle + ": " + ownCount) : "");

          const nextMilestoneTarget = Math.min(totalTarget, Math.ceil((totalUnique + 1) / 10) * 10);
          el("map-next-milestone").textContent =
            totalUnique >= totalTarget
              ? "Campaign milestone 100% complete!"
              : ("Next milestone: " + (nextMilestoneTarget - totalUnique) + " more unique condition(s) to reach " + nextMilestoneTarget + "/" + totalTarget);

          // Render clickable segmented progress bar
          el("campaign-seg-bar").innerHTML = segStats.map(function (st) {
            const pct = Math.round((100 * st.unique) / st.target);
            const isSel = selectedLine === st.line.cell;
            const barCol = activeTier === "fast" ? "var(--amber)" : (activeTier === "wetlab" ? "var(--cyan)" : "var(--emerald)");
            const guide = CELL_LINE_GUIDES[st.line.cell] || { short: st.line.dataset };
            return '<button type="button" class="seg-btn ' + (isSel ? "seg-active" : "") + '" data-cell="' + esc(st.line.cell) + '">' +
              '<div style="display:flex;justify-content:space-between;align-items:center;">' +
                '<strong>' + esc(st.line.cell) + '</strong>' +
                '<span class="mono" style="font-size:0.78rem;color:' + barCol + ';">' + st.unique + '/' + st.target + '</span>' +
              '</div>' +
              '<div style="font-size:0.73rem;color:var(--text-2);font-weight:550;margin-top:1px;">' + esc(guide.short) + '</div>' +
              '<div class="mono muted" style="font-size:0.68rem;">' + esc(st.line.depmap) + (st.reps > 0 ? (' · +' + st.reps + ' rep') : '') + '</div>' +
              '<div class="seg-track"><div class="seg-fill" style="width:' + pct + '%;background:' + barCol + ';"></div></div>' +
            '</button>';
          }).join("");

          document.querySelectorAll("#campaign-seg-bar .seg-btn").forEach(function (btn) {
            const cellKey = btn.getAttribute("data-cell") || "A549";
            function explainCell() {
              const g = CELL_LINE_GUIDES[cellKey];
              if (g) showMapExplain("map-cell-explainer", "cell:" + cellKey, g.title, g.what, g.action);
            }
            btn.addEventListener("mouseenter", explainCell);
            btn.addEventListener("focus", explainCell);
            btn.addEventListener("click", function () {
              explainCell();
              selectedLine = cellKey;
              selectedTileKey = null;
              el("condition-drawer").style.display = "none";
              renderCampaign();
            });
          });

          // Render zoomed cell-line panel (or All 5 Lines)
          const linesToShow = selectedLine === "ALL"
            ? CAMPAIGN_LINES
            : CAMPAIGN_LINES.filter(function (l) { return l.cell === selectedLine; });
          el("panel-title").textContent = selectedLine === "ALL"
            ? "All 5 Campaign Cell Lines (100 Exact Conditions)"
            : ("Panel: " + linesToShow[0].cell + " (" + linesToShow[0].depmap + ") — Click a tile to inspect or queue");

          const tilesHtml = [];
          for (const ln of linesToShow) {
            for (const drug of CAMPAIGN_DRUGS) {
              const k = normName(drug) + "|" + ln.cell.toUpperCase();
              const fullList = idx.fullByKey.get(k) || [];
              const fastList = idx.fastByKey.get(k) || [];
              const wetList = idx.wetByKey.get(k) || [];

              let cls = "tier-empty";
              let badge = "Untouched";
              let sub = "Click to queue";
              const showWet = wetList.length > 0 && (activeTier === "all" || activeTier === "wetlab");
              const showFull = fullList.length > 0 && (activeTier === "all" || activeTier === "full");
              const showFast = fastList.length > 0 && (activeTier === "all" || activeTier === "fast");

              if (showWet) {
                cls = "tier-wetlab";
                badge = "Tier 3 · Wet-Lab";
                sub = (wetList[0].dose || "measured") + " (" + wetList.length + ")";
              } else if (showFull) {
                cls = "tier-full";
                badge = "Tier 2 · Full (" + fullList.length + ")";
                sub = "8,192-tok decoded";
              } else if (showFast) {
                cls = "tier-fast";
                const reps = fastList.reduce(function (a, s) { return a + Number(s.repeat_count || 1); }, 0);
                badge = "Tier 1 · Fast" + (reps > 1 ? (" ×" + reps) : "");
                sub = "@" + (fastList[0].worker_handle || "gpu") + " · " + (fastList[0].dose_um ?? "unspecified") + " uM";
              } else if (activeTier === "fast" && (wetList.length > 0 || fullList.length > 0)) {
                badge = wetList.length > 0 ? "Has Real Lab ✓" : "Has Deep AI Full ✓";
                sub = "No Fast Screen yet (optional)";
              } else if (activeTier === "full" && wetList.length > 0) {
                badge = "Has Real Lab ✓";
                sub = "Lab proof done (optional AI)";
              }

              const runningJob = inFlightHostedRuns.get(k);
              const isRunningNow = Boolean(runningJob && runningJob.status === "running");
              const runSec = isRunningNow ? Math.max(1, Math.round((Date.now() - runningJob.startedAt) / 1000)) : 0;
              if (isRunningNow) {
                cls = "tile-running";
                badge = "\u23F3 Running on Cloud GPU...";
                sub = runSec + "s elapsed \u00b7 Cloud GPU";
              }

              const isSel = selectedTileKey === k;
              tilesHtml.push(
                '<button type="button" class="coop-tile ' + cls + (isSel ? " tile-selected" : "") + '" data-tile-key="' + esc(k) + '" data-drug="' + esc(drug) + '" data-cell="' + esc(ln.cell) + '" data-ds="' + esc(ln.dataset) + '">' +
                  '<div style="font-weight:700;font-size:0.84rem;">' + esc(drug) + (selectedLine === "ALL" ? (' <span class="muted mono" style="font-size:0.70rem;">' + esc(ln.cell) + '</span>') : '') + '</div>' +
                  '<div class="mono" style="font-size:0.70rem;margin-top:4px;">' + esc(badge) + '</div>' +
                  '<div class="muted" style="font-size:0.69rem;"' + (isRunningNow ? (' data-tile-running-sec="' + esc(k) + '"') : '') + '>' + esc(sub) + '</div>' +
                '</button>'
              );
            }
          }
          el("panel-grid").innerHTML = tilesHtml.join("");

          document.querySelectorAll("#panel-grid .coop-tile").forEach(function (tile) {
            const k = tile.getAttribute("data-tile-key");
            const drug = tile.getAttribute("data-drug") || "";
            const cell = tile.getAttribute("data-cell") || "";
            const ds = tile.getAttribute("data-ds") || "tahoe";
            function explainTile() {
              const cellShort = (CELL_LINE_GUIDES[cell] && CELL_LINE_GUIDES[cell].short) || cell;
              const drugDesc = DRUG_GUIDES[drug] || "An approved or clinical medicine we are testing to see how it changes gene activity inside these cancer cells.";
              const fullCnt = (idx.fullByKey.get(k) || []).length;
              const fastCnt = (idx.fastByKey.get(k) || []).length;
              const wetCnt = (idx.wetByKey.get(k) || []).length;
              const statusTxt = wetCnt
                ? "Status: Already measured in a real laboratory (" + wetCnt + " record" + (wetCnt === 1 ? "" : "s") + ")."
                : (fullCnt
                  ? "Status: Deep AI gene-by-gene checkup complete (" + fullCnt + " saved)."
                  : (fastCnt
                    ? "Status: Quick AI Speedrun done (" + fastCnt + " saved) — ready for a deeper check."
                    : "Status: Untouched so far — waiting for its first run!"));
              const clickAction = (fullCnt || fastCnt || wetCnt)
                ? "Click to open its saved results in Cell Studio, compare receipts, or run another dose."
                : ("Click to fill this exact tile (" + drug + " in " + cell + ") with your GPU" + (cell.toUpperCase() === "A549" ? " or 1-click free Google Cloud GPU." : "."));
              showMapExplain("map-tile-explainer", "tile:" + k, drug + " on " + cell + " (" + cellShort + ")", drugDesc + " " + statusTxt, clickAction);
            }
            tile.addEventListener("mouseenter", explainTile);
            tile.addEventListener("focus", explainTile);
            tile.addEventListener("click", function () {
              explainTile();
              selectedTileKey = k;
              renderConditionDrawer(k, drug, cell, ds, idx);
              document.querySelectorAll("#panel-grid .coop-tile").forEach(function (t) {
                t.classList.toggle("tile-selected", t.getAttribute("data-tile-key") === k);
              });
            });
          });

          // Latest real event + updated timestamp
          const latestTask = atlasTasks[0];
          const latestScreen = screenEntries[0];
          const latestEventStr = latestTask && (!latestScreen || String(latestTask.consensus_at) >= String(latestScreen.created_at))
            ? "Latest full result on this board: " + latestTask.label + " (" + latestTask.cell_context + ")"
            : latestScreen ? "Latest fast result on this board: " + latestScreen.drug_name + " (" + latestScreen.cell_name + ")" : "No saved model results on this board";
          el("map-last-event").textContent = latestEventStr + " · Updated " + lastUpdatedIso;
          el("map-block-telemetry").textContent = blockSummary && typeof blockSummary.done === "number"
            ? "Blocks: " + blockSummary.done + "/" + blockSummary.total_blocks + " done · " + blockSummary.total_screen_entries + " unique volunteer screens"
            : "Block telemetry unavailable";
        }

        function renderConditionDrawer(k, drug, cell, ds, idx) {
          const fullList = idx.fullByKey.get(k) || [];
          const fastList = idx.fastByKey.get(k) || [];
          const wetList = idx.wetByKey.get(k) || [];
          const runUrl = "/run?q=" + encodeURIComponent(drug) + "&dataset=" + encodeURIComponent(ds) + "&cell=" + encodeURIComponent(cell);

          const studioDose = fastList.length && fastList[0].dose_um != null ? fastList[0].dose_um : (cell.toUpperCase() === "A549" ? 0.05 : 0.5);
          const studioUrl = "/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drug) + "&dose=" + encodeURIComponent(studioDose);
          let html = '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:10px;">' +
            '<div><strong style="font-size:1.02rem;">' + esc(drug) + ' in ' + esc(cell) + '</strong> <span class="mono muted" style="font-size:0.78rem;">[' + esc(ds) + ']</span></div>' +
            '<div style="display:flex;gap:8px;flex-wrap:wrap;">' +
              '<a class="btn btn-sm" style="border-color:rgba(56,189,248,0.55);color:var(--cyan);" href="' + studioUrl + '">Open in Studio &rarr;</a>' +
              ((fullList.length || fastList.length)
                ? '<button type="button" class="btn btn-sm" id="btn-open-replay" style="border-color:rgba(52,211,153,0.55);color:var(--emerald);">Replay this prediction (read-only) &rarr;</button>'
                : '') +
              '<a class="btn btn-sm btn-primary" href="' + runUrl + '">Queue ' + esc(drug) + ' in ' + esc(cell) + ' on /run &rarr;</a>' +
            '</div>' +
          '</div>';

          const isA549 = cell.toUpperCase() === "A549";
          if (!fullList.length && !fastList.length && !wetList.length) {
            html += '<div class="muted" style="font-size:0.85rem;margin-bottom:10px;">No exact-condition receipts yet for <strong>' + esc(drug) + '</strong> in <strong>' + esc(cell) + '</strong>. Fill <strong>this exact tile</strong> below (runs only <code>' + esc(drug) + '</code> in <code>' + esc(cell) + '</code> &mdash; will not pull unrelated queue drugs):</div>';
          } else {
            html += '<div style="display:grid;gap:8px;font-size:0.82rem;margin-bottom:10px;">';
            fullList.forEach(function (t) {
              html += '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;padding:8px 10px;border-radius:8px;background:rgba(52,211,153,0.08);border:1px solid rgba(52,211,153,0.35);">' +
                '<div><span class="badge badge-consensus">Tier 2 · Full</span> <strong>' + esc(t.label) + '</strong> <span class="mono muted" style="font-size:0.74rem;">' + esc(t.id) + '</span></div>' +
                '<a class="btn btn-sm btn-primary" href="/atlas?task=' + encodeURIComponent(t.id) + '">Inspect Receipt &rarr;</a>' +
              '</div>';
            });
            fastList.forEach(function (s) {
              html += '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;padding:8px 10px;border-radius:8px;background:rgba(251,191,36,0.08);border:1px solid rgba(251,191,36,0.35);">' +
                '<div><span class="badge" style="border-color:rgba(251,191,36,0.5);color:var(--amber);">Tier 1 · Fast</span> <strong>' + esc(s.drug_name) + ' (' + esc(s.dose_um) + ' uM)</strong> ' +
                  '<span class="mono muted" style="font-size:0.74rem;">block=' + esc(s.block_id) + ' · repeats=' + esc(s.repeat_count || 1) + (s.baseline_id ? (' · ' + esc(s.baseline_id)) : '') + '</span></div>' +
                '<a class="btn btn-sm" href="/screen/' + encodeURIComponent(s.exp_key) + '">View Fast Receipt &rarr;</a>' +
              '</div>';
            });
            wetList.forEach(function (w) {
              html += '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;padding:8px 10px;border-radius:8px;background:rgba(56,189,248,0.10);border:1px solid rgba(56,189,248,0.45);">' +
                '<div><span class="badge badge-wetlab">Tier 3 · Wet-Lab</span> <strong>' + esc(w.label) + '</strong></div>' +
                '<a class="btn btn-sm" href="/atlas?task=' + encodeURIComponent(w.id) + '">View Ground Truth &rarr;</a>' +
              '</div>';
            });
            html += '</div>';
          }

          const fullAlreadyDone = fullList.length > 0;
          const fastMissing = fastList.length === 0;
          html +=
            '<div id="tile-fill-box" style="margin-top:8px;padding:12px 14px;border-radius:10px;border:1px solid rgba(2,132,199,0.35);background:var(--surface-2);">' +
              '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">' +
                '<strong style="font-size:0.88rem;">Fill THIS Exact Tile: ' + esc(drug) + ' in ' + esc(cell) + '</strong>' +
                '<div style="display:flex;align-items:center;gap:6px;">' +
                  '<label for="tile-fill-dose" class="mono muted" style="font-size:0.74rem;margin:0;">Dose:</label>' +
                  '<select id="tile-fill-dose" style="width:auto;padding:3px 8px;font-size:0.78rem;">' +
                    '<option value="0.05">0.05 &micro;M</option>' +
                    '<option value="0.5" selected>0.5 &micro;M</option>' +
                    '<option value="5">5 &micro;M</option>' +
                  '</select>' +
                '</div>' +
              '</div>' +
              (activeTier === "fast" && fastMissing && fullAlreadyDone
                ? '<div class="muted" style="font-size:0.79rem;margin-bottom:8px;"><strong>Why this box looked grey under Tier 1:</strong> <code>' + esc(drug) + '</code> already has a <strong>deeper Tier 2 Full checkup</strong> above, just no Tier 1 Quick Screen yet. Click the Tier 1 button below if you want to fill the Tier 1 box too.</div>'
                : '') +
              '<div style="display:flex;gap:8px;flex-wrap:wrap;">' +
                '<button type="button" class="btn btn-sm ' + (activeTier === "fast" || fullAlreadyDone ? 'btn-primary' : '') + '" id="btn-tile-fast-exact">Run Tier 1 Quick Speedrun for ONLY ' + esc(drug) + ' (~2s on GPU) &rarr;</button>' +
                '<button type="button" class="btn btn-sm ' + (activeTier !== "fast" && !fullAlreadyDone ? 'btn-primary' : '') + '" id="btn-tile-queue-exact">' + (fullAlreadyDone ? 'Queue Another Dose (Tier 2 Deep AI 8K)' : ('Queue Tier 2 Deep AI (8K) for ONLY ' + esc(drug) + ' &rarr;')) + '</button>' +
                (isA549 ? '<button type="button" class="btn btn-sm" id="btn-tile-hosted-now" style="border-color:var(--emerald);color:var(--emerald);">Run Now on Free Google Cloud GPU (~15s)</button>' : '') +
              '</div>' +
              '<div id="tile-fill-output" style="display:none;margin-top:10px;"></div>' +
            '</div>';

          const drawer = el("condition-drawer");
          drawer.innerHTML = html;
          drawer.style.display = "block";
          const replayBtn = el("btn-open-replay");
          if (replayBtn) {
            replayBtn.addEventListener("click", function () {
              openReplayDrawer(cell, drug, fastList, fullList);
            });
          }

          const fastExactBtn = el("btn-tile-fast-exact");
          if (fastExactBtn) {
            fastExactBtn.addEventListener("click", function () {
              const doseNum = (el("tile-fill-dose") && el("tile-fill-dose").value) || "0.5";
              const out = el("tile-fill-output");
              const safeDrugArg = String(drug).replace(/[^a-zA-Z0-9._-]/g, "");
              const safeCellArg = String(cell).replace(/[^a-zA-Z0-9._-]/g, "");
              const isUnix = typeof navigator !== "undefined" && /Mac|Linux|X11/i.test(navigator.userAgent || "") && !/Win/i.test(navigator.userAgent || "");
              const termCmd = isUnix
                ? "curl -fsSL " + SITE_ORIGIN + "/install.sh | bash -s -- --mode logit-screen --drug " + safeDrugArg + " --cell " + safeCellArg + " --dose-um " + doseNum + " --batch-size 1"
                : 'powershell -NoProfile -ExecutionPolicy Bypass -Command "& ([scriptblock]::Create((irm ' + SITE_ORIGIN + '/install.ps1))) -Mode logit-screen -Drug ' + safeDrugArg + ' -Cell ' + safeCellArg + ' -Dose ' + doseNum + ' -BatchSize 1"';
              const agentCmd =
                "Run ONLY a single-tile Tier 1 Fast Screen for " + drug + " (" + doseNum + " uM) in " + cell + " on VirtualCellAtHome. " +
                "Do NOT lease a 250-drug block or unrelated Frontier Queue tasks. In virtualcellathome, run: " +
                "python client/virtualcell_worker.py --api-url " + SITE_ORIGIN + " --mode logit-screen --drug " + safeDrugArg + " --cell " + safeCellArg + " --dose-um " + doseNum + " --batch-size 1 --max-batches 1 --handle anonymous " +
                "and report back once the Tier 1 box lights up on /map.";
              out.style.display = "block";
              out.innerHTML =
                '<div class="mono" style="font-size:0.76rem;color:var(--emerald);margin-bottom:6px;">Tier 1 Quick Speedrun command locked to <strong>' + esc(drug) + ' (' + esc(doseNum) + ' &micro;M, ' + esc(cell) + ')</strong> ONLY (~2s after model loads, stops automatically):</div>' +
                '<pre class="code-block" style="margin:0 0 8px;padding:10px 12px;font-size:0.76rem;white-space:pre-wrap;word-break:break-all;"><code>' + esc(termCmd) + '</code></pre>' +
                '<div style="display:flex;gap:8px;flex-wrap:wrap;">' +
                  '<button type="button" class="btn btn-sm btn-primary" id="btn-tile-copy-fast-term">Copy 1-Paste Tier 1 Command (This Tile Only)</button>' +
                  '<button type="button" class="btn btn-sm" id="btn-tile-copy-fast-agent">Copy Targeted AI Agent Prompt (Tier 1 Only)</button>' +
                '</div>';
              el("btn-tile-copy-fast-term").addEventListener("click", function () {
                navigator.clipboard && navigator.clipboard.writeText(termCmd);
                el("btn-tile-copy-fast-term").textContent = "Copied Tier 1 Command!";
                setTimeout(function () { if (el("btn-tile-copy-fast-term")) el("btn-tile-copy-fast-term").textContent = "Copy 1-Paste Tier 1 Command (This Tile Only)"; }, 1600);
              });
              el("btn-tile-copy-fast-agent").addEventListener("click", function () {
                navigator.clipboard && navigator.clipboard.writeText(agentCmd);
                el("btn-tile-copy-fast-agent").textContent = "Copied Tier 1 Agent Prompt!";
                setTimeout(function () { if (el("btn-tile-copy-fast-agent")) el("btn-tile-copy-fast-agent").textContent = "Copy Targeted AI Agent Prompt (Tier 1 Only)"; }, 1600);
              });
            });
          }

          const queueExactBtn = el("btn-tile-queue-exact");
          if (queueExactBtn) {
            queueExactBtn.addEventListener("click", function () {
              const doseNum = (el("tile-fill-dose") && el("tile-fill-dose").value) || "0.5";
              const out = el("tile-fill-output");
              queueExactBtn.disabled = true;
              out.style.display = "block";
              out.innerHTML = '<span class="mono muted" style="font-size:0.78rem;">Queueing exact task for ' + esc(drug) + ' (' + esc(doseNum) + ' uM) in ' + esc(cell) + '...</span>';
              fetch("/api/custom-task", {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({ dataset: ds, cell_context: cell, mode: "single_drug", drug: drug, dose: doseNum + " uM" }),
              }).then(function (r) { return r.json().then(function (d) { return { ok: r.ok, status: r.status, data: d }; }); })
                .then(function (res) {
                  queueExactBtn.disabled = false;
                  const d = res.data || {};
                  if (!res.ok || !d.task_id) {
                    out.innerHTML = '<span style="color:var(--rose);font-size:0.80rem;">' + esc(d.error || ("Could not queue task (HTTP " + res.status + ")")) + '</span>';
                    return;
                  }
                  if (d.already_published && d.atlas_url) {
                    out.innerHTML = '<span style="color:var(--emerald);font-size:0.82rem;"><strong>Already published!</strong> <a href="' + esc(d.atlas_url) + '">Open ' + esc(d.task_id) + ' in Atlas &rarr;</a></span>';
                    return;
                  }
                  const tid = String(d.task_id);
                  const isUnix = typeof navigator !== "undefined" && /Mac|Linux|X11/i.test(navigator.userAgent || "") && !/Win/i.test(navigator.userAgent || "");
                  const termCmd = isUnix
                    ? "curl -fsSL " + SITE_ORIGIN + "/install.sh | bash -s -- --mode full --task-id " + tid + " --batch-size 1"
                    : 'powershell -NoProfile -ExecutionPolicy Bypass -Command "& ([scriptblock]::Create((irm ' + SITE_ORIGIN + '/install.ps1))) -Mode full -TaskId ' + tid + ' -BatchSize 1"';
                  const agentCmd =
                    "Run ONLY VirtualCellAtHome task_id " + tid + " (" + drug + " " + doseNum + " uM in " + cell + "). " +
                    "Do NOT lease general Frontier Queue tasks. In virtualcellathome, run: " +
                    "python client/virtualcell_worker.py --api-url " + SITE_ORIGIN + " --mode full --task-id " + tid + " --batch-size 1 --max-batches 1 --handle anonymous " +
                    "(or paste the 1-line installer with -Mode full -TaskId " + tid + " -BatchSize 1) and send back the published /atlas URL.";
                  out.innerHTML =
                    '<div class="mono" style="font-size:0.76rem;color:var(--emerald);margin-bottom:6px;">Queued exact task ID: <strong>' + esc(tid) + '</strong> (locked to this single tile &mdash; stops automatically after finishing it)</div>' +
                    '<pre class="code-block" style="margin:0 0 8px;padding:10px 12px;font-size:0.76rem;white-space:pre-wrap;word-break:break-all;"><code>' + esc(termCmd) + '</code></pre>' +
                    '<div style="display:flex;gap:8px;flex-wrap:wrap;">' +
                      '<button type="button" class="btn btn-sm btn-primary" id="btn-tile-copy-term">Copy 1-Paste Terminal Command (This Tile Only)</button>' +
                      '<button type="button" class="btn btn-sm" id="btn-tile-copy-agent">Copy Targeted AI Agent Prompt (This Tile Only)</button>' +
                    '</div>';
                  el("btn-tile-copy-term").addEventListener("click", function () {
                    navigator.clipboard && navigator.clipboard.writeText(termCmd);
                    el("btn-tile-copy-term").textContent = "Copied Terminal Command!";
                    setTimeout(function () { if (el("btn-tile-copy-term")) el("btn-tile-copy-term").textContent = "Copy 1-Paste Terminal Command (This Tile Only)"; }, 1600);
                  });
                  el("btn-tile-copy-agent").addEventListener("click", function () {
                    navigator.clipboard && navigator.clipboard.writeText(agentCmd);
                    el("btn-tile-copy-agent").textContent = "Copied Targeted Agent Prompt!";
                    setTimeout(function () { if (el("btn-tile-copy-agent")) el("btn-tile-copy-agent").textContent = "Copy Targeted AI Agent Prompt (This Tile Only)"; }, 1600);
                  });
                })
                .catch(function (err) {
                  queueExactBtn.disabled = false;
                  out.innerHTML = '<span style="color:var(--rose);font-size:0.80rem;">Network error: ' + esc(String(err)) + '</span>';
                });
            });
          }

          const hostedNowBtn = el("btn-tile-hosted-now");
          if (hostedNowBtn) {
            hostedNowBtn.addEventListener("click", function () {
              const existingJob = inFlightHostedRuns.get(k);
              if (existingJob && existingJob.status === "running") return;
              const doseNum = Number((el("tile-fill-dose") && el("tile-fill-dose").value) || 0.5);
              inFlightHostedRuns.set(k, {
                drug: drug,
                cell: cell,
                dose: doseNum,
                startedAt: Date.now(),
                status: "running",
                msgHtml: "",
              });
              renderCampaign();
              syncInFlightUi();
              fetch("/api/hosted-run", {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({ cell_context: "A549", drug: drug, dose: doseNum, max_new_tokens: 512, temperature: 0.0 }),
              }).then(function (r) { return r.json().then(function (d) { return { ok: r.ok, status: r.status, data: d }; }); })
                .then(function (res) {
                  const d = res.data || {};
                  if (!res.ok || !d.ok) {
                    const demoLink = d.demo_url ? (' <a href="' + esc(d.demo_url) + '" target="_blank" rel="noopener">Open Google CellGemma Demo &#8599;</a>') : "";
                    inFlightHostedRuns.set(k, {
                      drug: drug, cell: cell, dose: doseNum, startedAt: Date.now(), finishedAt: Date.now(),
                      status: "error",
                      msgHtml: '<span style="color:var(--rose);font-size:0.80rem;">' + esc(d.error || ("HTTP " + res.status)) + demoLink + '</span>',
                    });
                    renderCampaign();
                    syncInFlightUi();
                    return;
                  }
                  const doneMsg = '<span style="color:var(--emerald);font-size:0.82rem;"><strong>' + esc(drug) + ' (' + esc(doseNum) + ' &micro;M, A549) filled in ' + esc(d.elapsed_s || "?") + 's</strong> (' + esc(d.n_up || 0) + ' up / ' + esc(d.n_down || 0) + ' down) &rarr; <a href="' + esc(d.studio_url) + '"><strong>Open in Studio</strong></a> &middot; <a href="' + esc(d.atlas_url) + '">Atlas Receipt</a></span>';
                  inFlightHostedRuns.set(k, {
                    drug: drug, cell: cell, dose: doseNum, startedAt: Date.now(), finishedAt: Date.now(),
                    status: "done",
                    msgHtml: doneMsg,
                  });
                  refreshLiveState().then(function () {
                    renderCampaign();
                    if (selectedTileKey === k) {
                      const activeTile = document.querySelector('#panel-grid .coop-tile[data-tile-key="' + k + '"]');
                      if (activeTile) activeTile.click();
                    }
                    syncInFlightUi();
                  });
                })
                .catch(function (err) {
                  inFlightHostedRuns.set(k, {
                    drug: drug, cell: cell, dose: doseNum, startedAt: Date.now(), finishedAt: Date.now(),
                    status: "error",
                    msgHtml: '<span style="color:var(--rose);font-size:0.80rem;">Network error: ' + esc(String(err)) + '</span>',
                  });
                  renderCampaign();
                  syncInFlightUi();
                });
            });
          }
          // Restore any active or recently finished Cloud GPU status for this tile immediately
          syncInFlightUi();
        }

        function openReplayDrawer(cell, drug, fastList, fullList) {
          const ticket = ++replayRequest;
          const box = el("replay-drawer");
          box.style.display = "block";
          box.innerHTML = '<div class="mono muted" style="padding:12px;">Loading saved receipts for ' + esc(cell) + ' / ' + esc(drug) + ' (read-only: 0 leases, 0 GPU calls)...</div>';

          function doseOfFull(t) {
            const value = t.perturbation && t.perturbation.dose || t.label || "";
            const match = String(value).match(/(?:^|[^0-9.])([0-9]+(?:\\.[0-9]+)?)\\s*[uµμ]M\\b/i);
            return match ? Number(match[1]) : null;
          }
          const sameDose = function (s, t) {
            return s.dose_um != null && doseOfFull(t) !== null && Number(s.dose_um) === doseOfFull(t);
          };
          const sameDigest = function (s, t) {
            return Boolean(s.baseline_sha256 && t.baseline_sha256 && s.baseline_sha256 === t.baseline_sha256);
          };
          const candidates = [];
          for (const fast of fastList || []) {
            for (const full of fullList || []) {
              if (sameDose(fast, full)) candidates.push({ fast: fast, full: full });
            }
          }
          const pair = candidates.find(function (p) { return sameDigest(p.fast, p.full); }) || candidates[0];
          const fastMeta = pair ? pair.fast : (fastList || [])[0] || null;
          const fullMeta = pair ? pair.full : (fullList || [])[0] || null;

          Promise.all([
            fullMeta ? getJson("/api/atlas/" + encodeURIComponent(fullMeta.id)) : null,
            fastMeta ? getJson("/api/screens/" + encodeURIComponent(fastMeta.exp_key)) : null,
          ]).then(function (details) {
            if (ticket !== replayRequest) return;
            const fullDetail = details[0], fastRec = details[1];
            const doseLabel = fastRec && fullMeta && !pair ? "different or unspecified doses" : fastRec && fastRec.dose_um != null ? (fastRec.dose_um + " uM") : (fullMeta ? String(fullMeta.label || "") : "5 uM");
            function normPair(p) {
              if (Array.isArray(p)) return { gene: String(p[0] || ""), score: p[1] };
              return { gene: String((p && p.gene) || ""), score: p && p.score };
            }
            const fastUp = ((fastRec && fastRec.compact_genes && Array.isArray(fastRec.compact_genes.top_up)) ? fastRec.compact_genes.top_up : []).map(normPair);
            const fastDown = ((fastRec && fastRec.compact_genes && Array.isArray(fastRec.compact_genes.top_down)) ? fastRec.compact_genes.top_down : []).map(normPair);

            const fullGenes = fullDetail && Array.isArray(fullDetail.decoded_genes) ? fullDetail.decoded_genes : [];
            // Receipts retain repeated tokens. The published matrix uses the last occurrence.
            const byGene = new Map();
            for (const gene of fullGenes) {
              if (gene.gene) byGene.set(String(gene.gene).toUpperCase(), gene);
            }
            const unique = Array.from(byGene.values()).filter(function (g) { return Number.isFinite(g.predicted_lfc); });
            const fullUp = unique.filter(function (g) { return g.predicted_lfc > 0; })
              .sort(function (a,b) { return b.predicted_lfc - a.predicted_lfc; }).slice(0,20);
            const fullDown = unique.filter(function (g) { return g.predicted_lfc < 0; })
              .sort(function (a,b) { return a.predicted_lfc - b.predicted_lfc; }).slice(0,20);

            const fastUp20 = fastUp.slice(0, 20).map(function (p) { return p.gene.toUpperCase(); }).filter(Boolean);
            const fastDown20 = fastDown.slice(0, 20).map(function (p) { return p.gene.toUpperCase(); }).filter(Boolean);
            const fullUp20Set = new Set(fullUp.map(function (g) { return String(g.gene || "").toUpperCase(); }));
            const fullDown20Set = new Set(fullDown.map(function (g) { return String(g.gene || "").toUpperCase(); }));

            const sharedUp = Array.from(new Set(fastUp20)).filter(function (g) { return fullUp20Set.has(g); });
            const sharedDown = Array.from(new Set(fastDown20)).filter(function (g) { return fullDown20Set.has(g); });
            const totalShared = sharedUp.length + sharedDown.length;
            const upSlots = Math.min(new Set(fastUp20).size, fullUp20Set.size);
            const downSlots = Math.min(new Set(fastDown20).size, fullDown20Set.size);
            const overlapDenom = upSlots + downSlots;
            const overlapPct = overlapDenom > 0 ? ((100 * totalShared) / overlapDenom).toFixed(1) : "—";

            const fastBaseId = fastRec && fastRec.baseline_id ? fastRec.baseline_id : null;
            const fastBaseSha = fastRec && fastRec.baseline_sha256 ? fastRec.baseline_sha256 : null;
            const fastModelSha = fastRec && fastRec.model_sha ? fastRec.model_sha : null;
            const fullBaseId = fullDetail ? (fullDetail.baseline_id || (fullDetail.dataset === "tahoe" && String(cell).toUpperCase() === "A549" ? "tahoe-default-a549-v1" : null)) : null;
            const fullBaseSha = fullDetail && fullDetail.baseline_sha256 ? fullDetail.baseline_sha256 : null;
            const fullModelId = fullDetail ? (fullDetail.model_id || "google/cellgemma-e4b") : null;
            const digestMatch = Boolean(fastBaseSha && fullBaseSha && fastBaseSha === fullBaseSha);
            const idOnlyMatch = Boolean((!fastBaseSha || !fullBaseSha) && fastBaseId && fullBaseId && fastBaseId === fullBaseId);
            const matchBadge = digestMatch
              ? '<span class="badge badge-consensus">✓ Baseline Digest Verified (' + esc(fastBaseId || "") + ')</span>'
              : (idOnlyMatch
                ? '<span class="badge" style="border-color:rgba(251,191,36,0.55);color:var(--amber);">Baseline ID Match Only (' + esc(fastBaseId) + ' · full digest unrecorded)</span>'
                : (fastRec && fullDetail
                  ? '<span class="badge" style="border-color:rgba(251,191,36,0.55);color:var(--amber);">⚠ Baseline Unverified</span>'
                  : '<span class="badge">Single-Tier Saved Receipt</span>'));

            const fastUnits = "Worker gene score in natural-log units: ln P(gene | prompt, +) - ln P(gene | prompt, -) (rank-ordered fast screen)";
            const fullUnits = (fullDetail && (fullDetail.expression_units || fullDetail.lfc_units)) ? (fullDetail.expression_units || fullDetail.lfc_units) : "log1p_normalized_delta (official ExpressionDecoder)";

            function renderFastTab() {
              if (!fastRec) return '<div class="muted" style="padding:10px;">No saved Tier 1 Speedrun receipt for this condition.</div>';
              const upRows = fastUp.slice(0, 20).map(function (p, i) { return '<tr><td class="mono">' + (i + 1) + '</td><td><strong>' + esc(p.gene) + '</strong></td><td class="mono" style="color:var(--emerald);">+' + esc(p.score) + '</td></tr>'; }).join("");
              const downRows = fastDown.slice(0, 20).map(function (p, i) { return '<tr><td class="mono">' + (i + 1) + '</td><td><strong>' + esc(p.gene) + '</strong></td><td class="mono" style="color:var(--rose);">' + esc(p.score) + '</td></tr>'; }).join("");
              return '<div class="mono muted" style="font-size:0.74rem;margin-bottom:8px;">Units: ' + esc(fastUnits) + ' · baseline_id=' + esc(fastBaseId || "none") + (fastBaseSha ? (' · sha256=' + esc(fastBaseSha.slice(0, 12)) + '…') : '') + (fastModelSha ? (' · model=' + esc(fastModelSha)) : '') + ' · repeats=' + esc(fastRec.repeat_count || 1) + '</div>' +
                '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;">' +
                  '<div><div style="font-weight:700;color:var(--emerald);margin-bottom:4px;">Highest positive fast scores</div><table><thead><tr><th>#</th><th>Gene</th><th>Logit Δ</th></tr></thead><tbody>' + upRows + '</tbody></table></div>' +
                  '<div><div style="font-weight:700;color:var(--rose);margin-bottom:4px;">Lowest negative fast scores</div><table><thead><tr><th>#</th><th>Gene</th><th>Logit Δ</th></tr></thead><tbody>' + downRows + '</tbody></table></div>' +
                '</div>';
            }

            function renderFullTab() {
              if (!fullDetail) return '<div class="muted" style="padding:10px;">No saved Tier 2 Full Decoder receipt for this condition.</div>';
              const upRows = fullUp.map(function (g, i) { const v = Number(g.predicted_lfc ?? g.lfc ?? 0); return '<tr><td class="mono">' + (i + 1) + '</td><td><strong>' + esc(g.gene) + '</strong></td><td class="mono" style="color:var(--emerald);">+' + v.toFixed(3) + '</td></tr>'; }).join("");
              const downRows = fullDown.map(function (g, i) { const v = Number(g.predicted_lfc ?? g.lfc ?? 0); return '<tr><td class="mono">' + (i + 1) + '</td><td><strong>' + esc(g.gene) + '</strong></td><td class="mono" style="color:var(--rose);">' + v.toFixed(3) + '</td></tr>'; }).join("");
              return '<div class="mono muted" style="font-size:0.74rem;margin-bottom:8px;">Units: ' + esc(fullUnits) + ' · baseline_id=' + esc(fullBaseId || "default") + ' · model=' + esc(fullModelId || "google/cellgemma-e4b") + ' · decoder=' + esc(fullDetail.decoder_id || fullDetail.dataset || "tahoe") + '</div>' +
                '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:12px;">' +
                  '<div><div style="font-weight:700;color:var(--emerald);margin-bottom:4px;">Largest predicted increases vs control</div><table><thead><tr><th>#</th><th>Gene</th><th>log1p Δ</th></tr></thead><tbody>' + upRows + '</tbody></table></div>' +
                  '<div><div style="font-weight:700;color:var(--rose);margin-bottom:4px;">Largest predicted decreases vs control</div><table><thead><tr><th>#</th><th>Gene</th><th>log1p Δ</th></tr></thead><tbody>' + downRows + '</tbody></table></div>' +
                '</div>';
            }

            function renderOverlapTab() {
              if (!pair || !fullDetail || !digestMatch) {
                return '<div class="muted" style="padding:10px;">To compare rankings we need both receipts at the same dose with the same verified baseline digest. Each available receipt can be inspected separately.</div>';
              }
              return '<div style="display:grid;gap:10px;font-size:0.84rem;">' +
                '<div style="padding:10px 12px;border-radius:8px;background:rgba(15,23,42,0.75);border:1px solid rgba(56,189,248,0.30);">' +
                  '<strong>Computed Top-20 Signed Overlap (Live from Saved Receipts):</strong> ' +
                  '<span class="mono" style="color:var(--cyan);">' + sharedUp.length + '/' + upSlots + ' UP + ' + sharedDown.length + '/' + downSlots + ' DOWN = ' + totalShared + '/' + overlapDenom + ' (' + overlapPct + '%)</span>' +
                '</div>' +
                '<div><strong>Shared Upregulated Genes (' + sharedUp.length + '):</strong> ' + (sharedUp.length ? sharedUp.map(function (g) { return '<span class="badge badge-consensus" style="margin:2px;">' + esc(g) + '</span>'; }).join(" ") : '<span class="muted">None in Top 20</span>') + '</div>' +
                '<div><strong>Shared Downregulated Genes (' + sharedDown.length + '):</strong> ' + (sharedDown.length ? sharedDown.map(function (g) { return '<span class="badge" style="margin:2px;border-color:rgba(244,63,94,0.5);color:var(--rose);">' + esc(g) + '</span>'; }).join(" ") : '<span class="muted">None in Top 20</span>') + '</div>' +
                '<div class="mono muted" style="font-size:0.74rem;">Speedrun units: ' + esc(fastUnits) + '<br/>Full units: ' + esc(fullUnits) + '<br/>Baseline match: fast=' + esc(fastBaseId || "unrecorded") + ' vs full=' + esc(fullBaseId || "default") + (fastBaseSha ? (' · baseline_sha256=' + esc(fastBaseSha)) : '') + (fastModelSha ? (' · model_sha=' + esc(fastModelSha)) : '') + '</div>' +
              '</div>';
            }

            const screenApiUrl = fastRec ? "/api/screens/" + encodeURIComponent(fastRec.exp_key) : "/api/screens?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drug);
            const fullAtlasUrl = fullMeta ? ("/atlas?task=" + encodeURIComponent(fullMeta.id)) : null;
            const fullApiUrl = fullMeta ? ("/api/atlas/" + encodeURIComponent(fullMeta.id)) : null;

            box.innerHTML =
              '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">' +
                '<div>' +
                  '<span class="badge badge-consensus">READ-ONLY RECEIPT REPLAY · 0 GPU · 0 LEASES · 0 COVERAGE CHANGE</span> ' + matchBadge +
                  '<h3 style="margin:6px 0 0;font-size:1.05rem;">Replay: ' + esc(cell) + ' / ' + esc(drug) + ' / ' + esc(doseLabel) + '</h3>' +
                '</div>' +
                '<button type="button" class="btn btn-sm" id="btn-close-replay">Close Replay &times;</button>' +
              '</div>' +
              '<div id="replay-tabs" style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:10px;">' +
                '<button type="button" class="btn btn-sm map-tab-active" data-rtab="overlap">Top-20 Signed Overlap (' + totalShared + '/' + (overlapDenom || 40) + ')</button>' +
                '<button type="button" class="btn btn-sm" data-rtab="fast">Tier 1 Speedrun (' + fastUp.length + '↑ / ' + fastDown.length + '↓)</button>' +
                '<button type="button" class="btn btn-sm" data-rtab="full">Tier 2 Full Decoder (' + fullUp.length + '↑ / ' + fullDown.length + '↓)</button>' +
              '</div>' +
              '<div id="replay-tab-body">' + renderOverlapTab() + '</div>' +
              '<div style="display:flex;gap:8px;flex-wrap:wrap;margin-top:12px;padding-top:10px;border-top:1px solid rgba(148,163,184,0.18);font-size:0.78rem;">' +
                (fullAtlasUrl ? '<a class="btn btn-sm btn-primary" href="' + fullAtlasUrl + '">Open Full Atlas Receipt &rarr;</a>' : '') +
                (fullApiUrl ? '<a class="btn btn-sm" href="' + fullApiUrl + '" target="_blank" rel="noopener">Full JSON Receipt &#8599;</a>' : '') +
                '<a class="btn btn-sm" href="' + screenApiUrl + '" target="_blank" rel="noopener">Speedrun JSON Receipt &#8599;</a>' +
              '</div>';

            el("btn-close-replay").addEventListener("click", function () { box.style.display = "none"; });
            document.querySelectorAll("#replay-tabs button").forEach(function (b) {
              b.addEventListener("click", function () {
                document.querySelectorAll("#replay-tabs button").forEach(function (x) { x.classList.toggle("map-tab-active", x === b); });
                const tab = b.getAttribute("data-rtab");
                el("replay-tab-body").innerHTML = tab === "fast" ? renderFastTab() : (tab === "full" ? renderFullTab() : renderOverlapTab());
              });
            });
          }).catch(function () {
            if (ticket === replayRequest) box.textContent = "Could not retrieve this receipt. Reopen replay to try again.";
          });
        }

        let activeExtCol = "offpatent";
        let extPage = 1;
        const EXT_PAGE_LIMIT = 50;

        function renderExternalTable() {
          const q = (el("ext-search").value || "").trim().toLowerCase();
          const oodBox = el("ext-ood-caution");
          if (oodBox) {
            if (activeExtCol === "longcovid") {
              oodBox.style.display = "block";
              oodBox.innerHTML =
                '<strong>Primary-Cell Out-of-Distribution (OOD) Caution:</strong> These external CC BY 4.0 Long-COVID scores target primary non-cancerous immune cells (monocytes, macrophages, cDCs). Independent lab benchmarking (<a href="/findings">Gamow Labs IMR-90, n = 2,124</a>) showed CellGemma does not reliably generalize to non-cancerous primary cells (Spearman <code>0.14</code>, family AUROC <code>0.52</code>). Treat strictly as exploratory external hypotheses; check real FDA clinical safety on <a href="/results">All Results (OrganTox-NAM, MIT)</a>.';
            } else if (activeExtCol === "subtypes" || activeExtCol === "dimensions") {
              oodBox.style.display = "block";
              oodBox.innerHTML =
                '<strong>Safety Column Note:</strong> The external <code>healthy_organ_safety</code> / stress columns come from in-silico primary-cell model probes, which remain unvalidated OOD (<a href="/findings">Gamow Labs IMR-90 audit</a>). For real clinical toxicity flags (FDA boxed warnings, ChEMBL withdrawals, DILIrank/DICTrank), cross-check drugs on <a href="/results">All Results (OrganTox-NAM, MIT)</a>.';
            } else {
              oodBox.style.display = "none";
              oodBox.innerHTML = "";
            }
          }
          if (activeExtCol === "offpatent") {
            el("ext-program").style.display = "inline-block";
            if (!extData || !Array.isArray(extData.screened_offpatent_library)) return;
            const prog = el("ext-program").value || "all";
            let rows = extData.screened_offpatent_library;
            if (q) {
              rows = rows.filter(function (r) {
                return String(r.drug || "").toLowerCase().includes(q) || String(r.best_program || "").toLowerCase().includes(q);
              });
            }
            rows = rows.slice().sort(function (a, b) {
              const va = prog === "all" ? (a.best_score ?? -999) : ((a.scores && a.scores[prog]) ?? -999);
              const vb = prog === "all" ? (b.best_score ?? -999) : ((b.scores && b.scores[prog]) ?? -999);
              return vb - va;
            });
            const totalPages = Math.max(1, Math.ceil(rows.length / EXT_PAGE_LIMIT));
            if (extPage > totalPages) extPage = totalPages;
            const start = (extPage - 1) * EXT_PAGE_LIMIT;
            const slice = rows.slice(start, start + EXT_PAGE_LIMIT);
            el("ext-pager-info").textContent = "Off-Patent 12-Cancer · Page " + extPage + "/" + totalPages + " (" + rows.length + " rows)";
            el("ext-api-link").href = "/assets/data/external_memeticist_v1.json";
            el("ext-prev-btn").disabled = extPage <= 1;
            el("ext-next-btn").disabled = extPage >= totalPages;
            el("ext-table-thead").innerHTML = "<tr><th>#</th><th>Compound</th><th>Program</th><th>External Score</th><th>Top Programs</th><th>Promote</th></tr>";
            el("ext-table-tbody").innerHTML = slice.map(function (r, i) {
              const scoreVal = prog === "all" ? r.best_score : (r.scores && r.scores[prog]);
              const topProgs = Object.entries(r.scores || {}).sort(function (a, b) { return b[1] - a[1]; }).slice(0, 3)
                .map(function (kv) { return kv[0] + ": " + (kv[1] > 0 ? "+" : "") + kv[1]; }).join(" · ");
              return '<tr>' +
                '<td class="mono">' + (start + i + 1) + '</td>' +
                '<td><strong>' + esc(r.drug) + '</strong></td>' +
                '<td class="mono" style="font-size:0.78rem;color:var(--cyan);">' + esc(prog === "all" ? (r.best_program || "—") : prog) + '</td>' +
                '<td class="mono"><strong>' + (scoreVal != null ? ((scoreVal > 0 ? "+" : "") + scoreVal) : "—") + '</strong></td>' +
                '<td class="mono muted" style="font-size:0.74rem;">' + esc(topProgs) + '</td>' +
                '<td><a class="btn btn-sm btn-primary" href="/run?q=' + encodeURIComponent(r.drug) + '&dataset=tahoe&cell=PANC-1">Promote &rarr;</a></td>' +
              '</tr>';
            }).join("");
            return;
          }

          el("ext-program").style.display = "none";
          const apiUrl = "/api/external/memeticist?collection=" + encodeURIComponent(activeExtCol) + "&page=" + extPage + "&limit=" + EXT_PAGE_LIMIT + (q ? ("&q=" + encodeURIComponent(q)) : "");
          el("ext-api-link").href = apiUrl;
          el("ext-table-tbody").innerHTML = '<tr><td colspan="6" class="muted mono" style="text-align:center;">Loading page ' + extPage + '...</td></tr>';
          fetch(apiUrl).then(function (r) { return r.json(); }).then(function (res) {
            if (!res || !res.ok) return;
            el("ext-pager-info").textContent = res.title + " (" + res.source_file + ") · Page " + res.page + "/" + res.total_pages + " · " + res.total_rows + " total cohort rows";
            el("ext-prev-btn").disabled = !res.has_prev;
            el("ext-next-btn").disabled = !res.has_next;
            const rows = res.rows || [];
            if (activeExtCol === "finalists") {
              el("ext-table-thead").innerHTML = "<tr><th>Row</th><th>Cancer Cohort</th><th>Cohort Members (Cell Lines)</th><th>Drug (Rank)</th><th>Positive Count</th><th>Verified Score</th></tr>";
              el("ext-table-tbody").innerHTML = rows.map(function (r) {
                return '<tr>' +
                  '<td class="mono">' + esc(r.source_row) + '</td>' +
                  '<td><strong>' + esc(r.cancer_name || r.cancer_id) + '</strong> <span class="mono muted" style="font-size:0.72rem;">(' + esc(r.cohort || "") + ')</span></td>' +
                  '<td class="mono" style="font-size:0.75rem;">' + esc(r.cell_lines || "—") + '</td>' +
                  '<td><strong>' + esc(r.generic_name) + '</strong> <span class="mono muted">#' + esc(r.rank) + '</span></td>' +
                  '<td class="mono" style="color:var(--emerald);font-weight:700;">' + esc(r.cells_positive || "—") + '</td>' +
                  '<td class="mono">' + esc(r.verified_score ?? "—") + '</td>' +
                '</tr>';
              }).join("");
            } else if (activeExtCol === "cell_lines_36") {
              el("ext-table-thead").innerHTML = "<tr><th>Row</th><th>Cell Line</th><th>DepMap ID</th><th>Cancer Cohort</th><th>Cohort</th><th>Top Off-Patent Generics</th></tr>";
              el("ext-table-tbody").innerHTML = rows.map(function (r) {
                return '<tr>' +
                  '<td class="mono">' + esc(r.source_row) + '</td>' +
                  '<td><strong>' + esc(r.cell_line) + '</strong></td>' +
                  '<td class="mono" style="color:var(--cyan);">' + esc(r.depmap_model_id) + '</td>' +
                  '<td>' + esc(r.cancer_name || r.cancer_id) + '</td>' +
                  '<td class="mono">' + esc(r.cohort || "—") + '</td>' +
                  '<td class="muted" style="font-size:0.76rem;">' + esc(r.top_offpatent_generics_in_cell || "—") + '</td>' +
                '</tr>';
              }).join("");
            } else if (activeExtCol === "subtypes") {
              el("ext-table-thead").innerHTML = "<tr><th>Row</th><th>Subtype / Disease</th><th>Lineage</th><th>Drug (Rank)</th><th>DepMap Cohort Lines</th><th>Score / Pos</th></tr>";
              el("ext-table-tbody").innerHTML = rows.map(function (r) {
                return '<tr>' +
                  '<td class="mono">' + esc(r.source_row) + '</td>' +
                  '<td><strong>' + esc(r.subtype_name || r.primary_disease) + '</strong></td>' +
                  '<td class="mono muted" style="font-size:0.75rem;">' + esc(r.lineage || "—") + '</td>' +
                  '<td><strong>' + esc(r.generic_name || r.drug_name || "—") + '</strong>' + (r.rank != null ? (' <span class="mono muted">#' + esc(r.rank) + '</span>') : '') + '</td>' +
                  '<td class="mono muted" style="font-size:0.74rem;">' + esc(r.depmap_cell_lines || "—") + '</td>' +
                  '<td class="mono">' + esc(r.verified_score ?? r.mean_score ?? r.score ?? "—") + (r.cells_positive ? (' (' + esc(r.cells_positive) + ')') : '') + '</td>' +
                '</tr>';
              }).join("");
            } else if (activeExtCol === "dimensions") {
              el("ext-table-thead").innerHTML = "<tr><th>Row</th><th>Dimension</th><th>Category</th><th>Drug (Rank)</th><th>MOA</th><th>Score</th></tr>";
              el("ext-table-tbody").innerHTML = rows.map(function (r) {
                return '<tr>' +
                  '<td class="mono">' + esc(r.source_row) + '</td>' +
                  '<td><strong>' + esc(r.dimension_title || r.dimension_id) + '</strong></td>' +
                  '<td class="mono muted" style="font-size:0.75rem;">' + esc(r.category || "—") + '</td>' +
                  '<td><strong>' + esc(r.drug_name || r.generic_name || "—") + '</strong> <span class="mono muted">#' + esc(r.rank ?? "") + '</span></td>' +
                  '<td class="muted" style="font-size:0.76rem;">' + esc(r.moa || "—") + '</td>' +
                  '<td class="mono">' + esc(r.verified_score ?? r.score ?? r.mean_score ?? "—") + '</td>' +
                '</tr>';
              }).join("");
            } else {
              el("ext-table-thead").innerHTML = "<tr><th>Row</th><th>Endotype</th><th>Primary Cell Types</th><th>Drug (Rank)</th><th>MOA</th><th>Score</th></tr>";
              el("ext-table-tbody").innerHTML = rows.map(function (r) {
                return '<tr>' +
                  '<td class="mono">' + esc(r.source_row) + '</td>' +
                  '<td><strong>' + esc(r.endotype_name || r.endotype_id) + '</strong></td>' +
                  '<td class="mono muted" style="font-size:0.74rem;">' + esc(r.primary_cell_types || "—") + '</td>' +
                  '<td><strong>' + esc(r.generic_name || r.drug_name || "—") + '</strong> <span class="mono muted">#' + esc(r.rank ?? "") + '</span></td>' +
                  '<td class="muted" style="font-size:0.76rem;">' + esc(r.moa || "—") + '</td>' +
                  '<td class="mono">' + esc(r.verified_score ?? r.score ?? r.mean_score ?? "—") + '</td>' +
                '</tr>';
              }).join("");
            }
          });
        }

        async function getJson(url) {
          const response = await fetch(url);
          if (!response.ok) throw new Error("HTTP " + response.status);
          return response.json();
        }

        async function panelRows(tier) {
          const rows = [];
          let cursor = "";
          do {
            const page = await getJson("/api/map/panel?tier=" + tier + "&after=" + encodeURIComponent(cursor));
            if (!Array.isArray(page.rows)) throw new Error("Missing panel rows");
            rows.push(...page.rows);
            const next = page.next_cursor || "";
            if (next && next === cursor) throw new Error("Repeated cursor");
            cursor = next;
          } while (cursor);
          const date = tier === "fast" ? "created_at" : "consensus_at";
          return rows.sort(function (a,b) { return String(b[date] || "").localeCompare(String(a[date] || "")); });
        }

        function refreshLiveState() {
          if (refreshing) return Promise.resolve();
          refreshing = true;
          return Promise.all([
            panelRows("full"), panelRows("fast"),
            getJson("/api/blocks").catch(function () { return {}; }),
            wetlabReady ? Promise.resolve(null) : getJson("/assets/data/wetlab_profiles.json"),
          ]).then(function (res) {
            if (res[3]) {
              if (!Array.isArray(res[3].profiles)) throw new Error("Missing experimental profiles");
              wetlabProfiles = res[3].profiles;
              wetlabReady = true;
            }
            atlasTasks = res[0];
            screenEntries = res[1];
            blockSummary = res[2].summary;
            coverageReady = true;
            const pb = res[2].pdac_breadth_001;
            if (pb && el("pdac-breadth-headline")) {
              const sc = Number(pb.screened_unique || 0);
              const tot = Number(pb.eligible_total || 1344);
              const pct = tot > 0 ? ((100 * sc) / tot).toFixed(1) : "0.0";
              el("pdac-breadth-headline").textContent = sc + " / " + tot.toLocaleString() + " unique conditions screened (" + pct + "%) · 0.5 uM Tahoe v2";
              el("pdac-breadth-fill").style.width = pct + "%";
              const bl = pb.by_line || {};
              const p1 = bl["ACH-000164"] || { screened: 0, eligible: 448 };
              const m2 = bl["ACH-000601"] || { screened: 0, eligible: 448 };
              const a1 = bl["ACH-000222"] || { screened: 0, eligible: 448 };
              el("pdac-breadth-lines").textContent =
                "PANC-1 (#3): " + p1.screened + "/" + p1.eligible +
                " · MIA PaCa-2 (#4): " + m2.screened + "/" + m2.eligible +
                " · AsPC-1 (#5): " + a1.screened + "/" + a1.eligible +
                " · Queued chunks: " + (pb.queued_chunks || 0);
            }
            const a549b = res[2].a549_breadth_002;
            if (a549b && el("a549-breadth-headline")) {
              const sc2 = Number(a549b.screened_unique || 0);
              const tot2 = Number(a549b.eligible_total || 448);
              const pct2 = tot2 > 0 ? ((100 * sc2) / tot2).toFixed(1) : "0.0";
              el("a549-breadth-headline").textContent = sc2 + " / " + tot2 + " unique conditions screened (" + pct2 + "%) · 0.05 uM";
              el("a549-breadth-fill").style.width = pct2 + "%";
              el("a549-breadth-meta").textContent = "A549 (#6): " + sc2 + "/" + tot2 + " · Queued chunks: " + (a549b.queued_chunks || 0) + " · tahoe-default-a549-v1";
            }
            lastUpdatedIso = new Date().toISOString().slice(11, 19) + " UTC";
            renderCampaign();
            el("map-refresh-status").textContent = "";
          }).catch(function () {
            el("map-refresh-status").textContent = lastUpdatedIso
              ? "Refresh failed. Showing the snapshot from " + lastUpdatedIso + "."
              : "Coverage is unavailable. Refresh the page to try again.";
          }).finally(function () { refreshing = false; });
        }

        document.querySelectorAll("#map-tier-tabs button").forEach(function (btn) {
          const tierKey = btn.getAttribute("data-tier") || "full";
          function explainTier() {
            const g = TIER_GUIDES[tierKey];
            if (g) showMapExplain("map-cell-explainer", "tier:" + tierKey, g.title, g.what, g.action);
          }
          btn.addEventListener("mouseenter", explainTier);
          btn.addEventListener("focus", explainTier);
          btn.addEventListener("click", function () {
            explainTier();
            activeTier = tierKey;
            document.querySelectorAll("#map-tier-tabs button").forEach(function (b) { b.classList.toggle("map-tab-active", b === btn); });
            renderCampaign();
          });
        });

        ["btn-show-all-lines", "btn-board-coop", "btn-board-ext"].forEach(function (btnId) {
          const b = el(btnId);
          const g = SUBPANEL_GUIDES[btnId];
          if (b && g) {
            const fn = function () { showMapExplain("map-tile-explainer", "sub:" + btnId, g.title, g.what, g.action); };
            b.addEventListener("mouseenter", fn);
            b.addEventListener("focus", fn);
          }
        });

        const breadthBox = el("pdac-breadth-banner");
        if (breadthBox) {
          const fnBreadth = function () {
            showMapExplain(
              "map-cell-explainer",
              "breadth",
              "Large 448-Medicine Breadth Campaigns (PDAC & A549)",
              "These two progress bars track our much bigger 448-medicine quick scans across all 3 pancreatic cancer lines (1,344 total tests) and A549 lung cancer (448 tests), kept separate from the 100-box core board above.",
              "Browse all 5,642+ finished Speedruns anytime on All Results (/results)."
            );
          };
          breadthBox.addEventListener("mouseenter", fnBreadth);
        }

        el("btn-show-all-lines").addEventListener("click", function () {
          selectedLine = selectedLine === "ALL" ? "A549" : "ALL";
          el("btn-show-all-lines").textContent = selectedLine === "ALL" ? "Zoom Back to A549" : "Show All 5 Lines";
          renderCampaign();
        });

        el("btn-board-coop").addEventListener("click", function () {
          activeBoard = "coop";
          el("btn-board-coop").classList.add("map-tab-active");
          el("btn-board-ext").classList.remove("map-tab-active");
          el("board-coop-wrap").style.display = "block";
          el("board-external-wrap").style.display = "none";
        });
        el("btn-board-ext").addEventListener("click", function () {
          activeBoard = "ext";
          el("btn-board-ext").classList.add("map-tab-active");
          el("btn-board-coop").classList.remove("map-tab-active");
          el("board-coop-wrap").style.display = "none";
          el("board-external-wrap").style.display = "block";
        });

        el("map-handle-filter").addEventListener("input", function () {
          myHandle = el("map-handle-filter").value || "";
          renderCampaign();
        });
        el("ext-search").addEventListener("input", function () { extPage = 1; renderExternalTable(); });
        el("ext-program").addEventListener("change", function () { extPage = 1; renderExternalTable(); });
        document.querySelectorAll("#ext-collection-tabs button").forEach(function (btn) {
          const colKey = btn.getAttribute("data-col") || "offpatent";
          function explainExtCol() {
            const g = SUBPANEL_GUIDES["ext-" + colKey];
            if (g) showMapExplain("map-tile-explainer", "ext:" + colKey, g.title, g.what, g.action);
          }
          btn.addEventListener("mouseenter", explainExtCol);
          btn.addEventListener("focus", explainExtCol);
          btn.addEventListener("click", function () {
            explainExtCol();
            activeExtCol = colKey;
            extPage = 1;
            document.querySelectorAll("#ext-collection-tabs button").forEach(function (b) { b.classList.toggle("map-tab-active", b === btn); });
            renderExternalTable();
          });
        });
        el("ext-prev-btn").addEventListener("click", function () { if (extPage > 1) { extPage--; renderExternalTable(); } });
        el("ext-next-btn").addEventListener("click", function () { extPage++; renderExternalTable(); });

        let batchMode = "logit-screen";
        let batchDur = "10m";
        let batchOs = (typeof navigator !== "undefined" && /Mac|Linux|X11/i.test(navigator.userAgent || "") && !/Win/i.test(navigator.userAgent || "")) ? "unix" : "windows";
        const SITE_ORIGIN = (typeof location !== "undefined" && location.origin && location.origin.indexOf("http") === 0)
          ? location.origin
          : "https://virtualcellathome.advancedsuperintelligence.workers.dev";

        function renderBatchCommand() {
          const handleRaw = (el("batch-handle-input") && el("batch-handle-input").value) || "";
          const cleanHandle = handleRaw.replace(/[^a-zA-Z0-9._-]/g, "").trim();
          let cmd = "";
          let noteHtml = "";
          if (batchOs === "windows") {
            const hFlag = cleanHandle ? (" -Handle " + cleanHandle) : "";
            const dFlag = batchMode === "full" ? "" : (" -Duration " + batchDur);
            cmd = 'powershell -NoProfile -ExecutionPolicy Bypass -Command "& ([scriptblock]::Create((irm ' + SITE_ORIGIN + '/install.ps1)))' + hFlag + ' -Mode ' + batchMode + dFlag + ' -BatchSize 4"';
            noteHtml = 'Works from <strong>any</strong> Windows Command Prompt or PowerShell folder (even <code>C:\\Windows\\System32</code>): downloads VirtualCellAtHome to <code>%USERPROFILE%\\virtualcellathome</code>, checks your GPU, prepares Python 3.12 + CUDA PyTorch, and starts your run. <a href="/install.ps1" target="_blank" rel="noopener">Inspect install.ps1 &#8599;</a>';
          } else if (batchOs === "unix") {
            const hFlag = cleanHandle ? (" --handle " + cleanHandle) : "";
            const dFlag = batchMode === "full" ? "" : (" --duration " + batchDur);
            cmd = "curl -fsSL " + SITE_ORIGIN + "/install.sh | bash -s --" + hFlag + " --mode " + batchMode + dFlag + " --batch-size 4";
            noteHtml = 'Works from <strong>any</strong> macOS or Linux terminal folder: clones into <code>~/virtualcellathome</code>, detects NVIDIA CUDA or Apple Silicon MLX, sets up <code>.venv</code>, and starts your run. <a href="/install.sh" target="_blank" rel="noopener">Inspect install.sh &#8599;</a>';
          } else {
            const hVal = cleanHandle || "your-handle";
            cmd = batchMode === "full"
              ? "cd virtualcellathome && python client/virtualcell_worker.py --handle " + hVal + " --mode full --batch-size 4"
              : "cd virtualcellathome && python client/virtualcell_worker.py --handle " + hVal + " --mode logit-screen --duration " + batchDur + " --batch-size 4";
            noteHtml = 'Already cloned and installed dependencies? Run this from the parent folder of <code>virtualcellathome</code> (or omit <code>cd virtualcellathome &amp;&amp;</code> if you are already inside it).';
          }
          el("batch-cmd-pre").innerHTML = "<code>" + esc(cmd) + "</code>";
          if (el("batch-cmd-note")) el("batch-cmd-note").innerHTML = noteHtml;
          document.querySelectorAll("#batch-os-btns button").forEach(function (b) {
            b.classList.toggle("map-tab-active", b.getAttribute("data-os") === batchOs);
          });
        }

        const BATCH_PRESET_GUIDES = {
          "logit-screen:10m": {
            title: "Speedrun · 10 Minutes (1 Block ≈ 250 Medicines)",
            what: "Runs one quick 2-step AI scan block on the next unfinished set of medicines (~1–2 seconds per medicine on an RTX 4090) and stops automatically after 10 minutes.",
            action: "Great first test! Select to generate a 1-paste command that earns +15 points and publishes right onto the map."
          },
          "logit-screen:1h": {
            title: "Speedrun · 1 Hour (Up to 8 Blocks ≈ 2,000 Medicines)",
            what: "Automatically claims and finishes disjoint fast-scan blocks back-to-back for 1 hour without duplicating anyone else\u2019s work.",
            action: "Select to run a 1-hour Speedrun session and upload compact ~800-byte receipts per medicine."
          },
          "logit-screen:overnight": {
            title: "Speedrun · Overnight (Continuous Fast Screening)",
            what: "Uses idle overnight GPU hours to sweep through the remaining unmapped drug blocks while you sleep; press Ctrl+C once anytime to finish and upload cleanly.",
            action: "Select if you want to leave a 16+ GB gaming PC crunching through the map overnight."
          },
          "full:1h": {
            title: "Full 8,192-Token Verification (Deep Gene-by-Gene Checkup)",
            what: "Runs the full slow CellGemma model (~70 seconds per drug on an RTX 4090) on the highest-priority unfinished drugs in the shared Frontier Queue (+25 points per published run).",
            action: "Select to generate deep gene-by-gene profiles that populate /atlas and Cell Studio."
          }
        };

        document.querySelectorAll("#batch-preset-btns button").forEach(function (btn) {
          const mKey = btn.getAttribute("data-mode") || "logit-screen";
          const dKey = btn.getAttribute("data-dur") || "10m";
          function explainPreset() {
            const g = BATCH_PRESET_GUIDES[mKey + ":" + dKey];
            if (g) showMapExplain("batch-preset-explainer", "preset:" + mKey + ":" + dKey, g.title, g.what, g.action);
          }
          btn.addEventListener("mouseenter", explainPreset);
          btn.addEventListener("focus", explainPreset);
          btn.addEventListener("click", function () {
            explainPreset();
            document.querySelectorAll("#batch-preset-btns button").forEach(function (b) { b.classList.toggle("map-tab-active", b === btn); });
            batchMode = mKey;
            batchDur = dKey;
            renderBatchCommand();
          });
        });

        document.querySelectorAll("#batch-os-btns button").forEach(function (btn) {
          btn.addEventListener("click", function () {
            batchOs = btn.getAttribute("data-os") || "windows";
            renderBatchCommand();
          });
        });

        if (el("batch-handle-input")) {
          el("batch-handle-input").addEventListener("input", renderBatchCommand);
        }
        renderBatchCommand();

        el("btn-copy-batch-cmd").addEventListener("click", function () {
          const text = el("batch-cmd-pre").textContent.trim();
          navigator.clipboard && navigator.clipboard.writeText(text);
          el("btn-copy-batch-cmd").textContent = "Copied!";
          setTimeout(function () { el("btn-copy-batch-cmd").textContent = "Copy 1-Paste GPU Command"; }, 1500);
        });

        // Initial load (static wetlab + external once, live APIs refreshed every 8s when Watch is checked)
        Promise.all([
          fetch("/assets/data/external_memeticist_v1.json").then(function (r) { return r.ok ? r.json() : null; }),
          refreshLiveState(),
        ]).then(function (res) {
          extData = res[0];
          if (extData && Array.isArray(extData.cancer_programs)) {
            const sel = el("ext-program");
            extData.cancer_programs.forEach(function (p) {
              const opt = document.createElement("option");
              opt.value = p;
              opt.textContent = "Sort by " + p;
              sel.appendChild(opt);
            });
          }
          renderCampaign();
          renderExternalTable();
          fetch("/assets/data/vit_seeds_001_v1.json").then(function (r) { return r.ok ? r.json() : null; }).then(function (vd) {
            if (!vd || !Array.isArray(vd.seed_matched_ifn) || !el("vit-seeds-tbody")) return;
            const rangesByArm = {};
            (vd.metric_ranges || []).forEach(function (m) {
              if (!rangesByArm[m.arm]) rangesByArm[m.arm] = {};
              rangesByArm[m.arm][m.metric] = m;
            });
            el("vit-seeds-tbody").innerHTML = vd.seed_matched_ifn.map(function (row, idx) {
              return '<tr style="cursor:pointer;" data-vit-idx="' + idx + '">' +
                '<td><strong>' + esc(row.arm) + '</strong></td>' +
                '<td class="mono" style="color:var(--emerald);">5/5 seeds</td>' +
                '<td class="mono" style="color:var(--amber);">Lower ' + esc(row.lower) + '/5 · Higher ' + esc(row.higher) + '/5</td>' +
                '<td class="mono">' + esc(row["42"]) + '</td>' +
                '<td><button type="button" class="btn btn-sm">Reveal 5 Seeds</button></td>' +
              '</tr>';
            }).join("");
            document.querySelectorAll("#vit-seeds-tbody tr[data-vit-idx]").forEach(function (tr) {
              tr.addEventListener("click", function () {
                const row = vd.seed_matched_ifn[Number(tr.getAttribute("data-vit-idx"))];
                const armR = rangesByArm[row.arm] || {};
                const ifnM = armR.ifn_jak_lfc;
                const trmM = armR.delta_trm_score;
                const det = el("vit-seeds-detail");
                det.style.display = "block";
                det.innerHTML =
                  '<strong>' + esc(row.arm) + ' vs ' + esc(row.reference) + ' — All 5 Seed-Matched Paired Differences (IFN/JAK):</strong><br/>' +
                  'seed 42: <strong>' + esc(row["42"]) + '</strong> · seed 101: <strong>' + esc(row["101"]) + '</strong> · seed 202: <strong>' + esc(row["202"]) + '</strong> · seed 303: <strong>' + esc(row["303"]) + '</strong> · seed 404: <strong>' + esc(row["404"]) + '</strong><br/>' +
                  'Directional consistency: Lower <strong>' + esc(row.lower) + '/5</strong>, Equal ' + esc(row.equal) + '/5, Higher <strong>' + esc(row.higher) + '/5</strong> (run completion: 5/5)<br/>' +
                  (ifnM ? ('Published IFN/JAK mean=' + Number(ifnM.mean).toFixed(4) + ' (SD=' + Number(ifnM.sample_sd).toFixed(4) + ', raw min=' + esc(ifnM.minimum) + ' > 0)') : '') +
                  (trmM ? (' · delta_trm_score mean=' + Number(trmM.mean).toFixed(4) + ' (SD=' + Number(trmM.sample_sd).toFixed(4) + ')') : '');
              });
            });
          });
          const replayParam = new URLSearchParams(window.location.search).get("replay");
          if (replayParam && coverageReady) {
            const parts = replayParam.split("|");
            if (parts.length >= 2) {
              const rCell = parts[0].trim();
              const rDrug = parts[1].trim();
              const idx = buildIndex();
              const rk = normName(rDrug) + "|" + rCell.toUpperCase();
              selectedLine = rCell;
              selectedTileKey = rk;
              renderCampaign();
              const ln = CAMPAIGN_LINES.find(function (l) { return l.cell.toUpperCase() === rCell.toUpperCase(); });
              renderConditionDrawer(rk, rDrug, rCell, ln ? ln.dataset : "tahoe", idx);
              openReplayDrawer(rCell, rDrug, idx.fastByKey.get(rk) || [], idx.fullByKey.get(rk) || []);
            }
          }
        });

        setInterval(function () {
          if (el("map-watch-toggle") && el("map-watch-toggle").checked) {
            refreshLiveState();
          }
        }, 8000);
      })();
    </script>
  `;
}
