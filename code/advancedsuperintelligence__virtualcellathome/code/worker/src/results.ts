/**
 * VirtualCellAtHome — Unified Massive Results Explorer (`/results`)
 * Search, filter, group, and drill down across EVERY piece of evidence on the platform
 * organized in plain English by certainty level:
 *   1. Real Lab Data         (Highest Certainty — 2,679 real wet-lab perturbations)
 *   2. Deep AI Checkup       (High AI Detail    — Full 8,192-token gene-by-gene runs)
 *   3. Quick AI Speedrun     (Fast AI Scan      — All 5,642+ live 2-step logit screens)
 *   4. Community Speedrun    (External AI Scan  — 2,440 @TheMemeticist CC BY 4.0 leads)
 * Cross-joined live with 2,120 FDA clinical safety profiles (OrganTox-NAM, MIT).
 * Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (VCAH data)
 */

export function renderResultsContent(): string {
  return `
    <style>
      .res-certainty-grid {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(min(100%, 200px), 1fr));
        gap: 10px;
        margin: 12px 0 16px;
      }
      .res-tier-btn {
        text-align: left;
        background: var(--surface-1);
        border: 1px solid var(--border-strong);
        border-radius: 12px;
        padding: 12px 14px;
        color: var(--text);
        cursor: pointer;
        transition: border-color 0.14s ease, transform 0.12s ease, box-shadow 0.14s ease, background 0.14s ease;
        display: flex;
        flex-direction: column;
        gap: 4px;
      }
      .res-tier-btn:hover {
        border-color: var(--cyan);
        transform: translateY(-1px);
      }
      .res-tier-btn.res-tier-active {
        border-color: var(--cyan);
        background: var(--surface-2);
        box-shadow: 0 0 0 2px rgba(2, 132, 199, 0.22);
      }
      .res-tier-num {
        font-family: var(--font-mono);
        font-size: 1.35rem;
        font-weight: 700;
        line-height: 1.15;
      }
      .res-tier-title {
        font-size: 0.86rem;
        font-weight: 650;
        color: var(--text);
      }
      .res-tier-sub {
        font-size: 0.74rem;
        color: var(--muted);
        line-height: 1.35;
      }
      .res-preset-row {
        display: flex;
        flex-wrap: wrap;
        gap: 6px;
        align-items: center;
        margin: 10px 0 12px;
      }
      .res-chip {
        padding: 5px 10px;
        border-radius: 999px;
        font-size: 0.76rem;
        font-weight: 550;
        background: var(--surface-2);
        border: 1px solid var(--border-strong);
        color: var(--text-2);
        cursor: pointer;
        transition: all 0.12s ease;
      }
      .res-chip:hover {
        border-color: var(--cyan);
        color: var(--cyan);
      }
      .res-chip.res-chip-active {
        background: var(--cyan);
        color: #ffffff;
        border-color: var(--cyan);
      }
      .res-controls-grid {
        display: grid;
        grid-template-columns: minmax(200px, 1.8fr) repeat(4, minmax(125px, 1fr));
        gap: 10px;
        align-items: end;
      }
      @media (max-width: 1080px) {
        .res-controls-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
      }
      @media (max-width: 560px) {
        .res-controls-grid { grid-template-columns: 1fr; }
      }
      .res-badge-ext {
        background: rgba(124, 58, 237, 0.10);
        border-color: rgba(124, 58, 237, 0.35);
        color: #6d28d9;
      }
      html[data-theme="dark"] .res-badge-ext {
        background: rgba(167, 139, 250, 0.14);
        border-color: rgba(167, 139, 250, 0.42);
        color: #c4b5fd;
      }
      .res-badge-danger {
        background: rgba(225, 29, 72, 0.10);
        border-color: rgba(225, 29, 72, 0.40);
        color: #be123c;
      }
      html[data-theme="dark"] .res-badge-danger {
        background: rgba(251, 113, 133, 0.14);
        border-color: rgba(251, 113, 133, 0.45);
        color: #fda4af;
      }
      .res-table td { vertical-align: middle; font-size: 0.83rem; }
      .res-table th { font-size: 0.74rem; white-space: nowrap; }
      .res-score-pos { color: var(--emerald); font-weight: 650; }
      .res-score-neg { color: var(--rose); font-weight: 650; }
      .res-mode-toggle {
        display: inline-flex;
        border: 1px solid var(--border-strong);
        border-radius: 10px;
        overflow: hidden;
        background: var(--surface-2);
      }
      .res-mode-toggle button {
        border: 0;
        background: transparent;
        color: var(--text-2);
        padding: 6px 12px;
        font-size: 0.78rem;
        font-weight: 600;
        cursor: pointer;
      }
      .res-mode-toggle button.active {
        background: var(--cyan);
        color: #ffffff;
      }
    </style>

    <section class="hero" style="padding:26px 28px 20px;margin-bottom:18px;">
      <div class="eyebrow">UNIFIED RESULTS EXPLORER &middot; EVERY LAB EXPERIMENT &amp; AI PREDICTION IN ONE SEARCH</div>
      <h1 style="margin:6px 0 8px;">Search Every Result by How Certain It Is.</h1>
      <p class="lead" style="margin:0 0 12px;max-width:74ch;">
        Drill down through everything we have collected &mdash; from <strong>Real Lab Data</strong> measured in real cells, to <strong>Deep AI Checkups</strong>, to all <strong>5,642+ Quick AI Speedruns</strong> (<code>112.2M+</code> gene-drug scores evaluated), to <strong>Community Speedruns</strong> &mdash; cross-checked automatically against <strong>2,120 FDA clinical safety profiles</strong>.
      </p>
      <div id="res-load-status" class="mono muted" style="font-size:0.78rem;">Loading unified index across all 4 certainty levels + FDA safety guardrails...</div>
    </section>

    <!-- PLAIN-ENGLISH CERTAINTY LADDER (CLICK TO FILTER) -->
    <section class="res-certainty-grid" id="res-certainty-cards" aria-label="Filter by certainty level">
      <button type="button" class="res-tier-btn res-tier-active" data-tier="all">
        <span class="mono muted" style="font-size:0.70rem;">ALL EVIDENCE</span>
        <span class="res-tier-num" id="cnt-all">&mdash;</span>
        <span class="res-tier-title">Everything Combined</span>
        <span class="res-tier-sub">Search across all real lab proof and AI scans at once.</span>
      </button>
      <button type="button" class="res-tier-btn" data-tier="wetlab">
        <span class="badge badge-wetlab" style="align-self:flex-start;font-size:0.68rem;">1 &middot; HIGHEST CERTAINTY</span>
        <span class="res-tier-num" id="cnt-wetlab" style="color:var(--cyan);">&mdash;</span>
        <span class="res-tier-title">Real Lab Data</span>
        <span class="res-tier-sub">Actually measured in real human cells (Tahoe-100M, Replogle, sci-Plex, Parse, Dong).</span>
      </button>
      <button type="button" class="res-tier-btn" data-tier="deep_ai">
        <span class="badge badge-consensus" style="align-self:flex-start;font-size:0.68rem;">2 &middot; HIGH AI DETAIL</span>
        <span class="res-tier-num" id="cnt-deep" style="color:var(--emerald);">&mdash;</span>
        <span class="res-tier-title">Deep AI Checkup</span>
        <span class="res-tier-sub">Full 8,192-token gene-by-gene CellGemma simulations run on volunteer GPUs.</span>
      </button>
      <button type="button" class="res-tier-btn" data-tier="speedrun">
        <span class="badge badge-baseline" style="align-self:flex-start;font-size:0.68rem;">3 &middot; FAST AI SCAN</span>
        <span class="res-tier-num" id="cnt-speedrun" style="color:var(--amber);">&mdash;</span>
        <span class="res-tier-title">Quick AI Speedrun (Ours)</span>
        <span class="res-tier-sub">Fast 2-step AI scans across 5 cancer lines &times; 3 doses (~19,881 genes/scan).</span>
      </button>
      <button type="button" class="res-tier-btn" data-tier="community">
        <span class="badge res-badge-ext" style="align-self:flex-start;font-size:0.68rem;">4 &middot; COMMUNITY SCAN</span>
        <span class="res-tier-num" id="cnt-community" style="color:#7c3aed;">&mdash;</span>
        <span class="res-tier-title">Community Speedrun (CC BY 4.0)</span>
        <span class="res-tier-sub">External 2,440-drug off-patent scan by @TheMemeticist across 12 cancers.</span>
      </button>
    </section>

    <!-- SEARCH, PRESETS & DRILL-DOWN CONTROLS -->
    <section class="card" style="margin-bottom:16px;padding:16px;">
      <div class="res-controls-grid">
        <div>
          <label for="res-search">Search Drug, Gene, Cell Line, Cancer Program, or Source</label>
          <input id="res-search" type="search" placeholder="e.g. Trametinib, Furosemide, Berberine, PANC-1, TP53, MYC..." />
        </div>
        <div>
          <label for="res-cell">Cell Line / Context</label>
          <select id="res-cell">
            <option value="all">All Cell Lines &amp; Contexts</option>
          </select>
        </div>
        <div>
          <label for="res-dose">Dose</label>
          <select id="res-dose">
            <option value="all">All Doses</option>
            <option value="0.05">0.05 &micro;M</option>
            <option value="0.5">0.5 &micro;M</option>
            <option value="5">5 &micro;M</option>
            <option value="other">Other / Lab / Multi-Dose</option>
          </select>
        </div>
        <div>
          <label for="res-safety">FDA Safety Flag (OrganTox-NAM)</label>
          <select id="res-safety">
            <option value="all">All Safety Statuses</option>
            <option value="clean">Hide Boxed Warnings &amp; Withdrawn</option>
            <option value="any_flag">Any FDA / Organ Flag</option>
            <option value="boxed">FDA Boxed Warning Only</option>
            <option value="withdrawn">Withdrawn Drugs Only</option>
          </select>
        </div>
        <div>
          <label for="res-sort">Sort Results By</label>
          <select id="res-sort">
            <option value="certainty">Highest Certainty First</option>
            <option value="growth_stop">Strongest Growth Suppression</option>
            <option value="brakes_up">Strongest Cell-Cycle Brakes</option>
            <option value="name_asc">Drug / Target Name (A &rarr; Z)</option>
            <option value="newest">Newest First</option>
          </select>
        </div>
      </div>

      <div class="res-preset-row">
        <span class="mono muted" style="font-size:0.72rem;margin-right:2px;">Quick views:</span>
        <button type="button" class="res-chip" data-preset="lab_vs_ai" style="border-color:var(--emerald);color:var(--emerald);font-weight:650;">Compare Real Lab vs. AI (Gene-by-Gene)</button>
        <button type="button" class="res-chip" data-preset="pdac_top">Top PDAC Growth-Stoppers</button>
        <button type="button" class="res-chip" data-preset="high_cert">Real Lab OR Deep AI</button>
        <button type="button" class="res-chip" data-preset="clean_safety">Hide Boxed &amp; Withdrawn</button>
        <button type="button" class="res-chip" data-preset="flagged_safety">Withdrawn / Boxed Drugs</button>
        <button type="button" class="res-chip" data-preset="drug_trametinib">Trametinib (All Tiers)</button>
        <button type="button" class="res-chip" data-preset="drug_panobinostat">Panobinostat (All Tiers)</button>
        <button type="button" class="res-chip" data-preset="drug_furosemide">Furosemide (All Tiers)</button>
        <button type="button" class="res-chip" data-preset="reset" style="margin-left:auto;">Reset Filters</button>
      </div>
      <div id="res-compare-banner" class="callout-box callout-emerald" style="display:none;margin:0 0 10px;font-size:0.81rem;"></div>

      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;padding-top:10px;border-top:1px solid var(--border);">
        <div style="display:flex;align-items:center;gap:10px;flex-wrap:wrap;">
          <div class="res-mode-toggle" role="group" aria-label="Table view mode">
            <button type="button" id="btn-view-flat" class="active">Every Condition</button>
            <button type="button" id="btn-view-grouped">Group by Drug / Target</button>
          </div>
          <span id="res-match-summary" class="mono muted" style="font-size:0.80rem;">Loading...</span>
        </div>
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <select id="res-page-size" aria-label="Rows per page" style="width:auto;padding:5px 10px;font-size:0.78rem;">
            <option value="50">50 / page</option>
            <option value="100" selected>100 / page</option>
            <option value="250">250 / page</option>
          </select>
          <button type="button" class="btn btn-sm" id="btn-res-csv">Export Filtered CSV</button>
        </div>
      </div>
    </section>

    <!-- RESULTS TABLE -->
    <section class="card" style="padding:0;overflow:hidden;margin-bottom:18px;">
      <div style="overflow-x:auto;">
        <table class="res-table" style="margin:0;">
          <thead id="res-thead">
            <tr>
              <th>Drug or Gene</th>
              <th>How Certain</th>
              <th>Cell Line / Context</th>
              <th>Dose</th>
              <th>Key Signal</th>
              <th>FDA Safety (OrganTox-NAM)</th>
              <th>Inspect / Open</th>
            </tr>
          </thead>
          <tbody id="res-tbody">
            <tr><td colspan="7" class="muted mono" style="text-align:center;padding:28px;">Loading all real lab data, Deep AI checkups, 5,642+ Speedruns, and community leads...</td></tr>
          </tbody>
        </table>
      </div>
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;padding:12px 16px;border-top:1px solid var(--border);background:var(--surface-2);">
        <span id="res-pager-label" class="mono muted" style="font-size:0.78rem;">Page 1</span>
        <div style="display:flex;gap:8px;">
          <button type="button" class="btn btn-sm" id="btn-res-prev" disabled>&larr; Prev</button>
          <button type="button" class="btn btn-sm" id="btn-res-next" disabled>Next &rarr;</button>
        </div>
      </div>
    </section>

    <div class="callout-box" style="font-size:0.82rem;">
      <strong>How to read the certainty levels:</strong>
      <strong>Real Lab Data</strong> was physically measured in living cells in published experiments.
      <strong>Deep AI Checkup</strong> ran the full 8,192-token CellGemma model gene-by-gene.
      <strong>Quick AI Speedrun</strong> ran our fast 2-step logit screen across all 19,881 genes to rank leads quickly (in-silico only &mdash; not medical advice).
      <strong>Community Speedrun</strong> shows external CC BY 4.0 leads from <code>@TheMemeticist</code>, kept clearly separate from our own runs.
      Clinical safety flags come from <a href="https://github.com/shamsburki/organtox-nam" target="_blank" rel="noopener">OrganTox-NAM (MIT) &#8599;</a> (FDA DILIrank 2.0, DICTrank, ChEMBL v34, OpenFDA).
    </div>

    <script>
      (function () {
        const el = (id) => document.getElementById(id);
        const esc = (v) => String(v == null ? "" : v).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
        const normKey = (s) => String(s || "").toLowerCase()
          .replace(/\\([^)]*\\)/g, " ")
          .replace(/\\s+(hydrochloride|mesylate|maleate|chloride|sodium|sulfate|citrate|hydrate|trihydrate|tartrate|fumarate|phosphate|acetate|besylate|tosylate|calcium|potassium|bromide|dihydrate|monohydrate|hemifumarate|succinate|ditosylate|hcl)\\b.*$/, "")
          .replace(/[^a-z0-9]+/g, " ").trim();

        const TIER_META = {
          wetlab:    { rank: 1, label: "Real Lab Data",      short: "1 · Real Lab",     cls: "badge-wetlab" },
          deep_ai:   { rank: 2, label: "Deep AI Checkup",    short: "2 · Deep AI",      cls: "badge-consensus" },
          speedrun:  { rank: 3, label: "Quick AI Speedrun",  short: "3 · Speedrun",     cls: "badge-baseline" },
          community: { rank: 4, label: "Community Speedrun", short: "4 · Community",    cls: "res-badge-ext" },
        };

        let allRows = [];
        let organToxMap = {};
        let wetlabProfileByKey = {};
        let activeTier = "all";
        let viewMode = "flat"; // "flat" | "grouped"
        let page = 1;
        let lastFiltered = [];
        let lastGrouped = [];

        function lookupSafety(name) {
          if (!name) return null;
          const exact = String(name).toLowerCase().trim();
          if (organToxMap[exact]) return organToxMap[exact];
          const norm = normKey(name);
          if (organToxMap[norm]) return organToxMap[norm];
          return null;
        }

        function safetyHtml(tox) {
          if (!tox) return '<span class="muted" style="font-size:0.74rem;">&mdash;</span>';
          const out = [];
          if (tox.wd) out.push('<span class="badge res-badge-danger" style="font-size:0.70rem;" title="' + esc(tox.wc || "Withdrawn in ChEMBL v34") + '">Withdrawn</span>');
          if (tox.bw) out.push('<span class="badge badge-baseline" style="font-size:0.70rem;" title="OpenFDA Boxed Warning">Boxed Warning</span>');
          if (tox.org && tox.org.length) {
            out.push('<span class="badge badge-wetlab" style="font-size:0.70rem;" title="FDA 5-organ clinical safety flag">' + esc(tox.org.join(", ")) + '</span>');
          } else if (!tox.wd && !tox.bw) {
            out.push('<span class="muted" style="font-size:0.74rem;">No severe flag</span>');
          }
          return out.join(" ");
        }

        function safetyPlain(tox) {
          if (!tox) return "";
          const p = [];
          if (tox.wd) p.push("Withdrawn");
          if (tox.bw) p.push("FDA Boxed Warning");
          if (tox.org && tox.org.length) p.push("Organs: " + tox.org.join("/"));
          return p.join("; ");
        }

        function parseDoseBucket(doseStr, doseNum) {
          const n = doseNum != null && Number.isFinite(Number(doseNum)) ? Number(doseNum) : (() => {
            const m = String(doseStr || "").match(/([0-9]+(?:\\.[0-9]+)?)/);
            return m ? Number(m[1]) : null;
          })();
          if (n == null) return "other";
          if (Math.abs(n - 0.05) < 1e-4) return "0.05";
          if (Math.abs(n - 0.5) < 1e-4) return "0.5";
          if (Math.abs(n - 5.0) < 1e-4) return "5";
          return "other";
        }

        function populateCellSelect() {
          const counts = new Map();
          for (const r of allRows) {
            const c = r.cell || "General";
            counts.set(c, (counts.get(c) || 0) + 1);
          }
          const sorted = Array.from(counts.entries()).sort((a, b) => b[1] - a[1]);
          const sel = el("res-cell");
          const prev = sel.value || "all";
          sel.innerHTML = '<option value="all">All Cell Lines &amp; Contexts (' + sorted.length + ')</option>' +
            sorted.slice(0, 40).map(([c, n]) => '<option value="' + esc(c) + '">' + esc(c) + ' (' + n.toLocaleString() + ')</option>').join("");
          if (Array.from(sel.options).some(o => o.value === prev)) sel.value = prev;
        }

        function applyFilters() {
          const q = (el("res-search").value || "").trim().toLowerCase();
          const cellF = el("res-cell").value || "all";
          const doseF = el("res-dose").value || "all";
          const safeF = el("res-safety").value || "all";
          const sortBy = el("res-sort").value || "certainty";

          const filtered = [];
          for (const r of allRows) {
            if (activeTier === "lab_vs_ai") {
              if (!r.compareUrl) continue;
            } else if (activeTier === "high_cert") {
              if (r.tier !== "wetlab" && r.tier !== "deep_ai") continue;
            } else if (activeTier !== "all" && r.tier !== activeTier) {
              continue;
            }
            if (cellF !== "all" && r.cell !== cellF) continue;
            if (doseF !== "all" && r.doseBucket !== doseF) continue;
            if (safeF === "clean" && r.tox && (r.tox.bw || r.tox.wd)) continue;
            if (safeF === "any_flag" && !(r.tox && (r.tox.bw || r.tox.wd || (r.tox.org && r.tox.org.length)))) continue;
            if (safeF === "boxed" && !(r.tox && r.tox.bw)) continue;
            if (safeF === "withdrawn" && !(r.tox && r.tox.wd)) continue;
            if (q && r.searchBlob.indexOf(q) === -1) continue;
            filtered.push(r);
          }

          if (activeTier === "lab_vs_ai" && sortBy === "certainty") {
            // Put Deep AI <-> Lab first, then exact same-cell A549 Speedrun <-> Lab, then cross-cell matches
            filtered.sort((a, b) =>
              (a.tierRank - b.tierRank) ||
              ((b.sameCellLabCompare ? 1 : 0) - (a.sameCellLabCompare ? 1 : 0)) ||
              (b.growthStop - a.growthStop) ||
              a.name.localeCompare(b.name)
            );
          } else if (sortBy === "certainty") {
            filtered.sort((a, b) => (a.tierRank - b.tierRank) || (b.growthStop - a.growthStop) || a.name.localeCompare(b.name));
          } else if (sortBy === "growth_stop") {
            filtered.sort((a, b) => (b.growthStop - a.growthStop) || (a.tierRank - b.tierRank));
          } else if (sortBy === "brakes_up") {
            filtered.sort((a, b) => (b.brakesUp - a.brakesUp) || (a.tierRank - b.tierRank));
          } else if (sortBy === "name_asc") {
            filtered.sort((a, b) => a.name.localeCompare(b.name) || (a.tierRank - b.tierRank));
          } else if (sortBy === "newest") {
            filtered.sort((a, b) => (b.ts || "").localeCompare(a.ts || "") || (a.tierRank - b.tierRank));
          }

          const cmpBanner = el("res-compare-banner");
          if (cmpBanner) {
            if (activeTier === "lab_vs_ai") {
              const nDeepCmp = filtered.filter((x) => x.tier === "deep_ai").length;
              const nSameCell = filtered.filter((x) => x.sameCellLabCompare).length;
              cmpBanner.style.display = "block";
              cmpBanner.innerHTML =
                '<strong>Matched Real Lab &harr; AI Pairs (Gene-by-Gene):</strong> Showing <strong>' + filtered.length + '</strong> AI runs whose drug also has a viewable <strong>Real Lab (Tahoe-100M A549)</strong> gene profile (' +
                nDeepCmp + ' Deep AI 8K match + ' + nSameCell + ' exact same-cell A549 matches). Click <strong>Compare Lab vs. AI (Genes) &rarr;</strong> on any row to open shared &amp; opposite genes side-by-side in <code>/atlas</code>. ' +
                '<span class="muted">(Because our Zero-Wasted-Compute rule skips already-measured Tahoe A549 drugs in Tier 2 Deep AI, most matched pairs compare Real Lab against our Quick AI Speedruns.)</span>';
            } else {
              cmpBanner.style.display = "none";
              cmpBanner.innerHTML = "";
            }
          }

          lastFiltered = filtered;

          if (viewMode === "grouped") {
            const byName = new Map();
            for (const r of filtered) {
              const k = normKey(r.name) || r.name.toLowerCase();
              let g = byName.get(k);
              if (!g) {
                g = {
                  key: k,
                  name: r.name,
                  bestTierRank: r.tierRank,
                  counts: { wetlab: 0, deep_ai: 0, speedrun: 0, community: 0 },
                  cells: new Set(),
                  bestGrowthStop: -9999,
                  bestBrakesUp: -9999,
                  tox: r.tox,
                  sampleStudioUrl: r.studioUrl || "",
                  bestCompareUrl: r.compareUrl || "",
                  bestCompareRank: r.compareUrl ? (r.tierRank * 10 - (r.sameCellLabCompare ? 5 : 0)) : 999,
                  total: 0,
                };
                byName.set(k, g);
              }
              g.total += 1;
              g.counts[r.tier] = (g.counts[r.tier] || 0) + 1;
              if (r.tierRank < g.bestTierRank) g.bestTierRank = r.tierRank;
              if (r.cell) g.cells.add(r.cell);
              if (r.growthStop > g.bestGrowthStop) g.bestGrowthStop = r.growthStop;
              if (r.brakesUp > g.bestBrakesUp) g.bestBrakesUp = r.brakesUp;
              if (!g.tox && r.tox) g.tox = r.tox;
              if (!g.sampleStudioUrl && r.studioUrl) g.sampleStudioUrl = r.studioUrl;
              if (r.compareUrl) {
                const cr = r.tierRank * 10 - (r.sameCellLabCompare ? 5 : 0);
                if (cr < g.bestCompareRank) {
                  g.bestCompareRank = cr;
                  g.bestCompareUrl = r.compareUrl;
                }
              }
            }
            const groups = Array.from(byName.values());
            if (sortBy === "growth_stop") groups.sort((a, b) => (b.bestGrowthStop - a.bestGrowthStop) || (b.total - a.total));
            else if (sortBy === "brakes_up") groups.sort((a, b) => (b.bestBrakesUp - a.bestBrakesUp) || (b.total - a.total));
            else if (sortBy === "name_asc") groups.sort((a, b) => a.name.localeCompare(b.name));
            else groups.sort((a, b) => (a.bestTierRank - b.bestTierRank) || (b.total - a.total) || a.name.localeCompare(b.name));
            lastGrouped = groups;
          }

          page = 1;
          renderTable();
        }

        function renderTable() {
          const perPage = Number(el("res-page-size").value || 100);
          const list = viewMode === "grouped" ? lastGrouped : lastFiltered;
          const totalPages = Math.max(1, Math.ceil(list.length / perPage));
          if (page > totalPages) page = totalPages;
          const start = (page - 1) * perPage;
          const slice = list.slice(start, start + perPage);

          el("res-match-summary").textContent = viewMode === "grouped"
            ? list.length.toLocaleString() + " unique drugs/targets (" + lastFiltered.length.toLocaleString() + " matching conditions)"
            : list.length.toLocaleString() + " matching results out of " + allRows.length.toLocaleString() + " total";
          el("res-pager-label").textContent = "Page " + page + " of " + totalPages + " (" + (list.length ? (start + 1).toLocaleString() + "-" + Math.min(list.length, start + perPage).toLocaleString() : "0") + " of " + list.length.toLocaleString() + ")";
          el("btn-res-prev").disabled = page <= 1;
          el("btn-res-next").disabled = page >= totalPages;

          if (viewMode === "grouped") {
            el("res-thead").innerHTML = "<tr><th>Drug or Gene</th><th>Evidence Levels Available</th><th>Cell Lines / Contexts</th><th>Best Signal</th><th>FDA Safety</th><th>Drill Down</th></tr>";
            if (!slice.length) {
              el("res-tbody").innerHTML = '<tr><td colspan="6" class="muted" style="text-align:center;padding:24px;">No drugs or genes match those filters. Try resetting filters.</td></tr>';
              return;
            }
            el("res-tbody").innerHTML = slice.map((g) => {
              const pills = [];
              if (g.counts.wetlab) pills.push('<span class="badge badge-wetlab" style="font-size:0.70rem;">Real Lab &times;' + g.counts.wetlab + '</span>');
              if (g.counts.deep_ai) pills.push('<span class="badge badge-consensus" style="font-size:0.70rem;">Deep AI &times;' + g.counts.deep_ai + '</span>');
              if (g.counts.speedrun) pills.push('<span class="badge badge-baseline" style="font-size:0.70rem;">Speedrun &times;' + g.counts.speedrun + '</span>');
              if (g.counts.community) pills.push('<span class="badge res-badge-ext" style="font-size:0.70rem;">Community &times;' + g.counts.community + '</span>');
              const cellArr = Array.from(g.cells);
              const cellStr = cellArr.slice(0, 4).join(", ") + (cellArr.length > 4 ? (" +" + (cellArr.length - 4)) : "");
              const sigStr = g.bestGrowthStop > -900
                ? '<span class="mono ' + (g.bestGrowthStop > 0 ? 'res-score-pos' : 'muted') + '">Best anti-growth: ' + (g.bestGrowthStop > 0 ? "+" : "") + g.bestGrowthStop.toFixed(1) + '</span>'
                : '<span class="muted">&mdash;</span>';
              return '<tr>' +
                '<td><strong>' + esc(g.name) + '</strong><div class="mono muted" style="font-size:0.72rem;">' + g.total + ' total record' + (g.total === 1 ? '' : 's') + '</div></td>' +
                '<td style="display:flex;flex-wrap:wrap;gap:4px;align-items:center;">' + pills.join("") + '</td>' +
                '<td class="mono" style="font-size:0.76rem;">' + esc(cellStr) + '</td>' +
                '<td>' + sigStr + '</td>' +
                '<td>' + safetyHtml(g.tox) + '</td>' +
                '<td><div style="display:flex;gap:6px;flex-wrap:wrap;">' +
                  (g.bestCompareUrl ? '<a class="btn btn-sm" style="border-color:var(--emerald);color:var(--emerald);font-weight:650;" href="' + esc(g.bestCompareUrl) + '">Compare Lab vs. AI &rarr;</a>' : '') +
                  '<button type="button" class="btn btn-sm btn-primary" data-drill-name="' + esc(g.name) + '">Drill Down (' + g.total + ')</button>' +
                  (g.sampleStudioUrl ? '<a class="btn btn-sm" href="' + esc(g.sampleStudioUrl) + '">Studio</a>' : '') +
                '</div></td>' +
              '</tr>';
            }).join("");
            el("res-tbody").querySelectorAll("[data-drill-name]").forEach((b) => {
              b.addEventListener("click", () => {
                el("res-search").value = b.getAttribute("data-drill-name") || "";
                setViewMode("flat");
                applyFilters();
              });
            });
            return;
          }

          el("res-thead").innerHTML = "<tr><th>Drug or Gene</th><th>How Certain</th><th>Cell Line / Context</th><th>Dose</th><th>Key Signal</th><th>FDA Safety (OrganTox-NAM)</th><th>Inspect / Open</th></tr>";
          if (!slice.length) {
            el("res-tbody").innerHTML = '<tr><td colspan="7" class="muted" style="text-align:center;padding:24px;">No results match those filters. Try broadening your search or clicking Reset Filters.</td></tr>';
            return;
          }
          el("res-tbody").innerHTML = slice.map((r) => {
            const tm = TIER_META[r.tier] || TIER_META.speedrun;
            const actions = [];
            if (r.compareUrl) actions.push('<a class="btn btn-sm" style="border-color:var(--emerald);color:var(--emerald);font-weight:650;" href="' + esc(r.compareUrl) + '">Compare Lab vs. AI (Genes) &rarr;</a>');
            if (r.studioUrl) actions.push('<a class="btn btn-sm btn-primary" href="' + esc(r.studioUrl) + '">Studio</a>');
            if (r.receiptUrl) actions.push('<a class="btn btn-sm" href="' + esc(r.receiptUrl) + '">' + esc(r.receiptLabel || "Receipt") + '</a>');
            if (r.drugUrl) actions.push('<a class="btn btn-sm" href="' + esc(r.drugUrl) + '">Info</a>');
            return '<tr>' +
              '<td><strong>' + esc(r.name) + '</strong>' + (r.sub ? '<div class="muted" style="font-size:0.72rem;">' + esc(r.sub) + '</div>' : '') + '</td>' +
              '<td><span class="badge ' + tm.cls + '" style="font-size:0.71rem;">' + esc(tm.short) + '</span></td>' +
              '<td class="mono" style="font-size:0.78rem;">' + esc(r.cell) + '</td>' +
              '<td class="mono" style="font-size:0.78rem;">' + esc(r.dose) + '</td>' +
              '<td style="font-size:0.78rem;">' + r.signalHtml + '</td>' +
              '<td>' + safetyHtml(r.tox) + '</td>' +
              '<td><div style="display:flex;gap:5px;flex-wrap:wrap;">' + actions.join("") + '</div></td>' +
            '</tr>';
          }).join("");
        }

        function setTier(t) {
          activeTier = t;
          document.querySelectorAll("#res-certainty-cards button").forEach((b) => {
            b.classList.toggle("res-tier-active", b.getAttribute("data-tier") === t);
          });
        }

        function setViewMode(m) {
          viewMode = m;
          el("btn-view-flat").classList.toggle("active", m === "flat");
          el("btn-view-grouped").classList.toggle("active", m === "grouped");
        }

        document.querySelectorAll("#res-certainty-cards button").forEach((btn) => {
          btn.addEventListener("click", () => {
            setTier(btn.getAttribute("data-tier") || "all");
            applyFilters();
          });
        });

        let searchTimer = null;
        el("res-search").addEventListener("input", () => {
          clearTimeout(searchTimer);
          searchTimer = setTimeout(applyFilters, 110);
        });
        ["res-cell", "res-dose", "res-safety", "res-sort", "res-page-size"].forEach((id) => {
          el(id).addEventListener("change", applyFilters);
        });
        el("btn-view-flat").addEventListener("click", () => { setViewMode("flat"); applyFilters(); });
        el("btn-view-grouped").addEventListener("click", () => { setViewMode("grouped"); applyFilters(); });
        el("btn-res-prev").addEventListener("click", () => { if (page > 1) { page--; renderTable(); } });
        el("btn-res-next").addEventListener("click", () => { page++; renderTable(); });

        document.querySelectorAll(".res-chip[data-preset]").forEach((chip) => {
          chip.addEventListener("click", () => {
            const p = chip.getAttribute("data-preset");
            el("res-search").value = "";
            el("res-cell").value = "all";
            el("res-dose").value = "all";
            el("res-safety").value = "all";
            el("res-sort").value = "certainty";
            setTier("all");
            setViewMode("flat");
            if (p === "lab_vs_ai") {
              activeTier = "lab_vs_ai";
              document.querySelectorAll("#res-certainty-cards button").forEach((b) => {
                const dt = b.getAttribute("data-tier");
                b.classList.toggle("res-tier-active", dt === "wetlab" || dt === "deep_ai" || dt === "speedrun");
              });
            } else if (p === "pdac_top") {
              setTier("speedrun");
              if (Array.from(el("res-cell").options).some(o => o.value === "PANC-1")) el("res-cell").value = "PANC-1";
              el("res-sort").value = "growth_stop";
            } else if (p === "high_cert") {
              activeTier = "high_cert";
              document.querySelectorAll("#res-certainty-cards button").forEach((b) => {
                const dt = b.getAttribute("data-tier");
                b.classList.toggle("res-tier-active", dt === "wetlab" || dt === "deep_ai");
              });
            } else if (p === "clean_safety") {
              el("res-safety").value = "clean";
              el("res-sort").value = "growth_stop";
            } else if (p === "flagged_safety") {
              el("res-safety").value = "any_flag";
              setViewMode("grouped");
            } else if (p === "drug_trametinib") {
              el("res-search").value = "Trametinib";
            } else if (p === "drug_panobinostat") {
              el("res-search").value = "Panobinostat";
            } else if (p === "drug_furosemide") {
              el("res-search").value = "Furosemide";
            }
            applyFilters();
          });
        });

        el("btn-res-csv").addEventListener("click", () => {
          const headers = ["name", "certainty_tier", "cell_context", "dose", "signal_summary", "fda_safety", "source", "url"];
          const csvCell = (s) => '"' + String(s == null ? "" : s).replace(/"/g, '""') + '"';
          const lines = [headers.join(",")];
          for (const r of lastFiltered.slice(0, 15000)) {
            lines.push([
              r.name,
              (TIER_META[r.tier] && TIER_META[r.tier].label) || r.tier,
              r.cell,
              r.dose,
              r.signalPlain || "",
              safetyPlain(r.tox),
              r.sub || "",
              r.receiptUrl || r.studioUrl || "",
            ].map(csvCell).join(","));
          }
          const blob = new Blob([lines.join("\\n")], { type: "text/csv;charset=utf-8;" });
          const url = URL.createObjectURL(blob);
          const a = document.createElement("a");
          a.href = url;
          a.download = "virtualcellathome-results.csv";
          a.click();
          setTimeout(() => URL.revokeObjectURL(url), 1000);
        });

        // Apply optional URL query params (?q=Trametinib&tier=speedrun)
        try {
          const sp = new URLSearchParams(location.search);
          if (sp.get("q")) el("res-search").value = sp.get("q");
          if (sp.get("tier") && TIER_META[sp.get("tier")]) setTier(sp.get("tier"));
          if (sp.get("view") === "grouped") setViewMode("grouped");
        } catch (_) {}

        // Load all 6 datasets in parallel (edge-cached JSONs + lightweight live APIs)
        Promise.all([
          fetch("/assets/data/organ_tox_guardrails.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/assets/data/wetlab_catalog.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/assets/data/wetlab_profiles.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/api/atlas?limit=500").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/api/results/screens").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/assets/data/external_memeticist_v1.json").then((r) => (r.ok ? r.json() : null)).catch(() => null),
        ]).then(([toxData, wetData, wetProfilesData, atlasData, scrData, extData]) => {
          organToxMap = (toxData && toxData.drugs) || {};
          wetlabProfileByKey = {};
          const wpList = (wetProfilesData && (wetProfilesData.profiles || wetProfilesData)) || [];
          if (Array.isArray(wpList)) {
            wpList.forEach((p) => {
              const nm = p && (p.drug || p.label || "");
              const k = normKey(nm);
              if (k && p.id && !wetlabProfileByKey[k]) wetlabProfileByKey[k] = p;
            });
          }
          const rows = [];
          let cWet = 0, cDeep = 0, cSpd = 0, cComm = 0;

          // 1. Real Lab Data (wetlab_catalog.json)
          if (wetData) {
            (wetData.tahoe_drugs || []).forEach((d) => {
              const name = typeof d === "string" ? d : String(d.name || "");
              if (!name) return;
              cWet++;
              const tox = lookupSafety(name);
              const moa = (typeof d === "object" && d.moa) ? String(d.moa) : "Tahoe-100M drug";
              rows.push({
                tier: "wetlab", tierRank: 1, name,
                sub: "Tahoe-100M · " + moa,
                cell: "Tahoe-100M (102 lines)",
                dose: "Multi-dose", doseBucket: "other",
                growthStop: -999, brakesUp: -999,
                signalHtml: '<span class="muted">Lab ground truth' + (d.targets ? (' · target: <code>' + esc(d.targets) + '</code>') : '') + '</span>',
                signalPlain: "Tahoe-100M measured" + (d.targets ? (" target " + d.targets) : ""),
                tox, ts: "2025-01-01",
                studioUrl: "/studio?cell=A549&drug=" + encodeURIComponent(name),
                receiptUrl: "/coverage?q=" + encodeURIComponent(name), receiptLabel: "Lab Coverage",
                drugUrl: "/drug/" + encodeURIComponent(name),
                searchBlob: (name + " tahoe-100m real lab " + moa + " " + (d.targets || "") + " " + safetyPlain(tox)).toLowerCase(),
              });
            });
            (wetData.replogle_genes || []).forEach((g) => {
              const name = String(g || "").trim();
              if (!name) return;
              cWet++;
              rows.push({
                tier: "wetlab", tierRank: 1, name,
                sub: "Replogle-Nadig CRISPRi knockdown",
                cell: "K562 / RPE1 / HepG2 / Jurkat",
                dose: "CRISPRi", doseBucket: "other",
                growthStop: -999, brakesUp: -999,
                signalHtml: '<span class="muted">Lab CRISPRi knockdown</span>',
                signalPlain: "Replogle-Nadig measured CRISPRi",
                tox: null, ts: "2024-01-01",
                studioUrl: "",
                receiptUrl: "/gene/" + encodeURIComponent(name), receiptLabel: "Gene Page",
                drugUrl: "",
                searchBlob: (name + " replogle nadig crispr knockdown k562 rpe1 hepg2 jurkat real lab").toLowerCase(),
              });
            });
            (wetData.sciplex_drugs || []).forEach((d) => {
              const name = String(d || "").trim();
              if (!name) return;
              cWet++;
              const tox = lookupSafety(name);
              rows.push({
                tier: "wetlab", tierRank: 1, name,
                sub: "sci-Plex 3 chemical screen",
                cell: "A549 / K562 / MCF-7",
                dose: "4 doses", doseBucket: "other",
                growthStop: -999, brakesUp: -999,
                signalHtml: '<span class="muted">Lab chemical screen</span>',
                signalPlain: "sci-Plex 3 measured",
                tox, ts: "2020-01-01",
                studioUrl: "/studio?cell=A549&drug=" + encodeURIComponent(name),
                receiptUrl: "/coverage?q=" + encodeURIComponent(name), receiptLabel: "Lab Coverage",
                drugUrl: "/drug/" + encodeURIComponent(name),
                searchBlob: (name + " sciplex sci-plex a549 k562 mcf7 real lab " + safetyPlain(tox)).toLowerCase(),
              });
            });
            (wetData.parse_cytokines || []).forEach((c) => {
              const name = String(c || "").trim();
              if (!name) return;
              cWet++;
              rows.push({
                tier: "wetlab", tierRank: 1, name,
                sub: "Parse 10M PBMC cytokine screen",
                cell: "Human PBMC (12 donors)",
                dose: "Cytokine", doseBucket: "other",
                growthStop: -999, brakesUp: -999,
                signalHtml: '<span class="muted">Lab cytokine stimulation</span>',
                signalPlain: "Parse 10M cytokine measured",
                tox: null, ts: "2025-01-01",
                studioUrl: "",
                receiptUrl: "/coverage?q=" + encodeURIComponent(name), receiptLabel: "Lab Coverage",
                drugUrl: "",
                searchBlob: (name + " parse 10m pbmc cytokine real lab").toLowerCase(),
              });
            });
            (wetData.dong_cytokines || []).forEach((c) => {
              const name = String(c || "").trim();
              if (!name) return;
              cWet++;
              rows.push({
                tier: "wetlab", tierRank: 1, name,
                sub: "Dong cytokine screen",
                cell: "Human primary cells",
                dose: "Cytokine", doseBucket: "other",
                growthStop: -999, brakesUp: -999,
                signalHtml: '<span class="muted">Lab cytokine screen</span>',
                signalPlain: "Dong cytokine measured",
                tox: null, ts: "2025-01-01",
                studioUrl: "",
                receiptUrl: "/coverage?q=" + encodeURIComponent(name), receiptLabel: "Lab Coverage",
                drugUrl: "",
                searchBlob: (name + " dong cytokine real lab").toLowerCase(),
              });
            });
          }

          // 2. Deep AI Checkups (/api/atlas)
          if (atlasData && Array.isArray(atlasData.tasks)) {
            atlasData.tasks.forEach((t) => {
              cDeep++;
              const pert = t.perturbation || {};
              const drugList = Array.isArray(pert.drugs) ? pert.drugs : (pert.drug ? [pert.drug] : []);
              const primaryName = drugList.length ? drugList.join(" + ") : (t.label || t.id);
              const tox = drugList.length ? lookupSafety(drugList[0]) : lookupSafety(primaryName);
              const doseStr = Array.isArray(pert.doses) && pert.doses.length ? pert.doses.join(" + ") : (pert.dose || pert.concentration || "Full 8K");
              const topUp = (t.top_up_preview || []).slice(0, 3).map((g) => "+" + g.gene).join(" ");
              const topDn = (t.top_down_preview || []).slice(0, 2).map((g) => "-" + g.gene).join(" ");
              const cell = t.cell_context || t.dataset || "A549";
              const sigPlain = [topUp, topDn].filter(Boolean).join(" | ") || "Full 8K decoded";
              const wlMatch = drugList.length === 1 ? wetlabProfileByKey[normKey(drugList[0])] : null;
              const cmpUrl = wlMatch ? ("/atlas?task=" + encodeURIComponent(t.id) + "&compare=" + encodeURIComponent(wlMatch.id)) : "";
              rows.push({
                tier: "deep_ai", tierRank: 2,
                name: primaryName,
                sub: (t.runtime_precision || "pytorch-bf16") + " · " + (t.dataset || "tahoe") + (wlMatch ? " · Matches Real Lab A549!" : ""),
                cell,
                dose: String(doseStr),
                doseBucket: parseDoseBucket(doseStr, null),
                growthStop: -500, brakesUp: -500,
                signalHtml: '<span class="mono" style="font-size:0.74rem;"><span class="res-score-pos">' + esc(topUp) + '</span> <span class="res-score-neg">' + esc(topDn) + '</span></span>',
                signalPlain: sigPlain,
                tox, ts: t.consensus_at || "",
                compareUrl: cmpUrl,
                sameCellLabCompare: Boolean(wlMatch && String(cell).toUpperCase() === "A549"),
                studioUrl: drugList.length ? ("/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drugList[0]) + "&tier=full") : "",
                receiptUrl: "/atlas?task=" + encodeURIComponent(t.id), receiptLabel: "Full Receipt",
                drugUrl: drugList.length ? ("/drug/" + encodeURIComponent(drugList[0])) : "",
                searchBlob: (primaryName + " " + t.id + " " + cell + " " + doseStr + " deep ai full 8k " + sigPlain + " " + safetyPlain(tox) + (wlMatch ? " lab compare matched" : "")).toLowerCase(),
              });
            });
          }

          // 3. Quick AI Speedruns (/api/results/screens — ALL 5,642+ live rows!)
          if (scrData && Array.isArray(scrData.rows)) {
            scrData.rows.forEach((arr) => {
              const expKey = arr[0] || "";
              const name = arr[1] || "Compound";
              const cell = arr[2] || "A549";
              const doseNum = arr[3];
              const p12Raw = arr[4];
              const worker = arr[5] || "volunteer";
              const createdAt = arr[8] || "";
              cSpd++;
              let p12 = [];
              if (typeof p12Raw === "string" && p12Raw.length > 2) {
                try { p12 = JSON.parse(p12Raw); } catch (_) {}
              } else if (Array.isArray(p12Raw)) {
                p12 = p12Raw;
              }
              const growth = Number(p12[0] || 0);
              const brakes = Number(p12[1] || 0);
              const mapk = Number(p12[7] || 0);
              const growthStop = Math.max(-growth, -mapk); // Higher = stronger growth or MAPK suppression
              const tox = lookupSafety(name);
              const doseStr = doseNum != null ? (String(doseNum) + " \u00b5M") : "0.5 \u00b5M";
              const gCls = growth <= -15 ? "res-score-pos" : (growth >= 15 ? "res-score-neg" : "muted");
              const mCls = mapk <= -15 ? "res-score-pos" : (mapk >= 15 ? "res-score-neg" : "muted");
              const sigHtml = '<span class="mono" style="font-size:0.75rem;">Growth <span class="' + gCls + '">' + (growth > 0 ? "+" : "") + growth.toFixed(1) + '</span> &middot; MAPK <span class="' + mCls + '">' + (mapk > 0 ? "+" : "") + mapk.toFixed(1) + '</span></span>';
              const sigPlain = "Growth " + growth.toFixed(1) + " | MAPK " + mapk.toFixed(1) + " | Brakes " + brakes.toFixed(1);
              const wlMatch = wetlabProfileByKey[normKey(name)] || null;
              const cmpUrl = wlMatch && expKey ? ("/atlas?task=" + encodeURIComponent("screen:" + expKey) + "&compare=" + encodeURIComponent(wlMatch.id)) : "";
              const sameCellLab = Boolean(wlMatch && String(cell).toUpperCase() === "A549");
              rows.push({
                tier: "speedrun", tierRank: 3,
                name,
                sub: "Tier 1 Speedrun · @" + worker + (sameCellLab ? " · Exact A549 Lab Match!" : (wlMatch ? " · Lab A549 Ref Available" : "")),
                cell,
                dose: doseStr,
                doseBucket: parseDoseBucket(doseStr, doseNum),
                growthStop, brakesUp: brakes,
                signalHtml: sigHtml,
                signalPlain: sigPlain,
                tox, ts: createdAt,
                compareUrl: cmpUrl,
                sameCellLabCompare: sameCellLab,
                studioUrl: "/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(name) + (doseNum != null ? ("&dose=" + encodeURIComponent(doseNum)) : ""),
                receiptUrl: "/screen/" + encodeURIComponent(expKey), receiptLabel: "Screen",
                drugUrl: "/drug/" + encodeURIComponent(name),
                searchBlob: (name + " " + cell + " " + doseStr + " speedrun " + worker + " " + safetyPlain(tox) + (wlMatch ? " lab compare matched" : "")).toLowerCase(),
              });
            });
          }

          // 4. Community Speedruns (@TheMemeticist, CC BY 4.0)
          if (extData && Array.isArray(extData.screened_offpatent_library)) {
            extData.screened_offpatent_library.forEach((e) => {
              const name = String(e.drug || "").trim();
              if (!name) return;
              cComm++;
              const tox = lookupSafety(name);
              const bestProg = String(e.best_program || "12-Cancer");
              const score = Number(e.best_score || 0);
              const sigHtml = '<span class="mono" style="font-size:0.75rem;">' + esc(bestProg) + ': <strong class="' + (score > 0 ? 'res-score-pos' : 'muted') + '">' + (score > 0 ? "+" : "") + score.toFixed(2) + '</strong></span>';
              rows.push({
                tier: "community", tierRank: 4,
                name,
                sub: "@TheMemeticist (CC BY 4.0)",
                cell: "12-Cancer Off-Patent (" + bestProg + ")",
                dose: "Multi-dose", doseBucket: "other",
                growthStop: score, brakesUp: score,
                signalHtml: sigHtml,
                signalPlain: bestProg + " score " + score.toFixed(2),
                tox, ts: "2026-11-30",
                studioUrl: "/studio?cell=PANC-1&drug=" + encodeURIComponent(name),
                receiptUrl: "/run?q=" + encodeURIComponent(name) + "&dataset=tahoe&cell=PANC-1", receiptLabel: "Verify",
                drugUrl: "/drug/" + encodeURIComponent(name),
                searchBlob: (name + " memeticist community off-patent cc by 4.0 " + bestProg + " " + safetyPlain(tox)).toLowerCase(),
              });
            });
          }

          allRows = rows;
          el("cnt-all").textContent = rows.length.toLocaleString("en-US");
          el("cnt-wetlab").textContent = cWet.toLocaleString("en-US");
          el("cnt-deep").textContent = cDeep.toLocaleString("en-US");
          el("cnt-speedrun").textContent = cSpd.toLocaleString("en-US");
          el("cnt-community").textContent = cComm.toLocaleString("en-US");
          const geneEvalsM = ((cSpd * 19881) / 1e6).toFixed(1);
          el("res-load-status").textContent =
            "Loaded " + rows.length.toLocaleString("en-US") + " searchable records (" +
            cWet.toLocaleString("en-US") + " Real Lab · " +
            cDeep.toLocaleString("en-US") + " Deep AI · " +
            cSpd.toLocaleString("en-US") + " Quick Speedruns / " + geneEvalsM + "M gene scores · " +
            cComm.toLocaleString("en-US") + " Community CC BY 4.0) + " +
            Object.keys(organToxMap).length.toLocaleString("en-US") + " FDA safety profiles.";
          populateCellSelect();
          applyFilters();
        }).catch((err) => {
          el("res-load-status").textContent = "Error loading unified results: " + String(err);
        });
      })();
    </script>
  `;
}
