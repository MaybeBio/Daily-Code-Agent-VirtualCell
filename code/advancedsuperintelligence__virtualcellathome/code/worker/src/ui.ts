/**
 * VirtualCellAtHome — Dark-Lab UI Renderer (7 Pages + Tooltips + 12-Gauge Pathway Explorer + Gene/Drug Explainers)
 * License: 0BSD (@advancedsuperintelligence)
 */

import { PathwayFingerprint } from "./pathways";
import { CELLGEMMA_CONTEXTS, CURATED_FDA_DRUGS, GENE_ALIAS_MAP } from "./validation";
import { BADGE_CSS, renderBadgeGalleryHtml } from "./badges";
import { renderGuideContent } from "./guide";
import { renderFindingsContent } from "./findings";
import { renderPdacPanelContent } from "./pdac";
import { renderCoopMapContent } from "./map";
import { renderDiOmicsBenchmarkContent } from "./di_omics";
import { renderStudioContent } from "./studio";
import { renderDeskContent } from "./desk";
import { renderResultsContent } from "./results";

export interface CampaignRow {
  id: string;
  slug: string;
  title: string;
  subtitle: string;
  description: string;
  dataset: string;
  perturbation_type: string;
  target_tasks: number;
  priority: number;
  status: string;
  published_count?: number;
  consensus_count?: number;
  queued_count?: number;
}

export interface TaskRow {
  id: string;
  campaign_id: string;
  status: string;
  dataset: string;
  cell_context: string;
  perturbation_type: string;
  perturbation_json: string;
  prompt_sha256: string;
  r2_consensus_key: string | null;
  mean_rbo: number | null;
  mean_pearson_r: number | null;
  top_up_preview: string | null;
  top_down_preview: string | null;
  consensus_stage1_b64: string | null;
  consensus_at: string | null;
  runtime_precision?: string | null;
}

export interface ContributorRow {
  handle: string;
  gpu_model: string;
  tasks_submitted: number;
  consensus_matches: number;
  points: number;
  medallion_tier: string;
  last_seen_at: string;
}

export interface BountyPilotArtifact {
  arm_id: string;
  drug_name: string;
  variant: string;
  stereochemistry_provenance?: string;
  artifact_url: string;
  prompt_sha256: string;
}

export interface BountyRow {
  id: number;
  title: string;
  requester_handle: string;
  dataset: string;
  cell_context: string;
  perturbation_type: string;
  perturbation_json: string;
  rationale: string;
  status: string;
  created_at: string;
  results_url?: string;
  pilot_artifacts?: BountyPilotArtifact[];
}

export interface ExclusionRow {
  dataset: string;
  cell_context: string;
  perturbation_type: string;
  perturbation_key: string;
  source_paper: string;
  source_doi: string | null;
  wet_lab_n_cells: number;
}

export interface ReverseGeneHit {
  task_id: string;
  campaign_id: string;
  dataset: string;
  cell_context: string;
  perturbation_label: string;
  perturbation_type: string;
  perturbation_json?: string;
  direction: "up" | "down";
  rank: number;
  predicted_lfc: number;
  predicted_expr: number;
  ctrl_expr: number;
  mean_rbo: number | null;
  consensus_at: string | null;
}

export interface DrugTaskSummary {
  task: TaskRow;
  label: string;
  drugs: string[];
  fingerprint: PathwayFingerprint | null;
}

export interface SiteTelemetry {
  published_tasks: number;
  queued_tasks: number;
  runnable_a549_k562_queued?: number;
  volunteers: number;
  exclusion_entries: number;
  bounties_count: number;
}

export type CoverageModality =
  | "Drug"
  | "Drug Combo"
  | "CRISPR"
  | "Dual-CRISPR"
  | "Cytokine"
  | "Clinical";

export interface WetLabDatasetRef {
  id: string;
  name: string;
  modality: string;
  modalityTag: CoverageModality;
  assay: string;
  measured: string;
  inSilicoFocus: string;
  url: string;
}

export interface CoverageEntry {
  id: string;
  status: "wetlab" | "published" | "queued";
  status_label: string;
  label: string;
  dataset: string;
  cell_context: string;
  modality: CoverageModality;
  perturbation_type: string;
  drugs: string[];
  genes: string[];
  provenance: string;
  provenance_url: string;
  action_url: string;
  priority_tier?: string;
  campaign_id?: string;
  wet_lab_n_cells?: number;
  consensus_at?: string | null;
}

export interface CoverageDatasetSummary extends WetLabDatasetRef {
  wetlab_entries: number;
  published_predictions: number;
  queued_gaps: number;
}

export interface CoverageCatalog {
  epistemic_notice: string;
  summary: {
    wetlab_datasets_count: number;
    wetlab_measured_entries: number;
    wetlab_catalog_perturbations: number;
    wetlab_viewable_a549_profiles: number;
    summary_label: string;
    published_predictions: number;
    queued_gaps: number;
    total_entries: number;
  };
  datasets: CoverageDatasetSummary[];
  entries: CoverageEntry[];
}

export const TIPS = {
  MEAN_RBO:
    "Rank-Biased Overlap: when replicate GPU runs exist, measures whether they place top genes in similar order.",
  MEAN_PEARSON:
    "Correlation of predicted gene changes across replicate GPU runs (-1 to +1; Single-pass for 1-run predictions).",
  LFC:
    "Log2 Fold Change: +1.0 = 2x higher, +2.0 = 4x higher, -1.0 = cut in half, -2.0 = 75% shut off.",
  BASELINE_EXPR: "Gene activity level before adding the drug or edit.",
  PREDICTED_EXPR: "Predicted gene activity level after the perturbation.",
  IN_SILICO_RUN:
    "Generated by google/cellgemma-e4b (bf16, T=0.7) and decoded in-browser from compact ~8 KB Stage-1 gene ranks.",
  STAGE1_PACKED:
    "Lossless compressed integer gene-ID list (~8 KB) decoded on-the-fly in your browser.",
} as const;

export function tip(label: string, explanation: string, below = false): string {
  return `<span class="tip${below ? " tip-below" : ""}" tabindex="0" data-tip="${escHtml(explanation)}">${label}</span>`;
}

export const WET_LAB_DATASETS: WetLabDatasetRef[] = [
  {
    id: "tahoe",
    name: "Tahoe-100M",
    modality: "Small-molecule drugs",
    modalityTag: "Drug",
    assay: "scRNA-seq (50 cancer lines)",
    measured: "379 drugs × 50 cancer lines (~100M cells across 3 doses)",
    inSilicoFocus: "Small molecules and combinations with gaps in our coverage",
    url: "https://doi.org/10.1101/2025.02.20.639398",
  },
  {
    id: "l1000",
    name: "LINCS L1000",
    modality: "Small molecules + genetic",
    modalityTag: "Drug",
    assay: "Bulk chemical & landmark transcriptomics",
    measured: "20,000+ compounds & shRNA/ORF signatures across cancer cell lines",
    inSilicoFocus: "Single-cell context transfer & full 20k-gene expansion",
    url: "https://doi.org/10.1016/j.cell.2017.10.049",
  },
  {
    id: "emeraldbay",
    name: "EmeraldBay",
    modality: "Combination cancer pharmacology",
    modalityTag: "Drug Combo",
    assay: "scRNA-seq chemical & combination screen",
    measured: "Single-cell combination cancer pharmacology panels",
    inSilicoFocus: "Out-of-panel drug combinations, dose & cell-line generalizations",
    url: "https://huggingface.co/datasets",
  },
  {
    id: "sciplex",
    name: "SciPlex 3",
    modality: "Small-molecule drugs",
    modalityTag: "Drug",
    assay: "Combinatorial indexing scRNA-seq (A549/K562/MCF7)",
    measured: "188 compounds across A549, K562, and MCF7 dose-response curves",
    inSilicoFocus: "Unmeasured drug pairs & resistance-escape combinations",
    url: "https://doi.org/10.1126/science.aax6234",
  },
  {
    id: "replogle/nadig",
    name: "Replogle / Nadig",
    modality: "CRISPRi single-gene",
    modalityTag: "CRISPR",
    assay: "Genome-scale Perturb-seq CRISPRi",
    measured: "Genome-scale CRISPRi in HepG2, Jurkat, K562, and RPE1",
    inSilicoFocus: "Unmeasured dual-CRISPR genetic interactions & epistasis",
    url: "https://doi.org/10.1016/j.cell.2022.05.013",
  },
  {
    id: "vcc",
    name: "Arc Virtual Cell Challenge (VCC)",
    modality: "hESC CRISPRi perturbation",
    modalityTag: "CRISPR",
    assay: "hESC Perturb-seq benchmark",
    measured: "Standardized H1-hESC CRISPRi reference perturbation splits",
    inSilicoFocus: "Cross-lineage unseen target predictions & calibration",
    url: "https://virtualcellchallenge.org",
  },
  {
    id: "norman",
    name: "Norman 2019",
    modality: "Pairwise CRISPRa",
    modalityTag: "Dual-CRISPR",
    assay: "Combinatorial Perturb-seq (K562)",
    measured: "131 pairwise CRISPRa gene pairs + single activation controls in K562",
    inSilicoFocus: "Million-pair combinatorial space beyond the 131 measured pairs",
    url: "https://doi.org/10.1126/science.aax4438",
  },
  {
    id: "parse",
    name: "Parse 10M PBMC",
    modality: "Cytokines / biologics",
    modalityTag: "Cytokine",
    assay: "Split-pool scRNA-seq (PBMC)",
    measured: "90 cytokines × 12 human donors (10M primary immune cells)",
    inSilicoFocus: "Unmeasured cytokine combinations & immune-modulator pairs",
    url: "https://www.parsebiosciences.com",
  },
  {
    id: "dong",
    name: "Dong Immune / PBMC Cytokines",
    modality: "PBMC cytokines & immune CRISPR",
    modalityTag: "Cytokine",
    assay: "Single-cell PBMC cytokine & T-cell Perturb-seq",
    measured: "Primary PBMC cytokine responses & immunotherapy target screens",
    inSilicoFocus: "Combinatorial checkpoint, cytokine & exhaustion-reversal edits",
    url: "https://doi.org/10.1016/j.cell.2019.07.044",
  },
  {
    id: "tisch",
    name: "TISCH2",
    modality: "Clinical tumor cohorts",
    modalityTag: "Clinical",
    assay: "Curated clinical tumor scRNA-seq TME atlas",
    measured: "190+ clinical tumor microenvironment cohorts across cancer types",
    inSilicoFocus: "Cell-state baseline conditioning for in silico drug screens",
    url: "https://doi.org/10.1093/nar/gkac959",
  },
];

export function renderWetLabMatrixSection(): string {
  const rows = WET_LAB_DATASETS.map(
    (d) => `<tr>
      <td class="mono"><a href="${escHtml(d.url)}" target="_blank" rel="noopener"><strong>${escHtml(d.id)}</strong></a><div class="muted" style="font-size:0.78rem;">${escHtml(d.name)}</div></td>
      <td><span class="badge badge-wetlab">${escHtml(d.modality)}</span><div class="muted" style="font-size:0.78rem;margin-top:4px;">${escHtml(d.assay)}</div></td>
      <td style="font-size:0.84rem;color:#cbd5e1;">${escHtml(d.measured)}</td>
      <td style="font-size:0.84rem;color:var(--emerald);">${escHtml(d.inSilicoFocus)}</td>
    </tr>`
  ).join("");

  return `
    <div class="section-title" id="wetlab-matrix">
      <span>Wet-Lab Ground-Truth Reference &amp; Exclusion Matrix (10 Training Datasets)</span>
      <a href="/bounties" style="font-size:0.86rem;">Test against exclusion guard &rarr;</a>
    </div>
    <section class="card" style="overflow-x:auto;">
      <p class="muted" style="font-size:0.86rem;margin:0 0 12px;">
        Canonical dataset IDs preserved for pathway/diff inspection and automated wet-lab deduplication. Pairs already measured in these 10 public wet-lab atlases are indexed in <code>exclusion_index</code> so volunteer GPUs focus strictly on unmeasured biology.
      </p>
      <table>
        <thead>
          <tr><th>Canonical Dataset ID</th><th>Modality &amp; Assay</th><th>Already Measured (Wet-Lab Ground Truth)</th><th>VirtualCellAtHome In Silico Frontier</th></tr>
        </thead>
        <tbody>${rows}</tbody>
      </table>
    </section>
  `;
}

export function escHtml(value: unknown): string {
  return String(value ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

export function perturbationLabel(jsonStr: string, fallback: string): string {
  try {
    const obj = JSON.parse(jsonStr) as Record<string, unknown>;
    if (typeof obj.label === "string" && obj.label.trim()) return obj.label;
    if (typeof obj.drug === "string") return obj.dose ? `${obj.drug} (${obj.dose})` : obj.drug;
    if (Array.isArray(obj.drugs)) return obj.drugs.join(" + ");
    if (Array.isArray(obj.targets)) return obj.targets.join(" + ");
  } catch {
    // ignore
  }
  return fallback;
}

/**
 * Extract clean drug names from perturbation_json for clickable `/drug/:name` links.
 */
export function extractDrugNames(jsonStr: string | undefined, perturbationType?: string): string[] {
  if (!jsonStr) return [];
  if (perturbationType === "crispr") return [];
  try {
    const obj = JSON.parse(jsonStr) as Record<string, unknown>;
    if (Array.isArray(obj.targets) && !obj.drug && !obj.drugs) return [];
    const names: string[] = [];
    if (typeof obj.drug === "string" && obj.drug.trim()) {
      names.push(obj.drug.trim());
    }
    if (Array.isArray(obj.drugs)) {
      for (const d of obj.drugs) {
        if (typeof d === "string" && d.trim()) names.push(d.trim());
      }
    }
    if (names.length === 0 && typeof obj.label === "string" && (perturbationType === "drug" || perturbationType === "combo" || perturbationType === "bounty")) {
      // Parse e.g. "Panobinostat (1 uM) + Trametinib (0.5 uM)"
      const parts = obj.label.split("+");
      for (const p of parts) {
        const cleaned = p.replace(/\([^)]*\)/g, "").trim();
        if (cleaned && !/crispr/i.test(cleaned)) names.push(cleaned);
      }
    }
    return Array.from(new Set(names));
  } catch {
    return [];
  }
}

export function renderDrugPillsHtml(drugs: string[]): string {
  if (!drugs.length) return "";
  return drugs
    .map(
      (d) =>
        `<a class="drug-chip" href="/drug/${encodeURIComponent(d)}" title="Open NIH PubChem drug explainer for ${escHtml(d)}">${escHtml(d)}</a>`
    )
    .join(" ");
}

const BASE_CSS = `
/* ==========================================================================
   VirtualCellAtHome Design System v2 — "Bioluminescent Lab Notebook"
   Chrome recedes, evidence glows. All legacy class names preserved.
   ========================================================================== */
:root {
  color-scheme: light;
  /* Light Lab Notebook (default) */
  --bg: #f5f7fb;
  --bg-elev: #eef2f8;
  --surface-1: #ffffff;
  --surface-2: #f1f5f9;
  --surface-3: #e8eef6;
  --card: #ffffff;
  --card-hover: #f8fafc;
  --edge: rgba(255, 255, 255, 0.9);
  --edge-hi: rgba(255, 255, 255, 1);
  --border: rgba(15, 23, 42, 0.12);
  --border-strong: rgba(15, 23, 42, 0.22);
  /* Text */
  --text: #0f172a;
  --text-2: #334155;
  --muted: #475569;
  --faint: #64748b;
  /* Semantic accents */
  --emerald: #059669;
  --cyan: #0284c7;
  --amber: #b45309;
  --rose: #be123c;
  --indigo: #4f46e5;
  --accent-grad: linear-gradient(120deg, #0ea5e9 0%, #10b981 100%);
  --tier-fast: var(--amber);
  --tier-full: var(--emerald);
  --tier-wet: var(--cyan);
  --up: #059669;
  --down: #e11d48;
  /* Type */
  --font-display: 'Fraunces', 'Iowan Old Style', Georgia, serif;
  --font-sans: 'Inter', system-ui, -apple-system, 'Segoe UI', Roboto, sans-serif;
  --font-mono: 'JetBrains Mono', ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  --mono: var(--font-mono);
  /* Shape & depth */
  --r-sm: 8px;
  --r-md: 12px;
  --r-lg: 18px;
  --r-xl: 24px;
  --shadow-1: 0 1px 2px rgba(15, 23, 42, 0.06), 0 6px 18px -10px rgba(15, 23, 42, 0.10);
  --shadow-2: 0 2px 6px rgba(15, 23, 42, 0.08), 0 16px 36px -18px rgba(15, 23, 42, 0.16);
  --ring: 0 0 0 3px rgba(2, 132, 199, 0.28);
  --ease: cubic-bezier(0.2, 0.7, 0.2, 1);
  --maxw: 100%;
}

html[data-theme="dark"] {
  color-scheme: dark;
  --bg: #05070d;
  --bg-elev: #0a0e18;
  --surface-1: #0b101b;
  --surface-2: #0f1522;
  --surface-3: #141b2b;
  --card: linear-gradient(180deg, rgba(20, 27, 43, 0.72), rgba(11, 16, 27, 0.78));
  --card-hover: rgba(20, 27, 43, 0.92);
  --edge: rgba(255, 255, 255, 0.06);
  --edge-hi: rgba(255, 255, 255, 0.10);
  --border: rgba(148, 163, 184, 0.13);
  --border-strong: rgba(148, 163, 184, 0.24);
  --text: #e8edf5;
  --text-2: #c3cddd;
  --muted: #8a97ab;
  --faint: #5e6b80;
  --emerald: #3ee0a5;
  --cyan: #4cc4ff;
  --amber: #f7c25c;
  --rose: #ff7d8f;
  --indigo: #9aa6ff;
  --accent-grad: linear-gradient(120deg, #4cc4ff 0%, #3ee0a5 100%);
  --up: #3ee0a5;
  --down: #ff7d8f;
  --shadow-1: 0 1px 0 var(--edge) inset, 0 8px 24px -12px rgba(0, 0, 0, 0.6);
  --shadow-2: 0 1px 0 var(--edge-hi) inset, 0 24px 60px -24px rgba(0, 0, 0, 0.75);
  --ring: 0 0 0 3px rgba(76, 196, 255, 0.35);
}

* { box-sizing: border-box; }
html { -webkit-text-size-adjust: 100%; scroll-behavior: smooth; }
html, body { overflow-x: clip; }
.container > *, .card { min-width: 0; max-width: 100%; }
html, body {
  margin: 0; padding: 0;
  background-color: var(--bg);
  background-image:
    radial-gradient(900px 520px at 12% -8%, rgba(76, 196, 255, 0.09), transparent 62%),
    radial-gradient(760px 460px at 92% -6%, rgba(62, 224, 165, 0.07), transparent 60%),
    radial-gradient(rgba(148, 163, 184, 0.06) 1px, transparent 1px);
  background-size: auto, auto, 28px 28px;
  background-attachment: fixed, fixed, fixed;
  color: var(--text);
  font-family: var(--font-sans);
  font-size: 15.5px;
  line-height: 1.6;
  font-feature-settings: "cv11", "ss01", "tnum";
  -webkit-font-smoothing: antialiased;
  -moz-osx-font-smoothing: grayscale;
  min-height: 100vh;
}
::selection { background: rgba(76, 196, 255, 0.28); color: #fff; }
h1, h2, h3, h4 { color: var(--text); letter-spacing: -0.01em; }
h1, h2 { font-family: var(--font-display); font-weight: 600; font-optical-sizing: auto; }
h3, h4 { font-family: var(--font-sans); font-weight: 650; }
p { color: var(--text-2); }
strong { color: var(--text); font-weight: 650; }
code, kbd, samp {
  font-family: var(--font-mono); font-size: 0.86em;
  background: rgba(148, 163, 184, 0.10); border: 1px solid var(--border);
  padding: 0.08em 0.38em; border-radius: 6px; color: #dbe5f3;
}
pre code { background: none; border: 0; padding: 0; }
a { color: var(--cyan); text-decoration: none; transition: color 0.15s var(--ease); }
a:hover { color: #8fdcff; text-decoration: underline; text-underline-offset: 3px; text-decoration-thickness: 1px; }
:focus-visible { outline: none; box-shadow: var(--ring); border-radius: 6px; }
hr { border: 0; height: 1px; background: var(--border); margin: 24px 0; }
img, svg, canvas { max-width: 100%; }

/* ---------- Research notice + header ---------- */
.disclaimer-inline {
  color: #92400e;
  font-size: 0.74rem;
  font-weight: 400;
  letter-spacing: 0.02em;
  line-height: 1.35;
}
html[data-theme="dark"] .disclaimer-inline { color: #e9cf95; }
.topbar {
  position: sticky; top: 0; z-index: 50;
  background: rgba(5, 7, 13, 0.72);
  backdrop-filter: saturate(160%) blur(14px);
  -webkit-backdrop-filter: saturate(160%) blur(14px);
  border-bottom: 1px solid var(--border);
}
.topbar-inner {
  max-width: var(--maxw); margin: 0 auto; padding: 10px 22px;
  display: flex; align-items: center; justify-content: space-between; gap: 18px;
}
.brand-group { display: flex; align-items: center; gap: 14px; min-width: 0; }
.brand {
  display: inline-flex; align-items: center; gap: 10px;
  font-family: var(--font-display); font-weight: 650; font-size: 1.14rem; color: var(--text);
  letter-spacing: -0.015em; white-space: nowrap;
}
.brand:hover { text-decoration: none; color: #fff; }
.brand-dot {
  width: 22px; height: 22px; border-radius: 7px; flex: none;
  background:
    radial-gradient(circle at 34% 34%, #ffffff 0 9%, transparent 10%),
    radial-gradient(circle at 50% 50%, rgba(62, 224, 165, 0.95) 0 26%, transparent 27%),
    conic-gradient(from 210deg, #4cc4ff, #3ee0a5, #4cc4ff);
  box-shadow: 0 0 0 1px rgba(255,255,255,0.08) inset, 0 0 18px rgba(62, 224, 165, 0.35);
}
.arena-switcher {
  display: inline-flex; align-items: center; gap: 2px;
  background: rgba(15, 21, 34, 0.8); border: 1px solid var(--border);
  border-radius: 999px; padding: 2px; font-size: 0.70rem; font-family: var(--font-mono);
}
.arena-pill { padding: 3px 9px; border-radius: 999px; color: var(--muted); transition: all 0.15s var(--ease); }
.arena-pill:hover { color: var(--text); text-decoration: none; }
.arena-pill.active { background: rgba(62, 224, 165, 0.12); color: var(--emerald); font-weight: 600; }
.nav { display: flex; align-items: center; gap: 2px; }
.nav a, .nav summary {
  color: var(--muted); font-size: 0.84rem; font-weight: 500;
  padding: 6px 9px; border-radius: 9px; transition: color 0.15s var(--ease), background 0.15s var(--ease);
  white-space: nowrap; cursor: pointer; list-style: none;
}
.nav summary::-webkit-details-marker { display: none; }
.nav a:hover, .nav summary:hover { color: var(--text); background: rgba(148, 163, 184, 0.08); text-decoration: none; }
.nav a.active { color: var(--text); background: rgba(148, 163, 184, 0.10); box-shadow: 0 0 0 1px var(--border) inset; }
.nav a.nav-cta {
  margin-left: 8px; color: #04130e; font-weight: 650;
  background: var(--accent-grad);
  box-shadow: 0 6px 20px -8px rgba(62, 224, 165, 0.7);
}
.nav a.nav-cta:hover, .nav a.nav-cta.active { color: #04130e; filter: brightness(1.07); background: var(--accent-grad); }
.nav a.nav-ghost { color: var(--text-2); box-shadow: 0 0 0 1px var(--border-strong) inset; margin-left: 6px; }
.nav-more { position: relative; }
.nav-more[open] > summary { color: var(--text); background: rgba(148, 163, 184, 0.10); }
.nav-more summary::after { content: "▾"; font-size: 0.7em; margin-left: 5px; opacity: 0.7; }
.nav-menu {
  position: absolute; right: 0; top: calc(100% + 8px); min-width: 240px; z-index: 60;
  background: rgba(12, 17, 28, 0.98); border: 1px solid var(--border-strong);
  border-radius: var(--r-md); padding: 6px; box-shadow: var(--shadow-2);
  display: grid; gap: 1px;
}
.nav-menu a { display: block; padding: 8px 10px; border-radius: 8px; }
.nav-menu .nav-menu-label {
  font-family: var(--font-mono); font-size: 0.66rem; letter-spacing: 0.1em; text-transform: uppercase;
  color: var(--faint); padding: 8px 10px 4px;
}
.nav-toggle { display: none; }
@media (max-width: 1080px) {
  .arena-switcher { display: none; }
}
@media (max-width: 1120px) {
  .topbar-inner { flex-wrap: wrap; padding: 10px 16px; }
  .nav-toggle { display: inline-flex; }
  .nav-toggle summary {
    list-style: none; cursor: pointer; padding: 7px 12px; border-radius: 9px;
    border: 1px solid var(--border-strong); color: var(--text-2); font-size: 0.86rem; font-weight: 550;
  }
  .nav-toggle summary::-webkit-details-marker { display: none; }
  .nav { display: none; width: 100%; flex-direction: column; align-items: stretch; gap: 2px; padding-top: 6px; }
  .nav-toggle[open] ~ .nav { display: flex; }
  .nav a, .nav summary { padding: 11px 12px; font-size: 0.95rem; }
  .nav a.nav-cta, .nav a.nav-ghost { margin: 6px 0 0; text-align: center; }
  .nav-more .nav-menu { position: static; box-shadow: none; margin-top: 4px; }
}

/* ---------- Layout ---------- */
.container { max-width: var(--maxw); margin: 0 auto; padding: 12px 18px 48px; }
@media (max-width: 640px) { .container { padding: 10px 12px 40px; } }

.hero {
  position: relative; overflow: hidden;
  background:
    radial-gradient(600px 260px at 88% 0%, rgba(62, 224, 165, 0.10), transparent 70%),
    radial-gradient(520px 260px at 0% 100%, rgba(76, 196, 255, 0.08), transparent 70%),
    linear-gradient(180deg, rgba(20, 27, 43, 0.75), rgba(10, 14, 24, 0.85));
  border: 1px solid var(--border);
  border-radius: var(--r-xl); padding: 44px 40px; margin-bottom: 28px;
  box-shadow: var(--shadow-2);
}
.hero::before {
  content: ""; position: absolute; inset: 0; pointer-events: none;
  background-image: linear-gradient(rgba(148,163,184,0.05) 1px, transparent 1px), linear-gradient(90deg, rgba(148,163,184,0.05) 1px, transparent 1px);
  background-size: 44px 44px;
  mask-image: radial-gradient(ellipse at 70% 10%, #000 0%, transparent 65%);
  -webkit-mask-image: radial-gradient(ellipse at 70% 10%, #000 0%, transparent 65%);
}
.hero > * { position: relative; }
.hero h1 {
  font-family: var(--font-display); font-weight: 600;
  font-size: clamp(2.0rem, 4.4vw, 3.35rem); line-height: 1.06; letter-spacing: -0.025em;
  margin: 0 0 16px; max-width: 22ch;
}
.hero h1 em, .hero h1 .grad {
  font-style: italic; background: var(--accent-grad); -webkit-background-clip: text; background-clip: text; color: transparent;
}
.hero p.lead { color: var(--text-2); font-size: 1.02rem; line-height: 1.55; max-width: none; margin: 0 0 18px; }
@media (max-width: 640px) { .hero { padding: 28px 20px; border-radius: var(--r-lg); } }

.eyebrow {
  display: inline-flex; align-items: center; gap: 8px;
  font-family: var(--font-mono); font-size: 0.70rem; letter-spacing: 0.08em; text-transform: uppercase;
  color: var(--emerald); background: rgba(62, 224, 165, 0.08);
  border: 1px solid rgba(62, 224, 165, 0.22);
  padding: 5px 11px; border-radius: 999px; margin-bottom: 16px;
}
.eyebrow::before { content: ""; width: 6px; height: 6px; border-radius: 999px; background: currentColor; box-shadow: 0 0 10px currentColor; }

/* ---------- Buttons ---------- */
.btn-row { display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }
.btn {
  display: inline-flex; align-items: center; justify-content: center; gap: 8px; cursor: pointer;
  font-family: var(--font-sans); font-weight: 600; font-size: 0.9rem; letter-spacing: -0.005em;
  padding: 10px 17px; min-height: 40px; border-radius: 11px;
  border: 1px solid var(--border-strong);
  background: rgba(20, 27, 43, 0.7); color: var(--text);
  box-shadow: 0 1px 0 var(--edge) inset;
  transition: transform 0.15s var(--ease), background 0.15s var(--ease), border-color 0.15s var(--ease), filter 0.15s var(--ease);
}
.btn:hover { background: rgba(30, 39, 60, 0.9); border-color: rgba(148, 163, 184, 0.38); text-decoration: none; color: var(--text); transform: translateY(-1px); }
.btn:active { transform: translateY(0); }
.btn:disabled, .btn[disabled] { opacity: 0.5; cursor: not-allowed; transform: none; }
.btn-sm { padding: 6px 11px; min-height: 32px; font-size: 0.79rem; border-radius: 9px; }
.btn-primary {
  background: var(--accent-grad); border-color: transparent; color: #03140e;
  box-shadow: 0 1px 0 rgba(255,255,255,0.35) inset, 0 10px 28px -12px rgba(62, 224, 165, 0.75);
}
.btn-primary:hover { filter: brightness(1.06) saturate(1.05); color: #03140e; background: var(--accent-grad); }

/* ---------- Grids & cards ---------- */
.grid { display: grid; gap: 12px; }
.grid-2 { grid-template-columns: repeat(auto-fit, minmax(min(100%, 340px), 1fr)); }
.grid-3 { grid-template-columns: repeat(auto-fit, minmax(min(100%, 270px), 1fr)); }
.grid-4 { grid-template-columns: repeat(auto-fit, minmax(min(100%, 200px), 1fr)); }
.card {
  background: var(--card); border: 1px solid var(--border);
  border-radius: var(--r-md); padding: 14px 16px;
  box-shadow: var(--shadow-1);
  transition: border-color 0.2s var(--ease), transform 0.2s var(--ease), box-shadow 0.2s var(--ease);
}
a.card:hover, .card.is-link:hover { border-color: rgba(148, 163, 184, 0.32); transform: translateY(-2px); box-shadow: var(--shadow-2); text-decoration: none; }
.card h2 { font-family: var(--font-display); font-weight: 600; font-size: 1.24rem; margin: 0 0 8px; letter-spacing: -0.015em; }
.card h3 { font-family: var(--font-sans); font-weight: 650; font-size: 1.0rem; margin: 0 0 6px; }
.stat-val {
  font-family: var(--font-display); font-weight: 600; font-size: 1.45rem;
  color: var(--text); line-height: 1.05; letter-spacing: -0.02em; font-variant-numeric: tabular-nums;
}
.stat-label { font-family: var(--font-mono); font-size: 0.66rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.08em; margin-bottom: 2px; }

/* ---------- Badges & chips ---------- */
.badge {
  display: inline-flex; align-items: center; gap: 6px;
  font-family: var(--font-mono); font-size: 0.68rem; font-weight: 600; letter-spacing: 0.04em;
  padding: 4px 9px; border-radius: 999px; border: 1px solid var(--border-strong);
  background: rgba(20, 27, 43, 0.7); color: var(--text-2); line-height: 1.3;
}
.badge-wetlab { color: var(--cyan); border-color: rgba(76, 196, 255, 0.30); background: rgba(76, 196, 255, 0.08); }
.badge-consensus { color: var(--emerald); border-color: rgba(62, 224, 165, 0.30); background: rgba(62, 224, 165, 0.08); }
.badge-baseline { color: var(--amber); border-color: rgba(247, 194, 92, 0.30); background: rgba(247, 194, 92, 0.08); }
.badge-down { color: var(--rose); border-color: rgba(255, 125, 143, 0.30); background: rgba(255, 125, 143, 0.08); }
.drug-chip, .gene-chip {
  display: inline-flex; align-items: center; gap: 4px;
  font-family: var(--font-mono); font-size: 0.72rem; font-weight: 600;
  padding: 2px 8px; border-radius: 7px; cursor: pointer;
  border: 1px solid rgba(76, 196, 255, 0.24);
  background: rgba(76, 196, 255, 0.07); color: #9fdcff;
  transition: all 0.15s var(--ease);
}
.drug-chip:hover, .gene-chip:hover { background: rgba(76, 196, 255, 0.16); border-color: rgba(76, 196, 255, 0.5); text-decoration: none; color: #d4efff; }
.gene-chip-up { color: var(--up); border-color: rgba(62, 224, 165, 0.26); background: rgba(62, 224, 165, 0.07); }
.gene-chip-down { color: var(--down); border-color: rgba(255, 125, 143, 0.26); background: rgba(255, 125, 143, 0.07); }

.code-block {
  background: #04060b; border: 1px solid var(--border); border-radius: var(--r-md);
  padding: 15px 18px; font-family: var(--font-mono); font-size: 0.82rem; line-height: 1.6;
  overflow-x: auto; color: #d7e2f0; margin: 12px 0; box-shadow: 0 1px 0 var(--edge) inset;
}
.section-title {
  font-family: var(--font-display); font-weight: 600; font-size: 1.6rem; letter-spacing: -0.02em;
  margin: 48px 0 16px;
  display: flex; align-items: baseline; justify-content: space-between; gap: 12px; flex-wrap: wrap;
}
.section-title a { font-family: var(--font-sans); font-size: 0.86rem; font-weight: 550; }
.section-kicker { font-family: var(--font-mono); font-size: 0.7rem; letter-spacing: 0.1em; text-transform: uppercase; color: var(--muted); display: block; margin-bottom: 6px; }
.muted { color: var(--muted); }
.mono { font-family: var(--font-mono); }

/* ---------- Tables & forms ---------- */
table { width: 100%; border-collapse: separate; border-spacing: 0; font-size: 0.875rem; font-variant-numeric: tabular-nums; }
th, td { padding: 11px 12px; text-align: left; border-bottom: 1px solid var(--border); vertical-align: top; }
thead th {
  color: var(--muted); font-family: var(--font-mono); font-size: 0.66rem; font-weight: 600;
  text-transform: uppercase; letter-spacing: 0.09em; background: rgba(11, 16, 27, 0.6);
  position: sticky; top: 0; z-index: 1;
}
tbody tr { transition: background 0.12s var(--ease); }
tbody tr:hover td { background: rgba(148, 163, 184, 0.045); }
tr.clickable-row { cursor: pointer; }
input, select, textarea {
  width: 100%; padding: 10px 12px; min-height: 40px; border-radius: 10px;
  background: rgba(5, 8, 14, 0.85); border: 1px solid var(--border-strong);
  color: var(--text); font-family: var(--font-sans); font-size: 0.9rem;
  transition: border-color 0.15s var(--ease), box-shadow 0.15s var(--ease);
}
input::placeholder, textarea::placeholder { color: var(--faint); }
input { text-overflow: ellipsis; }
select::-ms-expand { display: none; }
@media (max-width: 720px) {
  table { display: block; max-width: 100%; overflow-x: auto; -webkit-overflow-scrolling: touch; }
  th, td { white-space: nowrap; }
}
input:hover, select:hover, textarea:hover { border-color: rgba(148, 163, 184, 0.36); }
input:focus, select:focus, textarea:focus { outline: none; border-color: rgba(76, 196, 255, 0.6); box-shadow: var(--ring); }
input[type="checkbox"], input[type="radio"] { width: auto; min-height: 0; accent-color: var(--emerald); }
select { color-scheme: light; padding-right: 28px; white-space: nowrap; text-overflow: ellipsis; overflow: hidden; cursor: pointer; }
select option, select optgroup { background: #ffffff; color: #0f172a; }
html[data-theme="dark"] select { color-scheme: dark; }
html[data-theme="dark"] select option, html[data-theme="dark"] select optgroup { background: #0b101b; color: #e8edf5; }
label { display: block; font-size: 0.8rem; color: var(--text-2); margin-bottom: 6px; font-weight: 550; }
.bar-row { display: grid; grid-template-columns: 92px 1fr 72px; align-items: center; gap: 10px; margin: 5px 0; font-family: var(--font-mono); font-size: 0.78rem; }
.bar-track { height: 8px; background: rgba(148, 163, 184, 0.10); border-radius: 999px; overflow: hidden; }
.bar-fill-up { height: 100%; background: linear-gradient(90deg, rgba(62,224,165,0.55), var(--up)); border-radius: 999px; }
.bar-fill-down { height: 100%; background: linear-gradient(90deg, rgba(255,125,143,0.55), var(--down)); border-radius: 999px; }

/* ---------- Tooltips ---------- */
.tip { position: relative; display: inline-flex; align-items: center; border-bottom: 1px dotted rgba(148, 163, 184, 0.55); cursor: help; outline: none; }
.tip::after {
  content: attr(data-tip); position: absolute; left: 50%; bottom: calc(100% + 9px);
  transform: translateX(-50%) translateY(4px); width: max-content; max-width: 290px;
  white-space: normal; text-transform: none; letter-spacing: normal;
  font-family: var(--font-sans); font-size: 0.78rem; font-weight: 400; line-height: 1.5; color: var(--text);
  background: rgba(10, 14, 24, 0.98); border: 1px solid var(--border-strong);
  border-radius: 10px; padding: 9px 12px; box-shadow: var(--shadow-2);
  opacity: 0; visibility: hidden; pointer-events: none;
  transition: opacity 0.14s var(--ease), transform 0.14s var(--ease); z-index: 90;
}
.tip.tip-below::after { bottom: auto; top: calc(100% + 9px); transform: translateX(-50%) translateY(-4px); }
.tip:hover::after, .tip:focus::after, .tip:focus-visible::after { opacity: 1; visibility: visible; transform: translateX(-50%) translateY(0); }

/* ---------- Pathway gauges & compare ---------- */
.gauge-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 310px), 1fr)); gap: 10px; }
.gauge-row { background: rgba(5, 8, 14, 0.55); border: 1px solid var(--border); border-radius: var(--r-md); padding: 11px 13px; }
.gauge-head { display: flex; justify-content: space-between; align-items: center; gap: 8px; font-size: 0.82rem; margin-bottom: 7px; }
.gauge-track { position: relative; height: 8px; background: rgba(148, 163, 184, 0.10); border-radius: 999px; overflow: hidden; margin-bottom: 7px; }
.gauge-center { position: absolute; left: 50%; top: 0; bottom: 0; width: 1px; background: rgba(232, 237, 245, 0.32); }
.gauge-fill-pos { position: absolute; left: 50%; top: 0; bottom: 0; background: linear-gradient(90deg, rgba(62,224,165,0.5), var(--up)); border-radius: 0 999px 999px 0; }
.gauge-fill-neg { position: absolute; right: 50%; top: 0; bottom: 0; background: linear-gradient(270deg, rgba(255,125,143,0.5), var(--down)); border-radius: 999px 0 0 999px; }
.gauge-drivers { display: flex; flex-wrap: wrap; gap: 4px; align-items: center; font-size: 0.72rem; }
.cmp-dual-wrap { display: flex; flex-direction: column; gap: 3px; min-width: 150px; }
.cmp-dual-track { position: relative; height: 6px; background: rgba(148, 163, 184, 0.12); border-radius: 999px; overflow: hidden; }
.cmp-bar-a-pos { position: absolute; left: 50%; top: 0; bottom: 0; background: var(--cyan); border-radius: 0 999px 999px 0; }
.cmp-bar-a-neg { position: absolute; right: 50%; top: 0; bottom: 0; background: #2a8fc4; border-radius: 999px 0 0 999px; }
.cmp-bar-b-pos { position: absolute; left: 50%; top: 0; bottom: 0; background: var(--amber); border-radius: 0 999px 999px 0; }
.cmp-bar-b-neg { position: absolute; right: 50%; top: 0; bottom: 0; background: #e2566c; border-radius: 999px 0 0 999px; }
.mover-list { display: flex; flex-wrap: wrap; gap: 6px; }
.mover-chip {
  display: inline-flex; align-items: center; gap: 6px; padding: 4px 9px; border-radius: 8px;
  font-size: 0.75rem; font-family: var(--font-mono); cursor: pointer;
  background: rgba(15, 21, 34, 0.85); border: 1px solid var(--border); color: var(--text);
  transition: border-color 0.15s var(--ease);
}
.mover-chip:hover { border-color: rgba(76, 196, 255, 0.5); }
.mover-shared { border-color: rgba(62, 224, 165, 0.34); }
.mover-opposite { border-color: rgba(247, 194, 92, 0.38); }

/* ---------- Panels & lists ---------- */
.explainer-panel {
  background: linear-gradient(180deg, rgba(20, 27, 43, 0.8), rgba(10, 14, 24, 0.85));
  border: 1px solid var(--border-strong); border-radius: var(--r-lg);
  padding: 20px 22px; margin-bottom: 20px; box-shadow: var(--shadow-1);
}
.twin-card, .tier-card {
  background: rgba(5, 8, 14, 0.55); border: 1px solid var(--border);
  border-radius: var(--r-md); padding: 14px 15px;
  transition: border-color 0.15s var(--ease), background 0.15s var(--ease), transform 0.15s var(--ease);
}
.twin-card { cursor: pointer; }
.twin-card:hover { border-color: rgba(62, 224, 165, 0.4); background: rgba(15, 21, 34, 0.85); transform: translateY(-1px); }
.rank-item {
  display: flex; justify-content: space-between; align-items: center; gap: 10px;
  padding: 9px 12px; border-radius: 10px; background: rgba(5, 8, 14, 0.55); border: 1px solid var(--border);
  cursor: pointer; transition: border-color 0.15s var(--ease), background 0.15s var(--ease);
}
.rank-item:hover, .rank-item.active { border-color: rgba(62, 224, 165, 0.42); background: rgba(62, 224, 165, 0.06); }
.badge-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 175px), 1fr)); gap: 12px; }
.medallion-card {
  background: rgba(10, 14, 24, 0.8); border: 1px solid rgba(62, 224, 165, 0.28);
  border-radius: var(--r-md); padding: 16px 12px;
  display: flex; flex-direction: column; align-items: center; text-align: center; gap: 6px;
}
.medallion-card.medallion-locked { border-color: var(--border); opacity: 0.5; filter: grayscale(0.8); }

/* ---------- Tabs, pills, presets ---------- */
.mode-tabs { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 170px), 1fr)); gap: 8px; margin-bottom: 16px; }
.mode-tab {
  background: rgba(10, 14, 24, 0.7); border: 1px solid var(--border-strong); border-radius: var(--r-md);
  padding: 11px 13px; color: var(--muted); font-family: var(--font-sans); font-size: 0.86rem; font-weight: 600;
  cursor: pointer; text-align: left; transition: all 0.15s var(--ease);
}
.mode-tab:hover { border-color: rgba(76, 196, 255, 0.45); color: var(--text); }
.mode-tab.active { background: rgba(62, 224, 165, 0.08); border-color: rgba(62, 224, 165, 0.5); color: var(--text); box-shadow: 0 0 0 1px rgba(62,224,165,0.18) inset; }
.preset-row { display: flex; flex-wrap: wrap; gap: 6px; margin: 8px 0 14px; }
.preset-chip, .filter-pill {
  font-family: var(--font-mono); font-size: 0.74rem; font-weight: 600;
  padding: 6px 11px; border-radius: 999px; cursor: pointer; transition: all 0.14s var(--ease);
  border: 1px solid var(--border-strong); background: rgba(10, 14, 24, 0.7); color: var(--text-2);
}
.preset-chip:hover, .filter-pill:hover { color: var(--text); border-color: rgba(76, 196, 255, 0.5); background: rgba(76, 196, 255, 0.08); }
.filter-pill.active { background: rgba(62, 224, 165, 0.10); border-color: rgba(62, 224, 165, 0.5); color: var(--text); }
.filter-pills { display: flex; flex-wrap: wrap; gap: 6px; }
.step-pill {
  display: inline-flex; align-items: center; justify-content: center; width: 26px; height: 26px; flex: none;
  border-radius: 999px; background: var(--accent-grad); color: #03140e;
  font-family: var(--font-mono); font-size: 0.78rem; font-weight: 700; margin-right: 10px;
}

/* ---------- Guide, callouts, flows ---------- */
.guide-toc { display: flex; flex-wrap: wrap; gap: 8px; margin: 16px 0 0; }
.guide-toc a {
  display: inline-flex; align-items: center; gap: 6px; padding: 6px 12px; border-radius: 999px;
  font-size: 0.8rem; font-family: var(--font-sans); font-weight: 550;
  background: rgba(10, 14, 24, 0.7); border: 1px solid var(--border-strong); color: var(--text-2);
  transition: all 0.15s var(--ease);
}
.guide-toc a:hover { border-color: rgba(62, 224, 165, 0.5); color: var(--emerald); text-decoration: none; }
.guide-section { scroll-margin-top: 88px; margin-bottom: 26px; }
.guide-section p, .guide-section li { max-width: none; }
.callout-box {
  border: 1px solid rgba(76, 196, 255, 0.2); border-left: 3px solid var(--cyan);
  background: rgba(76, 196, 255, 0.05); border-radius: 0 var(--r-md) var(--r-md) 0;
  padding: 13px 17px; margin: 16px 0; font-size: 0.9rem; color: var(--text-2);
}
.callout-box.callout-emerald { border-color: rgba(62, 224, 165, 0.2); border-left-color: var(--emerald); background: rgba(62, 224, 165, 0.05); }
.callout-box.callout-amber { border-color: rgba(247, 194, 92, 0.2); border-left-color: var(--amber); background: rgba(247, 194, 92, 0.05); }
.flow-diagram {
  display: flex; flex-wrap: wrap; align-items: center; gap: 10px; padding: 16px;
  background: rgba(5, 8, 14, 0.6); border: 1px solid var(--border); border-radius: var(--r-md); margin: 16px 0;
}
.flow-node { flex: 1 1 170px; background: var(--surface-2); border: 1px solid var(--border); border-radius: 10px; padding: 11px 13px; font-size: 0.84rem; }
.flow-arrow { font-family: var(--font-mono); color: var(--emerald); font-weight: 700; font-size: 1.1rem; }

/* ---------- New homepage primitives ---------- */
.stat-strip {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 145px), 1fr));
  border: 1px solid var(--border); border-radius: var(--r-md); overflow: hidden;
  background: rgba(10, 14, 24, 0.6); margin-top: 10px;
}
.stat-strip > div { padding: 9px 14px; border-right: 1px solid var(--border); }
.stat-strip > div:last-child { border-right: 0; }
.tier-legend { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 280px), 1fr)); gap: 0; border: 1px solid var(--border); border-radius: var(--r-lg); overflow: hidden; }
.tier-legend > div { padding: 22px; background: rgba(10, 14, 24, 0.55); border-right: 1px solid var(--border); position: relative; }
.tier-legend > div:last-child { border-right: 0; }
.tier-legend > div::before { content: ""; position: absolute; left: 0; right: 0; top: 0; height: 2px; }
.tier-legend .t-fast::before { background: var(--tier-fast); }
.tier-legend .t-full::before { background: var(--tier-full); }
.tier-legend .t-wet::before { background: var(--tier-wet); }
.tier-legend h3 { margin: 10px 0 6px; }
.tier-legend p { margin: 0; font-size: 0.88rem; color: var(--muted); }
.explore-tile { display: flex; flex-direction: column; gap: 8px; color: var(--text); min-height: 150px; }
.explore-tile .tile-icon { width: 36px; height: 36px; border-radius: 10px; display: grid; place-items: center; font-size: 1.05rem; background: rgba(76,196,255,0.10); border: 1px solid rgba(76,196,255,0.22); }
.explore-tile p { margin: 0; font-size: 0.87rem; color: var(--muted); }
.explore-tile .tile-go { margin-top: auto; font-size: 0.82rem; font-weight: 600; color: var(--cyan); }
.campaign-row { display: grid; grid-template-columns: minmax(0, 1.4fr) minmax(0, 2fr) auto; gap: 16px; align-items: center; padding: 14px 0; border-bottom: 1px solid var(--border); }
.campaign-row:last-child { border-bottom: 0; }
.progress { height: 8px; background: rgba(148, 163, 184, 0.10); border-radius: 999px; overflow: hidden; }
.progress > span { display: block; height: 100%; background: var(--accent-grad); border-radius: 999px; }
@media (max-width: 720px) { .campaign-row { grid-template-columns: 1fr; gap: 8px; } }

/* ---------- Footer ---------- */
.footer { border-top: 1px solid var(--border); margin-top: 64px; color: var(--muted); font-size: 0.84rem; background: rgba(5, 7, 13, 0.6); }
.footer-inner { max-width: var(--maxw); margin: 0 auto; padding: 40px 22px 28px; display: grid; grid-template-columns: minmax(0, 1.4fr) repeat(3, minmax(0, 1fr)); gap: 28px; }
.footer h4 { font-family: var(--font-mono); font-size: 0.68rem; letter-spacing: 0.1em; text-transform: uppercase; color: var(--faint); margin: 0 0 12px; font-weight: 600; }
.footer ul { list-style: none; margin: 0; padding: 0; display: grid; gap: 7px; }
.footer a { color: var(--text-2); }
.footer a:hover { color: var(--text); }
.footer-base { max-width: var(--maxw); margin: 0 auto; padding: 16px 22px 28px; border-top: 1px solid var(--border); display: flex; flex-wrap: wrap; gap: 10px 18px; justify-content: space-between; font-size: 0.76rem; color: var(--faint); }
@media (max-width: 760px) { .footer-inner { grid-template-columns: 1fr 1fr; } .footer-inner > div:first-child { grid-column: 1 / -1; } }

@media (prefers-reduced-motion: reduce) {
  *, *::before, *::after { transition: none !important; animation: none !important; scroll-behavior: auto !important; }
}

/* ---------- Light mode surface refinements (default) & compact navbar theme toggle ---------- */
.theme-toggle {
  display: inline-flex; align-items: center; justify-content: center;
  width: 32px; height: 32px; margin-left: 6px; padding: 0; border-radius: 9px; flex: none;
  border: 1px solid var(--border-strong); background: var(--surface-2); color: var(--text);
  font-size: 0.95rem; line-height: 1; cursor: pointer; transition: background 0.15s, border-color 0.15s;
}
.theme-toggle:hover { border-color: var(--cyan); background: var(--surface-3); }
html:not([data-theme="dark"]) .topbar { background: rgba(255, 255, 255, 0.92); }
html:not([data-theme="dark"]) .brand:hover { color: #020617; }
html:not([data-theme="dark"]) a:hover { color: #0369a1; }
html:not([data-theme="dark"]) .nav-menu { background: #ffffff; }
html:not([data-theme="dark"]) .nav a.nav-cta, html:not([data-theme="dark"]) .btn-primary { color: #ffffff; }
html:not([data-theme="dark"]) .btn { background: #ffffff; color: #0f172a; }
html:not([data-theme="dark"]) .btn:hover { background: #f1f5f9; color: #0f172a; }
html:not([data-theme="dark"]) .badge { background: #f1f5f9; color: #334155; }
html:not([data-theme="dark"]) .badge-consensus { background: #ecfdf5; color: #047857; border-color: #a7f3d0; }
html:not([data-theme="dark"]) .badge-baseline { background: #fffbeb; color: #b45309; border-color: #fde68a; }
html:not([data-theme="dark"]) .badge-wetlab { background: #f0f9ff; color: #0369a1; border-color: #bae6fd; }
html:not([data-theme="dark"]) th { background: #f1f5f9; color: #334155; }
html:not([data-theme="dark"]) .tip::after { background: #ffffff; color: #0f172a; border-color: #cbd5e1; box-shadow: 0 12px 28px -8px rgba(15, 23, 42, 0.22); }
html:not([data-theme="dark"]) .stat-strip { background: #ffffff; }
html:not([data-theme="dark"]) .tier-legend > div { background: #ffffff; }
html:not([data-theme="dark"]) .gauge-row, html:not([data-theme="dark"]) .callout-box { background: #f8fafc; color: #0f172a; }
html:not([data-theme="dark"]) .twin-card:hover { background: #f1f5f9; }
html:not([data-theme="dark"]) .footer { background: #eef2f8; }
html:not([data-theme="dark"]) code, html:not([data-theme="dark"]) kbd, html:not([data-theme="dark"]) samp { background: #f1f5f9; color: #0f172a; }
html:not([data-theme="dark"]) .code-block, html:not([data-theme="dark"]) pre { background: #f1f5f9 !important; color: #0f172a !important; }
html:not([data-theme="dark"]) input, html:not([data-theme="dark"]) select, html:not([data-theme="dark"]) textarea { background: #ffffff; color: #0f172a; }
html:not([data-theme="dark"]) .hero { background: linear-gradient(180deg, #ffffff, #f8fafc); }
html:not([data-theme="dark"]) .explainer-panel, html:not([data-theme="dark"]) .twin-card, html:not([data-theme="dark"]) .tier-card, html:not([data-theme="dark"]) .rank-item, html:not([data-theme="dark"]) .medallion-card, html:not([data-theme="dark"]) .flow-diagram, html:not([data-theme="dark"]) .mode-tab, html:not([data-theme="dark"]) .preset-chip, html:not([data-theme="dark"]) .filter-pill, html:not([data-theme="dark"]) .mover-chip, html:not([data-theme="dark"]) .guide-toc a, html:not([data-theme="dark"]) .vcah-badge-card, html:not([data-theme="dark"]) .vcah-profile-medallion { background: #ffffff; color: #0f172a; border-color: #cbd5e1; box-shadow: 0 2px 8px rgba(15, 23, 42, 0.06); }
html:not([data-theme="dark"]) .guide-toc a:hover { background: #e0f2fe; color: #0369a1; border-color: #7dd3fc; }
html:not([data-theme="dark"]) .vcah-badge-card.vcah-badge-locked { background: #f8fafc; color: #334155; }
html:not([data-theme="dark"]) .drug-chip, html:not([data-theme="dark"]) .gene-chip { background: #e0f2fe; border-color: #7dd3fc; color: #0369a1; }
html:not([data-theme="dark"]) .drug-chip:hover, html:not([data-theme="dark"]) .gene-chip:hover { background: #bae6fd; color: #0c4a6e; }
html:not([data-theme="dark"]) .gene-chip-up { background: #ecfdf5; border-color: #6ee7b7; color: #047857; }
html:not([data-theme="dark"]) .gene-chip-down { background: #fff1f2; border-color: #fda4af; color: #be123c; }
html:not([data-theme="dark"]) [style*="rgba(4,8,18"], html:not([data-theme="dark"]) [style*="rgba(5,8,14"], html:not([data-theme="dark"]) [style*="rgba(6,12,24"], html:not([data-theme="dark"]) [style*="rgba(8,16,30"], html:not([data-theme="dark"]) [style*="rgba(10,14,24"], html:not([data-theme="dark"]) [style*="rgba(10,22,38"], html:not([data-theme="dark"]) [style*="rgba(15,23,42"], html:not([data-theme="dark"]) [style*="rgba(2,6,23"] { background: #f8fafc !important; background-image: none !important; color: #0f172a !important; }
html:not([data-theme="dark"]) [style*="color:#cbd5e1"], html:not([data-theme="dark"]) [style*="color: #cbd5e1"] { color: #334155 !important; }
html:not([data-theme="dark"]) [style*="color:#e2e8f0"], html:not([data-theme="dark"]) [style*="color: #e2e8f0"] { color: #1e293b !important; }
html:not([data-theme="dark"]) [style*="color:#f8fafc"], html:not([data-theme="dark"]) [style*="color: #f8fafc"] { color: #0f172a !important; }
html:not([data-theme="dark"]) [style*="color:#93c5fd"], html:not([data-theme="dark"]) [style*="color: #93c5fd"] { color: #0369a1 !important; }
html:not([data-theme="dark"]) [style*="color:#fde68a"], html:not([data-theme="dark"]) [style*="color: #fde68a"] { color: #92400e !important; }
html:not([data-theme="dark"]) [style*="color:#6ee7b7"], html:not([data-theme="dark"]) [style*="color:#34d399"] { color: #047857 !important; }
html:not([data-theme="dark"]) [style*="color:#fda4af"], html:not([data-theme="dark"]) [style*="color:#fb7185"] { color: #be123c !important; }
`;

export const PUBLIC_API_URL = "https://virtualcellathome.advancedsuperintelligence.workers.dev";

export interface AchievementBadge {
  id: string;
  name: string;
  criteria: string;
  svg: string;
  check: (c: Pick<ContributorRow, "tasks_submitted" | "consensus_matches" | "points">) => boolean;
}

export const ACHIEVEMENT_BADGES: AchievementBadge[] = [
  {
    id: "first-simulation",
    name: "First Simulation",
    criteria: "1+ task submitted",
    check: (c) => c.tasks_submitted >= 1,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-sim" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#34d399"/><stop offset="100%" stop-color="#38bdf8"/></linearGradient></defs><circle cx="20" cy="20" r="17" fill="#061224" stroke="url(#g-sim)" stroke-width="2.2"/><polygon points="17,13 28,20 17,27" fill="url(#g-sim)"/></svg>`,
  },
  {
    id: "atlas-contributor",
    name: "Atlas Contributor",
    criteria: "3+ published predictions",
    check: (c) => c.consensus_matches >= 3,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-ver" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#10b981"/><stop offset="100%" stop-color="#a7f3d0"/></linearGradient></defs><circle cx="20" cy="20" r="17" fill="#061224" stroke="url(#g-ver)" stroke-width="2.2"/><path d="M12.5 20.5 L17.8 25.8 L28 14.5" fill="none" stroke="url(#g-ver)" stroke-width="3" stroke-linecap="round" stroke-linejoin="round"/></svg>`,
  },
  {
    id: "drug-repurposer",
    name: "Drug Repurposer",
    criteria: "10+ published predictions",
    check: (c) => c.consensus_matches >= 10,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-drg" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#38bdf8"/><stop offset="100%" stop-color="#818cf8"/></linearGradient></defs><circle cx="20" cy="20" r="17" fill="#061224" stroke="url(#g-drg)" stroke-width="2.2"/><rect x="14" y="10.5" width="12" height="19" rx="6" transform="rotate(35 20 20)" fill="none" stroke="url(#g-drg)" stroke-width="2.4"/><line x1="15.5" y1="16.8" x2="24.5" y2="23.2" stroke="url(#g-drg)" stroke-width="2.2"/></svg>`,
  },
  {
    id: "combo-pioneer",
    name: "Combo Pioneer",
    criteria: "25+ published predictions",
    check: (c) => c.consensus_matches >= 25,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-cmb" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#fbbf24"/><stop offset="100%" stop-color="#fb7185"/></linearGradient></defs><circle cx="20" cy="20" r="17" fill="#061224" stroke="url(#g-cmb)" stroke-width="2.2"/><circle cx="15.5" cy="20" r="5.5" fill="none" stroke="#fbbf24" stroke-width="2.2"/><circle cx="24.5" cy="20" r="5.5" fill="none" stroke="#fb7185" stroke-width="2.2"/></svg>`,
  },
  {
    id: "atlas-architect",
    name: "Atlas Architect",
    criteria: "100+ published predictions",
    check: (c) => c.consensus_matches >= 100,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-atl" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#c084fc"/><stop offset="100%" stop-color="#38bdf8"/></linearGradient></defs><polygon points="20,3 35,11.5 35,28.5 20,37 5,28.5 5,11.5" fill="#061224" stroke="url(#g-atl)" stroke-width="2.2"/><circle cx="20" cy="20" r="6" fill="none" stroke="url(#g-atl)" stroke-width="2"/><circle cx="20" cy="20" r="2.2" fill="#38bdf8"/></svg>`,
  },
  {
    id: "zero-waste-steward",
    name: "Zero-Waste Steward",
    criteria: "500+ volunteer points",
    check: (c) => c.points >= 500,
    svg: `<svg viewBox="0 0 40 40" width="40" height="40" aria-hidden="true"><defs><linearGradient id="g-zws" x1="0" y1="0" x2="1" y2="1"><stop offset="0%" stop-color="#fde68a"/><stop offset="100%" stop-color="#34d399"/></linearGradient></defs><circle cx="20" cy="20" r="17" fill="#061224" stroke="url(#g-zws)" stroke-width="2.2"/><path d="M20 9 L29 14 V21 C29 26.2 25.1 30.3 20 32 C14.9 30.3 11 26.2 11 21 V14 Z" fill="none" stroke="url(#g-zws)" stroke-width="2.2"/><path d="M16 20.5 L19 23.5 L24.5 17.5" fill="none" stroke="#34d399" stroke-width="2.3" stroke-linecap="round" stroke-linejoin="round"/></svg>`,
  },
];

export function evaluateContributorBadges(
  contributor: Pick<ContributorRow, "tasks_submitted" | "consensus_matches" | "points">
): Array<AchievementBadge & { earned: boolean }> {
  return ACHIEVEMENT_BADGES.map((b) => ({ ...b, earned: b.check(contributor) }));
}

export function renderBadgeGridHtml(
  contributor?: Pick<ContributorRow, "tasks_submitted" | "consensus_matches" | "points"> | null
): string {
  return renderBadgeGalleryHtml(
    contributor
      ? {
          submits: contributor.tasks_submitted,
          published: contributor.consensus_matches,
          points: contributor.points,
        }
      : undefined
  );
}

export function renderModelRealityBanner(context: "home" | "contribute" | "map" = "home"): string {
  const queueNote =
    context === "contribute"
      ? ` <strong>New default GPU queue (2026-12-06):</strong> <code>POST /api/lease</code> and <code>POST /api/blocks/lease</code> now auto-assign ONLY <strong>(1) exact 0.05 &mu;M RDKit wet-lab calibration</strong> (35 A549 Tahoe-100M drugs) and <strong>(2) in-distribution A549 cancer kinase inhibitors</strong> (18 FDA TKIs). Low-signal queues like <code>dual-crispr-k562</code> are opt-in only via <code>--campaign</code> so volunteers do not waste electricity.`
      : ` <strong>Default volunteer GPUs</strong> now focus strictly on exact wet-lab calibration and canonical cancer kinases (low-signal queues moved to opt-in) while keeping this model-agnostic workbench ready for <strong>CellGemma v2</strong>, <strong>STATE</strong>, and <strong>Tahoe-x1</strong>.`;
  return `
    <aside class="card" id="model-reality-banner" aria-label="Current CellGemma-E4B effectiveness check" style="margin:${context === "home" ? "0" : "0 0 18px"};padding:11px 15px;border-color:rgba(217,119,6,0.48);border-left:4px solid var(--amber);background:var(--surface-2);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <span class="badge badge-baseline mono">HONEST EFFECTIVENESS CHECK &middot; CELLGEMMA-E4B v1</span>
          <span class="mono muted" style="font-size:0.74rem;">Updated 2026-12-06 &middot; Read before donating GPU hours</span>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap;">
          <a class="btn btn-sm" href="/findings">Read 7-Audit Report &rarr;</a>
          <a class="btn btn-sm" href="/results">Compare Real Lab vs. AI</a>
        </div>
      </div>
      <p style="margin:0;font-size:0.83rem;line-height:1.5;color:var(--text-2);">
        <strong style="color:var(--text);">Current model reality:</strong> CellGemma-E4B v1 is <em>not</em> reliable enough today as a standalone drug-discovery oracle. Across all <strong>35 matched A549 real wet-lab drugs</strong>, raw gene correlation (<code>r = +0.244</code>, <code>49.7%</code> direction) collapses to <strong><code>r = +0.031</code></strong> (<code>52.7%</code> direction) once shared generic cell stress is subtracted; global DepMap PRISM viability is <strong><code>r = +0.018</code></strong> (<code>n = 275</code>), and healthy primary non-cancer cells fail near chance (Gamow Labs IMR-90 AUROC <code>0.52</code>). Real drug-specific signal so far is narrow: <strong>canonical cancer kinase inhibitors</strong> (MAPK/FGFR/EGFR/MEK: <code>60&ndash;65%</code> direction, bg-sub <code>r = +0.15 to +0.52</code>) and extreme cancer-killing tails.${queueNote}
      </p>
    </aside>`;
}

export function buildDefaultAgentPrompt(apiUrl = PUBLIC_API_URL): string {
  return [
    `Connect to VirtualCellAtHome (${apiUrl}) and help me contribute local compute or run virtual-cell experiments:`,
    `0. HONEST SCOPE NOTE (2026-12-06): CellGemma-E4B v1 is a research benchmark baseline (bg-sub A549 r = +0.031 overall; real drug-specific signal mainly in canonical cancer kinases r = +0.15 to +0.52; fails on healthy primary cells). Default POST /api/lease and POST /api/blocks/lease now route GPUs ONLY to (1) exact 0.05 uM RDKit wet-lab calibration (35 A549 drugs) and (2) A549 cancer kinase inhibitors (18 FDA TKIs). Low-signal queues like dual-crispr-k562 are opt-in via campaign_id.`,
    `1. FIRST, run \`python client/detect_hardware.py\` (zero GPU memory allocation, zero downloads) before downloading any multi-GB model weights, and explain to me in plain English which capabilities my hardware unlocks (and what it cannot run locally):`,
    `   - NVIDIA CUDA >= 24 GB (cuda_24gb_plus, VERIFIED): Full capabilities: Tier 1 Speedrun (Batch=4, ~1,980 drugs/hr, pytorch-bf16), Tier 2 Full 8K Decoder (pytorch-bf16), and custom baselines & PDAC panels.`,
    `   - NVIDIA CUDA 16-23 GB (cuda_16gb_to_23gb, VERIFIED): Tier 1 Speedrun (Batch=1-2, pytorch-bf16) + Tier 2 Full 8K Decoder (pytorch-bf16).`,
    `   - Apple Silicon >= 16 GB unified RAM (apple_silicon_16gb_plus, COMMUNITY BETA, NEEDS FIRST MAC TESTER): Run \`python client/speedrun_portable.py --backend mlx --canary-only\` (mlx-8bit-ple-safe) first to verify Panobinostat 0.5 uM (A549) parity against pytorch-bf16 and report results at ${apiUrl}/feedback.`,
    `   - CPU >= 16 GB RAM (cpu_16gb_plus, COMMUNITY BETA, NEEDS FIRST CPU TESTER): Run \`python client/speedrun_portable.py --backend llamacpp --model-path <GGUF> --canary-only\` (llamacpp-q8-bf16ffn, ~15-45s/drug) and report parity at ${apiUrl}/feedback, or use No-GPU Google Space hosted runs (A549, <=1,024 tok via POST ${apiUrl}/api/hosted-run).`,
    `   - < 16 GB RAM & no supported GPU (no_local_ml_hardware): Do NOT download weights; offer No-GPU Google Space hosted runs (A549, <=1,024 tok via POST ${apiUrl}/api/hosted-run), submitting requests at ${apiUrl}/run, or running on free Kaggle/Colab GPUs.`,
    `2. Ask me for my volunteer handle (or use a clean public handle, no PII) and confirm which workload to run.`,
    `3. On verified 16+ GB NVIDIA CUDA GPUs, lease a priority batch of 4 tasks via POST ${apiUrl}/api/lease (or run the official runner: python client/virtualcell_worker.py --api-url ${apiUrl} --handle <HANDLE> --batch-size 4) using empirically proven RTX 4090 settings:`,
    `   - Use Batch=4 (~18.2 GB VRAM, ~4x speedup) or Batch=8 (~20.9 GB VRAM, ~7.4x speedup); avoid Batch=1 (~15 tok/s).`,
    `   - Use client/virtualcell_worker.py with built-in 100% lossless sign-token speculative decoding (100% accept rate on alternating +/- tokens -> ~115-120 agg tok/s on RTX 4090, ~70s/task).`,
    `   - If writing a custom runner, call past.activate_past_recording() right after prefill so Gemma 4's sliding-window cache supports past.crop() cleanly.`,
    `   - Always keep bf16, sdpa, temperature=0.7, do_sample=True, max_new_tokens=8192.`,
    `4. Pack only the compact ~8 KB signed-int16 gzip Stage-1 receipt (stage1_int16_gz_b64) and upload to POST ${apiUrl}/api/submit under my handle (or vcah-logit-screen-v1 Speedrun blocks via POST ${apiUrl}/api/blocks/submit).`,
    `5. Every valid single GPU submission publishes immediately live to /atlas (zero multi-GPU wait). Report the task/block IDs, live /atlas links, and points earned (+25 pts per Frontier Priority Queue task, +15 pts per Speedrun block, +5 pts for custom tasks).`,
  ].join("\n");
}

export function renderPage(opts: {
  title: string;
  exactTitle?: boolean;
  activeNav: "home" | "results" | "desk" | "map" | "studio" | "run" | "atlas" | "findings" | "coverage" | "gene" | "drug" | "bounties" | "contribute" | "guide" | "profile" | "feedback";
  openboundsUrl?: string;
  bodyHtml: string;
  extraHead?: string;
}): string {
  const navItem = (href: string, label: string, key: typeof opts.activeNav, extraCls = "") => {
    const cls = [extraCls, opts.activeNav === key ? "active" : ""].filter(Boolean).join(" ");
    return `<a href="${href}" class="${cls}">${label}</a>`;
  };

  const fullTitle = opts.exactTitle ? escHtml(opts.title) : `${escHtml(opts.title)} — VirtualCellAtHome`;

  return `<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>${fullTitle}</title>
  <link rel="icon" type="image/svg+xml" href="/favicon.svg" />
  <link rel="preconnect" href="https://fonts.googleapis.com" />
  <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin />
  <link href="https://fonts.googleapis.com/css2?family=Fraunces:opsz,wght@9..144,500;9..144,600;9..144,700&family=Inter:wght@400;500;600;700&family=JetBrains+Mono:wght@400;500;600&display=swap" rel="stylesheet" />
  <script>(function(){try{var t=localStorage.getItem("vcah_theme");document.documentElement.dataset.theme=(t==="dark"?"dark":"light");}catch(_){document.documentElement.dataset.theme="light";}})();</script>
  <style>${BASE_CSS}${BADGE_CSS}</style>
  ${opts.extraHead ?? ""}
</head>
<body>
  <header class="topbar">
    <div class="topbar-inner">
      <div class="brand-group">
        <a class="brand" href="/" aria-label="VirtualCellAtHome home"><span class="brand-dot" aria-hidden="true"></span>VirtualCellAtHome</a>
      </div>
      <details class="nav-toggle"><summary aria-label="Toggle navigation">Menu</summary></details>
      <nav class="nav" aria-label="Primary">
        ${navItem("/results", "All Results", "results")}
        ${navItem("/desk", "Problem Desk", "desk")}
        ${navItem("/map", "Co-op Map", "map")}
        ${navItem("/studio", "Cell Studio", "studio")}
        ${navItem("/atlas", "Atlas", "atlas")}
        ${navItem("/findings", "Findings", "findings")}
        <details class="nav-more">
          <summary>More</summary>
          <div class="nav-menu">
            <div class="nav-menu-label">Explore data</div>
            ${navItem("/guide", "How it works (Guide)", "guide")}
            ${navItem("/coverage", "Coverage &amp; gaps", "coverage")}
            ${navItem("/gene", "Gene search", "gene")}
            ${navItem("/pdac", "PDAC benchmark panel", "findings")}
            ${navItem("/di-omics", "di-omics K562 benchmark", "findings")}
            <div class="nav-menu-label">Community</div>
            ${navItem("/bounties", "Bounties &amp; requests", "bounties")}
            ${navItem("/feedback", "Feedback", "feedback")}
            <div class="nav-menu-label">For agents</div>
            <a href="/llms.txt">llms.txt</a>
            <a href="/openapi.json">OpenAPI spec</a>
          </div>
        </details>
        ${navItem("/run", "Request a run", "run", "nav-ghost")}
        ${navItem("/contribute", "Contribute GPU", "contribute", "nav-cta")}
        <button id="theme-toggle" class="theme-toggle" type="button" aria-label="Toggle dark mode" title="Toggle light / dark mode">&#9790;</button>
      </nav>
    </div>
  </header>
  <main class="container">
    ${opts.bodyHtml}
  </main>
  <footer class="footer">
    <div class="footer-inner">
      <div>
        <a class="brand" href="/" style="margin-bottom:10px;"><span class="brand-dot" aria-hidden="true"></span>VirtualCellAtHome</a>
        <p style="margin:10px 0 0;max-width:42ch;color:var(--muted);font-size:0.86rem;">
          An open co-op mapping how drugs and genetic perturbations reshape human cells, one volunteer GPU at a time.
          Probabilistic leads for scientists to verify.
        </p>
      </div>
      <div>
        <h4>Explore</h4>
        <ul>
          <li><a href="/results">All Results Explorer</a></li>
          <li><a href="/map">Co-op Map</a></li>
          <li><a href="/studio">Cell Studio</a></li>
          <li><a href="/atlas">Atlas</a></li>
          <li><a href="/coverage">Coverage &amp; gaps</a></li>
          <li><a href="/gene">Gene search</a></li>
        </ul>
      </div>
      <div>
        <h4>Results</h4>
        <ul>
          <li><a href="/findings">Findings</a></li>
          <li><a href="/pdac">PDAC panel</a></li>
          <li><a href="/di-omics">di-omics benchmark</a></li>
          <li><a href="/guide">How it works</a></li>
        </ul>
      </div>
      <div>
        <h4>Participate</h4>
        <ul>
          <li><a href="/desk">Problem Desk</a></li>
          <li><a href="/contribute">Contribute GPU</a></li>
          <li><a href="/run">Request a run</a></li>
          <li><a href="/bounties">Bounties</a></li>
          <li><a href="/feedback">Feedback</a></li>
        </ul>
      </div>
    </div>
    <div class="footer-base">
      <span>Public identity <code>@advancedsuperintelligence</code> &middot; Code <code>0BSD</code> &middot; Data <code>CC0-1.0</code></span>
      <span>Agents: <a href="/llms.txt">/llms.txt</a> &middot; <a href="/openapi.json">/openapi.json</a> &middot; <a href="/api/health">/api/health</a> &middot; <code>POST /mcp</code></span>
    </div>
  </footer>
  <script>
    (function () {
      var btn = document.getElementById("theme-toggle");
      if (!btn) return;
      function sync() {
        var dark = document.documentElement.dataset.theme === "dark";
        btn.textContent = dark ? "\u2600" : "\u263E";
        btn.setAttribute("aria-label", dark ? "Switch to light mode" : "Switch to dark mode");
        btn.setAttribute("title", dark ? "Switch to light mode" : "Switch to dark mode");
      }
      sync();
      btn.addEventListener("click", function () {
        var next = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
        document.documentElement.dataset.theme = next;
        try { localStorage.setItem("vcah_theme", next); } catch (_) {}
        sync();
      });
    })();
  </script>
</body>
</html>`;
}

export function renderHomePage(
  telemetry: SiteTelemetry,
  campaigns: CampaignRow[],
  recentPublished: TaskRow[],
  openboundsUrl: string
): string {
  const campaignCards = campaigns
    .map(
      (c) => `
      <div class="card">
        <div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:8px;">
          <span class="badge badge-consensus">${escHtml(c.dataset)}</span>
          <span class="mono muted" style="font-size:0.78rem;">${escHtml(c.perturbation_type)}</span>
        </div>
        <h3>${escHtml(c.title)}</h3>
        <p class="muted" style="font-size:0.88rem;margin:0 0 12px;">${escHtml(c.subtitle)}</p>
        <p style="font-size:0.84rem;color:#cbd5e1;margin:0 0 14px;">${escHtml(c.description)}</p>
        <div style="display:flex;justify-content:space-between;align-items:center;font-family:var(--font-mono);font-size:0.78rem;">
          <span><strong style="color:var(--emerald);">${c.published_count ?? c.consensus_count ?? 0}</strong> ${tip("published", TIPS.IN_SILICO_RUN)} &middot; ${c.queued_count ?? 0} queued</span>
          <a href="/atlas?campaign=${encodeURIComponent(c.id)}">Explore &rarr;</a>
        </div>
      </div>`
    )
    .join("");

  const recentRows = recentPublished
    .map((t) => {
      const label = perturbationLabel(t.perturbation_json, t.id);
      const drugs = extractDrugNames(t.perturbation_json, t.perturbation_type);
      const drugPills = drugs.length ? `<div style="margin-top:4px;display:flex;gap:5px;flex-wrap:wrap;">${renderDrugPillsHtml(drugs)}</div>` : "";
      const runDetail =
        t.mean_rbo != null && t.mean_pearson_r != null
          ? `RBO ${t.mean_rbo.toFixed(3)} · r=${t.mean_pearson_r.toFixed(3)}`
          : "Single-pass (T=0.7)";
      return `<tr>
        <td><a href="/atlas?task=${encodeURIComponent(t.id)}"><strong>${escHtml(label)}</strong></a>${drugPills}</td>
        <td class="mono">${escHtml(t.dataset)} / ${escHtml(t.cell_context)}</td>
        <td><span class="badge badge-consensus">${tip("In Silico Run", TIPS.IN_SILICO_RUN)}</span></td>
        <td class="mono">${runDetail}</td>
      </tr>`;
    })
    .join("");

  const homeHeroExtrasHtml = `
      <style>
        .hero-stat-wrap{border:1px solid var(--border);border-radius:12px;background:var(--surface-1);overflow:hidden;}
        .hero-stat-wrap .stat-strip{margin:0;border:none;border-radius:0;background:transparent;}
        .hero-stat-tile{cursor:pointer;border-radius:8px;padding:4px 8px;margin:-4px -8px;transition:background-color 0.25s ease,box-shadow 0.25s ease;outline:none;}
        .hero-stat-tile:hover,.hero-stat-tile:focus-visible,.hero-stat-tile.stat-active{background:rgba(2,132,199,0.08);box-shadow:inset 0 0 0 1px rgba(2,132,199,0.28);}
        html[data-theme="dark"] .hero-stat-tile:hover,html[data-theme="dark"] .hero-stat-tile:focus-visible,html[data-theme="dark"] .hero-stat-tile.stat-active{background:rgba(56,189,248,0.12);box-shadow:inset 0 0 0 1px rgba(56,189,248,0.34);}
        .hero-stat-explain{padding:5px 14px;border-top:1px solid var(--border);border-left:3px solid transparent;font-size:0.78rem;line-height:1.4;color:var(--muted);background:var(--surface-2);min-height:1.95rem;display:flex;align-items:center;gap:8px;flex-wrap:wrap;transition:border-left-color 0.35s ease,background-color 0.35s ease;}
        .hero-stat-explain strong{color:var(--text);}
        @keyframes statPulseLight{0%{background:var(--surface-2);border-left-color:transparent;}22%{background:#dbeafe;border-left-color:#0284c7;}100%{background:var(--surface-2);border-left-color:#0284c7;}}
        @keyframes statPulseDark{0%{background:var(--surface-2);border-left-color:transparent;}22%{background:rgba(56,189,248,0.18);border-left-color:#38bdf8;}100%{background:var(--surface-2);border-left-color:#38bdf8;}}
        @keyframes statTextIn{0%{opacity:0.42;}100%{opacity:1;}}
        .hero-stat-explain.stat-pulse{animation:statPulseLight 1.35s cubic-bezier(0.22,1,0.36,1) forwards;}
        html[data-theme="dark"] .hero-stat-explain.stat-pulse{animation:statPulseDark 1.35s cubic-bezier(0.22,1,0.36,1) forwards;}
        .hero-stat-explain.stat-pulse .stat-exp-body{animation:statTextIn 0.55s ease-out;}
        @media(prefers-reduced-motion:reduce){.hero-stat-explain.stat-pulse,.hero-stat-explain.stat-pulse .stat-exp-body{animation:none;border-left-color:#0284c7;}}
      </style>
      <div style="margin-top:8px;display:grid;gap:8px;">
        ${renderModelRealityBanner("home")}
        <div class="hero-stat-wrap" id="home-hero-stats">
          <div class="stat-strip" aria-label="What we have accomplished so far">
            <div class="hero-stat-tile" tabindex="0" data-stat-key="fast">
              <div class="stat-label">Quick AI drug tests</div>
              <div class="stat-val" id="home-hero-screens">&mdash;</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">5 cancer types &middot; 3 doses</div>
            </div>
            <div class="hero-stat-tile" tabindex="0" data-stat-key="scores">
              <div class="stat-label">Gene-drug scores</div>
              <div class="stat-val" id="home-hero-gene-evals">&mdash;</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">19,881 genes per Speedrun</div>
            </div>
            <div class="hero-stat-tile" tabindex="0" data-stat-key="panels">
              <div class="stat-label">Full drug sets finished</div>
              <div class="stat-val" id="home-hero-panels">&mdash;</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">448 medicines per set</div>
            </div>
            <div class="hero-stat-tile" tabindex="0" data-stat-key="full8k">
              <div class="stat-label">${tip("Deep AI simulations", TIPS.IN_SILICO_RUN, true)}</div>
              <div class="stat-val">${Number(telemetry.published_tasks || 0).toLocaleString("en-US")}</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">Full gene-by-gene checkups</div>
            </div>
            <div class="hero-stat-tile" tabindex="0" data-stat-key="wetlab">
              <div class="stat-label">Real lab results linked</div>
              <div class="stat-val">${Math.max(2679, Number(telemetry.exclusion_entries || 0)).toLocaleString("en-US")}</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">5 public atlases &middot; never wasted</div>
            </div>
            <div class="hero-stat-tile" tabindex="0" data-stat-key="organtox">
              <div class="stat-label">FDA safety profiles</div>
              <div class="stat-val">2,120</div>
              <div class="muted mono" style="font-size:0.68rem;margin-top:1px;">Boxed warnings &amp; 5-organ flags</div>
            </div>
          </div>
          <div class="hero-stat-explain" id="home-stat-explain" role="status" aria-live="polite">
            <span class="stat-exp-body">Hover any number above to see what it measures &mdash; or <a href="/results"><strong>search &amp; filter all 10,900+ results by certainty &rarr;</strong></a></span>
          </div>
        </div>
        <div class="card" style="padding:7px 13px;border-color:rgba(14,165,233,0.28);background:var(--surface-1);">
          <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px 12px;">
            <div style="flex:1;min-width:240px;display:flex;align-items:center;gap:8px;flex-wrap:wrap;font-size:0.83rem;">
              <span class="badge badge-consensus">Help map the next drug</span>
              <span class="muted">Have a gaming PC or AI agent? Donate idle graphics-card time in 10 seconds &mdash; or try Google&rsquo;s free cloud GPU with no hardware.</span>
            </div>
            <div class="btn-row" style="margin:0;">
              <a class="btn btn-primary btn-sm" href="/results">Search All Results &rarr;</a>
              <button class="btn btn-sm" id="home-hero-copy-prompt" type="button">Copy 10-Sec Agent Prompt</button>
              <a class="btn btn-sm" href="/desk">Problem Desk</a>
              <a class="btn btn-sm" href="/contribute">GPU Setup</a>
              <a class="btn btn-sm" href="/run">Request a Run</a>
              <button class="btn btn-sm" id="home-hosted-toggle" type="button" aria-expanded="false" aria-controls="home-hosted-drawer" title="Run eligible A549 drugs on Google's public ZeroGPU Space without a local GPU">No GPU? Google Space &#9662;</button>
              <a class="btn btn-sm" href="/map">Live Map</a>
            </div>
          </div>
          <div id="home-hosted-drawer" style="display:none;margin-top:8px;padding-top:8px;border-top:1px solid var(--border);font-size:0.82rem;">
            <div style="display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:8px;">
              <span class="muted"><strong>Eligible for instant hosted run:</strong> <code>A549 (Cell #0)</code> &middot; verified drug &amp; dose (<code>0.05&ndash;100 &micro;M</code>) &middot; <code>&le; 1,024 tokens</code> on Google ZeroGPU. <em>(PDAC / A-427 lines or 8K / Speedrun panels use volunteer GPUs.)</em></span>
              <a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener" style="font-weight:600;white-space:nowrap;">Open Google&rsquo;s Demo &#8599;</a>
            </div>
            <div style="display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin-top:6px;">
              <input id="home-hosted-drug" type="text" value="Panobinostat" placeholder="Drug name (e.g. Caffeine, Vorinostat)" style="width:min(100%,210px);min-height:32px;padding:4px 9px;font-size:0.82rem;" />
              <input id="home-hosted-dose" type="number" step="0.05" min="0.01" max="100" value="0.5" style="width:82px;min-height:32px;padding:4px 8px;font-size:0.82rem;" aria-label="Dose in micromolar" />
              <span class="mono muted" style="font-size:0.76rem;">&micro;M &middot; A549 Cell #0</span>
              <button class="btn btn-primary btn-sm" id="home-hosted-run-btn" type="button">Run on Google Space &amp; Save Instantly</button>
              <span id="home-hosted-status" class="mono muted" style="font-size:0.76rem;"></span>
            </div>
          </div>
        </div>
      </div>`;

  const bodyHtml = `
    ${renderStudioContent(true, homeHeroExtrasHtml)}

    <!-- 2. LIVE CAMPAIGNS: urgency + social proof -->
    <div class="section-title">
      <span><span class="section-kicker">Happening now</span>Live screening campaigns</span>
      <a href="/bounties">All requests &rarr;</a>
    </div>
    <section class="card" id="home-campaigns" style="padding:8px 22px;">
      <div class="muted mono" style="padding:16px 0;font-size:0.82rem;">Loading live campaign progress&hellip;</div>
    </section>

    <!-- 3. HOW IT WORKS: one evidence legend -->
    <div class="section-title"><span><span class="section-kicker">How to read every result</span>Three tiers of evidence, never mixed</span><a href="/guide">Full guide &rarr;</a></div>
    <section class="tier-legend">
      <div class="t-fast">
        <span class="badge badge-baseline">Tier 1 &middot; Speedrun</span>
        <h3>Sketch the map at ~1,980 Drugs/Hr</h3>
        <p>Direct two-step logit screens on one RTX 4090 (<code>Batch=4</code>, ~1.6 KB per drug), plus 2,440 imported CC BY 4.0 compounds from <code>@TheMemeticist</code>. Fast, probabilistic triage.</p>
      </div>
      <div class="t-full">
        <span class="badge badge-consensus">Tier 2 &middot; ${tip("Full decoder", TIPS.IN_SILICO_RUN)}</span>
        <h3>Full 8,192-token CellGemma runs</h3>
        <p>Official ExpressionDecoder on pinned per-line baselines, ~8 KB lossless receipts decoded in-browser, pathway fingerprints and reproducible cohort findings.</p>
      </div>
      <div class="t-wet">
        <span class="badge badge-wetlab">Tier 3 &middot; Measured</span>
        <h3>Anchored in 2,679+ wet-lab experiments</h3>
        <p>Cross-referenced against Tahoe-100M, Replogle-Nadig, sci-Plex 3, Parse 10M and more, with a ${tip("baseline", TIPS.BASELINE_EXPR)} guard so GPUs never recompute measured science.</p>
      </div>
    </section>

    <!-- 4. EXPLORE -->
    <div class="section-title"><span><span class="section-kicker">Explore</span>Dive into the data</span></div>
    <section class="grid grid-4">
      <a class="card explore-tile" href="/map">
        <span class="tile-icon">&#9638;</span><h3 style="margin:0;">Co-op Map</h3>
        <p>Watch campaigns fill the drug &times; cell-line search space in real time.</p><span class="tile-go">Open map &rarr;</span>
      </a>
      <a class="card explore-tile" href="/studio">
        <span class="tile-icon">&#9673;</span><h3 style="margin:0;">Cell Studio</h3>
        <p>Rotate the molecule, replay the predicted response, pin any gene.</p><span class="tile-go">Open studio &rarr;</span>
      </a>
      <a class="card explore-tile" href="/atlas">
        <span class="tile-icon">&#9776;</span><h3 style="margin:0;">Atlas</h3>
        <p>Every published full-decoder prediction with receipts and pathway gauges.</p><span class="tile-go">Browse atlas &rarr;</span>
      </a>
      <a class="card explore-tile" href="/findings">
        <span class="tile-icon">&#10022;</span><h3 style="margin:0;">Findings</h3>
        <p>Cohort-level patterns, benchmarks and honest limitations.</p><span class="tile-go">See findings &rarr;</span>
      </a>
    </section>

    <section class="card" style="margin-top:18px;display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:16px;">
      <div style="flex:1;min-width:260px;">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <span class="badge badge-baseline">What we learned &middot; live findings</span>
          <span class="mono muted" style="font-size:0.74rem;">Updated 2026-12-06</span>
        </div>
        <h3 style="margin:8px 0 6px;">35-Drug A549 Wet-Lab Audit (r = +0.031 bg-sub) + DepMap PRISM Check + Gamow IMR-90</h3>
        <p class="muted" style="margin:0;font-size:0.9rem;">
          Across <strong>35 matched A549 wet-lab drugs</strong>, raw correlation (<code>r = +0.244</code>) collapsed to <strong><code>r = +0.031</code></strong> after subtracting generic A549 cell stress, leaving real drug-specific signal mainly in canonical cancer kinases (<code>OTS514 +0.52</code>, <code>Infigratinib +0.31</code>, <code>Erdafitinib +0.23</code>, <code>Lapatinib +0.22</code>). Cross-checking <strong>275 drugs</strong> in <strong>DepMap PRISM 19Q4</strong> confirmed top PDAC hits (<strong>Trametinib</strong>, <strong>Homoharringtonine</strong>, <strong>Cobimetinib</strong>) while global viability correlation stayed near zero (<code>r = +0.018</code>; <strong>Furosemide</strong> inert at <code>+0.13</code>). We also added a <code>&lt;500</code>-token OOD collapse gate, moved default GPU queues to calibration + cancer kinases only, and preserved our A549 5&nbsp;&micro;M finding (<strong>Oxcarbazepine / Carbamazepine</strong> lead at K=40 after removing <code>-FTH1</code> at 60.9%).
        </p>
      </div>
      <a class="btn" href="/findings">Read dated findings &rarr;</a>
    </section>

    <!-- 5. CONTRIBUTE (consolidated) -->
    <div class="section-title"><span><span class="section-kicker">Participate</span>Help fill in the unmapped space</span><a href="/feedback">Report a bug or suggest a panel &rarr;</a></div>
    <section class="grid grid-2">
      <div class="card">
        <span class="badge badge-consensus">Fastest way to contribute</span>
        <h2 style="margin:12px 0 10px;">Send Your AI Agent in 10 Seconds</h2>
        <ol style="padding-left:20px;margin:0 0 16px;color:var(--text-2);font-size:0.9rem;display:grid;gap:6px;">
          <li><strong>Copy the prompt</strong> with one click.</li>
          <li><strong>Paste into Antigravity, Claude, Codex or OpenClaw</strong> on a machine with a 16+ GB bf16 GPU.</li>
          <li><strong>Your GPU runs CellGemma locally</strong> and uploads compact receipts that publish live.</li>
        </ol>
        <div class="btn-row">
          <button class="btn btn-primary" id="home-card-copy-agent-prompt" type="button">Copy Prompt for My AI Agent</button>
          <a class="btn" href="/run">Or request a specific run &rarr;</a>
        </div>
        <div class="section-kicker" style="margin-top:18px;">Or paste 1 command in Windows CMD/PowerShell (works from any folder)</div>
        <pre class="code-block" style="white-space:pre-wrap;word-break:break-all;margin:6px 0 0;">powershell -NoProfile -ExecutionPolicy Bypass -Command "&amp; ([scriptblock]::Create((irm ${PUBLIC_API_URL}/install.ps1))) -Mode logit-screen -Duration 10m -BatchSize 4"</pre>
        <p class="muted" style="font-size:0.8rem;margin:8px 0 0;">Auto-downloads to <code>%USERPROFILE%\virtualcellathome</code>, checks your GPU, and sets up Python 3.12 + CUDA. <a href="/install.ps1" target="_blank" rel="noopener">Inspect install.ps1 &#8599;</a> &middot; macOS/Linux &amp; raw Python on <a href="/contribute">/contribute</a> (${tip("~8 KB Stage-1 receipts", TIPS.STAGE1_PACKED)}).</p>
      </div>
      <div class="card" style="display:flex;flex-direction:column;justify-content:space-between;gap:16px;">
        <div>
          <span class="badge badge-wetlab">Open science &middot; CC0-1.0</span>
          <h2 style="margin:12px 0 10px;">Share VirtualCellAtHome</h2>
          <p class="muted" style="margin:0;font-size:0.9rem;">
            Every unmeasured perturbation computed on a volunteer GPU publishes immediately under CC0-1.0.
            Use it, test it, break it &mdash; and tell a friend with an idle GPU.
          </p>
        </div>
        <div class="btn-row">
          <a class="btn btn-primary" href="https://x.com/intent/tweet?text=${encodeURIComponent(
            "Folding@home for single-cell perturbation biology: volunteer GPUs run open-weight CellGemma and publish open CC0-1.0 predictions immediately. Send your AI agent in 10 seconds:"
          )}&amp;url=${encodeURIComponent(PUBLIC_API_URL)}" target="_blank" rel="noopener">Post on X &#8599;</a>
          <button class="btn" id="home-copy-site-link" type="button">Copy Site Link</button>
        </div>
      </div>
    </section>

    <!-- 6. FRONTIER CAMPAIGNS -->
    <div class="section-title">
      <span><span class="section-kicker">Curated</span>Frontier campaigns</span>
      <a href="/bounties">Submit a biologist bounty &rarr;</a>
    </div>
    <section class="grid grid-3">${campaignCards}</section>

    <!-- 7. LATEST PREDICTIONS -->
    <div class="section-title">
      <span><span class="section-kicker">Fresh off the GPUs</span>Latest published predictions</span>
      <a href="/atlas">Open interactive explorer &rarr;</a>
    </div>
    <section class="card" style="overflow-x:auto;padding:6px 8px;">
      <table>
        <thead>
          <tr>
            <th>Perturbation</th>
            <th>Dataset / Context</th>
            <th>Epistemic Tier</th>
            <th>${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)}</th>
          </tr>
        </thead>
        <tbody>${recentRows || '<tr><td colspan="4" class="muted">No predictions published yet — volunteer GPUs are ready to start screening.</td></tr>'}</tbody>
      </table>
    </section>

    ${renderWetLabMatrixSection()}

    <!-- 8. LATEST USER & VOLUNTEER ACTIVITY (LIVE FEED AT BOTTOM OF HOME) -->
    <div class="section-title" id="latest-activity">
      <span><span class="section-kicker">Live network pulse</span>Latest user &amp; volunteer activity</span>
      <a href="/contribute">Join the leaderboard &rarr;</a>
    </div>
    <section class="card" style="overflow-x:auto;padding:8px 12px;">
      <table>
        <thead>
          <tr>
            <th>Contributor</th>
            <th>Mode</th>
            <th>Condition Screened</th>
            <th>Cell / Dose</th>
            <th>Published (UTC)</th>
          </tr>
        </thead>
        <tbody id="home-latest-activity">
          <tr><td colspan="5" class="muted mono" style="font-size:0.80rem;">Loading latest live receipts&hellip;</td></tr>
        </tbody>
      </table>
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;padding:10px 6px 4px;border-top:1px solid var(--border);margin-top:8px;font-size:0.82rem;">
        <span class="muted">Every completed GPU block or requested run appears here immediately under the contributor&rsquo;s public handle.</span>
        <a class="btn btn-sm btn-primary" href="/contribute">Run on your GPU &rarr;</a>
      </div>
    </section>

    <script>
      (function () {
        const AGENT_PROMPT = ${JSON.stringify(buildDefaultAgentPrompt()).replace(/</g, "\\u003c")};
        const SITE_URL = ${JSON.stringify(PUBLIC_API_URL)};
        function wireCopy(id, text, fallbackLabel) {
          const btn = document.getElementById(id);
          if (!btn) return;
          btn.addEventListener("click", async () => {
            try {
              await navigator.clipboard.writeText(text);
              const orig = btn.textContent;
              btn.textContent = "Copied!";
              setTimeout(() => { btn.textContent = orig; }, 1800);
            } catch (_) {
              window.prompt(fallbackLabel, text);
            }
          });
        }
        wireCopy("home-hero-copy-prompt", AGENT_PROMPT, "Copy this prompt for your AI agent:");
        wireCopy("home-copy-agent-prompt", AGENT_PROMPT, "Copy this prompt for your AI agent:");
        wireCopy("home-card-copy-agent-prompt", AGENT_PROMPT, "Copy this prompt for your AI agent:");
        wireCopy("home-copy-site-link", SITE_URL, "Copy VirtualCellAtHome URL:");

        const STAT_DOCS = {
          fast: ["Quick AI drug tests (Tier 1 Speedrun)", "A fast 1-second scan per medicine that checks how CellGemma thinks 5 cancer cell lines react across 3 doses (0.05, 0.5, 5 \u00b5M) \u2014 about 200\u00d7 faster than a full run, built to spot promising leads quickly."],
          scores: ["Gene-drug scores evaluated (Speedrun scale)", "Every 2-step Speedrun scores all 19,881 human genes in one forward pass (live total = Quick AI drug tests \u00d7 19,881, over 112M evaluations so far), saving the Top 50 UP, Top 50 DOWN, and key pathway marker scores (~846,000+ stored scores) in our searchable database."],
          panels: ["Full drug sets finished (448-compound cohorts)", "Complete sets of 448 approved medicines tested on the exact same cancer cell type and dose, so scientists can compare every drug side-by-side fairly."],
          full8k: ["Deep AI simulations (Tier 2 \u00b7 Full 8K decoder)", "Detailed full-model CellGemma checkups (up to 8,192 tokens) run through Google\u2019s official ExpressionDecoder to estimate how strongly each individual gene turns up or down."],
          wetlab: ["Real lab results linked (Tier 3 \u00b7 Wet-lab guardrails)", "2,679 unique wet-lab perturbations across 5 public atlases (Tahoe-100M, Replogle-Nadig, sci-Plex 3, Parse 10M, Dong) linked free under CC0-1.0 so we check AI predictions against reality and never waste volunteer GPUs re-running already-measured science."],
          organtox: ["FDA clinical safety profiles (OrganTox-NAM \u00b7 MIT)", "2,120 FDA/ChEMBL clinical safety guardrails (492 FDA boxed warnings, 273 withdrawn drugs, 893 severe 5-organ toxicity flags from DILIrank 2.0, DICTrank, ChEMBL v34 &amp; OpenFDA), integrated from shamsburki/organtox-nam (MIT license) so in-silico leads surface clinical risk immediately."],
        };
        const statExp = document.getElementById("home-stat-explain");
        let lastStatKey = "";
        document.querySelectorAll("#home-hero-stats .hero-stat-tile[data-stat-key]").forEach((tile) => {
          const key = tile.getAttribute("data-stat-key") || "";
          function showStat() {
            const info = STAT_DOCS[key];
            if (!info || !statExp || lastStatKey === key) return;
            lastStatKey = key;
            document.querySelectorAll("#home-hero-stats .hero-stat-tile").forEach((t) => t.classList.toggle("stat-active", t === tile));
            statExp.innerHTML = '<span class="stat-exp-body"><strong>' + info[0] + ':</strong> ' + info[1] + '</span>';
            statExp.classList.remove("stat-pulse");
            void statExp.offsetWidth;
            statExp.classList.add("stat-pulse");
          }
          tile.addEventListener("mouseenter", showStat);
          tile.addEventListener("focus", showStat);
          tile.addEventListener("click", showStat);
        });

        const hostedToggle = document.getElementById("home-hosted-toggle");
        const hostedDrawer = document.getElementById("home-hosted-drawer");
        if (hostedToggle && hostedDrawer) {
          hostedToggle.addEventListener("click", () => {
            const open = hostedDrawer.style.display === "none";
            hostedDrawer.style.display = open ? "block" : "none";
            hostedToggle.setAttribute("aria-expanded", String(open));
          });
        }
        const hostedRunBtn = document.getElementById("home-hosted-run-btn");
        if (hostedRunBtn) {
          hostedRunBtn.addEventListener("click", async () => {
            const drug = (document.getElementById("home-hosted-drug")?.value || "").trim();
            const dose = Number(document.getElementById("home-hosted-dose")?.value || 0.5);
            const st = document.getElementById("home-hosted-status");
            if (!drug) { if (st) st.textContent = "Enter a drug name first."; return; }
            hostedRunBtn.disabled = true;
            if (st) st.textContent = "Calling Google CellGemma Space (~10–25s)…";
            try {
              const r = await fetch("/api/hosted-run", {
                method: "POST",
                headers: { "Content-Type": "application/json" },
                body: JSON.stringify({ cell_context: "A549", drug, dose, max_new_tokens: 512, temperature: 0.0 }),
              });
              const d = await r.json().catch(() => ({}));
              if (!r.ok || !d.ok) {
                if (st) st.innerHTML = esc(d.error || ("HTTP " + r.status)) + ' <a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener">Open Google Demo &#8599;</a>';
              } else {
                if (st) st.innerHTML = (d.cached ? "Loaded saved hosted receipt" : ("Saved! " + (d.n_up || 0) + " up / " + (d.n_down || 0) + " down in " + (d.elapsed_s || "?") + "s")) + ' &rarr; <a href="' + esc(d.studio_url) + '"><strong>Open in Studio</strong></a> &middot; <a href="' + esc(d.atlas_url) + '">Atlas Receipt</a>';
              }
            } catch (err) {
              if (st) st.textContent = "Network error: " + String(err);
            } finally {
              hostedRunBtn.disabled = false;
            }
          });
        }

        const esc = (v) => String(v == null ? "" : v).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
        fetch("/api/blocks").then((r) => (r.ok ? r.json() : null)).then((d) => {
          if (d && d.summary) {
            const rawCount = Number(d.summary.total_screen_entries || 0);
            const totalStr = rawCount.toLocaleString("en-US");
            if (document.getElementById("home-stat-screens")) document.getElementById("home-stat-screens").textContent = totalStr;
            if (document.getElementById("home-hero-screens")) document.getElementById("home-hero-screens").textContent = totalStr;
            const geneEl = document.getElementById("home-hero-gene-evals");
            if (geneEl) {
              const totalGenes = rawCount * 19881;
              geneEl.textContent = totalGenes >= 1e6 ? ((totalGenes / 1e6).toFixed(1) + "M") : totalGenes.toLocaleString("en-US");
            }
          }
        }).catch(() => {});
        fetch("/api/bounties").then((r) => (r.ok ? r.json() : null)).then((d) => {
          const allTracked = ((d && d.bounties) || []).filter((b) => b.eligible_total);
          const heroPanels = document.getElementById("home-hero-panels");
          if (heroPanels && allTracked.length) {
            const doneCnt = allTracked.filter((b) => b.status === "completed").length;
            heroPanels.textContent = doneCnt + " / " + allTracked.length;
          }
          const box = document.getElementById("home-campaigns");
          if (!box) return;
          const rows = allTracked.sort((a, b) => {
            const rank = (x) => (x.status === "active" ? 0 : x.status === "completed" ? 2 : 1);
            return rank(a) - rank(b) || Number(b.id) - Number(a.id);
          }).slice(0, 6);
          if (!rows.length) { box.innerHTML = '<div class="muted" style="padding:16px 0;">No active campaigns right now.</div>'; return; }
          box.innerHTML = rows.map((b) => {
            const pct = Math.min(100, Math.round((100 * (b.screened_unique || 0)) / (b.eligible_total || 1)));
            const badge = b.status === "completed" ? '<span class="badge badge-consensus">Complete</span>'
              : b.status === "active" ? '<span class="badge badge-baseline">Running</span>'
              : '<span class="badge">Queued</span>';
            const title = String(b.title || "").split("|");
            return '<div class="campaign-row">' +
              '<div><div style="font-weight:650;">' + esc((title[0] || "").trim()) + '</div><div class="muted mono" style="font-size:0.74rem;">#' + esc(b.id) + ' &middot; ' + esc(b.cell_context) + '</div></div>' +
              '<div><div class="progress"><span style="width:' + pct + '%"></span></div><div class="muted mono" style="font-size:0.72rem;margin-top:5px;">' + Number(b.screened_unique || 0).toLocaleString() + ' / ' + Number(b.eligible_total).toLocaleString() + ' conditions &middot; ' + pct + '%</div></div>' +
              '<div style="display:flex;gap:8px;align-items:center;">' + badge + (b.results_url ? '<a class="btn btn-sm" href="/map">View</a>' : '') + '</div>' +
            '</div>';
          }).join("");
        }).catch(() => {
          const box = document.getElementById("home-campaigns");
          if (box) box.innerHTML = '<div class="muted" style="padding:16px 0;">Campaign feed unavailable &mdash; <a href="/map">open the map</a>.</div>';
        });
        Promise.all([
          fetch("/api/atlas?limit=15").then((r) => (r.ok ? r.json() : null)).catch(() => null),
          fetch("/api/screens?limit=15").then((r) => (r.ok ? r.json() : null)).catch(() => null),
        ]).then(([atlasRes, scrRes]) => {
          const tbody = document.getElementById("home-latest-activity");
          if (!tbody) return;
          const combined = [];
          ((atlasRes && atlasRes.tasks) || []).forEach((t) => {
            const pert = t.perturbation || {};
            const drugs = Array.isArray(pert.drugs) ? pert.drugs : (pert.drug ? [pert.drug] : []);
            const drugName = drugs.length ? drugs.join(" + ") : (t.label || t.id);
            const cell = String(t.cell_context || t.dataset || "A549");
            const dose = Array.isArray(pert.doses) && pert.doses.length ? pert.doses.join(" + ") : (pert.dose || pert.concentration || "");
            const isHosted = t.runtime_precision === "hosted-zerogpu-1024tok";
            const handle = isHosted ? "google-space" : String(t.worker_handle || "volunteer");
            combined.push({
              tsRaw: String(t.consensus_at || t.created_at || ""),
              handle,
              isHosted,
              badgeHtml: isHosted
                ? '<span class="badge badge-wetlab">Cloud Space</span>'
                : '<span class="badge badge-consensus">Deep AI 8K</span>',
              drugName,
              cell,
              dose,
              recUrl: "/atlas?task=" + encodeURIComponent(t.id),
              studioUrl: drugs.length ? ("/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drugs[0]) + "&tier=full") : "",
            });
          });
          ((scrRes && (scrRes.entries || scrRes.screens)) || []).forEach((e) => {
            const handle = String(e.worker_handle || "volunteer");
            const drugName = String(e.drug_name || e.pubchem_cid || "Compound");
            const cell = String(e.cell_name || e.cell_depmap_id || "Cell");
            const dose = e.dose_um != null ? (String(e.dose_um) + " \u00b5M") : "";
            const key = String(e.exp_key || "");
            combined.push({
              tsRaw: String(e.created_at || ""),
              handle,
              isHosted: false,
              badgeHtml: '<span class="badge badge-baseline">Speedrun</span>',
              drugName,
              cell,
              dose,
              recUrl: key ? ("/screen/" + encodeURIComponent(key)) : "/map",
              studioUrl: "/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drugName) + (e.dose_um != null ? ("&dose=" + encodeURIComponent(e.dose_um)) : ""),
            });
          });
          combined.sort((a, b) => b.tsRaw.localeCompare(a.tsRaw));
          const items = combined.slice(0, 15);
          if (!items.length) {
            tbody.innerHTML = '<tr><td colspan="5" class="muted">No recent volunteer runs recorded yet &mdash; <a href="/contribute">be the first to contribute</a>.</td></tr>';
            return;
          }
          tbody.innerHTML = items.map((e) => {
            const ts = e.tsRaw ? e.tsRaw.replace("T", " ").slice(0, 16) + " UTC" : "—";
            const who = e.isHosted
              ? '<span class="mono muted">@google-space</span>'
              : '<a class="mono" href="/a/' + encodeURIComponent(e.handle) + '">@' + esc(e.handle) + '</a>';
            return '<tr>' +
              '<td>' + who + '</td>' +
              '<td>' + e.badgeHtml + '</td>' +
              '<td><a href="' + e.recUrl + '"><strong>' + esc(e.drugName) + '</strong></a>' + (e.studioUrl ? (' &middot; <a href="' + e.studioUrl + '" style="font-size:0.78rem;">Studio</a>') : '') + '</td>' +
              '<td class="mono">' + esc(e.cell) + (e.dose ? (' &middot; ' + esc(e.dose)) : '') + '</td>' +
              '<td class="mono muted" style="font-size:0.78rem;">' + esc(ts) + '</td>' +
            '</tr>';
          }).join("");
        }).catch(() => {
          const tbody = document.getElementById("home-latest-activity");
          if (tbody) tbody.innerHTML = '<tr><td colspan="5" class="muted">Live activity feed unavailable &mdash; <a href="/results">open All Results</a>.</td></tr>';
        });
      })();
    </script>
  `;

  return renderPage({ title: "VirtualCellAtHome", exactTitle: true, activeNav: "home", openboundsUrl, bodyHtml });
}

export function renderAtlasPage(
  tasks: TaskRow[],
  campaigns: CampaignRow[],
  selectedTaskId: string | null,
  selectedCampaign: string | null,
  openboundsUrl: string
): string {
  const initialTask = tasks.find((t) => t.id === selectedTaskId) ?? tasks[0] ?? null;

  const taskPayloadJson = JSON.stringify(
    tasks.map((t) => {
      let pertObj: Record<string, unknown> = {};
      try {
        pertObj = JSON.parse(t.perturbation_json || "{}");
      } catch {
        pertObj = {};
      }
      return {
        id: t.id,
        source_tier: "in_silico",
        campaign_id: t.campaign_id,
        dataset: t.dataset,
        cell_context: t.cell_context,
        depmap_id: typeof pertObj.depmap_id === "string" ? pertObj.depmap_id : null,
        baseline_id: typeof pertObj.baseline_id === "string" ? pertObj.baseline_id : null,
        baseline_sha256: typeof pertObj.baseline_sha256 === "string" ? pertObj.baseline_sha256 : null,
        baseline_asset: typeof pertObj.baseline_asset === "string" ? pertObj.baseline_asset : null,
        perturbation_type: t.perturbation_type,
        label: perturbationLabel(t.perturbation_json, t.id),
        drugs: extractDrugNames(t.perturbation_json, t.perturbation_type),
        perturbation_json: t.perturbation_json,
        mean_rbo: t.mean_rbo,
        mean_pearson_r: t.mean_pearson_r,
        consensus_at: t.consensus_at,
        runtime_precision: t.runtime_precision || "pytorch-bf16",
        stage1_b64: t.consensus_stage1_b64,
      };
    })
  ).replace(/</g, "\\u003c");

  const campaignOptions = campaigns
    .map(
      (c) =>
        `<option value="${escHtml(c.id)}" ${selectedCampaign === c.id ? "selected" : ""}>${escHtml(c.title)}</option>`
    )
    .join("");

  const bodyHtml = `
    <div style="display:flex;justify-content:space-between;align-items:flex-end;flex-wrap:wrap;gap:12px;margin-bottom:18px;">
      <div>
        <h1 style="font-family:var(--font-display);margin:0 0 6px;">Interactive Perturbation Atlas</h1>
        <p class="muted" style="margin:0;">
          Compare <strong>${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)}</strong> predictions side-by-side with
          <strong>Wet-Lab Ground Truth</strong> profiles from Tahoe-100M.
          ${tip("Stage-1 Packed", TIPS.STAGE1_PACKED, true)} payloads decode live in your browser in <strong>&lt; 1 ms</strong>.
        </p>
      </div>
      <div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
        <span class="badge badge-wetlab">Wet-Lab Ground Truth &middot; Tahoe-100M (35)</span>
        <span class="badge badge-baseline">Fast Logit Screen &middot; 2-Step</span>
        <span class="badge badge-consensus">${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)} Full Stage 1+2</span>
      </div>
    </div>

    <!-- Search & Rank Atlas by Biological Effect -->
    <div class="card" style="margin-bottom:18px;border-color:rgba(52,211,153,0.32);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <h2 style="font-size:1.05rem;margin:0;color:var(--emerald);">Search &amp; Rank Atlas by Biological Effect (12 Pathway Gauges)</h2>
        <span id="pathway-index-status" class="mono muted" style="font-size:0.76rem;">Scoring published atlas, Fast Logit Screens &amp; Wet-Lab Ground Truth...</span>
      </div>
      <div class="grid grid-4" style="margin-bottom:12px;">
        <div>
          <label for="filter-source">Source</label>
          <select id="filter-source">
            <option value="">All Sources</option>
            <option value="in_silico">VirtualCellAtHome (Full Stage 1+2)</option>
            <option value="fast_logit_screen">Fast Logit Screen (2-Step)</option>
            <option value="wet_lab_ground_truth">Wet-Lab Ground Truth (Measured)</option>
          </select>
        </div>
        <div>
          <label for="filter-effect">Rank by Biological Effect</label>
          <select id="filter-effect"></select>
        </div>
        <div>
          <label for="filter-campaign">Campaign</label>
          <select id="filter-campaign">
            <option value="">All Campaigns</option>
            ${campaignOptions}
          </select>
        </div>
        <div>
          <label for="filter-type">Perturbation Type</label>
          <select id="filter-type">
            <option value="">All Types</option>
            <option value="drug">Single Drug</option>
            <option value="crispr">Single CRISPR</option>
            <option value="combo">Combination</option>
            <option value="bounty">Bounty</option>
          </select>
        </div>
      </div>
      <div style="display:grid;grid-template-columns:1fr;gap:8px;">
        <div class="grid grid-2" style="gap:10px;">
          <div>
            <label for="filter-task">Select Perturbation (Run A &mdash; In Silico &amp; Wet-Lab Ground Truth)</label>
            <select id="filter-task"></select>
          </div>
          <div>
            <label for="compare-select">Compare With... (Side-by-Side Run B)</label>
            <select id="compare-select">
              <option value="">None (Single View)</option>
            </select>
          </div>
        </div>
        <div id="effect-ranked-list" style="display:none;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:8px;margin-top:4px;"></div>
      </div>
    </div>

    <!-- Side-by-Side Compare Two Runs Panel -->
    <div id="compare-panel" class="card" style="display:none;margin-bottom:18px;border-color:rgba(2,132,199,0.45);background:var(--surface-1);">
      <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:12px;margin-bottom:12px;">
        <div>
          <span class="badge badge-wetlab" style="margin-bottom:6px;">Side-by-Side Gene &amp; Pathway Comparison</span>
          <h2 id="cmp-title" style="margin:0 0 6px;font-size:1.18rem;">Comparison</h2>
          <div id="cmp-subtitle" class="muted" style="font-size:0.84rem;line-height:1.45;"></div>
        </div>
        <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap;">
          <span id="cmp-cosine-badge" class="badge" style="font-size:0.84rem;padding:5px 12px;">Pathway Cosine: —</span>
          <button type="button" class="btn btn-sm" id="btn-cmp-swap">Swap Left &harr; Right</button>
          <button type="button" class="btn btn-sm btn-primary" id="btn-cmp-export-ipynb">Export Matched Pair (.ipynb)</button>
          <button type="button" class="btn btn-sm" id="btn-cmp-close">Close Compare &times;</button>
        </div>
      </div>

      <!-- Crystal-Clear Identity Cards: Which side is Real Wet Lab vs. AI Prediction -->
      <div class="grid grid-2" style="gap:10px;margin-bottom:14px;">
        <div id="cmp-card-a" class="card" style="padding:11px 14px;background:var(--surface-2);border-left:4px solid var(--cyan);">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;">
            <span id="cmp-badge-a" class="badge badge-consensus">SIDE A</span>
            <span class="mono muted" style="font-size:0.72rem;">Blue bars &middot; Left column</span>
          </div>
          <div id="cmp-card-a-title" style="font-weight:700;font-size:0.96rem;margin-top:5px;">&mdash;</div>
          <div id="cmp-card-a-desc" class="muted" style="font-size:0.79rem;margin-top:2px;">&mdash;</div>
        </div>
        <div id="cmp-card-b" class="card" style="padding:11px 14px;background:var(--surface-2);border-left:4px solid var(--amber);">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;">
            <span id="cmp-badge-b" class="badge badge-wetlab">SIDE B</span>
            <span class="mono muted" style="font-size:0.72rem;">Amber bars &middot; Right column</span>
          </div>
          <div id="cmp-card-b-title" style="font-weight:700;font-size:0.96rem;margin-top:5px;">&mdash;</div>
          <div id="cmp-card-b-desc" class="muted" style="font-size:0.79rem;margin-top:2px;">&mdash;</div>
        </div>
      </div>

      <div id="cmp-plain-verdict" class="callout-box" style="margin:0 0 14px;font-size:0.84rem;"></div>

      <div style="overflow-x:auto;margin-bottom:16px;">
        <table>
          <thead>
            <tr>
              <th>12-Gauge Biological Pathway</th>
              <th style="text-align:right;color:var(--cyan);" id="cmp-col-a">Side A</th>
              <th style="text-align:right;color:var(--amber);" id="cmp-col-b">Side B</th>
              <th style="text-align:right;" id="cmp-col-delta">Difference</th>
              <th style="min-width:170px;" id="cmp-col-bars">Side-by-Side Bars</th>
            </tr>
          </thead>
          <tbody id="cmp-pathway-tbody"></tbody>
        </table>
      </div>
      <div class="grid grid-2" style="margin-bottom:14px;">
        <div class="card" style="background:var(--surface-2);border-color:rgba(5,150,105,0.35);">
          <h3 id="cmp-shared-heading" style="margin:0 0 8px;font-size:0.95rem;color:var(--emerald);">Shared Movers &mdash; Genes Agreeing (Same Direction)</h3>
          <div id="cmp-shared-movers" class="mover-list"></div>
        </div>
        <div class="card" style="background:var(--surface-2);border-color:rgba(217,119,6,0.38);">
          <h3 id="cmp-opposite-heading" style="margin:0 0 8px;font-size:0.95rem;color:var(--amber);">Opposite Movers &mdash; Genes Disagreeing (Opposite Direction)</h3>
          <div id="cmp-opposite-movers" class="mover-list"></div>
        </div>
      </div>

      <!-- Direct Gene-by-Gene Comparison Scorecard -->
      <div class="card" style="background:var(--surface-2);padding:12px 14px;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <h3 style="margin:0;font-size:0.95rem;">Gene-by-Gene Comparison Table (Top Overlapping Genes)</h3>
          <span class="mono muted" style="font-size:0.74rem;">Click any gene to open its NIH/NCBI plain-English summary</span>
        </div>
        <div style="overflow-x:auto;max-height:320px;overflow-y:auto;">
          <table style="margin:0;font-size:0.82rem;">
            <thead>
              <tr>
                <th>Gene</th>
                <th style="text-align:right;color:var(--cyan);" id="cmp-gene-col-a">Side A</th>
                <th style="text-align:right;color:var(--amber);" id="cmp-gene-col-b">Side B</th>
                <th>Agreement</th>
              </tr>
            </thead>
            <tbody id="cmp-gene-tbody"></tbody>
          </table>
        </div>
      </div>
    </div>

    <div id="atlas-detail" class="card" style="margin-bottom:18px;">
      <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:12px;margin-bottom:14px;">
        <div>
          <div id="detail-source-badge" style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;margin-bottom:8px;"></div>
          <h2 id="detail-title" style="margin:0 0 6px;">${initialTask ? escHtml(perturbationLabel(initialTask.perturbation_json, initialTask.id)) : "Loading Perturbation Atlas..."}</h2>
          <div id="detail-drugs" style="display:flex;gap:6px;flex-wrap:wrap;margin-bottom:6px;"></div>
          <div id="detail-organ-tox" style="display:none;gap:6px;flex-wrap:wrap;align-items:center;margin-bottom:6px;"></div>
          <div id="detail-meta" class="mono muted" style="font-size:0.82rem;"></div>
        </div>
        <div class="btn-row">
          <button class="btn" id="btn-export-csv" type="button">Export CSV</button>
          <button class="btn" id="btn-export-json" type="button">Export JSON</button>
          <button class="btn" id="btn-export-graph" type="button" title="Export top 80 movers as Knowledge Graph JSON + Cypher statements (Neo4j / Cell-KG / Cytoscape)">Export Graph (Cypher/JSON)</button>
        </div>
      </div>

      <div id="promote-fast-bar" style="display:none;margin-bottom:14px;padding:12px 14px;border-radius:11px;border:1px solid rgba(52,211,153,0.38);background:rgba(16,185,129,0.08);"></div>
      <div id="ood-collapse-bar" style="display:none;margin-bottom:14px;padding:11px 14px;border-radius:11px;border:1px solid rgba(217,119,6,0.55);background:rgba(251,191,36,0.12);font-size:0.84rem;"></div>

      <div class="grid grid-4" style="margin-bottom:18px;">
        <div class="card" style="padding:12px;">
          <div class="stat-label" id="m-label-1">${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)}</div>
          <div class="stat-val" id="m-rbo" style="font-size:1.05rem;color:var(--emerald);">Single-pass (T=0.7)</div>
        </div>
        <div class="card" style="padding:12px;">
          <div class="stat-label" id="m-label-2">${tip("Replicate Agreement", TIPS.MEAN_PEARSON, true)}</div>
          <div class="stat-val" id="m-pearson" style="font-size:1.05rem;color:var(--cyan);">Single-pass (T=0.7)</div>
        </div>
        <div class="card" style="padding:12px;">
          <div class="stat-label" id="m-label-3">Browser Decode Time</div>
          <div class="stat-val" id="m-decode-ms" style="font-size:1.2rem;">—</div>
        </div>
        <div class="card" style="padding:12px;">
          <div class="stat-label" id="m-label-4">${tip("Stage-1 Packed", TIPS.STAGE1_PACKED, true)}</div>
          <div class="stat-val" id="m-bytes" style="font-size:1.1rem;">—</div>
        </div>
      </div>

      <!-- 12-Gauge Biological Pathway Fingerprint Dashboard -->
      <div class="card" style="background:var(--surface-2);margin-bottom:18px;border-color:rgba(2,132,199,0.25);">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
          <h3 style="margin:0;font-size:1.05rem;">12-Gauge Biological Pathway Fingerprint</h3>
          <span class="mono muted" style="font-size:0.76rem;">-100 (Suppressed) &larr; 0 &rarr; +100 (Activated) &middot; Click any gene for NIH summary</span>
        </div>
        <p id="pathway-summary" style="margin:0 0 14px;color:var(--text);font-size:0.92rem;background:rgba(16,185,129,0.10);border:1px solid rgba(5,150,105,0.28);padding:9px 12px;border-radius:9px;">
          Select a perturbation to compute its 12-gauge biological fingerprint.
        </p>
        <div id="pathway-gauges" class="gauge-grid"></div>
      </div>

      <!-- Closest Drug Twins (Cosine Similarity) -->
      <div id="drug-twins-section" class="card" style="background:var(--surface-2);margin-bottom:18px;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
          <h3 style="margin:0;font-size:1rem;">Closest Drug Twins (12-Gauge Cosine Similarity)</h3>
          <span class="mono muted" style="font-size:0.75rem;">Cross-atlas similarity across both Wet-Lab Ground Truth &amp; In Silico predictions</span>
        </div>
        <div id="drug-twins-grid" class="grid grid-2"></div>
      </div>

      <!-- Inline NIH/NCBI Gene Explainer Panel (opens on gene click) -->
      <div id="gene-explainer-panel" class="explainer-panel" style="display:none;">
        <div style="display:flex;justify-content:space-between;align-items:flex-start;gap:12px;margin-bottom:8px;">
          <div>
            <span class="badge badge-wetlab" style="margin-bottom:6px;">NIH / NCBI Live Gene Explainer (Edge-Cached)</span>
            <h3 id="ge-title" style="margin:0;font-size:1.15rem;"></h3>
            <div id="ge-aliases" class="mono muted" style="font-size:0.76rem;margin-top:3px;"></div>
          </div>
          <button type="button" class="btn btn-sm" id="ge-close">Close &times;</button>
        </div>
        <p id="ge-summary" style="margin:8px 0 12px;color:var(--text-2);font-size:0.88rem;"></p>
        <div id="ge-links" class="btn-row"></div>
      </div>

      <div class="grid grid-2" style="margin-bottom:18px;">
        <div class="card" style="background:var(--surface-2);">
          <h3 style="font-size:1rem;color:var(--emerald);">Top Upregulated Genes (<span id="chart-up-metric">${tip("Predicted LFC", TIPS.LFC, true)}</span>)</h3>
          <div id="chart-up"></div>
        </div>
        <div class="card" style="background:var(--surface-2);">
          <h3 style="font-size:1rem;color:var(--rose);">Top Downregulated Genes (<span id="chart-down-metric">${tip("Predicted LFC", TIPS.LFC, true)}</span>)</h3>
          <div id="chart-down"></div>
        </div>
      </div>

      <div style="display:flex;justify-content:space-between;align-items:center;gap:12px;flex-wrap:wrap;margin-bottom:10px;">
        <div>
          <h3 id="table-heading" style="margin:0;">Decoded Expression Table</h3>
          <div class="muted" style="font-size:0.78rem;">Click any gene row to open its live NIH/NCBI plain-English summary.</div>
        </div>
        <div style="min-width:240px;">
          <input id="gene-search" type="search" placeholder="Filter genes (e.g. CDKN1A, HSPA6, MYC)..." />
        </div>
      </div>
      <div style="overflow-x:auto;max-height:440px;overflow-y:auto;">
        <table>
          <thead id="decoded-thead">
            <tr>
              <th>Rank</th>
              <th>Gene</th>
              <th>Dir</th>
              <th>${tip("Baseline Expr", TIPS.BASELINE_EXPR, true)}</th>
              <th>${tip("Predicted Expr", TIPS.PREDICTED_EXPR, true)}</th>
              <th><span class="tip" title="Stage 1+2 residual relative to dataset mean-shift baseline. Its sign matches CellGemma's +GENE/-GENE token; Net Δ from untreated control can differ when the dataset mean-shift baseline is strongly opposite.">Residual Δ</span></th>
              <th>${tip("Net Δ (vs Ctrl)", TIPS.LFC, true)}</th>
            </tr>
          </thead>
          <tbody id="decoded-tbody"></tbody>
        </table>
      </div>
    </div>

    <script src="/assets/decoder.js"></script>
    <script src="/assets/pathways.js"></script>
    <script>
      const ATLAS_TASKS = ${taskPayloadJson};
      const REQUESTED_TASK_ID = ${JSON.stringify(selectedTaskId ?? "")} || (new URLSearchParams(window.location.search).get("task") || "");
      const INITIAL_TASK_ID = REQUESTED_TASK_ID || ${JSON.stringify(initialTask?.id ?? "")};
      const INITIAL_COMPARE_ID = new URLSearchParams(window.location.search).get("compare") || "";
      let currentDecoded = [];
      let currentTask = null;
      const decodedCache = new Map();
      const fingerprintCache = new Map();
      const geneInfoCache = new Map();
      let a549BackgroundLookup = null;

      fetch("/assets/data/cohort_findings.json")
        .then(r => (r.ok ? r.json() : null))
        .then(data => {
          const cohorts = data && Array.isArray(data.cohorts) ? data.cohorts : [];
          const c = cohorts.find(x => x && x.cohort_id === "a549-5um") || cohorts[0];
          if (c && c.background_lookup_k20 && typeof c.background_lookup_k20 === "object") {
            a549BackgroundLookup = c.background_lookup_k20;
            if (currentTask && currentDecoded && currentDecoded.length) {
              renderTable();
            }
          }
        })
        .catch(() => {});

      const IN_SILICO_LABELS = {
        l1: el("m-label-1").innerHTML,
        l2: el("m-label-2").innerHTML,
        l3: el("m-label-3").innerHTML,
        l4: el("m-label-4").innerHTML,
        thead: el("decoded-thead").innerHTML,
      };

      function el(id) { return document.getElementById(id); }
      function esc(s) {
        return String(s == null ? "" : s)
          .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
          .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
      }
      function fmtInt(n) {
        return n != null && isFinite(Number(n)) ? Number(n).toLocaleString() : "—";
      }
      function fmtPadj(p) {
        if (p == null || !isFinite(Number(p))) return "—";
        const v = Number(p);
        if (v === 0) return "< 1e-300";
        if (v < 0.001) return v.toExponential(2);
        return v.toFixed(4);
      }

      // Populate Biological Effect Ranking presets
      (function initEffectSelect() {
        const sel = el("filter-effect");
        const presets = (window.VCAHPathways && window.VCAHPathways.RANKING_PRESETS) || [];
        for (const p of presets) {
          const opt = document.createElement("option");
          opt.value = p.key;
          opt.textContent = p.label;
          sel.appendChild(opt);
        }
      })();

      async function ensureTaskDecoded(task) {
        if (decodedCache.has(task.id)) return decodedCache.get(task.id);
        if (task.source_tier === "wet_lab_ground_truth") {
          const t0 = performance.now();
          const mapRow = (g, idx) => ({
            rank: g.rank != null ? g.rank : (idx + 1),
            gene: g.gene,
            direction: g.direction || (Number(g.predicted_lfc) >= 0 ? "up" : "down"),
            raw_score: Number(g.predicted_lfc || 0),
            ctrl_expr: null,
            predicted_expr: null,
            predicted_lfc: Number(g.predicted_lfc || 0),
            padj: g.padj != null ? Number(g.padj) : null,
          });
          const rows = (task.top_genes || []).map(mapRow);
          const seenGenes = new Set(rows.map(r => String(r.gene || "").toUpperCase()));
          const extraPathwayRows = [];
          for (const pg of (task.pathway_genes || [])) {
            if (!pg || !pg.gene) continue;
            const key = String(pg.gene).toUpperCase();
            if (seenGenes.has(key)) continue;
            seenGenes.add(key);
            extraPathwayRows.push(mapRow(pg, rows.length + extraPathwayRows.length));
          }
          const scoringRows = extraPathwayRows.length ? rows.concat(extraPathwayRows) : rows;
          const res = {
            rows,
            all_rows: scoringRows,
            decode_ms: Number((performance.now() - t0).toFixed(2)),
            packed_bytes: 0,
            is_wetlab: true,
          };
          decodedCache.set(task.id, res);
          if (window.VCAHPathways) {
            fingerprintCache.set(task.id, window.VCAHPathways.scorePathwayFingerprint(scoringRows));
          }
          return res;
        }
        if (task.source_tier === "fast_logit_screen") {
          const t0 = performance.now();
          const cg = task.compact_genes || {};
          const rows = [];
          const seenGenes = new Set();
          const pushList = (arr, dir) => {
            if (!Array.isArray(arr)) return;
            for (const g of arr) {
              if (!g || !g.gene) continue;
              const sym = String(g.gene).toUpperCase();
              if (seenGenes.has(sym)) continue;
              seenGenes.add(sym);
              const rawScore = Number(g.score != null ? g.score : (g.predicted_lfc || 0));
              const signedScore = dir === "down" ? -Math.abs(rawScore) : Math.abs(rawScore);
              rows.push({
                rank: rows.length + 1,
                gene: sym,
                direction: dir,
                raw_score: rawScore,
                ctrl_expr: null,
                predicted_expr: null,
                predicted_lfc: signedScore,
                padj: null,
              });
            }
          };
          pushList(cg.top_up, "up");
          pushList(cg.top_down, "down");
          const extraMarkers = [];
          if (Array.isArray(cg.pathway_markers)) {
            for (const mg of cg.pathway_markers) {
              if (!mg || !mg.gene) continue;
              const sym = String(mg.gene).toUpperCase();
              if (seenGenes.has(sym)) continue;
              seenGenes.add(sym);
              const sc = Number(mg.score != null ? mg.score : (mg.predicted_lfc || 0));
              extraMarkers.push({
                rank: rows.length + extraMarkers.length + 1,
                gene: sym,
                direction: sc >= 0 ? "up" : "down",
                raw_score: sc,
                ctrl_expr: null,
                predicted_expr: null,
                predicted_lfc: sc,
                padj: null,
              });
            }
          }
          const scoringRows = extraMarkers.length ? rows.concat(extraMarkers) : rows;
          const res = {
            rows,
            all_rows: scoringRows,
            decode_ms: Number((performance.now() - t0).toFixed(2)),
            packed_bytes: 0,
            is_fast_screen: true,
          };
          decodedCache.set(task.id, res);
          if (window.VCAHPathways) {
            const fp = window.VCAHPathways.scorePathwayFingerprint(scoringRows);
            if (Array.isArray(task.pathway_12) && task.pathway_12.length === fp.gauges.length) {
              const vec = task.pathway_12.map(v => Number(v || 0));
              fp.vector = vec;
              fp.gauges = fp.gauges.map((g, i) => Object.assign({}, g, { score: vec[i] }));
            }
            fingerprintCache.set(task.id, fp);
          }
          return res;
        }
        if (!task.stage1_b64 || !window.VCAHDecoder) {
          const empty = {
            rows: [],
            all_rows: [],
            decode_ms: 0,
            packed_bytes: 0,
            lfc_method: "rank_estimate_fallback",
            decoder_id: null,
            expression_units: "log1p_normalized_delta",
          };
          task.lfc_method = empty.lfc_method;
          task.decoder_id = empty.decoder_id;
          task.expression_units = empty.expression_units;
          decodedCache.set(task.id, empty);
          return empty;
        }
        const res = await window.VCAHDecoder.unpackStage1Base64(task.stage1_b64, {
          dataset: task.dataset,
          baselineAsset: task.baseline_asset || null,
          baselineSha256: task.baseline_sha256 || null,
        });
        res.all_rows = res.rows || [];
        task.lfc_method = res.lfc_method || "rank_estimate_fallback";
        task.decoder_id = res.decoder_id || null;
        task.expression_units = res.expression_units || "log1p_normalized_delta";
        decodedCache.set(task.id, res);
        if (window.VCAHPathways) {
          const fp = window.VCAHPathways.scorePathwayFingerprint(res.rows);
          fingerprintCache.set(task.id, fp);
        }
        return res;
      }

      async function loadWetLabProfiles() {
        try {
          const resp = await fetch("/assets/data/wetlab_profiles.json");
          if (!resp.ok) return 0;
          const data = await resp.json();
          const profiles = Array.isArray(data && data.profiles) ? data.profiles : [];
          const existingIds = new Set(ATLAS_TASKS.map(t => t.id));
          let added = 0;
          for (const p of profiles) {
            if (!p || !p.id || existingIds.has(p.id)) continue;
            existingIds.add(p.id);
            ATLAS_TASKS.push({
              id: p.id,
              source_tier: "wet_lab_ground_truth",
              campaign_id: "wetlab-tahoe-100m",
              dataset: p.dataset || "tahoe",
              cell_context: p.cell_context || "A549",
              cell_organ: p.cell_organ || "Lung",
              perturbation_type: "drug",
              label: p.label || ((p.drug || p.id) + (p.dose ? " (" + p.dose + ")" : "") + " in " + (p.cell_context || "A549")),
              drugs: p.drug ? [p.drug] : [],
              drug: p.drug || "",
              dose: p.dose || "",
              moa: p.moa || "",
              targets: p.targets || "",
              source_paper: p.source_paper || (data && data.source_paper) || "Tahoe-100M (Zhang et al., 2025)",
              source_url: p.source_url || (data && data.source_url) || "https://huggingface.co/datasets/tahoebio/Tahoe-100M",
              n_cells_trt: p.n_cells_trt,
              n_cells_ctrl: p.n_cells_ctrl,
              n_genes_measured: p.n_genes_measured,
              n_genes_significant: p.n_genes_significant,
              top_genes: Array.isArray(p.top_genes) ? p.top_genes : [],
              pathway_genes: Array.isArray(p.pathway_genes) ? p.pathway_genes : [],
              stage1_b64: null,
              consensus_at: null,
            });
            added++;
          }
          return added;
        } catch (_) {
          return 0;
        }
      }

      async function loadFastLogitScreens() {
        try {
          const resp = await fetch("/api/screens?limit=100");
          if (!resp.ok) return 0;
          const data = await resp.json();
          const entries = Array.isArray(data && data.entries) ? data.entries : [];
          // Also fetch any explicitly requested screen:<exp_key> in ?task= or ?compare= even if outside newest 100
          const wantedKeys = [REQUESTED_TASK_ID, INITIAL_COMPARE_ID]
            .filter(x => typeof x === "string" && x.startsWith("screen:"))
            .map(x => x.slice("screen:".length));
          const loadedKeys = new Set(entries.map(e => e && e.exp_key).filter(Boolean));
          for (const wk of wantedKeys) {
            if (!wk || loadedKeys.has(wk)) continue;
            try {
              const singleResp = await fetch("/api/screens/" + encodeURIComponent(wk));
              if (singleResp.ok) {
                const sd = await singleResp.json();
                const ent = (sd && (sd.entry || sd.screen)) || sd;
                if (ent && ent.exp_key) {
                  entries.push(ent);
                  loadedKeys.add(ent.exp_key);
                }
              }
            } catch (_) {}
          }
          const existingIds = new Set(ATLAS_TASKS.map(t => t.id));
          let added = 0;
          for (const e of entries) {
            if (!e || !e.exp_key) continue;
            const id = "screen:" + e.exp_key;
            if (existingIds.has(id)) continue;
            existingIds.add(id);
            const doseLabel = e.dose_um != null ? (e.dose_um + " uM") : "0.5 uM";
            ATLAS_TASKS.push({
              id,
              exp_key: e.exp_key,
              block_id: e.block_id || null,
              source_tier: "fast_logit_screen",
              campaign_id: "fast-logit-screen",
              dataset: e.mode || "logit_screen_v1",
              cell_context: e.cell_name || e.cell_depmap_id || "A549",
              cell_depmap_id: e.cell_depmap_id || "",
              perturbation_type: "drug",
              label: (e.drug_name || e.exp_key) + " (" + doseLabel + ")",
              drugs: e.drug_name ? [e.drug_name] : [],
              drug: e.drug_name || "",
              pubchem_cid: e.pubchem_cid ?? null,
              dose_um: e.dose_um ?? 0.5,
              pathway_12: Array.isArray(e.pathway_12) ? e.pathway_12 : [],
              compact_genes: e.compact_genes || { top_up: [], top_down: [] },
              worker_handle: e.worker_handle || "community",
              source_credit: e.source_credit || null,
              source_license: e.source_license || "CC0-1.0",
              stage1_b64: null,
              consensus_at: e.created_at || null,
            });
            added++;
          }
          return added;
        } catch (_) {
          return 0;
        }
      }

      async function indexAllFingerprints() {
        const t0 = performance.now();
        for (const t of ATLAS_TASKS) {
          try { await ensureTaskDecoded(t); } catch (_) {}
        }
        const ms = (performance.now() - t0).toFixed(1);
        const nInSilico = ATLAS_TASKS.filter(t => t.source_tier === "in_silico").length;
        const nFastScreen = ATLAS_TASKS.filter(t => t.source_tier === "fast_logit_screen").length;
        const nWetLab = ATLAS_TASKS.filter(t => t.source_tier === "wet_lab_ground_truth").length;
        el("pathway-index-status").textContent =
          nInSilico + " Full Stage 1+2 + " + nFastScreen + " Fast Logit Screen + " + nWetLab + " Wet-Lab Ground Truth indexed in " + ms + " ms";
        if (currentTask) {
          renderDrugTwins(currentTask);
        }
        if (el("filter-effect").value) {
          populateTaskSelect();
        }
      }

      function getFilteredAndRankedTasks() {
        const src = el("filter-source").value;
        const camp = el("filter-campaign").value;
        const ptype = el("filter-type").value;
        const effectKey = el("filter-effect").value;
        let list = ATLAS_TASKS.filter(t =>
          (!src || t.source_tier === src) &&
          (!camp || t.campaign_id === camp) &&
          (!ptype || t.perturbation_type === ptype)
        );

        if (effectKey && window.VCAHPathways) {
          const [pwId, dir] = effectKey.split(":");
          const pwIdx = window.VCAHPathways.CANONICAL_PATHWAYS.findIndex(p => p.id === pwId);
          if (pwIdx >= 0) {
            list = [...list].sort((a, b) => {
              const fa = fingerprintCache.get(a.id);
              const fb = fingerprintCache.get(b.id);
              const sa = fa ? fa.vector[pwIdx] : 0;
              const sb = fb ? fb.vector[pwIdx] : 0;
              return dir === "asc" ? sa - sb : sb - sa;
            });
          }
        }
        return list;
      }

      function renderRankedEffectCards(filtered) {
        const box = el("effect-ranked-list");
        const effectKey = el("filter-effect").value;
        if (!effectKey || !filtered.length || !window.VCAHPathways) {
          box.style.display = "none";
          box.innerHTML = "";
          return;
        }
        const [pwId] = effectKey.split(":");
        const pwIdx = window.VCAHPathways.CANONICAL_PATHWAYS.findIndex(p => p.id === pwId);
        if (pwIdx < 0) { box.style.display = "none"; return; }

        box.style.display = "grid";
        box.innerHTML = filtered.slice(0, 6).map((t, i) => {
          const fp = fingerprintCache.get(t.id);
          const sc = fp ? fp.vector[pwIdx] : 0;
          const color = sc >= 0 ? "var(--emerald)" : "var(--rose)";
          const activeCls = currentTask && currentTask.id === t.id ? " active" : "";
          const tierTag = t.source_tier === "wet_lab_ground_truth"
            ? '<span class="badge badge-wetlab" style="font-size:0.64rem;padding:1px 6px;margin-left:6px;">Wet-Lab</span>'
            : (t.source_tier === "fast_logit_screen"
              ? '<span class="badge badge-baseline" style="font-size:0.64rem;padding:1px 6px;margin-left:6px;">Fast Screen</span>'
              : '<span class="badge badge-consensus" style="font-size:0.64rem;padding:1px 6px;margin-left:6px;">Full Stage 1+2</span>');
          return '<div class="rank-item' + activeCls + '" data-task-id="' + esc(t.id) + '">' +
            '<div><div style="font-weight:600;font-size:0.86rem;">#' + (i + 1) + ' ' + esc(t.label) + tierTag + '</div>' +
            '<div class="mono muted" style="font-size:0.74rem;">' + esc(t.dataset) + ' / ' + esc(t.cell_context) + '</div></div>' +
            '<div class="mono" style="font-weight:700;color:' + color + ';">' + (sc > 0 ? "+" : "") + sc.toFixed(1) + '</div>' +
          '</div>';
        }).join("");

        box.querySelectorAll(".rank-item").forEach(node => {
          node.addEventListener("click", () => {
            const tid = node.getAttribute("data-task-id");
            const t = ATLAS_TASKS.find(x => x.id === tid);
            if (t) {
              el("filter-task").value = t.id;
              renderTask(t);
              renderRankedEffectCards(getFilteredAndRankedTasks());
            }
          });
        });
      }

      function populateTaskSelect(preferredId) {
        const filtered = getFilteredAndRankedTasks();
        const sel = el("filter-task");
        sel.innerHTML = "";
        const effectKey = el("filter-effect").value;
        const pwIdx = effectKey && window.VCAHPathways
          ? window.VCAHPathways.CANONICAL_PATHWAYS.findIndex(p => p.id === effectKey.split(":")[0])
          : -1;

        const inSilicoList = filtered.filter(t => t.source_tier === "in_silico");
        const fastScreenList = filtered.filter(t => t.source_tier === "fast_logit_screen");
        const wetLabList = filtered.filter(t => t.source_tier === "wet_lab_ground_truth");

        const makeOpt = (t) => {
          const opt = document.createElement("option");
          opt.value = t.id;
          let suffix = "";
          if (pwIdx >= 0 && fingerprintCache.has(t.id)) {
            const sc = fingerprintCache.get(t.id).vector[pwIdx];
            suffix = " | Gauge " + (sc > 0 ? "+" : "") + sc.toFixed(1);
          }
          const extra = t.source_tier === "wet_lab_ground_truth" && t.moa
            ? (" · " + t.moa)
            : (t.source_tier === "fast_logit_screen" && t.source_credit ? (" · " + t.source_credit) : "");
          opt.textContent = t.label + " [" + t.dataset + " / " + t.cell_context + "]" + extra + suffix;
          return opt;
        };

        if (inSilicoList.length) {
          const og1 = document.createElement("optgroup");
          og1.label = "VirtualCellAtHome · Full Stage 1+2 (CellGemma) (" + inSilicoList.length + ")";
          for (const t of inSilicoList) og1.appendChild(makeOpt(t));
          sel.appendChild(og1);
        }
        if (fastScreenList.length) {
          const ogFast = document.createElement("optgroup");
          ogFast.label = "Fast Logit Screen · 2-Step (" + fastScreenList.length + ")";
          for (const t of fastScreenList) ogFast.appendChild(makeOpt(t));
          sel.appendChild(ogFast);
        }
        if (wetLabList.length) {
          const og2 = document.createElement("optgroup");
          og2.label = "Wet-Lab Ground Truth · Tahoe-100M Measured (" + wetLabList.length + ")";
          for (const t of wetLabList) og2.appendChild(makeOpt(t));
          sel.appendChild(og2);
        }

        renderRankedEffectCards(filtered);

        if (filtered.length === 0) {
          el("detail-source-badge").innerHTML = "";
          el("detail-title").textContent = ATLAS_TASKS.length === 0
            ? "No published tasks yet"
            : "No matching perturbations";
          el("detail-drugs").innerHTML = "";
          el("detail-meta").textContent = ATLAS_TASKS.length === 0
            ? "Volunteer GPUs are queued to screen unmeasured perturbations. Check /contribute to join."
            : "Adjust the Source, Campaign, or Type filter above.";
          el("pathway-summary").textContent = "No perturbation selected.";
          el("pathway-gauges").innerHTML = "";
          el("drug-twins-grid").innerHTML = '<div class="muted" style="font-size:0.84rem;">No other perturbations available for comparison yet.</div>';
          el("chart-up").innerHTML = "";
          el("chart-down").innerHTML = "";
          el("decoded-tbody").innerHTML = "";
          return;
        }

        const preferFirst = Boolean(effectKey) && !preferredId;
        const targetId = preferredId || (currentTask ? currentTask.id : INITIAL_TASK_ID);
        const pick = preferFirst
          ? filtered[0]
          : (filtered.find(t => t.id === targetId) || filtered[0]);
        sel.value = pick.id;
        renderTask(pick);
      }

      function formatRuntimePrecisionLabel(rp) {
        const key = String(rp || "pytorch-bf16").trim().toLowerCase();
        if (key === "mlx-8bit-ple-safe") return "MLX-8bit PLE-safe";
        if (key === "llamacpp-q8-bf16ffn") return "llama.cpp Q8+bf16";
        if (key === "hosted-zerogpu-1024tok") return "Google Space (≤1K tok)";
        if (key === "other-unbenchmarked") return "unbenchmarked";
        return "bf16";
      }

      function formatCreditHandle(credit, workerHandle) {
        const raw = String(credit || "").trim();
        if (raw) {
          if (raw.startsWith("@") || /\\s|\\/|\\./.test(raw)) return raw;
          return "@" + raw;
        }
        const wh = String(workerHandle || "community").trim();
        return wh.startsWith("@") ? wh : ("@" + wh);
      }

      let organToxCachePromise = null;
      function getOrganToxData() {
        if (!organToxCachePromise) {
          organToxCachePromise = fetch("/assets/data/organ_tox_guardrails.json")
            .then(r => (r.ok ? r.json() : null))
            .catch(() => null);
        }
        return organToxCachePromise;
      }

      function renderOrganToxBadges(drugNames, slot) {
        if (!slot) return;
        const names = (drugNames || []).map(x => String(x || "").trim()).filter(Boolean);
        if (!names.length) {
          slot.style.display = "none";
          slot.innerHTML = "";
          return;
        }
        const renderToken = (slot.__toxSeq = (slot.__toxSeq || 0) + 1);
        getOrganToxData().then(data => {
          if (slot.__toxSeq !== renderToken) return;
          const map = data && data.drugs;
          if (!map) { slot.style.display = "none"; slot.innerHTML = ""; return; }
          const pills = [];
          for (const rawName of names) {
            const key = rawName.toLowerCase().replace(/[^a-z0-9]+/g, " ").trim();
            const rec = map[key] || map[rawName.toLowerCase().trim()];
            if (!rec) continue;
            const prefix = names.length > 1 ? (esc(rawName) + ": ") : "";
            if (rec.wd) {
              pills.push('<span class="badge" style="border-color:rgba(225,29,72,0.55);color:var(--rose);font-size:0.74rem;" title="' + esc(rec.wc || "Withdrawn in ChEMBL v34") + '">' + prefix + 'ChEMBL Withdrawn</span>');
            }
            if (rec.bw) {
              pills.push('<span class="badge badge-baseline" style="font-size:0.74rem;" title="OpenFDA Boxed Warning' + (rec.bwo && rec.bwo.length ? (" (" + esc(rec.bwo.join(", ")) + ")") : "") + '">' + prefix + 'FDA Boxed Warning</span>');
            }
            if (rec.org && rec.org.length) {
              pills.push('<span class="badge badge-wetlab" style="font-size:0.74rem;" title="FDA DILIrank 2.0 / DICTrank / OpenFDA / ChEMBL 5-organ clinical safety profile">' + prefix + '5-Organ Flags: ' + esc(rec.org.join(", ")) + '</span>');
            } else if (rec.dili || rec.dict) {
              const lbl = [rec.dili ? ("DILI: " + rec.dili) : "", rec.dict ? ("DICT: " + rec.dict) : ""].filter(Boolean).join(" · ");
              pills.push('<span class="badge" style="font-size:0.74rem;">' + prefix + esc(lbl) + '</span>');
            }
          }
          if (!pills.length) {
            slot.style.display = "none";
            slot.innerHTML = "";
            return;
          }
          pills.push('<a class="muted mono" style="font-size:0.72rem;margin-left:2px;" href="https://github.com/shamsburki/organtox-nam" target="_blank" rel="noopener">OrganTox-NAM (MIT) &#8599;</a>');
          slot.innerHTML = pills.join("");
          slot.style.display = "flex";
        });
      }

      async function promoteFastHitToFull(task, btn, statusEl) {
        if (!task || !task.drug) return;
        const origLabel = btn.textContent;
        btn.disabled = true;
        btn.textContent = "Validating PubChem & Queuing...";
        statusEl.style.color = "var(--cyan)";
        statusEl.textContent = "Validating exact PubChem IsomericSMILES and queuing Full 8,192-Token Stage 1+2 task...";
        try {
          const cellName = String(task.cell_context || "A549").trim();
          const dataset = cellName.toUpperCase() === "K562" ? "k562" : "tahoe";
          const dose = task.dose_um != null ? (task.dose_um + " uM") : "0.5 uM";
          const resp = await fetch("/api/custom-task", {
            method: "POST",
            headers: { "Content-Type": "application/json" },
            body: JSON.stringify({
              dataset,
              cell_context: cellName,
              mode: "single_drug",
              drug: task.drug,
              dose,
            }),
          });
          const data = await resp.json();
          if (resp.ok && data && data.task_id) {
            const runUrl = "/run?q=" + encodeURIComponent(task.drug);
            if (data.already_published && data.atlas_url) {
              statusEl.style.color = "var(--emerald)";
              statusEl.innerHTML =
                'Already published in Full Stage 1+2 Atlas: <code>' + esc(data.task_id) + '</code> ' +
                '<a href="' + esc(data.atlas_url) + '" style="font-weight:600;margin-left:6px;">Open Full Prediction &rarr;</a> ' +
                '<a href="' + esc(runUrl) + '" style="margin-left:8px;">Open /run &rarr;</a>';
            } else {
              statusEl.style.color = "var(--emerald)";
              statusEl.innerHTML =
                (data.created ? "Queued Full Stage 1+2 verification task: " : "Already queued for Full Stage 1+2 verification: ") +
                '<code>' + esc(data.task_id) + '</code> ' +
                '<a href="' + esc(runUrl) + '" style="font-weight:600;margin-left:8px;">Run on your GPU at /run &rarr;</a>';
            }
          } else {
            statusEl.style.color = resp.status === 409 ? "var(--amber)" : "var(--rose)";
            statusEl.textContent = (data && data.error) ? data.error : "Could not queue Full Stage 1+2 task.";
          }
        } catch (err) {
          statusEl.style.color = "var(--rose)";
          statusEl.textContent = "Network error while promoting task: " + String(err);
        } finally {
          btn.disabled = false;
          btn.textContent = origLabel;
        }
      }

      async function renderTask(task) {
        currentTask = task;
        const isWetLab = task.source_tier === "wet_lab_ground_truth";
        const isFastScreen = task.source_tier === "fast_logit_screen";
        el("detail-title").textContent = task.label;

        const promoteBar = el("promote-fast-bar");
        const oodBar = el("ood-collapse-bar");
        if (oodBar) {
          const cg = task.collapse_gate;
          if (!isWetLab && !isFastScreen && cg && cg.status === "collapsed_unassessed") {
            oodBar.style.display = "block";
            oodBar.innerHTML =
              '<strong><span class="badge badge-baseline" style="margin-right:6px;">OOD COLLAPSE GATE (&lt;500 TOKENS) &middot; UNASSESSED</span></strong>' +
              'Estimated output length is only <code>' + Number(cg.estimated_tokens || 0) + ' tokens</code> (below the 500-token premature-EOS gate from Garibaldi 2026 / HLTH-20515). Treat this run as <strong>UNASSESSED</strong>, not &ldquo;safe&rdquo; or &ldquo;no effect&rdquo; &mdash; <a href="/findings">see failure-mode audit &rarr;</a>';
          } else if (!isWetLab && !isFastScreen && cg && cg.status === "truncated_8192_cap") {
            oodBar.style.display = "block";
            oodBar.innerHTML =
              '<span class="badge badge-baseline" style="margin-right:6px;">8,192-TOKEN CAP REACHED</span>' +
              'This run hit the <code>8,192</code>-token generation cap (<code>' + Number(cg.estimated_tokens || 8192) + '</code> est. tokens); tail ranks may include repeated gene tokens.';
          } else {
            oodBar.style.display = "none";
            oodBar.innerHTML = "";
          }
        }
        if (isWetLab) {
          const srcUrl = task.source_url || "https://huggingface.co/datasets/tahoebio/Tahoe-100M";
          el("detail-source-badge").innerHTML =
            '<span class="badge badge-wetlab" style="font-size:0.78rem;padding:4px 10px;">Wet-Lab Ground Truth &middot; Tahoe-100M Measured</span>' +
            '<a class="btn btn-sm" style="border-color:rgba(56,189,248,0.45);color:var(--cyan);" href="' + esc(srcUrl) + '" target="_blank" rel="noopener">Tahoe-100M Dataset (HuggingFace) &#8599;</a>';
          if (promoteBar) { promoteBar.style.display = "none"; promoteBar.innerHTML = ""; }
        } else if (isFastScreen) {
          const creditDisplay = formatCreditHandle(task.source_credit, task.worker_handle);
          const creditPill = '<span class="badge" style="font-size:0.74rem;padding:3px 9px;border-color:rgba(251,191,36,0.42);color:#fde68a;">Credit: ' + esc(creditDisplay) + '</span>';
          const licensePill = '<span class="badge" style="font-size:0.74rem;padding:3px 9px;">License: ' + esc(task.source_license || "CC0-1.0") + '</span>';
          el("detail-source-badge").innerHTML =
            '<span class="badge badge-baseline" style="font-size:0.78rem;padding:4px 10px;">Fast Logit Screen &middot; 2-Step</span>' +
            creditPill +
            licensePill;
          if (promoteBar) {
            promoteBar.style.display = "block";
            promoteBar.innerHTML =
              '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">' +
                '<div style="font-size:0.84rem;color:#cbd5e1;">' +
                  '<strong style="color:var(--emerald);">Promote Fast Hit &rarr; Full 8,192-Token Stage 1+2 Verification</strong>' +
                  '<div class="muted" style="font-size:0.78rem;">Validates exact PubChem <code>IsomericSMILES</code> and queues <code>' + esc(task.drug || task.label) + '</code> (' + esc(task.dose_um != null ? (task.dose_um + " uM") : "0.5 uM") + ') in <code>' + esc(task.cell_context) + '</code> for full 20,000-gene CellGemma decoding.</div>' +
                '</div>' +
                '<button type="button" class="btn btn-primary" id="btn-promote-full" style="background:linear-gradient(135deg,#10b981,#34d399);color:#03111c;font-weight:700;">Promote to Full 8,192-Token Verification &rarr;</button>' +
              '</div>' +
              '<div id="promote-fast-status" class="mono" style="font-size:0.80rem;margin-top:8px;"></div>';
            const promoteBtn = el("btn-promote-full");
            const promoteStatus = el("promote-fast-status");
            if (promoteBtn && promoteStatus) {
              promoteBtn.addEventListener("click", () => promoteFastHitToFull(task, promoteBtn, promoteStatus));
            }
          }
        } else {
          const rpRaw = task.runtime_precision || "pytorch-bf16";
          const rpLabel = formatRuntimePrecisionLabel(rpRaw);
          el("detail-source-badge").innerHTML =
            '<span class="badge badge-consensus" style="font-size:0.78rem;padding:4px 10px;">VirtualCellAtHome &middot; Full Stage 1+2 (CellGemma)</span>' +
            '<span class="badge" style="font-size:0.72rem;padding:3px 9px;border-color:rgba(148,163,184,0.34);color:#cbd5e1;" title="Runtime precision provenance: ' + esc(rpRaw) + '">' + esc(rpLabel) + '</span>';
          if (promoteBar) { promoteBar.style.display = "none"; promoteBar.innerHTML = ""; }
        }

        el("detail-drugs").innerHTML = (task.drugs || []).map(d =>
          '<a class="drug-chip" href="/drug/' + encodeURIComponent(d) + '">Drug Explainer (NIH PubChem): ' + esc(d) + ' &rarr;</a>'
        ).join("") + (isWetLab && task.targets ? task.targets.split(/[,;]+/).map(s => s.trim()).filter(Boolean).map(g =>
          '<button type="button" class="gene-chip" data-target-gene="' + esc(g) + '">Target: ' + esc(g) + '</button>'
        ).join("") : "");

        el("detail-drugs").querySelectorAll("[data-target-gene]").forEach(btn => {
          btn.addEventListener("click", () => openGeneExplainer(btn.getAttribute("data-target-gene")));
        });
        renderOrganToxBadges((task.drugs && task.drugs.length) ? task.drugs : (task.drug ? [task.drug] : []), el("detail-organ-tox"));

        if (isWetLab) {
          el("detail-meta").textContent =
            task.id + " · " + task.dataset + " / " + task.cell_context +
            (task.cell_organ ? " (" + task.cell_organ + ")" : "") +
            (task.moa ? " · MoA: " + task.moa : "") +
            " · " + (task.source_paper || "Tahoe-100M (Zhang et al., 2025)");
          el("m-label-1").textContent = "Genes Measured";
          el("m-rbo").style.color = "var(--cyan)";
          el("m-rbo").textContent = fmtInt(task.n_genes_measured);
          el("m-label-2").textContent = "Significant (padj < 0.05)";
          el("m-pearson").style.color = "var(--emerald)";
          el("m-pearson").textContent = fmtInt(task.n_genes_significant);
          el("m-label-3").textContent = "Cells (Treated / Control)";
          el("m-decode-ms").textContent = fmtInt(task.n_cells_trt) + " / " + fmtInt(task.n_cells_ctrl);
          el("m-label-4").textContent = "Mechanism of Action (MoA)";
          el("m-bytes").textContent = task.moa || "Unclassified";
          el("chart-up-metric").textContent = "Measured LFC";
          el("chart-down-metric").textContent = "Measured LFC";
          el("table-heading").textContent = "Measured Differential Expression Table (Top 40 Up + Top 40 Down)";
          el("decoded-thead").innerHTML =
            "<tr><th>Rank</th><th>Gene</th><th>Dir</th><th>Source</th><th>Adjusted p-value (padj)</th><th>Measured LFC</th></tr>";
        } else if (isFastScreen) {
          el("detail-meta").textContent =
            (task.exp_key || task.id) +
            (task.block_id ? " · block " + task.block_id : "") +
            " · " + (task.cell_depmap_id ? task.cell_depmap_id + " / " : "") + task.cell_context +
            " · worker @" + (task.worker_handle || "community") +
            (task.source_credit ? " · credit: " + task.source_credit : "") +
            " · " + (task.source_license || "CC0-1.0");
          el("m-label-1").textContent = "Screen Tier";
          el("m-rbo").style.color = "var(--amber)";
          el("m-rbo").textContent = "Fast Logit Screen (2-Step)";
          el("m-label-2").textContent = "Source Credit";
          el("m-pearson").style.color = "var(--cyan)";
          el("m-pearson").textContent = task.source_credit || ("@" + (task.worker_handle || "community"));
          el("m-label-3").textContent = "License";
          el("m-decode-ms").textContent = task.source_license || "CC0-1.0";
          el("m-label-4").textContent = "Cell DepMap ID";
          el("m-bytes").textContent = task.cell_depmap_id || task.cell_context;
          el("chart-up-metric").textContent = "Logit Score";
          el("chart-down-metric").textContent = "Logit Score";
          el("table-heading").textContent = "Compact Fast Logit Screen Table (Top 50 Up + Top 50 Down)";
          el("decoded-thead").innerHTML =
            "<tr><th>Rank</th><th>Gene</th><th>Dir</th><th>Screen Mode</th><th>Block</th><th>Logit Score</th></tr>";
        } else {
          el("detail-meta").textContent = task.id + " · " + task.dataset + " / " + task.cell_context + " · " + task.perturbation_type + " · published " + (task.consensus_at || "");
          el("m-label-1").innerHTML = IN_SILICO_LABELS.l1;
          el("m-rbo").style.color = "var(--emerald)";
          el("m-rbo").textContent = task.mean_rbo != null ? "RBO " + Number(task.mean_rbo).toFixed(3) : "Single-pass (T=0.7)";
          el("m-label-2").innerHTML = IN_SILICO_LABELS.l2;
          el("m-pearson").style.color = "var(--cyan)";
          el("m-pearson").textContent = task.mean_pearson_r != null ? "r = " + Number(task.mean_pearson_r).toFixed(3) : "Single-pass (T=0.7)";
          el("m-label-3").innerHTML = IN_SILICO_LABELS.l3;
          el("m-label-4").innerHTML = IN_SILICO_LABELS.l4;
          el("chart-up-metric").textContent = "Predicted LFC";
          el("chart-down-metric").textContent = "Predicted LFC";
          el("table-heading").textContent = "Decoded Expression Table";
          el("decoded-thead").innerHTML = IN_SILICO_LABELS.thead;
        }

        try {
          const res = await ensureTaskDecoded(task);
          currentDecoded = res.rows || [];
          if (!isWetLab && !isFastScreen) {
            el("m-decode-ms").textContent = res.decode_ms != null ? res.decode_ms + " ms" : "—";
            el("m-bytes").textContent = res.packed_bytes ? res.packed_bytes + " B" : "—";
            const rpRaw = task.runtime_precision || "pytorch-bf16";
            const rpLabel = formatRuntimePrecisionLabel(rpRaw);
            const isOfficialDec = res.lfc_method === "official_expression_decoder";
            const decPill = isOfficialDec
              ? '<span class="badge badge-consensus" style="font-size:0.72rem;padding:3px 9px;" title="Exact Google DeepMind ExpressionDecoder MLP (log1p_normalized_delta)">Official ExpressionDecoder (' + esc(res.decoder_id || task.dataset || "tahoe") + ')</span>'
              : '<span class="badge badge-baseline" style="font-size:0.72rem;padding:3px 9px;" title="Fallback rank-derived LFC estimate (decoder weights unavailable)">Rank-Derived Estimate</span>';
            el("detail-source-badge").innerHTML =
              '<span class="badge badge-consensus" style="font-size:0.78rem;padding:4px 10px;">VirtualCellAtHome &middot; Full Stage 1+2 (CellGemma)</span>' +
              '<span class="badge" style="font-size:0.72rem;padding:3px 9px;border-color:rgba(148,163,184,0.34);color:#cbd5e1;" title="Runtime precision provenance: ' + esc(rpRaw) + '">' + esc(rpLabel) + '</span>' +
              decPill;
          }
          renderPathwayFingerprint(task);
          renderDrugTwins(task);
          renderCharts(currentDecoded);
          renderTable();
          renderComparisonPanel();
        } catch (err) {
          if (!isWetLab && !isFastScreen) el("m-decode-ms").textContent = "Error";
          el("pathway-summary").textContent = "Failed to decode payload: " + String(err);
        }
      }

      function populateCompareSelect(preferredId) {
        const sel = el("compare-select");
        if (!sel) return;
        const prev = preferredId !== undefined ? preferredId : sel.value;
        sel.innerHTML = '<option value="">None (Single View)</option>';

        const inSilicoList = ATLAS_TASKS.filter(t => t.source_tier === "in_silico");
        const fastScreenList = ATLAS_TASKS.filter(t => t.source_tier === "fast_logit_screen");
        const wetLabList = ATLAS_TASKS.filter(t => t.source_tier === "wet_lab_ground_truth");

        const makeOpt = (t) => {
          const opt = document.createElement("option");
          opt.value = t.id;
          const tag = t.source_tier === "wet_lab_ground_truth"
            ? "Wet-Lab"
            : (t.source_tier === "fast_logit_screen" ? "Fast Screen" : "Full Stage 1+2");
          opt.textContent = "[" + tag + "] " + t.label + " (" + t.dataset + " / " + t.cell_context + ")";
          return opt;
        };

        if (inSilicoList.length) {
          const og1 = document.createElement("optgroup");
          og1.label = "VirtualCellAtHome · Full Stage 1+2 (CellGemma) (" + inSilicoList.length + ")";
          for (const t of inSilicoList) og1.appendChild(makeOpt(t));
          sel.appendChild(og1);
        }
        if (fastScreenList.length) {
          const ogFast = document.createElement("optgroup");
          ogFast.label = "Fast Logit Screen · 2-Step (" + fastScreenList.length + ")";
          for (const t of fastScreenList) ogFast.appendChild(makeOpt(t));
          sel.appendChild(ogFast);
        }
        if (wetLabList.length) {
          const og2 = document.createElement("optgroup");
          og2.label = "Wet-Lab Ground Truth · Tahoe-100M Measured (" + wetLabList.length + ")";
          for (const t of wetLabList) og2.appendChild(makeOpt(t));
          sel.appendChild(og2);
        }

        if (prev && ATLAS_TASKS.some(t => t.id === prev)) {
          sel.value = prev;
        } else {
          sel.value = "";
        }
      }

      let lastComparePair = null;

      async function renderComparisonPanel() {
        const panel = el("compare-panel");
        const sel = el("compare-select");
        if (!panel || !sel) return;
        const compareId = sel.value;
        if (!compareId || !currentTask) {
          lastComparePair = null;
          panel.style.display = "none";
          return;
        }
        const taskB = ATLAS_TASKS.find(x => x.id === compareId);
        if (!taskB) {
          lastComparePair = null;
          panel.style.display = "none";
          return;
        }

        panel.style.display = "block";
        const describeRole = (t) => {
          if (t.source_tier === "wet_lab_ground_truth") {
            return {
              short: "Real Lab",
              badge: "REAL WET-LAB DATA (Measured in Living Cells)",
              badgeCls: "badge-wetlab",
              desc: "Physically measured laboratory gene-expression experiment (" + (t.source_paper || "Tahoe-100M") + ") in " + t.cell_context + ".",
              units: "Measured LFC",
            };
          }
          if (t.source_tier === "fast_logit_screen") {
            return {
              short: "Quick AI",
              badge: "AI PREDICTION (Quick 2-Step Speedrun)",
              badgeCls: "badge-baseline",
              desc: "In-silico 2-step CellGemma logit prediction in " + t.cell_context + " (fast screening score, not lab measurement).",
              units: "AI Logit Score",
            };
          }
          return {
            short: "Deep AI",
            badge: "AI PREDICTION (Deep 8,192-Token Checkup)",
            badgeCls: "badge-consensus",
            desc: "In-silico full CellGemma prediction decoded through Google\u2019s ExpressionDecoder in " + t.cell_context + ".",
            units: "AI Predicted LFC",
          };
        };
        const roleA = describeRole(currentTask);
        const roleB = describeRole(taskB);
        const tagA = roleA.short === roleB.short ? (roleA.short + " A") : roleA.short;
        const tagB = roleA.short === roleB.short ? (roleB.short + " B") : roleB.short;

        el("cmp-title").innerHTML =
          '<span style="color:var(--cyan);">' + esc(tagA) + ': ' + esc(currentTask.label) + '</span>' +
          ' <span class="muted" style="font-weight:400;">vs.</span> ' +
          '<span style="color:var(--amber);">' + esc(tagB) + ': ' + esc(taskB.label) + '</span>';
        el("cmp-subtitle").textContent =
          "Compare left (" + tagA + " · " + currentTask.cell_context + ") directly against right (" + tagB + " · " + taskB.cell_context + ") across 12 biological pathways and individual overlapping genes.";

        if (el("cmp-badge-a")) { el("cmp-badge-a").className = "badge " + roleA.badgeCls; el("cmp-badge-a").textContent = roleA.badge; }
        if (el("cmp-card-a-title")) el("cmp-card-a-title").textContent = currentTask.label + " (" + currentTask.cell_context + ")";
        if (el("cmp-card-a-desc")) el("cmp-card-a-desc").textContent = roleA.desc;

        if (el("cmp-badge-b")) { el("cmp-badge-b").className = "badge " + roleB.badgeCls; el("cmp-badge-b").textContent = roleB.badge; }
        if (el("cmp-card-b-title")) el("cmp-card-b-title").textContent = taskB.label + " (" + taskB.cell_context + ")";
        if (el("cmp-card-b-desc")) el("cmp-card-b-desc").textContent = roleB.desc;

        el("cmp-col-a").textContent = tagA + " (" + currentTask.cell_context + ")";
        el("cmp-col-b").textContent = tagB + " (" + taskB.cell_context + ")";
        if (el("cmp-col-delta")) el("cmp-col-delta").textContent = "Diff (" + tagB + " \u2212 " + tagA + ")";
        if (el("cmp-col-bars")) el("cmp-col-bars").innerHTML = 'Bars (<span style="color:var(--cyan);font-weight:700;">Top = ' + esc(tagA) + '</span> &middot; <span style="color:var(--amber);font-weight:700;">Bottom = ' + esc(tagB) + '</span>)';
        if (el("cmp-gene-col-a")) el("cmp-gene-col-a").textContent = tagA + " (" + roleA.units + ")";
        if (el("cmp-gene-col-b")) el("cmp-gene-col-b").textContent = tagB + " (" + roleB.units + ")";

        const [resA, resB] = await Promise.all([ensureTaskDecoded(currentTask), ensureTaskDecoded(taskB)]);
        const fpA = fingerprintCache.get(currentTask.id);
        const fpB = fingerprintCache.get(taskB.id);
        let pairCosine = null;

        if (fpA && fpB && window.VCAHPathways) {
          const cos = window.VCAHPathways.cosineSimilarity(fpA.vector, fpB.vector);
          pairCosine = Number(cos.toFixed(4));
          const pct = Math.round(cos * 100);
          const cosColor = cos >= 0.5 ? "var(--emerald)" : (cos < 0 ? "var(--rose)" : "var(--cyan)");
          const badge = el("cmp-cosine-badge");
          badge.style.color = cosColor;
          badge.style.borderColor = cosColor;
          badge.textContent = "Pathway Agreement: " + pct + "% (cos " + cos.toFixed(2) + ")";

          el("cmp-pathway-tbody").innerHTML = fpA.gauges.map((gA, idx) => {
            const gB = fpB.gauges[idx];
            const sA = gA ? gA.score : 0;
            const sB = gB ? gB.score : 0;
            const delta = Number((sB - sA).toFixed(1));
            const pctA = Math.min(50, Math.abs(sA) / 2).toFixed(1);
            const pctB = Math.min(50, Math.abs(sB) / 2).toFixed(1);
            const barA = sA >= 0
              ? '<div class="cmp-bar-a-pos" style="width:' + pctA + '%"></div>'
              : '<div class="cmp-bar-a-neg" style="width:' + pctA + '%"></div>';
            const barB = sB >= 0
              ? '<div class="cmp-bar-b-pos" style="width:' + pctB + '%"></div>'
              : '<div class="cmp-bar-b-neg" style="width:' + pctB + '%"></div>';
            const dColor = Math.abs(delta) < 5 ? "var(--muted)" : (delta > 0 ? "var(--emerald)" : "var(--rose)");
            return '<tr>' +
              '<td><span class="tip" tabindex="0" data-tip="' + esc(gA.description) + '"><strong>' + esc(gA.name) + '</strong></span></td>' +
              '<td class="mono" style="text-align:right;color:var(--cyan);font-weight:600;">' + (sA > 0 ? "+" : "") + sA.toFixed(1) + '</td>' +
              '<td class="mono" style="text-align:right;color:var(--amber);font-weight:600;">' + (sB > 0 ? "+" : "") + sB.toFixed(1) + '</td>' +
              '<td class="mono" style="text-align:right;font-weight:700;color:' + dColor + ';">' + (delta > 0 ? "+" : "") + delta.toFixed(1) + '</td>' +
              '<td><div class="cmp-dual-wrap">' +
                '<div class="cmp-dual-track" title="' + esc(tagA) + ': ' + sA.toFixed(1) + '"><div class="gauge-center"></div>' + barA + '</div>' +
                '<div class="cmp-dual-track" title="' + esc(tagB) + ': ' + sB.toFixed(1) + '"><div class="gauge-center"></div>' + barB + '</div>' +
              '</div></td>' +
            '</tr>';
          }).join("");
        } else {
          el("cmp-cosine-badge").textContent = "Pathway Agreement: N/A";
          el("cmp-pathway-tbody").innerHTML = '<tr><td colspan="5" class="muted">Pathway scores unavailable for one of the selected runs.</td></tr>';
        }

        // Compute Shared vs. Opposite Movers across all available genes in Side A & Side B (last-write-wins)
        const mapA = new Map();
        for (const r of (resA.all_rows || resA.rows || [])) {
          if (!r || !r.gene) continue;
          const k = String(r.gene).toUpperCase();
          mapA.set(k, { gene: r.gene, lfc: Number(r.predicted_lfc || 0) });
        }
        const mapB = new Map();
        for (const r of (resB.all_rows || resB.rows || [])) {
          if (!r || !r.gene) continue;
          const k = String(r.gene).toUpperCase();
          mapB.set(k, { gene: r.gene, lfc: Number(r.predicted_lfc || 0) });
        }
        const shared = [];
        const opposite = [];
        for (const [k, b] of mapB.entries()) {
          const a = mapA.get(k);
          if (!a) continue;
          const lfcB = b.lfc;
          if (a.lfc * lfcB > 0) {
            shared.push({ gene: a.gene, lfcA: a.lfc, lfcB, same: true, rankScore: Math.abs(a.lfc) + Math.abs(lfcB) });
          } else if (a.lfc * lfcB < 0) {
            opposite.push({ gene: a.gene, lfcA: a.lfc, lfcB, same: false, rankScore: Math.abs(lfcB - a.lfc) });
          }
        }
        shared.sort((x, y) => y.rankScore - x.rankScore);
        opposite.sort((x, y) => y.rankScore - x.rankScore);

        if (el("cmp-shared-heading")) el("cmp-shared-heading").textContent = "Genes Agreeing (" + shared.length + " moving the SAME way in " + tagA + " & " + tagB + ")";
        if (el("cmp-opposite-heading")) el("cmp-opposite-heading").textContent = "Genes Disagreeing (" + opposite.length + " moving OPPOSITE ways in " + tagA + " vs. " + tagB + ")";

        if (el("cmp-plain-verdict")) {
          const overlapTotal = shared.length + opposite.length;
          const agreePct = overlapTotal > 0 ? Math.round((100 * shared.length) / overlapTotal) : null;
          el("cmp-plain-verdict").innerHTML =
            '<strong>Plain-English Summary:</strong> Across <strong>' + overlapTotal + '</strong> overlapping genes reported in both ' +
            '<strong style="color:var(--cyan);">' + esc(tagA) + '</strong> (' + esc(currentTask.label) + ') and ' +
            '<strong style="color:var(--amber);">' + esc(tagB) + '</strong> (' + esc(taskB.label) + '), ' +
            '<strong>' + shared.length + '</strong> moved in the <strong style="color:var(--emerald);">same direction</strong> and ' +
            '<strong>' + opposite.length + '</strong> moved in <strong style="color:var(--rose);">opposite directions</strong>' +
            (agreePct !== null ? (' (' + agreePct + '% directional agreement). ') : '. ') +
            'Note: pay attention to dose differences (e.g., 5 &micro;M vs. 0.05 &micro;M) when comparing AI predictions to real wet-lab profiles.';
        }

        const fmtLfc = (v) => (v >= 0 ? "+" : "") + v.toFixed(2);
        const renderMovers = (list, cls, emptyMsg) => {
          if (!list.length) return '<span class="muted" style="font-size:0.82rem;">' + emptyMsg + '</span>';
          return list.slice(0, 12).map(m =>
            '<button type="button" class="mover-chip ' + cls + '" data-gene="' + esc(m.gene) + '">' +
              '<strong>' + esc(m.gene) + '</strong>' +
              '<span style="color:var(--cyan);">' + esc(tagA) + ':' + fmtLfc(m.lfcA) + '</span>' +
              '<span style="color:var(--amber);">' + esc(tagB) + ':' + fmtLfc(m.lfcB) + '</span>' +
            '</button>'
          ).join("");
        };

        el("cmp-shared-movers").innerHTML = renderMovers(
          shared,
          "mover-shared",
          "No overlapping genes moving in the same direction across these two profiles."
        );
        el("cmp-opposite-movers").innerHTML = renderMovers(
          opposite,
          "mover-opposite",
          "No overlapping genes moving in opposite directions across these two profiles."
        );

        const geneTbody = el("cmp-gene-tbody");
        if (geneTbody) {
          const mergedGenes = [...shared, ...opposite].sort((x, y) => y.rankScore - x.rankScore).slice(0, 40);
          if (!mergedGenes.length) {
            geneTbody.innerHTML = '<tr><td colspan="4" class="muted" style="text-align:center;padding:14px;">No overlapping genes appeared in both top-gene lists.</td></tr>';
          } else {
            geneTbody.innerHTML = mergedGenes.map(m =>
              '<tr class="clickable-row" data-gene="' + esc(m.gene) + '" style="cursor:pointer;">' +
                '<td><strong>' + esc(m.gene) + '</strong></td>' +
                '<td class="mono" style="text-align:right;color:var(--cyan);font-weight:600;">' + fmtLfc(m.lfcA) + '</td>' +
                '<td class="mono" style="text-align:right;color:var(--amber);font-weight:600;">' + fmtLfc(m.lfcB) + '</td>' +
                '<td>' + (m.same
                  ? '<span class="badge badge-consensus" style="font-size:0.72rem;">&#10003; Same direction (' + (m.lfcA > 0 ? 'Both UP' : 'Both DOWN') + ')</span>'
                  : '<span class="badge badge-baseline" style="font-size:0.72rem;">&#10007; Opposite (' + esc(tagA) + ' ' + (m.lfcA > 0 ? 'UP' : 'DOWN') + ' vs ' + esc(tagB) + ' ' + (m.lfcB > 0 ? 'UP' : 'DOWN') + ')</span>') +
                '</td>' +
              '</tr>'
            ).join("");
            geneTbody.querySelectorAll("tr[data-gene]").forEach(tr => {
              tr.addEventListener("click", () => openGeneExplainer(tr.getAttribute("data-gene")));
            });
          }
        }
        lastComparePair = {
          taskA: currentTask,
          taskB,
          resA,
          resB,
          fpA,
          fpB,
          cosine: pairCosine,
          shared,
          opposite,
        };

        panel.querySelectorAll(".mover-chip[data-gene]").forEach(btn => {
          btn.addEventListener("click", () => openGeneExplainer(btn.getAttribute("data-gene")));
        });
      }

      function renderPathwayFingerprint(task) {
        const fp = fingerprintCache.get(task.id);
        if (!fp) {
          el("pathway-summary").textContent = "Pathway scoring unavailable for this perturbation.";
          el("pathway-gauges").innerHTML = "";
          return;
        }
        el("pathway-summary").textContent = fp.summary;
        el("pathway-gauges").innerHTML = fp.gauges.map(g => {
          const pct = Math.min(50, Math.abs(g.score) / 2);
          const barHtml = g.score >= 0
            ? '<div class="gauge-fill-pos" style="width:' + pct.toFixed(1) + '%"></div>'
            : '<div class="gauge-fill-neg" style="width:' + pct.toFixed(1) + '%"></div>';
          const scoreColor = g.score > 4 ? "var(--emerald)" : (g.score < -4 ? "var(--rose)" : "var(--muted)");
          const driversHtml = g.top_drivers.length
            ? g.top_drivers.map(d =>
                '<button type="button" class="gene-chip ' + (d.direction === "up" ? "gene-chip-up" : "gene-chip-down") + '" data-gene="' + esc(d.gene) + '">' +
                  esc(d.gene) + ' ' + (d.predicted_lfc >= 0 ? "+" : "") + d.predicted_lfc.toFixed(1) +
                '</button>'
              ).join("")
            : '<span class="muted">No marker genes in profile</span>';

          return '<div class="gauge-row">' +
            '<div class="gauge-head">' +
              '<span class="tip" tabindex="0" data-tip="' + esc(g.description) + '"><strong>' + esc(g.name) + '</strong></span>' +
              '<span class="mono" style="color:' + scoreColor + ';font-weight:700;">' + (g.score > 0 ? "+" : "") + g.score.toFixed(1) +
                ' <span class="muted" style="font-weight:400;font-size:0.72rem;">(' + g.matched_genes + '/' + g.total_genes + ')</span></span>' +
            '</div>' +
            '<div class="gauge-track"><div class="gauge-center"></div>' + barHtml + '</div>' +
            '<div class="gauge-drivers">' + driversHtml + '</div>' +
          '</div>';
        }).join("");

        el("pathway-gauges").querySelectorAll("[data-gene]").forEach(btn => {
          btn.addEventListener("click", () => openGeneExplainer(btn.getAttribute("data-gene")));
        });
      }

      function renderDrugTwins(task) {
        const grid = el("drug-twins-grid");
        const fp = fingerprintCache.get(task.id);
        if (!fp || !window.VCAHPathways) {
          grid.innerHTML = '<div class="muted" style="font-size:0.84rem;">Indexing atlas fingerprints...</div>';
          return;
        }
        const candidates = [];
        const tierById = new Map();
        for (const t of ATLAS_TASKS) {
          tierById.set(t.id, t.source_tier);
          const tfp = fingerprintCache.get(t.id);
          if (tfp) {
            candidates.push({
              id: t.id,
              label: t.label,
              dataset: t.dataset,
              cell_context: t.cell_context,
              perturbation_type: t.perturbation_type,
              vector: tfp.vector,
              summary: tfp.summary,
            });
          }
        }
        const twins = window.VCAHPathways.findClosestDrugTwins(task.id, fp.vector, candidates, 4);
        if (!twins.length) {
          grid.innerHTML = '<div class="muted" style="font-size:0.84rem;">Add more perturbations to compare biological drug twins.</div>';
          return;
        }
        grid.innerHTML = twins.map(tw => {
          const pct = Math.round(tw.similarity * 100);
          const color = tw.similarity >= 0.5 ? "var(--emerald)" : (tw.similarity < 0 ? "var(--rose)" : "var(--cyan)");
          const twTier = tierById.get(tw.id);
          const tierBadge = twTier === "wet_lab_ground_truth"
            ? '<span class="badge badge-wetlab" style="font-size:0.66rem;padding:1px 6px;">Wet-Lab</span>'
            : (twTier === "fast_logit_screen"
              ? '<span class="badge badge-baseline" style="font-size:0.66rem;padding:1px 6px;">Fast Screen</span>'
              : '<span class="badge badge-consensus" style="font-size:0.66rem;padding:1px 6px;">Full Stage 1+2</span>');
          return '<div class="twin-card" data-twin-id="' + esc(tw.id) + '">' +
            '<div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:4px;">' +
              '<strong>' + esc(tw.label) + '</strong>' +
              '<span class="badge" style="color:' + color + ';border-color:' + color + ';">cos ' + tw.similarity.toFixed(2) + ' (' + pct + '%)</span>' +
            '</div>' +
            '<div class="mono muted" style="font-size:0.75rem;margin-bottom:4px;display:flex;gap:6px;align-items:center;">' + tierBadge + '<span>' + esc(tw.dataset) + ' / ' + esc(tw.cell_context) + '</span></div>' +
            '<div class="muted" style="font-size:0.79rem;">' + esc(tw.summary || "") + '</div>' +
          '</div>';
        }).join("");

        grid.querySelectorAll(".twin-card").forEach(card => {
          card.addEventListener("click", () => {
            const tid = card.getAttribute("data-twin-id");
            const t = ATLAS_TASKS.find(x => x.id === tid);
            if (t) {
              if (el("filter-source").value && el("filter-source").value !== t.source_tier) {
                el("filter-source").value = "";
                populateTaskSelect(t.id);
              } else {
                el("filter-task").value = t.id;
                renderTask(t);
              }
            }
          });
        });
      }

      async function openGeneExplainer(symbol) {
        if (!symbol) return;
        const sym = symbol.toUpperCase();
        const panel = el("gene-explainer-panel");
        panel.style.display = "block";
        el("ge-title").innerHTML = '<span class="mono" style="color:var(--cyan);">' + esc(sym) + '</span> &middot; <span class="muted">Loading NIH/NCBI summary...</span>';
        el("ge-aliases").textContent = "";
        el("ge-summary").textContent = "Querying edge-cached NIH/MyGene.info...";
        el("ge-links").innerHTML = '<a class="btn btn-sm btn-primary" href="/gene/' + encodeURIComponent(sym) + '">Reverse-Gene Search (' + esc(sym) + ') &rarr;</a>';
        panel.scrollIntoView({ behavior: "smooth", block: "nearest" });

        let info = geneInfoCache.get(sym);
        if (!info) {
          try {
            const resp = await fetch("/api/info/gene/" + encodeURIComponent(sym));
            info = await resp.json();
            geneInfoCache.set(sym, info);
          } catch (err) {
            info = {
              symbol: sym,
              name: "Gene information temporarily unavailable",
              summary: "Could not reach /api/info/gene/" + sym + " right now.",
              aliases: [],
              links: {
                ncbi: "https://www.ncbi.nlm.nih.gov/gene/?term=" + encodeURIComponent(sym + "[sym]+AND+human[orgn]"),
                genecards: "https://www.genecards.org/cgi-bin/carddisp.pl?gene=" + encodeURIComponent(sym),
                uniprot: "https://www.uniprot.org/uniprotkb?query=gene:" + encodeURIComponent(sym) + "+AND+organism_id:9606",
                reverse_search: "/gene/" + encodeURIComponent(sym),
              },
            };
          }
        }

        el("ge-title").innerHTML = '<span class="mono" style="color:var(--cyan);">' + esc(info.symbol || sym) + '</span>' +
          (info.name ? ' &mdash; <span style="font-weight:500;">' + esc(info.name) + '</span>' : '');
        const aliasList = Array.isArray(info.aliases) && info.aliases.length ? "Aliases: " + info.aliases.slice(0, 8).join(", ") : "";
        const typeStr = info.type_of_gene ? "Type: " + info.type_of_gene : "";
        el("ge-aliases").textContent = [typeStr, aliasList].filter(Boolean).join(" · ");
        el("ge-summary").textContent = info.summary || "No RefSeq summary returned for this gene symbol.";
        const links = info.links || {};
        el("ge-links").innerHTML =
          '<a class="btn btn-sm btn-primary" href="' + esc(links.reverse_search || ("/gene/" + encodeURIComponent(sym))) + '">Reverse-Gene Search &rarr;</a>' +
          '<a class="btn btn-sm" href="' + esc(links.ncbi || ("https://www.ncbi.nlm.nih.gov/gene/?term=" + encodeURIComponent(sym))) + '" target="_blank" rel="noopener">NCBI Gene &#8599;</a>' +
          '<a class="btn btn-sm" href="' + esc(links.genecards || ("https://www.genecards.org/cgi-bin/carddisp.pl?gene=" + encodeURIComponent(sym))) + '" target="_blank" rel="noopener">GeneCards &#8599;</a>' +
          '<a class="btn btn-sm" href="' + esc(links.uniprot || ("https://www.uniprot.org/uniprotkb?query=gene:" + encodeURIComponent(sym))) + '" target="_blank" rel="noopener">UniProt &#8599;</a>';
      }

      function renderCharts(rows) {
        const up = rows.filter(r => r.direction === "up").slice(0, 8);
        const dn = rows.filter(r => r.direction === "down").slice(0, 8);
        const maxUp = Math.max(1, ...up.map(r => Math.abs(r.predicted_lfc)));
        const maxDn = Math.max(1, ...dn.map(r => Math.abs(r.predicted_lfc)));

        el("chart-up").innerHTML = up.map(r =>
          '<div class="bar-row">' +
            '<a href="/gene/' + encodeURIComponent(r.gene) + '" class="chart-gene-link" data-gene="' + esc(r.gene) + '">' + esc(r.gene) + '</a>' +
            '<div class="bar-track"><div class="bar-fill-up" style="width:' + Math.min(100, (Math.abs(r.predicted_lfc)/maxUp)*100).toFixed(1) + '%"></div></div>' +
            '<span style="text-align:right;color:var(--emerald);">+' + r.predicted_lfc.toFixed(2) + '</span>' +
          '</div>'
        ).join("");

        el("chart-down").innerHTML = dn.map(r =>
          '<div class="bar-row">' +
            '<a href="/gene/' + encodeURIComponent(r.gene) + '" class="chart-gene-link" data-gene="' + esc(r.gene) + '">' + esc(r.gene) + '</a>' +
            '<div class="bar-track"><div class="bar-fill-down" style="width:' + Math.min(100, (Math.abs(r.predicted_lfc)/maxDn)*100).toFixed(1) + '%"></div></div>' +
            '<span style="text-align:right;color:var(--rose);">' + r.predicted_lfc.toFixed(2) + '</span>' +
          '</div>'
        ).join("");

        document.querySelectorAll(".chart-gene-link").forEach(a => {
          a.addEventListener("click", (ev) => {
            if (!ev.metaKey && !ev.ctrlKey) {
              ev.preventDefault();
              openGeneExplainer(a.getAttribute("data-gene"));
            }
          });
        });
      }

      function renderTable() {
        const q = (el("gene-search").value || "").trim().toUpperCase();
        const filtered = q ? currentDecoded.filter(r => r.gene.toUpperCase().includes(q)) : currentDecoded;
        const isWetLab = currentTask && currentTask.source_tier === "wet_lab_ground_truth";
        const isFastScreen = currentTask && currentTask.source_tier === "fast_logit_screen";
        const isA549 = Boolean(currentTask && String(currentTask.cell_context || "").toUpperCase().includes("A549"));
        const colSpan = (isWetLab || isFastScreen) ? 6 : 7;
        // Cap initial DOM render to 400 rows for instant responsiveness on 4,096-gene outputs; search filters all rows!
        const rows = filtered.slice(0, 400);
        el("decoded-tbody").innerHTML = rows.map(r => {
          let bgPill = "";
          if (isA549 && a549BackgroundLookup) {
            const signedTok = (r.direction === "up" ? "+" : "-") + String(r.gene || "").toUpperCase();
            const bgHit = a549BackgroundLookup[signedTok];
            if (bgHit && Number(bgHit.pct) >= 35) {
              const pctRound = Math.round(Number(bgHit.pct));
              bgPill =
                ' <span class="badge" style="margin-left:5px;font-size:0.66rem;padding:1px 6px;border-color:rgba(251,191,36,0.48);color:var(--amber);background:rgba(251,191,36,0.10);vertical-align:middle;" title="Appears in top-20 signed residual genes in ' +
                esc(bgHit.count) + '/' + esc(bgHit.total) + ' A549 5 uM runs">Common in ' + pctRound + '% of A549 runs</span>';
            }
          }
          const resDelta = r.residual_delta != null ? Number(r.residual_delta) : null;
          const resDeltaCell = resDelta != null
            ? '<td class="mono" style="color:' + (resDelta >= 0 ? "var(--emerald)" : "var(--rose)") + ';">' + (resDelta >= 0 ? "+" : "") + resDelta.toFixed(3) + '</td>'
            : '<td class="mono muted">—</td>';
          return '<tr class="clickable-row" data-gene="' + esc(r.gene) + '">' +
            '<td class="mono">' + r.rank + '</td>' +
            '<td><a class="mono" href="/gene/' + encodeURIComponent(r.gene) + '" onclick="event.stopPropagation();"><strong>' + esc(r.gene) + '</strong></a>' + bgPill + '</td>' +
            '<td><span class="badge ' + (r.direction === "up" ? "badge-consensus" : "badge-down") + '">' + r.direction.toUpperCase() + '</span></td>' +
            (isWetLab
              ? '<td class="mono" style="color:var(--cyan);">Tahoe-100M</td><td class="mono">' + fmtPadj(r.padj) + '</td>'
              : (isFastScreen
                ? '<td class="mono" style="color:var(--amber);">2-Step Logit</td><td class="mono">' + esc(currentTask.block_id || "import") + '</td>'
                : '<td class="mono">' + (r.ctrl_expr != null ? r.ctrl_expr.toFixed(3) : "—") + '</td><td class="mono">' + (r.predicted_expr != null ? r.predicted_expr.toFixed(3) : "—") + '</td>' + resDeltaCell)) +
            '<td class="mono" style="color:' + (r.predicted_lfc >= 0 ? "var(--emerald)" : "var(--rose)") + ';">' + (r.predicted_lfc >= 0 ? "+" : "") + r.predicted_lfc.toFixed(3) + '</td>' +
          '</tr>';
        }).join("") + (filtered.length > 400
          ? '<tr><td colspan="' + colSpan + '" class="muted mono" style="text-align:center;">Showing top 400 of ' + filtered.length + ' genes — use the search box above or Export CSV for all rows.</td></tr>'
          : "");

        el("decoded-tbody").querySelectorAll("tr.clickable-row").forEach(tr => {
          tr.addEventListener("click", () => openGeneExplainer(tr.getAttribute("data-gene")));
        });
      }

      function downloadFile(filename, content, mime) {
        const blob = new Blob([content], { type: mime });
        const url = URL.createObjectURL(blob);
        const a = document.createElement("a");
        a.href = url; a.download = filename; a.click();
        setTimeout(() => URL.revokeObjectURL(url), 1000);
      }

      el("filter-source").addEventListener("change", () => populateTaskSelect());
      el("filter-effect").addEventListener("change", () => populateTaskSelect());
      el("filter-campaign").addEventListener("change", () => populateTaskSelect());
      el("filter-type").addEventListener("change", () => populateTaskSelect());
      el("filter-task").addEventListener("change", () => {
        const t = ATLAS_TASKS.find(x => x.id === el("filter-task").value);
        if (t) renderTask(t);
      });
      el("compare-select").addEventListener("change", () => {
        renderComparisonPanel();
      });
      el("btn-cmp-close").addEventListener("click", () => {
        el("compare-select").value = "";
        lastComparePair = null;
        el("compare-panel").style.display = "none";
      });
      el("btn-cmp-export-ipynb").addEventListener("click", () => {
        if (!lastComparePair || !lastComparePair.taskA || !lastComparePair.taskB) return;
        const { taskA, taskB, resA, resB, fpA, fpB, cosine, shared, opposite } = lastComparePair;
        const buildMeta = (t, r) => ({
          task_id: t.id,
          label: t.label,
          dataset: t.dataset,
          cell_context: t.cell_context,
          source_tier: t.source_tier,
          decoder_id: (r && r.decoder_id) || t.decoder_id || null,
          lfc_method: (r && r.lfc_method) || t.lfc_method || (t.source_tier === "wet_lab_ground_truth" ? "measured_wet_lab_lfc" : (t.source_tier === "fast_logit_screen" ? "fast_logit_screen_2step" : "rank_estimate_fallback")),
          expression_units: (r && r.expression_units) || t.expression_units || (t.source_tier === "wet_lab_ground_truth" ? "measured_log2_fold_change" : "log1p_normalized_delta"),
          runtime_precision: t.runtime_precision || null,
          source_credit: t.source_credit || (t.worker_handle ? "@" + t.worker_handle : (t.source_paper || "@advancedsuperintelligence")),
          source_license: t.source_license || "CC0-1.0",
        });
        const metaA = buildMeta(taskA, resA);
        const metaB = buildMeta(taskB, resB);
        const pathwayRows = (fpA && fpB && Array.isArray(fpA.gauges))
          ? fpA.gauges.map((gA, idx) => {
              const gB = fpB.gauges[idx];
              const sA = gA ? Number(gA.score) : 0;
              const sB = gB ? Number(gB.score) : 0;
              return {
                id: gA.id,
                pathway: gA.name,
                run_a: sA,
                run_b: sB,
                delta: Number((sB - sA).toFixed(2)),
              };
            })
          : [];
        const buildUnionGeneMask = () => {
          const mapA = new Map();
          const mapB = new Map();
          const listA = (resA && (resA.all_rows || resA.rows || resA.genes)) || [];
          const listB = (resB && (resB.all_rows || resB.rows || resB.genes)) || [];
          for (const g of listA) mapA.set(String(g.gene).toUpperCase(), Number(g.predicted_lfc));
          for (const g of listB) mapB.set(String(g.gene).toUpperCase(), Number(g.predicted_lfc));
          const classify = (val, inOtherDataset) => {
            if (val == null || !Number.isFinite(val)) return inOtherDataset ? "unavailable" : "unreported";
            return Math.abs(val) < 1e-12 ? "zero" : "measured";
          };
          const sameDs = String(taskA.dataset || "").toLowerCase() === String(taskB.dataset || "").toLowerCase();
          const unionGenes = Array.from(new Set([...mapA.keys(), ...mapB.keys()])).sort();
          return unionGenes.map((sym) => {
            const vA = mapA.has(sym) ? mapA.get(sym) : null;
            const vB = mapB.has(sym) ? mapB.get(sym) : null;
            return {
              gene: sym,
              lfc_a: vA != null ? Number(vA.toFixed(4)) : null,
              status_a: classify(vA, !sameDs && vA == null),
              lfc_b: vB != null ? Number(vB.toFixed(4)) : null,
              status_b: classify(vB, !sameDs && vB == null),
            };
          });
        };
        const embeddedPayload = {
          epistemic_notice: "In Silico Research Only — Not Medical Advice",
          duplicate_gene_policy: "last_write_wins (matching CellGemma residual_vec[idxs] = deltas)",
          missingness_mask_policy: "3-way: unavailable (outside assay) | unreported (not emitted in top-K) | zero (explicit 0) | measured",
          pathway_cosine_similarity: cosine,
          run_a: metaA,
          run_b: metaB,
          pathway_table_12: pathwayRows,
          shared_top_genes: (shared || []).slice(0, 40).map(m => ({ gene: m.gene, lfc_a: Number(m.lfcA.toFixed(4)), lfc_b: Number(m.lfcB.toFixed(4)) })),
          opposite_top_genes: (opposite || []).slice(0, 40).map(m => ({ gene: m.gene, lfc_a: Number(m.lfcA.toFixed(4)), lfc_b: Number(m.lfcB.toFixed(4)) })),
          union_genes_with_missingness_mask: buildUnionGeneMask(),
        };
        const bt = String.fromCharCode(96);
        const mdLines = [
          "# VirtualCellAtHome — Matched Perturbation Pair Analysis\\n",
          "\\n",
          "> **In Silico Research Only — Not Medical Advice**\\n",
          "\\n",
          "Generated directly from " + bt + "/atlas" + bt + " Side-by-Side Compare Two Runs.\\n",
          "\\n",
          "| Field | Run A | Run B |\\n",
          "|---|---|---|\\n",
          "| " + bt + "task_id" + bt + " | " + bt + metaA.task_id + bt + " | " + bt + metaB.task_id + bt + " |\\n",
          "| " + bt + "label" + bt + " | " + metaA.label + " | " + metaB.label + " |\\n",
          "| " + bt + "dataset / cell_context" + bt + " | " + bt + metaA.dataset + " / " + metaA.cell_context + bt + " | " + bt + metaB.dataset + " / " + metaB.cell_context + bt + " |\\n",
          "| " + bt + "source_tier" + bt + " | " + bt + metaA.source_tier + bt + " | " + bt + metaB.source_tier + bt + " |\\n",
          "| " + bt + "decoder_id" + bt + " | " + bt + String(metaA.decoder_id) + bt + " | " + bt + String(metaB.decoder_id) + bt + " |\\n",
          "| " + bt + "lfc_method" + bt + " | " + bt + metaA.lfc_method + bt + " | " + bt + metaB.lfc_method + bt + " |\\n",
          "| " + bt + "expression_units" + bt + " | " + bt + metaA.expression_units + bt + " | " + bt + metaB.expression_units + bt + " |\\n",
          "| " + bt + "runtime_precision" + bt + " | " + bt + String(metaA.runtime_precision) + bt + " | " + bt + String(metaB.runtime_precision) + bt + " |\\n",
          "| " + bt + "source_credit" + bt + " | " + metaA.source_credit + " | " + metaB.source_credit + " |\\n",
          "| " + bt + "source_license" + bt + " | " + bt + metaA.source_license + bt + " | " + bt + metaB.source_license + bt + " |\\n",
          "\\n",
          "**12-Gauge Pathway Cosine Similarity:** " + bt + (cosine != null ? cosine : "N/A") + bt + "\\n"
        ];
        const jsonLiteral = JSON.stringify(JSON.stringify(embeddedPayload, null, 2));
        const codeLines = [
          "import json\\n",
          "import pandas as pd\\n",
          "import matplotlib.pyplot as plt\\n",
          "\\n",
          "PAIR_DATA = json.loads(" + jsonLiteral + ")\\n",
          "df_pathways = pd.DataFrame(PAIR_DATA['pathway_table_12'])\\n",
          "df_union = pd.DataFrame(PAIR_DATA['union_genes_with_missingness_mask'])\\n",
          "df_shared = pd.DataFrame(PAIR_DATA['shared_top_genes'])\\n",
          "df_opposite = pd.DataFrame(PAIR_DATA['opposite_top_genes'])\\n",
          "print('Union genes exported (complete, untruncated):', len(df_union))\\n",
          "if len(df_union):\\n",
          "    print('Status counts A:', df_union['status_a'].value_counts().to_dict(), '| B:', df_union['status_b'].value_counts().to_dict())\\n",
          "df_genes = pd.concat([\\n",
          "    df_shared.assign(group='shared') if len(df_shared) else pd.DataFrame(columns=['gene','lfc_a','lfc_b','group']),\\n",
          "    df_opposite.assign(group='opposite') if len(df_opposite) else pd.DataFrame(columns=['gene','lfc_a','lfc_b','group']),\\n",
          "], ignore_index=True)\\n",
          "\\n",
          "print('Run A:', PAIR_DATA['run_a']['label'], '|', PAIR_DATA['run_a']['lfc_method'])\\n",
          "print('Run B:', PAIR_DATA['run_b']['label'], '|', PAIR_DATA['run_b']['lfc_method'])\\n",
          "print('Pathway Cosine Similarity:', PAIR_DATA['pathway_cosine_similarity'])\\n",
          "if len(df_pathways) >= 2:\\n",
          "    print('Pathway Pearson r:', round(float(df_pathways['run_a'].corr(df_pathways['run_b'])), 4))\\n",
          "if len(df_genes) >= 2:\\n",
          "    print('Matched-Gene Pearson r:', round(float(df_genes['lfc_a'].corr(df_genes['lfc_b'])), 4))\\n",
          "display(df_pathways)\\n",
          "\\n",
          "fig, axes = plt.subplots(1, 2, figsize=(13, 5))\\n",
          "if len(df_pathways):\\n",
          "    axes[0].scatter(df_pathways['run_a'], df_pathways['run_b'], color='#38bdf8', s=65)\\n",
          "    for _, row in df_pathways.iterrows():\\n",
          "        axes[0].annotate(row['pathway'][:14], (row['run_a'], row['run_b']), fontsize=7, alpha=0.85)\\n",
          "    axes[0].axhline(0, color='gray', lw=0.7, ls='--'); axes[0].axvline(0, color='gray', lw=0.7, ls='--')\\n",
          "    axes[0].set_title('12-Gauge Pathway Scores (Run A vs Run B)')\\n",
          "    axes[0].set_xlabel('Run A'); axes[0].set_ylabel('Run B')\\n",
          "if len(df_genes):\\n",
          "    for grp, col in [('shared', '#34d399'), ('opposite', '#fbbf24')]:\\n",
          "        sub = df_genes[df_genes['group'] == grp]\\n",
          "        if len(sub):\\n",
          "            axes[1].scatter(sub['lfc_a'], sub['lfc_b'], label=grp, color=col, alpha=0.85)\\n",
          "    axes[1].axhline(0, color='gray', lw=0.7, ls='--'); axes[1].axvline(0, color='gray', lw=0.7, ls='--')\\n",
          "    axes[1].set_title('Matched Top Genes LFC (Shared vs Opposite)')\\n",
          "    axes[1].set_xlabel('Run A LFC'); axes[1].set_ylabel('Run B LFC'); axes[1].legend()\\n",
          "plt.tight_layout(); plt.show()\\n"
        ];
        const notebook = {
          nbformat: 4,
          nbformat_minor: 5,
          metadata: {
            kernelspec: { display_name: "Python 3", language: "python", name: "python3" },
            language_info: { name: "python", version: "3.11" },
          },
          cells: [
            { cell_type: "markdown", metadata: {}, source: mdLines },
            { cell_type: "code", execution_count: null, metadata: {}, outputs: [], source: codeLines },
          ],
        };
        const safeA = String(taskA.id || "runA").replace(/[^a-zA-Z0-9._-]+/g, "_");
        const safeB = String(taskB.id || "runB").replace(/[^a-zA-Z0-9._-]+/g, "_");
        downloadFile(safeA + "_vs_" + safeB + ".ipynb", JSON.stringify(notebook, null, 2), "application/x-ipynb+json");
      });
      el("btn-cmp-swap").addEventListener("click", () => {
        const compareId = el("compare-select").value;
        if (!compareId || !currentTask) return;
        const oldA = currentTask.id;
        const newA = ATLAS_TASKS.find(x => x.id === compareId);
        if (!newA) return;
        el("compare-select").value = oldA;
        if (el("filter-source").value && el("filter-source").value !== newA.source_tier) {
          el("filter-source").value = "";
          populateTaskSelect(newA.id);
        } else {
          el("filter-task").value = newA.id;
          renderTask(newA);
        }
      });
      el("gene-search").addEventListener("input", renderTable);
      el("ge-close").addEventListener("click", () => { el("gene-explainer-panel").style.display = "none"; });
      el("btn-export-csv").addEventListener("click", () => {
        if (!currentTask || !currentDecoded.length) return;
        if (currentTask.source_tier === "wet_lab_ground_truth") {
          const csv = [
            "rank,gene,direction,measured_lfc,padj",
            ...currentDecoded.map(r => [r.rank, r.gene, r.direction, r.predicted_lfc, r.padj == null ? "" : r.padj].join(","))
          ].join("\\n");
          downloadFile(currentTask.id + ".csv", csv, "text/csv");
        } else {
          downloadFile(currentTask.id + ".csv", window.VCAHDecoder.toCsv(currentDecoded), "text/csv");
        }
      });
      el("btn-export-json").addEventListener("click", () => {
        if (!currentTask || !currentDecoded.length) return;
        downloadFile(currentTask.id + ".json", JSON.stringify({
          task_id: currentTask.id,
          source_tier: currentTask.source_tier,
          runtime_precision: currentTask.runtime_precision || null,
          lfc_method: currentTask.lfc_method || null,
          decoder_id: currentTask.decoder_id || null,
          expression_units: currentTask.expression_units || "log1p_normalized_delta",
          label: currentTask.label,
          moa: currentTask.moa || null,
          targets: currentTask.targets || null,
          source_url: currentTask.source_url || null,
          n_cells_trt: currentTask.n_cells_trt ?? null,
          n_cells_ctrl: currentTask.n_cells_ctrl ?? null,
          n_genes_measured: currentTask.n_genes_measured ?? null,
          n_genes_significant: currentTask.n_genes_significant ?? null,
          fingerprint: fingerprintCache.get(currentTask.id) || null,
          rows: currentDecoded
        }, null, 2), "application/json");
      });
      el("btn-export-graph").addEventListener("click", () => {
        if (!currentTask || !currentDecoded.length) return;
        const cypherStr = (v) => String(v == null ? "" : v).replace(/\\\\/g, "\\\\\\\\").replace(/'/g, "\\\\'");
        const graphByGene = new Map();
        for (const r of currentDecoded) {
          if (!r || !r.gene) continue;
          graphByGene.set(String(r.gene).toUpperCase(), r);
        }
        const topMovers = Array.from(graphByGene.values())
          .sort((a, b) => Math.abs(Number(b.predicted_lfc || 0)) - Math.abs(Number(a.predicted_lfc || 0)))
          .slice(0, 80);
        const pertNode = {
          id: currentTask.id,
          type: "Perturbation",
          label: currentTask.label,
          dataset: currentTask.dataset,
          cell_context: currentTask.cell_context,
          perturbation_type: currentTask.perturbation_type,
          source_tier: currentTask.source_tier,
          runtime_precision: currentTask.runtime_precision || null,
        };
        const nodes = [pertNode];
        const edges = [];
        const cypher_statements = [
          "MERGE (p:Perturbation {id: '" + cypherStr(currentTask.id) + "'}) " +
          "SET p.label = '" + cypherStr(currentTask.label) + "', " +
          "p.dataset = '" + cypherStr(currentTask.dataset) + "', " +
          "p.cell_context = '" + cypherStr(currentTask.cell_context) + "', " +
          "p.source_tier = '" + cypherStr(currentTask.source_tier) + "';"
        ];
        for (const r of topMovers) {
          const sym = String(r.gene || "").toUpperCase();
          if (!sym) continue;
          const rel = r.direction === "up" ? "UPREGULATES" : "DOWNREGULATES";
          const lfc = Number(Number(r.predicted_lfc || 0).toFixed(4));
          const rank = Number(r.rank || 0);
          nodes.push({ id: "gene:" + sym, type: "Gene", symbol: sym, label: sym });
          edges.push({
            source: currentTask.id,
            target: "gene:" + sym,
            relation: rel,
            lfc,
            rank,
            cell_context: currentTask.cell_context,
            source_tier: currentTask.source_tier,
          });
          cypher_statements.push(
            "MERGE (g:Gene {symbol: '" + cypherStr(sym) + "'}) " +
            "WITH g MATCH (p:Perturbation {id: '" + cypherStr(currentTask.id) + "'}) " +
            "MERGE (p)-[r:" + rel + " {cell_context: '" + cypherStr(currentTask.cell_context) + "', source_tier: '" + cypherStr(currentTask.source_tier) + "'}]->(g) " +
            "SET r.lfc = " + lfc + ", r.rank = " + rank + ";"
          );
        }
        const safeName = String(currentTask.id || "perturbation").replace(/[^a-zA-Z0-9._-]+/g, "_");
        downloadFile(safeName + ".graph.json", JSON.stringify({
          schema: "vcah-cell-kg-v1",
          task_id: currentTask.id,
          label: currentTask.label,
          cell_context: currentTask.cell_context,
          source_tier: currentTask.source_tier,
          runtime_precision: currentTask.runtime_precision || null,
          mover_count: edges.length,
          nodes,
          edges,
          cypher_statements,
        }, null, 2), "application/json");
      });

      (async function bootAtlas() {
        populateTaskSelect(INITIAL_TASK_ID);
        populateCompareSelect(INITIAL_COMPARE_ID);
        const [addedWet, addedScreens] = await Promise.all([
          loadWetLabProfiles(),
          loadFastLogitScreens(),
        ]);
        const added = addedWet + addedScreens;
        await indexAllFingerprints();
        if (added > 0) {
          populateTaskSelect(REQUESTED_TASK_ID || (currentTask ? currentTask.id : INITIAL_TASK_ID));
          populateCompareSelect(el("compare-select").value || INITIAL_COMPARE_ID);
        }
        if (el("compare-select").value) {
          await renderComparisonPanel();
          if (INITIAL_COMPARE_ID && el("compare-panel")) {
            el("compare-panel").scrollIntoView({ behavior: "smooth", block: "start" });
          }
        }
      })();
    </script>
  `;

  return renderPage({ title: "Atlas Explorer", activeNav: "atlas", openboundsUrl, bodyHtml });
}

export function renderGenePage(
  symbol: string | null,
  hits: ReverseGeneHit[],
  openboundsUrl: string
): string {
  const cleanSym = symbol ? symbol.toUpperCase() : "";
  const rows = hits
    .map((h) => {
      const drugs = extractDrugNames(h.perturbation_json, h.perturbation_type);
      const drugPills = drugs.length ? `<div style="margin-top:4px;display:flex;gap:5px;flex-wrap:wrap;">${renderDrugPillsHtml(drugs)}</div>` : "";
      return `<tr>
        <td><a href="/atlas?task=${encodeURIComponent(h.task_id)}"><strong>${escHtml(h.perturbation_label)}</strong></a>${drugPills}</td>
        <td class="mono">${escHtml(h.dataset)} / ${escHtml(h.cell_context)}</td>
        <td><span class="badge ${h.direction === "up" ? "badge-consensus" : "badge-down"}">${h.direction.toUpperCase()}</span></td>
        <td class="mono">#${h.rank}</td>
        <td class="mono">${h.ctrl_expr.toFixed(3)} &rarr; ${h.predicted_expr.toFixed(3)}</td>
        <td class="mono" style="color:${h.predicted_lfc >= 0 ? "var(--emerald)" : "var(--rose)"};">${h.predicted_lfc >= 0 ? "+" : ""}${h.predicted_lfc.toFixed(3)}</td>
        <td class="mono">${h.mean_rbo != null ? `RBO ${h.mean_rbo.toFixed(3)}` : "Single-pass (T=0.7)"}</td>
      </tr>`;
    })
    .join("");

  const explainerCard = cleanSym
    ? `
      <div id="gene-explainer-card" class="explainer-panel">
        <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:10px;margin-bottom:8px;">
          <div>
            <span class="badge badge-wetlab" style="margin-bottom:6px;">NIH / NCBI Gene Explainer (Edge-Cached &middot; 0 B D1)</span>
            <h2 id="gene-exp-title" style="margin:0;"><span class="mono" style="color:var(--cyan);">${escHtml(cleanSym)}</span> &middot; <span class="muted" style="font-size:0.95rem;">Loading NIH/NCBI details...</span></h2>
            <div id="gene-exp-meta" class="mono muted" style="font-size:0.78rem;margin-top:4px;"></div>
          </div>
          <div id="gene-exp-links" class="btn-row">
            <a class="btn btn-sm" href="https://www.ncbi.nlm.nih.gov/gene/?term=${encodeURIComponent(cleanSym + "[sym]+AND+human[orgn]")}" target="_blank" rel="noopener">NCBI Gene &#8599;</a>
            <a class="btn btn-sm" href="https://www.genecards.org/cgi-bin/carddisp.pl?gene=${encodeURIComponent(cleanSym)}" target="_blank" rel="noopener">GeneCards &#8599;</a>
            <a class="btn btn-sm" href="https://www.uniprot.org/uniprotkb?query=gene:${encodeURIComponent(cleanSym)}+AND+organism_id:9606" target="_blank" rel="noopener">UniProt &#8599;</a>
          </div>
        </div>
        <p id="gene-exp-summary" style="margin:8px 0 0;color:#cbd5e1;font-size:0.90rem;">Fetching plain-English human gene description from edge-cached MyGene.info / NCBI...</p>
      </div>
      <script>
        (async function loadGeneExplainer() {
          try {
            const resp = await fetch("/api/info/gene/" + encodeURIComponent(${JSON.stringify(cleanSym)}));
            const info = await resp.json();
            const titleEl = document.getElementById("gene-exp-title");
            const metaEl = document.getElementById("gene-exp-meta");
            const sumEl = document.getElementById("gene-exp-summary");
            const linksEl = document.getElementById("gene-exp-links");
            if (info.name) {
              titleEl.innerHTML = '<span class="mono" style="color:var(--cyan);">' + (info.symbol || ${JSON.stringify(cleanSym)}) + '</span> &mdash; ' + info.name;
            } else {
              titleEl.innerHTML = '<span class="mono" style="color:var(--cyan);">' + ${JSON.stringify(cleanSym)} + '</span>';
            }
            const parts = [];
            if (info.type_of_gene) parts.push("Type: " + info.type_of_gene);
            if (info.entrezgene) parts.push("Entrez ID: " + info.entrezgene);
            if (Array.isArray(info.aliases) && info.aliases.length) parts.push("Aliases: " + info.aliases.slice(0, 8).join(", "));
            metaEl.textContent = parts.join(" · ");
            sumEl.textContent = info.summary || "No RefSeq summary available for this gene symbol.";
            if (info.links) {
              linksEl.innerHTML =
                '<a class="btn btn-sm" href="' + info.links.ncbi + '" target="_blank" rel="noopener">NCBI Gene &#8599;</a>' +
                '<a class="btn btn-sm" href="' + info.links.genecards + '" target="_blank" rel="noopener">GeneCards &#8599;</a>' +
                '<a class="btn btn-sm" href="' + info.links.uniprot + '" target="_blank" rel="noopener">UniProt &#8599;</a>';
            }
          } catch (_) {
            document.getElementById("gene-exp-summary").textContent = "Live NIH/NCBI summary is temporarily unavailable; use the external links above.";
          }
        })();
      </script>
    `
    : "";

  const bodyHtml = `
    <h1 style="font-family:var(--font-display);margin:0 0 6px;">Full 20,000-Gene Reverse-Gene Search</h1>
    <p class="muted" style="margin:0 0 18px;">
      Find every ${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)} perturbation that up- or down-regulates a target gene — with <strong>zero top-50 cutoff</strong>.
    </p>

    <div class="card" style="margin-bottom:18px;">
      <form method="GET" action="/gene" style="display:flex;gap:10px;flex-wrap:wrap;align-items:flex-end;">
        <div style="flex:1;min-width:220px;">
          <label for="gene-input">HGNC Gene Symbol</label>
          <input id="gene-input" name="symbol" value="${escHtml(cleanSym)}" placeholder="e.g. CDKN1A, MYC, DUSP6, BCL2L11, TXNIP" required />
        </div>
        <button class="btn btn-primary" type="submit">Search Atlas</button>
      </form>
      <div class="muted" style="font-size:0.82rem;margin-top:10px;">
        Quick examples:
        <a href="/gene/CDKN1A">CDKN1A</a> &middot;
        <a href="/gene/MYC">MYC</a> &middot;
        <a href="/gene/DUSP6">DUSP6</a> &middot;
        <a href="/gene/BCL2L11">BCL2L11</a> &middot;
        <a href="/gene/TXNIP">TXNIP</a> &middot;
        <a href="/gene/HLA-A">HLA-A</a>
      </div>
    </div>

    ${explainerCard}

    ${
      cleanSym
        ? `<div class="card" style="margin-bottom:18px;overflow-x:auto;">
            <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:12px;">
              <h2 style="margin:0;">Perturbation Hits for <span class="mono" style="color:var(--cyan);">${escHtml(cleanSym)}</span></h2>
              <span class="badge badge-consensus">${hits.length} published perturbation(s)</span>
            </div>
            <table>
              <thead>
                <tr>
                  <th>Perturbation</th>
                  <th>Dataset / Context</th>
                  <th>Direction</th>
                  <th>Rank</th>
                  <th>${tip("Baseline Expr", TIPS.BASELINE_EXPR, true)} &rarr; ${tip("Predicted Expr", TIPS.PREDICTED_EXPR, true)}</th>
                  <th>${tip("Predicted LFC", TIPS.LFC, true)}</th>
                  <th>${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)}</th>
                </tr>
              </thead>
              <tbody>
                ${rows || `<tr><td colspan="7" class="muted">No published perturbations matched ${escHtml(cleanSym)} yet.</td></tr>`}
              </tbody>
            </table>
          </div>`
        : ""
    }

    <div class="card">
      <h3>1M+ Perturbation Scale Architecture: DuckDB-WASM over R2 Parquet</h3>
      <p class="muted" style="font-size:0.88rem;margin:6px 0 0;">
        Live D1 published tasks are queried directly on the edge for instant results. As the atlas scales past
        100k–1M perturbations, nightly compaction writes gene-partitioned Apache Parquet shards to Cloudflare R2
        (<code>r2://virtualcellathome-atlas/parquet/gene_shards/</code>), enabling zero-egress, client-side
        <strong>DuckDB-WASM</strong> SQL range scans across all 20,000 genes with zero top-50 truncation.
      </p>
    </div>
  `;

  return renderPage({
    title: cleanSym ? `Gene ${cleanSym}` : "Reverse-Gene Search",
    activeNav: "gene",
    openboundsUrl,
    bodyHtml,
  });
}

export function renderDrugPage(
  drugName: string,
  matchingTasks: DrugTaskSummary[],
  openboundsUrl: string
): string {
  const cleanName = drugName.trim();
  const taskCards = matchingTasks
    .map((m) => {
      const topGauges = m.fingerprint
        ? [...m.fingerprint.gauges]
            .filter((g) => g.matched_genes > 0 && Math.abs(g.score) >= 5)
            .sort((a, b) => Math.abs(b.score) - Math.abs(a.score))
            .slice(0, 4)
        : [];

      const gaugePills = topGauges
        .map(
          (g) =>
            `<span class="badge ${g.score >= 0 ? "badge-consensus" : "badge-down"}">${escHtml(g.shortName)}: ${g.score > 0 ? "+" : ""}${g.score.toFixed(1)}</span>`
        )
        .join(" ");

      return `
        <div class="card" style="margin-bottom:14px;">
          <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:10px;margin-bottom:8px;">
            <div>
              <h3 style="margin:0 0 4px;"><a href="/atlas?task=${encodeURIComponent(m.task.id)}">${escHtml(m.label)}</a></h3>
              <div class="mono muted" style="font-size:0.78rem;">${escHtml(m.task.dataset)} / ${escHtml(m.task.cell_context)} &middot; ${escHtml(m.task.perturbation_type)}</div>
            </div>
            <div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;">
              <span class="badge badge-consensus">${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)} ${m.task.mean_rbo != null ? `RBO ${m.task.mean_rbo.toFixed(3)}` : "Single-pass (T=0.7)"}</span>
              ${m.task.mean_pearson_r != null ? `<span class="badge badge-wetlab">${tip("Replicate Agreement", TIPS.MEAN_PEARSON, true)} r=${m.task.mean_pearson_r.toFixed(3)}</span>` : ""}
              <a class="btn btn-sm btn-primary" href="/atlas?task=${encodeURIComponent(m.task.id)}">Open in Atlas &rarr;</a>
            </div>
          </div>
          ${m.fingerprint ? `<p style="margin:6px 0 10px;font-size:0.88rem;color:#cbd5e1;">${escHtml(m.fingerprint.summary)}</p>` : ""}
          <div style="display:flex;gap:6px;flex-wrap:wrap;">${gaugePills || '<span class="muted" style="font-size:0.80rem;">Open in Atlas to inspect full 12-gauge fingerprint.</span>'}</div>
        </div>
      `;
    })
    .join("");

  const bodyHtml = `
    <div style="margin-bottom:14px;">
      <a href="/atlas" class="mono" style="font-size:0.82rem;">&larr; Back to Atlas Explorer</a>
    </div>

    <div class="explainer-panel" style="margin-bottom:22px;">
      <div style="display:flex;justify-content:space-between;align-items:flex-start;flex-wrap:wrap;gap:12px;margin-bottom:10px;">
        <div>
          <span class="badge badge-wetlab" style="margin-bottom:6px;">NIH PubChem Live Drug Explainer (Edge-Cached &middot; 0 B D1)</span>
          <h1 style="font-family:var(--font-display);margin:0 0 4px;">${escHtml(cleanName)}</h1>
          <div id="drug-chem-meta" class="mono muted" style="font-size:0.82rem;">Loading molecular formula &amp; weight from NIH PubChem...</div>
        </div>
        <div id="drug-ext-links" class="btn-row">
          <a class="btn btn-sm" href="https://pubchem.ncbi.nlm.nih.gov/#query=${encodeURIComponent(cleanName)}" target="_blank" rel="noopener">PubChem &#8599;</a>
        </div>
      </div>
      <p id="drug-description" style="margin:10px 0 8px;color:#cbd5e1;font-size:0.93rem;">Querying edge-cached NIH PubChem REST API...</p>
      <div id="drug-smiles" class="mono muted" style="font-size:0.75rem;word-break:break-all;"></div>
    </div>

    <div class="section-title">
      <span>VirtualCellAtHome ${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)} Perturbations Involving ${escHtml(cleanName)}</span>
      <span class="badge badge-consensus">${matchingTasks.length} published run(s)</span>
    </div>

    ${
      taskCards ||
      `<div class="card">
        <p class="muted" style="margin:0;">No published perturbations involving <strong>${escHtml(cleanName)}</strong> have completed yet.
        <a href="/bounties">Nominate a panel</a> or <a href="/contribute">run a volunteer GPU worker</a>.</p>
      </div>`
    }

    <script>
      (async function loadDrugInfo() {
        try {
          const resp = await fetch("/api/info/drug/" + encodeURIComponent(${JSON.stringify(cleanName)}));
          const info = await resp.json();
          const metaParts = [];
          if (info.molecular_formula) metaParts.push("Formula: " + info.molecular_formula);
          if (info.molecular_weight) metaParts.push("MW: " + info.molecular_weight + " g/mol");
          if (info.cid) metaParts.push("PubChem CID: " + info.cid);
          document.getElementById("drug-chem-meta").textContent = metaParts.join(" · ") || "Small-molecule compound";
          document.getElementById("drug-description").textContent = info.description || "No PubChem description available.";
          if (info.canonical_smiles) {
            document.getElementById("drug-smiles").textContent = "Canonical SMILES: " + info.canonical_smiles;
          }
          if (info.pubchem_url) {
            document.getElementById("drug-ext-links").innerHTML =
              '<a class="btn btn-sm btn-primary" href="' + info.pubchem_url + '" target="_blank" rel="noopener">View on NIH PubChem &#8599;</a>';
          }
        } catch (_) {
          document.getElementById("drug-description").textContent = "NIH PubChem details are temporarily unavailable; use the PubChem link above.";
        }
      })();
    </script>
  `;

  return renderPage({
    title: `Drug ${cleanName}`,
    activeNav: "drug",
    openboundsUrl,
    bodyHtml,
  });
}

export function renderBountiesPage(
  bounties: BountyRow[],
  exclusions: ExclusionRow[],
  openboundsUrl: string
): string {
  const bountyRows = bounties
    .map((b) => {
      const artifactLinks = Array.isArray(b.pilot_artifacts) && b.pilot_artifacts.length > 0
        ? `<div style="margin-top:6px;display:flex;flex-wrap:wrap;gap:6px;">
            ${b.results_url ? `<a class="btn btn-secondary" style="font-size:0.74rem;padding:3px 8px;" href="${escHtml(b.results_url)}">Manifest Index JSON</a>` : ""}
            ${b.pilot_artifacts
              .map(
                (a) =>
                  `<a class="btn btn-secondary" style="font-size:0.74rem;padding:3px 8px;" href="${escHtml(a.artifact_url)}" title="${escHtml(a.stereochemistry_provenance || a.variant)} · prompt ${escHtml(a.prompt_sha256.slice(0, 12))}">${escHtml(a.arm_id)}</a>`
              )
              .join("")}
          </div>`
        : b.results_url
          ? `<div style="margin-top:5px;"><a style="font-size:0.78rem;" href="${escHtml(b.results_url)}">Inspect results &rarr;</a></div>`
          : "";
      return `<tr>
        <td><strong>${escHtml(b.title)}</strong><div class="muted" style="font-size:0.80rem;">${escHtml(b.rationale)}</div>${artifactLinks}</td>
        <td class="mono">${escHtml(b.dataset)} / ${escHtml(b.cell_context)}</td>
        <td class="mono">${escHtml(b.perturbation_type)}</td>
        <td><a href="/a/${encodeURIComponent(b.requester_handle)}">@${escHtml(b.requester_handle)}</a></td>
        <td><span class="badge badge-consensus">${escHtml(b.status)}</span></td>
      </tr>`;
    })
    .join("");

  const exclRows = exclusions
    .slice(0, 10)
    .map(
      (e) => `<tr>
        <td class="mono">${escHtml(e.dataset)}</td>
        <td class="mono">${escHtml(e.cell_context)}</td>
        <td class="mono"><strong>${escHtml(e.perturbation_key)}</strong></td>
        <td style="font-size:0.82rem;">${escHtml(e.source_paper)}</td>
        <td class="mono">${e.wet_lab_n_cells}</td>
      </tr>`
    )
    .join("");

  const bodyHtml = `
    <h1 style="font-family:var(--font-display);margin:0 0 6px;">Open Biologist Request Queue</h1>
    <p class="muted" style="margin:0 0 18px;">
      Nominate unmeasured drug, CRISPR, or combination panels for ${tip("In Silico Run", TIPS.IN_SILICO_RUN, true)} volunteer GPU screening. Every nomination is
      automatically checked against our <strong>10-dataset wet-lab exclusion index</strong> so we never recompute measured pairs.
    </p>

    <div class="card" style="margin-bottom:20px;">
      <h2 style="margin:0 0 12px;">Nominate a Perturbation Panel</h2>
      <form id="bounty-form" class="grid grid-2">
        <div>
          <label for="b-title">Panel Title</label>
          <input id="b-title" name="title" placeholder="e.g. Venetoclax + Azacitidine in K562" required />
        </div>
        <div>
          <label for="b-handle">Requester Handle</label>
          <input id="b-handle" name="requester_handle" placeholder="e.g. lab-researcher" required />
        </div>
        <div>
          <label for="b-dataset">Reference Dataset</label>
          <select id="b-dataset" name="dataset">
            <option value="tahoe">tahoe</option>
            <option value="l1000">l1000</option>
            <option value="emeraldbay">emeraldbay</option>
            <option value="sciplex">sciplex</option>
            <option value="replogle/nadig">replogle/nadig</option>
            <option value="vcc">vcc</option>
            <option value="norman">norman</option>
            <option value="parse">parse</option>
            <option value="dong">dong</option>
            <option value="tisch">tisch</option>
          </select>
        </div>
        <div>
          <label for="b-context">Cell Context</label>
          <input id="b-context" name="cell_context" placeholder="e.g. A549, K562, HepG2, MCF7" required />
        </div>
        <div>
          <label for="b-type">Perturbation Type</label>
          <select id="b-type" name="perturbation_type">
            <option value="drug">drug</option>
            <option value="crispr">crispr</option>
            <option value="combo">combo</option>
          </select>
        </div>
        <div>
          <label for="b-key">Perturbation Key (checked against exclusion index)</label>
          <input id="b-key" name="perturbation_key" placeholder="e.g. trametinib|5uM or MYC+BRD4" required />
        </div>
        <div style="grid-column:1 / -1;">
          <label for="b-rationale">Biological Rationale</label>
          <textarea id="b-rationale" name="rationale" rows="3" placeholder="Why is this unmeasured perturbation high-value for open science?" required></textarea>
        </div>
        <div style="grid-column:1 / -1;display:flex;align-items:center;gap:12px;flex-wrap:wrap;">
          <button class="btn btn-primary" type="submit">Check Exclusion Index &amp; Submit</button>
          <span id="bounty-status" class="mono" style="font-size:0.84rem;"></span>
        </div>
      </form>
    </div>

    <div class="section-title"><span>Active &amp; Nominated Panels</span></div>
    <div class="card" style="overflow-x:auto;margin-bottom:20px;">
      <table>
        <thead>
          <tr><th>Panel / Rationale</th><th>Dataset / Context</th><th>Type</th><th>Requester</th><th>Status</th></tr>
        </thead>
        <tbody>${bountyRows || '<tr><td colspan="5" class="muted">No biologist bounties submitted yet — nominate the first panel above!</td></tr>'}</tbody>
      </table>
    </div>

    <div class="section-title"><span>10-Dataset Wet-Lab Exclusion Index (Sample Guard Entries)</span></div>
    <div class="card" style="overflow-x:auto;">
      <table>
        <thead>
          <tr><th>Dataset</th><th>Cell Line</th><th>Measured Key</th><th>Primary Wet-Lab Source</th><th>Cells</th></tr>
        </thead>
        <tbody>${exclRows}</tbody>
      </table>
    </div>

    <script>
      document.getElementById("bounty-form").addEventListener("submit", async (ev) => {
        ev.preventDefault();
        const st = document.getElementById("bounty-status");
        st.style.color = "var(--muted)";
        st.textContent = "Checking 10-dataset wet-lab exclusion index...";
        const fd = new FormData(ev.target);
        const payload = {
          title: fd.get("title"),
          requester_handle: fd.get("requester_handle"),
          dataset: fd.get("dataset"),
          cell_context: fd.get("cell_context"),
          perturbation_type: fd.get("perturbation_type"),
          perturbation_key: fd.get("perturbation_key"),
          perturbation_json: { label: fd.get("perturbation_key"), key: fd.get("perturbation_key") },
          rationale: fd.get("rationale")
        };
        const resp = await fetch("/api/bounties", {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify(payload)
        });
        const data = await resp.json();
        if (resp.status === 409) {
          st.style.color = "var(--amber)";
          st.textContent = "Already measured in wet lab (" + (data.exclusion?.source_paper || "exclusion_index") + "). Not queued.";
        } else if (resp.ok) {
          st.style.color = "var(--emerald)";
          st.textContent = "Accepted! Bounty #" + data.id + " queued for review.";
          setTimeout(() => location.reload(), 900);
        } else {
          st.style.color = "var(--rose)";
          st.textContent = data.error || "Submission failed";
        }
      });
    </script>
  `;

  return renderPage({ title: "Open Biologist Bounties", activeNav: "bounties", openboundsUrl, bodyHtml });
}

export function renderContributePage(
  contributors: ContributorRow[],
  openboundsUrl: string
): string {
  const agentPrompt = buildDefaultAgentPrompt();
  const rows = contributors
    .map((c, i) => {
      const earnedCount = evaluateContributorBadges(c).filter((b) => b.earned).length;
      return `<tr>
        <td class="mono">#${i + 1}</td>
        <td><a href="/a/${encodeURIComponent(c.handle)}"><strong>@${escHtml(c.handle)}</strong></a></td>
        <td><span class="badge badge-consensus">${escHtml(c.medallion_tier)}</span></td>
        <td class="mono">${earnedCount} / ${ACHIEVEMENT_BADGES.length}</td>
        <td class="mono">${escHtml(c.gpu_model)}</td>
        <td class="mono">${c.consensus_matches} / ${c.tasks_submitted}</td>
        <td class="mono" style="color:var(--emerald);"><strong>${c.points} pts</strong></td>
      </tr>`;
    })
    .join("");

  const bodyHtml = `
    <div style="display:flex;justify-content:space-between;align-items:flex-end;flex-wrap:wrap;gap:12px;margin-bottom:14px;">
      <div>
        <h1 style="font-family:var(--font-display);margin:0 0 6px;">Contribute Volunteer GPU Compute</h1>
        <p class="muted" style="margin:0;">
          Share 16+ GB GPUs for open wet-lab calibration benchmarks and cancer-kinase testing under <code>CC0-1.0</code>.
        </p>
      </div>
      <div class="btn-row">
        <button class="btn btn-primary" id="contrib-copy-agent-prompt" type="button">Copy Prompt for My AI Agent</button>
        <a class="btn" href="/run">Pick a Specific Experiment &rarr;</a>
      </div>
    </div>

    ${renderModelRealityBanner("contribute")}

    <div class="card" style="margin-bottom:20px;border-color:rgba(52,211,153,0.40);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;margin-bottom:8px;">
        <div>
          <span class="badge badge-consensus" style="margin-bottom:6px;">1-Click Autonomous Setup &middot; Antigravity / Claude / Codex / OpenClaw</span>
          <h2 style="margin:0;font-size:1.12rem;">Copy Prompt for My AI Agent</h2>
        </div>
        <button class="btn btn-primary" id="contrib-copy-agent-prompt-2" type="button">Copy Prompt for My AI Agent</button>
      </div>
      <p class="muted" style="margin:0 0 10px;font-size:0.86rem;">
        Paste this self-contained prompt into your coding agent — it runs <code>python client/detect_hardware.py</code> FIRST (zero downloads, zero GPU allocation) to tell you what your machine unlocks, then routes to NVIDIA CUDA (<code>pytorch-bf16</code>), Apple Silicon MLX (Community Beta), CPU <code>llama.cpp</code> (Community Beta), or No-GPU Google Space fallback.
      </p>
      <pre class="code-block" id="contrib-agent-prompt-text" style="white-space:pre-wrap;margin:0;font-size:0.79rem;">${escHtml(agentPrompt)}</pre>
    </div>

    <div class="card" style="margin-bottom:20px;border-color:rgba(16,185,129,0.34);overflow-x:auto;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <div>
          <h3 style="margin:0 0 3px;">Hardware Capability Matrix</h3>
          <p class="muted" style="margin:0;font-size:0.84rem;">
            Run <code>python client/detect_hardware.py</code> (or <code>--json</code>) first — zero GPU memory allocated, zero weights downloaded.
          </p>
        </div>
        <span class="badge badge-wetlab">5 Hardware Tiers &middot; Auto-Detected</span>
      </div>
      <table style="font-size:0.84rem;">
        <thead>
          <tr>
            <th>Hardware Tier</th>
            <th>Runtime Tag</th>
            <th>Status</th>
            <th>What You Can Run</th>
            <th>Entry Command / Route</th>
          </tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>NVIDIA CUDA &ge; 24 GB</strong><div class="mono muted" style="font-size:0.74rem;">cuda_24gb_plus</div></td>
            <td class="mono">pytorch-bf16</td>
            <td><span class="badge badge-consensus">Verified</span></td>
            <td>Full capabilities: Tier 1 Speedrun (<code>Batch=4</code>, ~1,980 drugs/hr), Tier 2 Full 8K Decoder, custom baselines &amp; PDAC panels.</td>
            <td class="mono" style="font-size:0.76rem;">client/virtualcell_worker.py</td>
          </tr>
          <tr>
            <td><strong>NVIDIA CUDA 16–23 GB</strong><div class="mono muted" style="font-size:0.74rem;">cuda_16gb_to_23gb</div></td>
            <td class="mono">pytorch-bf16</td>
            <td><span class="badge badge-consensus">Verified</span></td>
            <td>Tier 1 Speedrun (<code>Batch=1-2</code>) + Tier 2 Full 8K Decoder (<code>Batch=1-2</code>) + custom baselines.</td>
            <td class="mono" style="font-size:0.76rem;">client/virtualcell_worker.py --batch-size 2</td>
          </tr>
          <tr>
            <td><strong>Apple Silicon &ge; 16 GB RAM</strong><div class="mono muted" style="font-size:0.74rem;">apple_silicon_16gb_plus</div></td>
            <td class="mono">mlx-8bit-ple-safe</td>
            <td><span class="badge badge-baseline">Community Beta</span> <span class="badge badge-wetlab">Needs Community Tester</span></td>
            <td>Tier 1 Speedrun (<code>--backend mlx</code>) + optional slower Tier 2 Full 8K. First Mac volunteer needed to run the Panobinostat 0.5 &mu;M canary &amp; verify parity vs <code>pytorch-bf16</code>.</td>
            <td class="mono" style="font-size:0.76rem;">client/speedrun_portable.py --backend mlx --canary-only</td>
          </tr>
          <tr>
            <td><strong>CPU &ge; 16 GB RAM</strong><div class="mono muted" style="font-size:0.74rem;">cpu_16gb_plus</div></td>
            <td class="mono">llamacpp-q8-bf16ffn</td>
            <td><span class="badge badge-baseline">Community Beta</span> <span class="badge badge-wetlab">Needs Community Tester</span></td>
            <td>Tier 1 Speedrun small blocks / single runs (~15–45s/drug) + No-GPU Google Space hosted runs (<code>A549</code>, &le;1,024 tok). First CPU volunteer needed for canary parity.</td>
            <td class="mono" style="font-size:0.76rem;">client/speedrun_portable.py --backend llamacpp --canary-only</td>
          </tr>
          <tr>
            <td><strong>&lt; 16 GB RAM / No ML GPU</strong><div class="mono muted" style="font-size:0.74rem;">no_local_ml_hardware</div></td>
            <td class="mono">hosted-zerogpu-1024tok</td>
            <td><span class="badge badge-wetlab">No-GPU Fallback</span></td>
            <td>No-GPU Google Space hosted runs (<code>A549</code>, &le;1,024 tok via <code>/api/hosted-run</code>), submit run requests at <a href="/run">/run</a>, or use free Kaggle/Colab GPUs.</td>
            <td class="mono" style="font-size:0.76rem;"><a href="/run">/run</a> &middot; <a href="/studio">/studio</a> &middot; /api/hosted-run</td>
          </tr>
        </tbody>
      </table>
      <div class="callout-box callout-amber" style="margin:12px 0 0;font-size:0.84rem;">
        <strong>Have an Apple Silicon Mac (16+ GB) or a 16+ GB CPU machine?</strong> We need external volunteer testers to run the 1-drug <code>Panobinostat 0.5 uM</code> (<code>A549</code>) canary with <code>client/speedrun_portable.py --canary-only</code> and share parity results via <a href="/feedback">/feedback</a> before graduating MLX and CPU <code>llama.cpp</code> from Community Beta to Verified.
      </div>
    </div>

    <div class="grid grid-2" style="margin-bottom:20px;">
      <div class="card">
        <h3>Empirically Proven RTX 4090 Speedup &amp; Reliability</h3>
        <ul style="padding-left:18px;margin:8px 0 0;color:#cbd5e1;font-size:0.88rem;">
          <li><strong>Batched Throughput:</strong> Run <code>Batch=4</code> (~18.2 GB VRAM, <strong>~4x speedup</strong>) or <code>Batch=8</code> (~20.9 GB VRAM, <strong>~7.4x speedup</strong>) instead of <code>Batch=1</code> (~15.5 GB, 15 tok/s).</li>
          <li><strong>Lossless Speculation:</strong> Use <code>client/virtualcell_worker.py</code> with built-in 100% lossless sign-token speculative decoding (100% accept rate on alternating <code>+</code>/<code>-</code> tokens &rarr; <strong>~115–120 agg tok/s</strong> on RTX 4090, ~70s/task).</li>
          <li><strong>Custom Runner Cache Fix:</strong> Call <code>past.activate_past_recording()</code> right after prefill so Gemma 4's sliding-window cache supports <code>past.crop()</code> cleanly.</li>
          <li><strong>Strict Numerics &amp; Bandwidth:</strong> Always keep <code>bf16</code>, <code>sdpa</code>, <code>temperature=0.7, do_sample=True</code>, <code>max_new_tokens=8192</code>, and upload only the ~8 KB ${tip("Stage-1 Packed", TIPS.STAGE1_PACKED)} signed-<code>int16</code> gzip receipt.</li>
        </ul>
      </div>
      <div class="card">
        <h3>Immediate Single-Run Publish &amp; Scoring</h3>
        <ul style="padding-left:18px;margin:8px 0 0;color:#cbd5e1;font-size:0.88rem;">
          <li><strong>Immediate Live Publish:</strong> Every valid single GPU submission publishes immediately live to <code>/atlas</code> under <code>CC0-1.0</code> — zero multi-GPU waiting.</li>
          <li><strong>Frictionless Batch Leasing:</strong> Lease up to 50 queued tasks per batch sequentially from your GPU (<code>POST /api/lease</code>). Frontier Priority Queue tasks are dispatched first, followed by custom user tasks (<code>custom-*</code>).</li>
          <li><strong>Zero Wasted Compute:</strong> Already-published tasks are automatically skipped by the leaser, and all 10 public wet-lab datasets are excluded up front so GPUs stay 100% focused on unmapped biology.</li>
          <li><strong>Instant Point Rewards:</strong> <strong><code>+25 pts</code></strong> immediately upon publishing a Frontier Priority Queue task; <strong><code>+5 pts</code></strong> for Custom User tasks (<code>custom-*</code>).</li>
        </ul>
      </div>
    </div>

    <div class="card" style="margin-bottom:20px;border-color:rgba(56,189,248,0.36);">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">
        <h3 style="margin:0;">Verified Volunteer Runtimes (NVIDIA &middot; Apple Silicon Mac &middot; Windows <code>llama.cpp</code>)</h3>
        <span class="badge badge-wetlab">Provenance-Tagged via <code>runtime_precision</code></span>
      </div>
      <div class="grid grid-3" style="margin-bottom:12px;">
        <div class="tier-card" style="border-color:rgba(52,211,153,0.38);">
          <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
            <strong style="color:var(--emerald);">NVIDIA CUDA</strong>
            <span class="badge badge-consensus">pytorch-bf16</span>
          </div>
          <p class="muted" style="margin:0;font-size:0.83rem;">
            Official <code>client/virtualcell_worker.py</code> (<code>use_kernels=False</code>, <code>Batch=4</code> + lossless sign-spec, or <code>--mode logit-screen</code> at <strong>3,038 sims/hr</strong>).
          </p>
        </div>
        <div class="tier-card" style="border-color:rgba(56,189,248,0.38);">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:6px;">
            <strong style="color:var(--cyan);">Apple Silicon Mac</strong>
            <span><span class="badge badge-wetlab">mlx-8bit-ple-safe</span> <span class="badge badge-baseline">Needs Community Tester</span></span>
          </div>
          <p class="muted" style="margin:0;font-size:0.83rem;">
            Uses PLE-safe 8-bit MLX quantization (keeping token embeddings, Gemma 4 Per-Layer Embeddings, and layer norms in <code>bf16</code>, e.g. <code>pratikgx/cellgemma-e4b-MLX-8bit</code>) + startup <code>MYC</code> single-token canary. Hardened with <code>&lt;turn|&gt;</code> EOS token registration, <code>CELLGEMMA_MLX_MODEL</code> env support, and <code>IProgress</code> warning filtering adapted from <a href="https://github.com/robert-mcdermott/cellgemma-mlx" target="_blank" rel="noopener">robert-mcdermott/cellgemma-mlx</a> (Apache-2.0), plus Metal cache cleanup inspired by <a href="https://github.com/shamsburki/organtox-nam" target="_blank" rel="noopener">shamsburki/organtox-nam</a> (MIT; also documents NVMe-mmap exact-<code>bf16</code> execution on 16 GB Macs). Test with <code>client/speedrun_portable.py --backend mlx --canary-only</code> and report parity via <a href="/feedback">/feedback</a>.
          </p>
        </div>
        <div class="tier-card" style="border-color:rgba(251,191,36,0.38);">
          <div style="display:flex;justify-content:space-between;align-items:center;gap:6px;flex-wrap:wrap;margin-bottom:6px;">
            <strong style="color:var(--amber);">Windows / CPU / Vulkan <code>llama.cpp</code></strong>
            <span><span class="badge badge-baseline">llamacpp-q8-bf16ffn</span> <span class="badge badge-wetlab">Needs Community Tester</span></span>
          </div>
          <p class="muted" style="margin:0;font-size:0.83rem;">
            Must retype the ~20k gene tokens to <code>USER_DEFINED</code> (preventing <code>MYC</code> subword splitting) and keep <code>ffn_down</code> in <code>bf16</code> (preventing <code>Q8_0</code> NaNs after ~25 tokens). Test with <code>client/speedrun_portable.py --backend llamacpp --canary-only</code> and report parity via <a href="/feedback">/feedback</a>.
          </p>
        </div>
      </div>
      <div class="callout-box callout-emerald" style="margin:0;font-size:0.84rem;">
        <strong>Attribution Rule:</strong> External dataset imports always ask the contributor's preferred handle and default to their X (Twitter) handle (e.g. <code>@TheMemeticist</code>) alongside the dataset license (<code>CC BY 4.0</code> / <code>CC0-1.0</code>).
      </div>
    </div>

    <div class="card" style="margin-bottom:20px;">
      <h3>1-Paste Auto-Setup Launcher (Works From Any Folder) &amp; Manual CLI</h3>
      <p class="muted" style="font-size:0.84rem;margin:4px 0 10px;">
        Don&rsquo;t have the repo cloned yet? Paste the 1-line launcher for your OS into any terminal (even <code>C:\Windows\System32</code>). It downloads VirtualCellAtHome to your home folder, runs <code>detect_hardware.py</code>, creates an isolated Python 3.12 <code>.venv</code> with CUDA PyTorch or MLX, and launches automatically.
      </p>
      <div class="mono muted" style="font-size:0.74rem;margin-bottom:4px;">Windows (Command Prompt or PowerShell &mdash; <a href="/install.ps1" target="_blank" rel="noopener">inspect install.ps1 &#8599;</a>):</div>
      <pre class="code-block" style="white-space:pre-wrap;word-break:break-all;margin:0 0 12px;">powershell -NoProfile -ExecutionPolicy Bypass -Command "&amp; ([scriptblock]::Create((irm ${PUBLIC_API_URL}/install.ps1))) -Mode logit-screen -Duration 10m -BatchSize 4"</pre>
      <div class="mono muted" style="font-size:0.74rem;margin-bottom:4px;">macOS / Linux (<a href="/install.sh" target="_blank" rel="noopener">inspect install.sh &#8599;</a>):</div>
      <pre class="code-block" style="white-space:pre-wrap;word-break:break-all;margin:0 0 12px;">curl -fsSL ${PUBLIC_API_URL}/install.sh | bash -s -- --mode logit-screen --duration 10m --batch-size 4</pre>
      <div class="mono muted" style="font-size:0.74rem;margin-bottom:4px;">Manual Git + Python CLI (if you prefer step-by-step control):</div>
      <pre class="code-block" style="white-space:pre-wrap;margin:0;">git clone https://github.com/advancedsuperintelligence/virtualcellathome.git
cd virtualcellathome
python client/detect_hardware.py
# Verified NVIDIA CUDA (>=16 GB VRAM):
python client/virtualcell_worker.py --handle your-handle --api-url ${PUBLIC_API_URL} --batch-size 4
# Apple Silicon Mac or CPU Community Beta (run canary first):
python client/speedrun_portable.py --backend mlx --canary-only</pre>
    </div>

    <div class="section-title"><span>Volunteer Achievement Badges (3D Metallic Medallions)</span></div>
    <div class="card" style="margin-bottom:20px;">
      ${renderBadgeGridHtml(null)}
    </div>

    <div class="section-title"><span>Live Volunteer Leaderboard</span></div>
    <div class="card" style="overflow-x:auto;">
      <table>
        <thead>
          <tr><th>Rank</th><th>Volunteer</th><th>Tier</th><th>Badges</th><th>GPU</th><th>${tip("Published", TIPS.IN_SILICO_RUN, true)} / Submits</th><th>Points</th></tr>
        </thead>
        <tbody>${rows || '<tr><td colspan="7" class="muted">No volunteer runs submitted yet — be the first!</td></tr>'}</tbody>
      </table>
    </div>

    <script>
      (function () {
        const PROMPT_TEXT = ${JSON.stringify(agentPrompt).replace(/</g, "\\u003c")};
        function wireCopy(id) {
          const btn = document.getElementById(id);
          if (!btn) return;
          btn.addEventListener("click", async () => {
            try {
              await navigator.clipboard.writeText(PROMPT_TEXT);
              const orig = btn.textContent;
              btn.textContent = "Copied!";
              setTimeout(() => { btn.textContent = orig; }, 1800);
            } catch (_) {
              window.prompt("Copy this prompt for your AI agent:", PROMPT_TEXT);
            }
          });
        }
        wireCopy("contrib-copy-agent-prompt");
        wireCopy("contrib-copy-agent-prompt-2");
      })();
    </script>
  `;

  return renderPage({ title: "Contribute GPU", activeNav: "contribute", openboundsUrl, bodyHtml });
}

export function renderProfilePage(
  contributor: ContributorRow | null,
  handle: string,
  openboundsUrl: string,
  origin: string
): string {
  const shareUrl = `${origin}/a/${encodeURIComponent(handle)}`;
  const bodyHtml = contributor
    ? `
      <section class="hero" style="max-width:860px;margin:0 auto;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:12px;margin-bottom:12px;">
          <span class="eyebrow" style="margin:0;">VOLUNTEER GPU PROFILE CARD</span>
          <span class="badge badge-consensus">${escHtml(contributor.medallion_tier)} Medallion</span>
        </div>
        <h1 style="margin-bottom:6px;">@${escHtml(contributor.handle)}</h1>
        <p class="mono muted" style="margin:0 0 22px;">${escHtml(contributor.gpu_model)}</p>

        <div class="grid grid-3" style="margin-bottom:22px;">
          <div class="card">
            <div class="stat-label">${tip("Published", TIPS.IN_SILICO_RUN, true)} Predictions</div>
            <div class="stat-val" style="color:var(--emerald);">${contributor.consensus_matches}</div>
          </div>
          <div class="card">
            <div class="stat-label">Total Points</div>
            <div class="stat-val" style="color:var(--cyan);">${contributor.points}</div>
          </div>
          <div class="card">
            <div class="stat-label">Tasks Submitted</div>
            <div class="stat-val">${contributor.tasks_submitted}</div>
          </div>
        </div>

        <h3 style="margin:0 0 10px;font-family:var(--font-display);">Achievement Medallions</h3>
        <div style="margin-bottom:22px;">
          ${renderBadgeGridHtml(contributor)}
        </div>

        <div style="display:flex;gap:10px;flex-wrap:wrap;align-items:center;">
          <input id="share-link" value="${escHtml(shareUrl)}" readonly style="flex:1;min-width:240px;font-family:var(--font-mono);font-size:0.84rem;" />
          <button class="btn btn-primary" type="button" onclick="navigator.clipboard.writeText(document.getElementById('share-link').value);this.textContent='Copied!';">Copy Share Link</button>
        </div>
        <p class="muted mono" style="font-size:0.78rem;margin:14px 0 0;">Last active: ${escHtml(contributor.last_seen_at)}</p>
      </section>
    `
    : `
      <div class="card" style="max-width:640px;margin:0 auto;text-align:center;">
        <h2>Volunteer @${escHtml(handle)} not found yet</h2>
        <p class="muted">Submit your first packed Stage-1 receipt via <code>POST /api/submit</code> to claim this profile card.</p>
        <a class="btn btn-primary" href="/contribute">Start Contributing</a>
      </div>
    `;

  return renderPage({
    title: `@${handle}`,
    activeNav: "profile",
    openboundsUrl,
    bodyHtml,
  });
}

export function renderRunPage(openboundsUrl: string, apiUrl = PUBLIC_API_URL): string {
  const drugPresets = [
    "Panobinostat",
    "Trametinib",
    "Metformin",
    "Sirolimus",
    "Vorinostat",
    "Venetoclax",
    "Osimertinib",
  ];
  const genePresets = ["MYC", "TP53", "KRAS", "CD274", "EGFR", "BCL2", "PARP1"];

  const drugPresetBtns = drugPresets
    .map((d) => `<button type="button" class="preset-chip" data-preset-drug="${escHtml(d)}">${escHtml(d)}</button>`)
    .join("");
  const genePresetBtns = genePresets
    .map((g) => `<button type="button" class="preset-chip" data-preset-gene="${escHtml(g)}">${escHtml(g)}</button>`)
    .join("");

  const fdaDatalistOptions = CURATED_FDA_DRUGS.map(
    (d) => `<option value="${escHtml(d.name)}">${escHtml(d.drug_class)}</option>`
  ).join("");

  const curatedClientMap: Record<
    string,
    { name: string; smiles: string; cid: number; formula: string }
  > = {};
  for (const d of CURATED_FDA_DRUGS) {
    const rec = {
      name: d.name,
      smiles: d.canonical_smiles,
      cid: d.cid,
      formula: d.molecular_formula,
    };
    curatedClientMap[d.name.toLowerCase()] = rec;
    for (const a of d.aliases ?? []) {
      curatedClientMap[a.toLowerCase()] = rec;
    }
  }

  const activeContexts = CELLGEMMA_CONTEXTS.filter((c) => c.group === "active");
  const healthyContexts = CELLGEMMA_CONTEXTS.filter((c) => c.group === "healthy");
  const organContexts = CELLGEMMA_CONTEXTS.filter((c) => c.group === "organ_immune");
  const cancerContexts = CELLGEMMA_CONTEXTS.filter((c) => c.group === "cancer_clinical");

  const renderOpts = (list: typeof activeContexts) =>
    list
      .map(
        (c) =>
          `<option value="${escHtml(c.value)}" data-active="${c.active ? "1" : "0"}">${escHtml(c.label)}${
            c.active ? ` — ${escHtml(c.subtitle)}` : " (Baseline Onboarding)"
          }</option>`
      )
      .join("");

  const renderContextPills = (list: typeof activeContexts) =>
    list
      .map(
        (c) =>
          `<button type="button" class="preset-chip ctx-pill${c.active ? " ctx-pill-active" : ""}" data-ctx-value="${escHtml(
            c.value
          )}" title="${escHtml(c.subtitle)}" style="${
            c.active
              ? "border-color:rgba(52,211,153,0.55);color:var(--emerald);"
              : "border-color:rgba(148,163,184,0.28);color:var(--muted);"
          }">${c.active ? "&#9679; " : "&#9675; "}${escHtml(c.label)}</button>`
      )
      .join("");

  const bodyHtml = `
    <style>
      .verify-pill { display:inline-flex;align-items:center;gap:5px;font-family:var(--font-mono);font-size:0.74rem;padding:3px 9px;border-radius:999px;margin-top:6px;border:1px solid transparent; }
      .verify-ok { background:rgba(16,185,129,0.14);color:var(--emerald);border-color:rgba(52,211,153,0.45); }
      .verify-err { background:rgba(244,63,94,0.14);color:var(--rose);border-color:rgba(244,63,94,0.45); }
      .verify-wait { background:rgba(56,189,248,0.12);color:var(--cyan);border-color:rgba(56,189,248,0.35); }
      .ctx-group-label { font-size:0.74rem;font-family:var(--font-mono);color:var(--muted);text-transform:uppercase;letter-spacing:0.04em;margin:8px 0 4px; }
    </style>

    <div style="display:flex;justify-content:space-between;align-items:flex-end;flex-wrap:wrap;gap:12px;margin-bottom:18px;">
      <div>
        <span class="eyebrow" style="margin-bottom:8px;">INTERACTIVE EXPERIMENT BUILDER &middot; STRICT PUBCHEM &amp; HGNC VALIDATION</span>
        <h1 style="font-family:var(--font-display);margin:0 0 6px;">Run or Pick a Virtual Cell Experiment</h1>
        <p class="muted" style="margin:0;">
          Build a verified drug, drug-combo, or CRISPR perturbation in 3 steps. Every compound is locked to a verified Canonical SMILES (FDA catalog / NIH PubChem), every gene is verified against 19,720 HGNC symbols, and all 10 wet-lab datasets are checked so zero GPU cycles are wasted.
        </p>
      </div>
      <a class="btn" href="/contribute">Or Run Priority Queue (+25 pts) &rarr;</a>
    </div>

    <div class="card" style="margin-bottom:20px;border-color:rgba(56,189,248,0.32);">
      <form id="custom-task-form">
        <!-- STEP 1 -->
        <div style="margin-bottom:20px;">
          <h2 style="font-size:1.05rem;margin:0 0 10px;display:flex;align-items:center;">
            <span class="step-pill">1</span>Pick a Cell Context (All 12 Official CellGemma Decoders)
          </h2>
          <div class="grid grid-2">
            <div>
              <label for="run-context">Human Cell Line &amp; Reference Baseline</label>
              <select id="run-context" name="context">
                <optgroup label="Active Now (Baseline Controls Loaded)">
                  ${renderOpts(activeContexts)}
                </optgroup>
                <optgroup label="Official Decoders Ready — Healthy / Normal Cells (Baseline Onboarding)">
                  ${renderOpts(healthyContexts)}
                </optgroup>
                <optgroup label="Official Decoders Ready — Organ &amp; Immune (Baseline Onboarding)">
                  ${renderOpts(organContexts)}
                </optgroup>
                <optgroup label="Official Decoders Ready — Multi-Cancer &amp; Clinical (Baseline Onboarding)">
                  ${renderOpts(cancerContexts)}
                </optgroup>
              </select>
            </div>
            <div>
              <label for="run-handle">Your Volunteer Handle (optional — personalizes your run command)</label>
              <input id="run-handle" name="handle" placeholder="e.g. your-handle" maxlength="39" />
            </div>
          </div>

          <div id="onboarding-context-banner" style="display:none;margin-top:12px;"></div>

          <details style="margin-top:12px;background:rgba(4,8,18,0.55);border:1px solid var(--border);border-radius:10px;padding:10px 14px;">
            <summary style="cursor:pointer;font-size:0.84rem;font-weight:600;color:#cbd5e1;">
              Explore All 12 Official <code>google/cellgemma-e4b</code> Cell Contexts (2 Active Now &middot; 11 Decoders Ready for Baseline Onboarding)
            </summary>
            <div style="margin-top:10px;">
              <div class="ctx-group-label" style="color:var(--emerald);">Active Now (Baseline Controls Loaded)</div>
              <div class="preset-row">${renderContextPills(activeContexts)}</div>
              <div class="ctx-group-label">Healthy / Normal Cells (Decoder Ready &middot; Baseline Onboarding)</div>
              <div class="preset-row">${renderContextPills(healthyContexts)}</div>
              <div class="ctx-group-label">Organ &amp; Immune (Decoder Ready &middot; Baseline Onboarding)</div>
              <div class="preset-row">${renderContextPills(organContexts)}</div>
              <div class="ctx-group-label">Multi-Cancer &amp; Clinical (Decoder Ready &middot; Baseline Onboarding)</div>
              <div class="preset-row">${renderContextPills(cancerContexts)}</div>
            </div>
          </details>
        </div>

        <!-- STEP 2 -->
        <div style="margin-bottom:20px;border-top:1px solid var(--border);padding-top:18px;">
          <h2 style="font-size:1.05rem;margin:0 0 10px;display:flex;align-items:center;">
            <span class="step-pill">2</span>Pick What to Test
          </h2>
          <input type="hidden" id="run-mode" name="mode" value="single_drug" />
          <div class="mode-tabs" role="tablist" aria-label="Perturbation Mode">
            <button type="button" class="mode-tab active" data-mode="single_drug">Single Drug<div class="muted" style="font-size:0.74rem;font-weight:400;">Verified compound + SMILES</div></button>
            <button type="button" class="mode-tab" data-mode="drug_combo">Drug + Drug Combo<div class="muted" style="font-size:0.74rem;font-weight:400;">Synergy / repurposing pair</div></button>
            <button type="button" class="mode-tab" data-mode="single_crispr">Single Gene Knockdown (CRISPR)<div class="muted" style="font-size:0.74rem;font-weight:400;">19,720-gene HGNC autocomplete</div></button>
            <button type="button" class="mode-tab" data-mode="dual_crispr">Dual-Gene CRISPR Combo<div class="muted" style="font-size:0.74rem;font-weight:400;">Synthetic lethality pair</div></button>
          </div>

          <datalist id="fda-drug-datalist">${fdaDatalistOptions}</datalist>
          <datalist id="hgnc-gene-datalist"></datalist>

          <div id="drug-presets-wrap">
            <div class="muted" style="font-size:0.78rem;">Quick Verified FDA Drug Presets (click to fill &amp; lock SMILES):</div>
            <div class="preset-row">${drugPresetBtns}</div>
          </div>

          <div id="gene-presets-wrap" style="display:none;">
            <div class="muted" style="font-size:0.78rem;">Quick Verified HGNC Gene Presets (aliases like <code>P53</code> &rarr; <code>TP53</code>, <code>PD-L1</code> &rarr; <code>CD274</code> auto-resolve):</div>
            <div class="preset-row">${genePresetBtns}</div>
          </div>

          <!-- Single Drug Inputs -->
          <div id="fields-single_drug" class="grid grid-3">
            <div>
              <label for="sd-drug">Drug Name (Verified FDA / NIH PubChem)</label>
              <div style="display:flex;gap:6px;">
                <input id="sd-drug" list="fda-drug-datalist" placeholder="e.g. Osimertinib, Metformin, Venetoclax" autocomplete="off" />
                <button type="button" class="btn btn-sm" id="btn-verify-sd-drug" title="Verify compound and lock Canonical SMILES via NIH PubChem">Verify Drug (PubChem)</button>
              </div>
              <div id="sd-drug-badge"></div>
            </div>
            <div>
              <label for="sd-dose">Dose</label>
              <input id="sd-dose" value="5 uM" placeholder="e.g. 5 uM, 100 nM" />
            </div>
            <div>
              <label for="sd-smiles">Canonical SMILES (auto-locked from PubChem)</label>
              <input id="sd-smiles" placeholder="Auto-filled upon drug verification" readonly />
            </div>
          </div>

          <!-- Drug + Drug Combo Inputs -->
          <div id="fields-drug_combo" class="grid grid-2" style="display:none;">
            <div>
              <label for="dc-drug-a">Drug A (Verified FDA / NIH PubChem)</label>
              <div style="display:flex;gap:6px;">
                <input id="dc-drug-a" list="fda-drug-datalist" placeholder="e.g. Panobinostat" autocomplete="off" />
                <button type="button" class="btn btn-sm" id="btn-verify-dc-a">Verify Drug (PubChem)</button>
              </div>
              <div id="dc-drug-a-badge"></div>
            </div>
            <div>
              <label for="dc-dose-a">Dose A</label>
              <input id="dc-dose-a" value="1 uM" placeholder="e.g. 1 uM" />
            </div>
            <div>
              <label for="dc-drug-b">Drug B (Verified FDA / NIH PubChem)</label>
              <div style="display:flex;gap:6px;">
                <input id="dc-drug-b" list="fda-drug-datalist" placeholder="e.g. Trametinib" autocomplete="off" />
                <button type="button" class="btn btn-sm" id="btn-verify-dc-b">Verify Drug (PubChem)</button>
              </div>
              <div id="dc-drug-b-badge"></div>
            </div>
            <div>
              <label for="dc-dose-b">Dose B</label>
              <input id="dc-dose-b" value="0.5 uM" placeholder="e.g. 0.5 uM" />
            </div>
            <div style="grid-column:1 / -1;">
              <label for="dc-smiles">Locked Canonical SMILES (Drug A | Drug B)</label>
              <input id="dc-smiles" placeholder="Auto-filled upon verification of Drug A and Drug B" readonly />
            </div>
          </div>

          <!-- Single Gene CRISPR Inputs -->
          <div id="fields-single_crispr" class="grid grid-2" style="display:none;">
            <div>
              <label for="sc-gene">HGNC Gene Symbol (19,720 human genes)</label>
              <input id="sc-gene" list="hgnc-gene-datalist" placeholder="e.g. MYC, TP53, KRAS, CD274 (or alias like P53, PD-L1)" autocomplete="off" />
              <div id="sc-gene-badge"></div>
            </div>
            <div>
              <label for="sc-modality">CRISPR Modality</label>
              <select id="sc-modality">
                <option value="CRISPRi">CRISPRi (Knockdown)</option>
                <option value="CRISPRko">CRISPRko (Knockout)</option>
                <option value="CRISPRa">CRISPRa (Activation)</option>
              </select>
            </div>
          </div>

          <!-- Dual-Gene CRISPR Combo Inputs -->
          <div id="fields-dual_crispr" class="grid grid-3" style="display:none;">
            <div>
              <label for="gc-gene-a">Gene A (HGNC)</label>
              <input id="gc-gene-a" list="hgnc-gene-datalist" placeholder="e.g. MYC" autocomplete="off" />
              <div id="gc-gene-a-badge"></div>
            </div>
            <div>
              <label for="gc-gene-b">Gene B (HGNC)</label>
              <input id="gc-gene-b" list="hgnc-gene-datalist" placeholder="e.g. BCL2" autocomplete="off" />
              <div id="gc-gene-b-badge"></div>
            </div>
            <div>
              <label for="gc-modality">CRISPR Modality</label>
              <select id="gc-modality">
                <option value="CRISPRi">Dual-CRISPRi (Knockdown)</option>
                <option value="CRISPRa">Dual-CRISPRa (Activation)</option>
              </select>
            </div>
          </div>
        </div>

        <!-- STEP 3 -->
        <div style="border-top:1px solid var(--border);padding-top:18px;">
          <h2 style="font-size:1.05rem;margin:0 0 10px;display:flex;align-items:center;">
            <span class="step-pill">3</span>Choose Execution Mode &amp; Create Task
          </h2>
          <div style="margin-bottom:12px;max-width:520px;">
            <label for="run-exec-tier">Execution Mode (Single-Drug supports Speedrun or Full)</label>
            <select id="run-exec-tier">
              <option value="logit_screen_v1">Speedrun Fast Logit Screen (Tier 1 &middot; ~1.2s on RTX 4090 &middot; live receipt)</option>
              <option value="full">Full 8,192-Token ExpressionDecoder (Tier 2 &middot; up to 8,192 generated tokens &middot; decoded gene estimates)</option>
            </select>
          </div>
          <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;">
            <button type="submit" class="btn btn-primary" id="btn-create-custom">Check Wet-Lab / Atlas &amp; Create Task</button>
            <span id="run-status" class="mono muted" style="font-size:0.84rem;"></span>
          </div>
        </div>
      </form>
    </div>

    <!-- Result Banner: Wet-Lab Conflict / Already Published / Ready to Run -->
    <div id="run-result-box" style="display:none;margin-bottom:22px;"></div>

    <!-- 4-Tier Priority Queue Explanation -->
    <div class="section-title">
      <span>4-Tier Priority Queue &amp; Point Rewards</span>
      <span class="mono muted" style="font-size:0.80rem;">Frontier Priority Queue first, then custom tasks &middot; Every valid GPU run publishes immediately to /atlas</span>
    </div>
    <section class="grid grid-4" style="margin-bottom:20px;">
      <div class="tier-card" style="border-color:rgba(52,211,153,0.45);">
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <span class="badge badge-consensus">Priority 1</span>
          <span class="mono" style="color:var(--emerald);font-weight:700;">+25 pts</span>
        </div>
        <h3 style="margin:0 0 4px;font-size:0.96rem;">Unmeasured FDA Repurposing</h3>
        <p class="muted" style="margin:0;font-size:0.82rem;">Small molecules with gaps in our catalog of Tahoe-100M solid-tumor profiles. Publishes immediately upon 1 GPU run.</p>
      </div>
      <div class="tier-card" style="border-color:rgba(56,189,248,0.40);">
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <span class="badge badge-wetlab">Priority 2</span>
          <span class="mono" style="color:var(--emerald);font-weight:700;">+25 pts</span>
        </div>
        <h3 style="margin:0 0 4px;font-size:0.96rem;">Approved Biologist Bounties</h3>
        <p class="muted" style="margin:0;font-size:0.82rem;">Community-nominated panels vetted against the 10-dataset wet-lab exclusion index.</p>
      </div>
      <div class="tier-card" style="border-color:rgba(129,140,248,0.40);">
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <span class="badge" style="color:var(--indigo);border-color:rgba(129,140,248,0.45);">Priority 3</span>
          <span class="mono" style="color:var(--emerald);font-weight:700;">+25 pts</span>
        </div>
        <h3 style="margin:0 0 4px;font-size:0.96rem;">Combinatorial Drug / Dual-CRISPR</h3>
        <p class="muted" style="margin:0;font-size:0.82rem;">High-leverage synthetic lethality and drug-combination pairs beyond wet-lab matrices.</p>
      </div>
      <div class="tier-card" style="border-color:rgba(251,191,36,0.40);">
        <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:6px;">
          <span class="badge badge-baseline">Priority 4</span>
          <span class="mono" style="color:var(--amber);font-weight:700;">+5 pts</span>
        </div>
        <h3 style="margin:0 0 4px;font-size:0.96rem;">Custom User Experiments</h3>
        <p class="muted" style="margin:0;font-size:0.82rem;">On-demand experiments created here (<code>custom-*</code>). Publishes immediately on 1 GPU run, +5 pts.</p>
      </div>
    </section>

    <script>
      (function () {
        const API_URL = ${JSON.stringify(apiUrl)};
        const CURATED_DRUGS = ${JSON.stringify(curatedClientMap).replace(/</g, "\\u003c")};
        const GENE_ALIASES = ${JSON.stringify(GENE_ALIAS_MAP).replace(/</g, "\\u003c")};
        const CONTEXTS = ${JSON.stringify(CELLGEMMA_CONTEXTS).replace(/</g, "\\u003c")};
        const CONTEXT_MAP = Object.fromEntries(CONTEXTS.map(c => [c.value, c]));

        let currentMode = "single_drug";
        let comboToggle = 0;
        let hgncList = [];
        let hgncSet = null;
        let hgncLoading = false;
        const comboSmiles = { a: "", b: "" };

        function el(id) { return document.getElementById(id); }
        function esc(s) {
          return String(s == null ? "" : s)
            .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
        }

        function updateContextBanner() {
          const val = el("run-context").value;
          const ctx = CONTEXT_MAP[val];
          const banner = el("onboarding-context-banner");
          const submitBtn = el("btn-create-custom");
          if (!ctx || ctx.active) {
            banner.style.display = "none";
            banner.innerHTML = "";
            submitBtn.disabled = false;
            submitBtn.style.opacity = "1";
            return;
          }
          const fbUrl = "/feedback?category=dataset&context=" + encodeURIComponent(ctx.dataset);
          banner.style.display = "block";
          banner.innerHTML =
            '<div class="card" style="background:rgba(56,189,248,0.08);border-color:rgba(56,189,248,0.45);padding:12px 14px;">' +
              '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">' +
                '<div>' +
                  '<span class="badge badge-wetlab" style="margin-bottom:4px;">Official Decoder Ready · Baseline Control Onboarding</span>' +
                  '<div style="font-weight:600;font-size:0.92rem;">' + esc(ctx.label) + ' — ' + esc(ctx.subtitle) + '</div>' +
                  '<div class="muted" style="font-size:0.82rem;margin-top:3px;">Its ~22 KB expression decoder is already included in <code>google/cellgemma-e4b</code> and only needs its public baseline control vector onboarded. Select <strong>A549 [tahoe]</strong> or <strong>K562 [k562]</strong> to queue a live run now, or upvote this context:</div>' +
                '</div>' +
                '<a class="btn btn-sm btn-primary" href="' + fbUrl + '">Upvote / Request Priority &rarr;</a>' +
              '</div>' +
            '</div>';
          submitBtn.disabled = true;
          submitBtn.style.opacity = "0.55";
        }

        el("run-context").addEventListener("change", updateContextBanner);
        document.querySelectorAll(".ctx-pill").forEach(btn => {
          btn.addEventListener("click", () => {
            el("run-context").value = btn.getAttribute("data-ctx-value");
            updateContextBanner();
          });
        });
        updateContextBanner();

        async function verifyDrugInput(inputId, badgeId, smilesTarget) {
          const inp = el(inputId);
          const badge = el(badgeId);
          const raw = (inp.value || "").trim();
          if (!raw) {
            badge.innerHTML = "";
            if (smilesTarget === "single") el("sd-smiles").value = "";
            else if (smilesTarget === "a") { comboSmiles.a = ""; el("dc-smiles").value = ""; }
            else if (smilesTarget === "b") { comboSmiles.b = ""; el("dc-smiles").value = ""; }
            return false;
          }
          const curated = CURATED_DRUGS[raw.toLowerCase()];
          if (curated) {
            inp.value = curated.name;
            badge.innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified Compound &middot; SMILES locked (' + esc(curated.formula) + ')</span>';
            if (smilesTarget === "single") el("sd-smiles").value = curated.smiles;
            else {
              comboSmiles[smilesTarget] = curated.smiles;
              el("dc-smiles").value = [comboSmiles.a, comboSmiles.b].filter(Boolean).join(" | ");
            }
            return true;
          }
          badge.innerHTML = '<span class="verify-pill verify-wait">Checking NIH PubChem...</span>';
          try {
            const resp = await fetch("/api/info/drug/" + encodeURIComponent(raw));
            const info = await resp.json();
            if (resp.ok && info.verified && info.canonical_smiles) {
              if (info.canonical_name) inp.value = info.canonical_name;
              const meta = info.molecular_formula ? " (" + info.molecular_formula + ")" : "";
              badge.innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified Compound &middot; SMILES locked' + esc(meta) + '</span>';
              if (smilesTarget === "single") el("sd-smiles").value = info.canonical_smiles;
              else {
                comboSmiles[smilesTarget] = info.canonical_smiles;
                el("dc-smiles").value = [comboSmiles.a, comboSmiles.b].filter(Boolean).join(" | ");
              }
              return true;
            }
          } catch (_) {
            // fall through to warning
          }
          badge.innerHTML = '<span class="verify-pill verify-err">&#10005; Unrecognized drug &lsquo;' + esc(raw) + '&rsquo; &mdash; check spelling or pick from verified FDA catalog</span>';
          if (smilesTarget === "single") el("sd-smiles").value = "";
          else {
            comboSmiles[smilesTarget] = "";
            el("dc-smiles").value = [comboSmiles.a, comboSmiles.b].filter(Boolean).join(" | ");
          }
          return false;
        }

        el("sd-drug").addEventListener("blur", () => verifyDrugInput("sd-drug", "sd-drug-badge", "single"));
        el("btn-verify-sd-drug").addEventListener("click", () => verifyDrugInput("sd-drug", "sd-drug-badge", "single"));
        el("dc-drug-a").addEventListener("blur", () => verifyDrugInput("dc-drug-a", "dc-drug-a-badge", "a"));
        el("btn-verify-dc-a").addEventListener("click", () => verifyDrugInput("dc-drug-a", "dc-drug-a-badge", "a"));
        el("dc-drug-b").addEventListener("blur", () => verifyDrugInput("dc-drug-b", "dc-drug-b-badge", "b"));
        el("btn-verify-dc-b").addEventListener("click", () => verifyDrugInput("dc-drug-b", "dc-drug-b-badge", "b"));

        async function ensureHgncLoaded() {
          if (hgncSet || hgncLoading) return;
          hgncLoading = true;
          try {
            const resp = await fetch("/assets/data/tahoe_genes.json");
            if (resp.ok) {
              const arr = await resp.json();
              if (Array.isArray(arr)) {
                hgncList = arr.map(g => String(g).toUpperCase());
                hgncSet = new Set(hgncList);
              }
            }
          } catch (_) {
            // fallback to server-side /api/info/gene
          } finally {
            hgncLoading = false;
          }
        }

        function updateGeneDatalist(prefixRaw) {
          const dl = el("hgnc-gene-datalist");
          if (!dl || !hgncList.length) return;
          const q = (prefixRaw || "").trim().toUpperCase();
          const matches = [];
          if (!q) {
            ["MYC", "TP53", "KRAS", "CD274", "EGFR", "BCL2", "PARP1", "PTPN11", "ERBB2", "PDCD1"].forEach(g => matches.push(g));
          } else {
            for (let i = 0; i < hgncList.length && matches.length < 35; i++) {
              if (hgncList[i].startsWith(q)) matches.push(hgncList[i]);
            }
            if (matches.length < 20 && q.length >= 2) {
              for (let i = 0; i < hgncList.length && matches.length < 35; i++) {
                if (!hgncList[i].startsWith(q) && hgncList[i].includes(q)) matches.push(hgncList[i]);
              }
            }
          }
          dl.innerHTML = matches.map(g => '<option value="' + esc(g) + '"></option>').join("");
        }

        async function verifyGeneInput(inputId, badgeId) {
          const inp = el(inputId);
          const badge = el(badgeId);
          const raw = (inp.value || "").trim().toUpperCase();
          if (!raw) {
            badge.innerHTML = "";
            return false;
          }
          if (GENE_ALIASES[raw]) {
            const canon = GENE_ALIASES[raw];
            inp.value = canon;
            badge.innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified HGNC Gene (' + esc(raw) + ' &rarr; ' + esc(canon) + ')</span>';
            return true;
          }
          await ensureHgncLoaded();
          if (hgncSet && hgncSet.has(raw)) {
            inp.value = raw;
            badge.innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified HGNC Gene</span>';
            return true;
          }
          badge.innerHTML = '<span class="verify-pill verify-wait">Checking MyGene.info...</span>';
          try {
            const resp = await fetch("/api/info/gene/" + encodeURIComponent(raw));
            const info = await resp.json();
            if (resp.ok && info.verified && info.symbol) {
              const resolvedNote = info.symbol !== raw ? " (" + raw + " &rarr; " + info.symbol + ")" : "";
              inp.value = info.symbol;
              badge.innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified HGNC Gene' + resolvedNote + '</span>';
              return true;
            }
          } catch (_) {
            // fall through
          }
          badge.innerHTML = '<span class="verify-pill verify-err">&#10005; Unrecognized HGNC gene &lsquo;' + esc(raw) + '&rsquo; &mdash; check spelling</span>';
          return false;
        }

        ["sc-gene", "gc-gene-a", "gc-gene-b"].forEach(id => {
          const inp = el(id);
          const badgeId = id + "-badge";
          inp.addEventListener("focus", () => { ensureHgncLoaded().then(() => updateGeneDatalist(inp.value)); });
          inp.addEventListener("input", () => {
            updateGeneDatalist(inp.value);
            const raw = inp.value.trim().toUpperCase();
            if (hgncSet && hgncSet.has(raw)) {
              el(badgeId).innerHTML = '<span class="verify-pill verify-ok">&#10003; Verified HGNC Gene</span>';
            }
          });
          inp.addEventListener("blur", () => verifyGeneInput(id, badgeId));
        });

        function setMode(mode) {
          currentMode = mode;
          el("run-mode").value = mode;
          document.querySelectorAll(".mode-tab").forEach(btn => {
            btn.classList.toggle("active", btn.getAttribute("data-mode") === mode);
          });
          ["single_drug", "drug_combo", "single_crispr", "dual_crispr"].forEach(m => {
            el("fields-" + m).style.display = m === mode ? "grid" : "none";
          });
          const isDrug = mode === "single_drug" || mode === "drug_combo";
          el("drug-presets-wrap").style.display = isDrug ? "block" : "none";
          el("gene-presets-wrap").style.display = isDrug ? "none" : "block";
          if (!isDrug) ensureHgncLoaded();
        }

        document.querySelectorAll(".mode-tab").forEach(btn => {
          btn.addEventListener("click", () => setMode(btn.getAttribute("data-mode")));
        });

        document.querySelectorAll("[data-preset-drug]").forEach(btn => {
          btn.addEventListener("click", () => {
            const name = btn.getAttribute("data-preset-drug");
            if (currentMode === "single_drug") {
              el("sd-drug").value = name;
              verifyDrugInput("sd-drug", "sd-drug-badge", "single");
            } else if (currentMode === "drug_combo") {
              if (!el("dc-drug-a").value.trim() || comboToggle % 2 === 0) {
                el("dc-drug-a").value = name;
                comboToggle = 1;
                verifyDrugInput("dc-drug-a", "dc-drug-a-badge", "a");
              } else {
                el("dc-drug-b").value = name;
                comboToggle = 0;
                verifyDrugInput("dc-drug-b", "dc-drug-b-badge", "b");
              }
            }
          });
        });

        document.querySelectorAll("[data-preset-gene]").forEach(btn => {
          btn.addEventListener("click", () => {
            const sym = btn.getAttribute("data-preset-gene");
            if (currentMode === "single_crispr") {
              el("sc-gene").value = sym;
              verifyGeneInput("sc-gene", "sc-gene-badge");
            } else if (currentMode === "dual_crispr") {
              if (!el("gc-gene-a").value.trim() || comboToggle % 2 === 0) {
                el("gc-gene-a").value = sym;
                comboToggle = 1;
                verifyGeneInput("gc-gene-a", "gc-gene-a-badge");
              } else {
                el("gc-gene-b").value = sym;
                comboToggle = 0;
                verifyGeneInput("gc-gene-b", "gc-gene-b-badge");
              }
            }
          });
        });

        function buildTaskAgentPrompt(task, handle) {
          const h = handle || "<YOUR_HANDLE>";
          return [
            "Run this specific VirtualCellAtHome experiment on my local 16+ GB bf16 GPU:",
            "- API URL: " + API_URL,
            "- Task ID: " + task.task_id,
            "- Perturbation: " + task.label + " (" + task.perturbation_type + ")",
            "- Cell Context: " + task.cell_context + " [" + task.dataset + "]",
            "- Volunteer Handle: " + h,
            "",
            "Steps:",
            "1. Lease task " + task.task_id + " via POST " + API_URL + "/api/lease (or run: python client/virtualcell_worker.py --api-url " + API_URL + " --handle " + h + " --task-id " + task.task_id + ").",
            "2. Run google/cellgemma-e4b locally with bf16, sdpa, temperature=0.7, do_sample=True, max_new_tokens=8192 (use Batch=4/8 + lossless sign-token speculation in client/virtualcell_worker.py; if custom, call past.activate_past_recording() after prefill so past.crop() works on Gemma 4's sliding-window cache).",
            "3. Upload the compact ~8 KB signed-int16 gzip Stage-1 receipt (stage1_int16_gz_b64) to POST " + API_URL + "/api/submit.",
            "4. Every valid single GPU submission publishes immediately live to /atlas. Report the live link (" + API_URL + "/atlas?task=" + task.task_id + ") and points awarded (+" + (task.reward_points || 5) + " pts)."
          ].join("\\n");
        }

        function attachCopy(btnId, text) {
          const btn = el(btnId);
          if (!btn) return;
          btn.addEventListener("click", async () => {
            try {
              await navigator.clipboard.writeText(text);
              const orig = btn.textContent;
              btn.textContent = "Copied!";
              setTimeout(() => { btn.textContent = orig; }, 1800);
            } catch (_) {
              window.prompt("Copy text:", text);
            }
          });
        }

        el("custom-task-form").addEventListener("submit", async (ev) => {
          ev.preventDefault();
          const st = el("run-status");
          const box = el("run-result-box");
          st.style.color = "var(--muted)";
          st.textContent = "Checking 10 wet-lab datasets and In Silico Atlas...";
          box.style.display = "none";

          const [dataset, cellContext] = el("run-context").value.split("|");
          const handle = (el("run-handle").value || "").trim();
          const execTier = el("run-exec-tier") ? el("run-exec-tier").value : "full";
          const payload = {
            dataset,
            cell_context: cellContext,
            mode: currentMode,
            execution_tier: currentMode === "single_drug" ? execTier : "full",
            drug: el("sd-drug").value.trim(),
            dose: el("sd-dose").value.trim(),
            smiles: currentMode === "drug_combo" ? el("dc-smiles").value.trim() : el("sd-smiles").value.trim(),
            drug_a: el("dc-drug-a").value.trim(),
            dose_a: el("dc-dose-a").value.trim(),
            drug_b: el("dc-drug-b").value.trim(),
            dose_b: el("dc-dose-b").value.trim(),
            gene: el("sc-gene").value.trim(),
            gene_a: el("gc-gene-a").value.trim(),
            gene_b: el("gc-gene-b").value.trim(),
            modality: currentMode === "dual_crispr" ? el("gc-modality").value : el("sc-modality").value,
          };

          try {
            const resp = await fetch("/api/custom-task", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify(payload),
            });
            const data = await resp.json();

            if (resp.status === 409) {
              st.style.color = "var(--amber)";
              st.textContent = "Exact condition already measured in wet-lab ground truth — zero GPU cycles wasted!";
              const ex = data.exclusion || {};
              const wetlabBtn = data.wetlab_url
                ? '<div style="margin-top:10px;"><a class="btn btn-sm btn-primary" href="' + esc(data.wetlab_url) + '">Inspect Measured Wet-Lab Profile &rarr;</a></div>'
                : "";
              box.style.display = "block";
              box.innerHTML =
                '<div class="card" style="border-color:rgba(251,191,36,0.55);background:rgba(251,191,36,0.08);">' +
                  '<span class="badge badge-baseline" style="margin-bottom:8px;">Exact Wet-Lab Match (HTTP 409)</span>' +
                  '<h3 style="margin:0 0 6px;">Already Measured in Wet-Lab Reference Dataset</h3>' +
                  '<p style="margin:0 0 8px;color:#fde68a;font-size:0.90rem;">' + esc(data.error) + '</p>' +
                  '<div class="mono muted" style="font-size:0.80rem;">Dataset: <strong>' + esc(ex.dataset || "") + '</strong> · Cell: <strong>' + esc(ex.cell_context || "") + '</strong> · Key: <strong>' + esc(ex.perturbation_key || "") + '</strong> · Cells: ' + esc(ex.wet_lab_n_cells || 0) + '</div>' +
                  '<div style="font-size:0.84rem;margin-top:6px;color:#cbd5e1;">Source: ' + esc(ex.source_paper || "10-dataset wet-lab exclusion index") + '</div>' +
                  wetlabBtn +
                '</div>';
              return;
            }

            if (!resp.ok) {
              st.style.color = "var(--rose)";
              st.textContent = data.error || "Invalid experiment specification";
              return;
            }

            if (data.already_published || data.already_consensus) {
              st.style.color = "var(--emerald)";
              st.textContent = "Already published in the In Silico Atlas!";
              box.style.display = "block";
              box.innerHTML =
                '<div class="card" style="border-color:rgba(52,211,153,0.55);background:rgba(16,185,129,0.09);">' +
                  '<span class="badge badge-consensus" style="margin-bottom:8px;">Already Published — Zero GPU Power Needed</span>' +
                  '<h3 style="margin:0 0 6px;">' + esc(data.label) + '</h3>' +
                  '<p style="margin:0 0 12px;color:#cbd5e1;font-size:0.90rem;">This exact perturbation is already live in the In Silico Atlas. Open it directly in the Atlas Explorer:</p>' +
                  '<a class="btn btn-primary" href="' + esc(data.atlas_url) + '">Open in Atlas Explorer &rarr;</a>' +
                '</div>';
              return;
            }

            if (data.execution_tier === "logit_screen_v1" && !data.already_published) {
              st.style.color = "var(--emerald)";
              st.textContent = "Speedrun request queued (" + data.block_id + ") — tracking real state live...";
              box.style.display = "block";
              box.innerHTML =
                '<div class="card" style="border-color:rgba(52,211,153,0.55);background:rgba(16,185,129,0.08);">' +
                  '<span class="badge badge-consensus" id="speedrun-req-state" style="margin-bottom:8px;">STATUS: QUEUED</span>' +
                  '<h3 style="margin:0 0 6px;">' + esc(data.label || data.block_id) + '</h3>' +
                  '<div class="mono muted" style="font-size:0.80rem;margin-bottom:10px;">Request ID: <strong>' + esc(data.block_id) + '</strong> &middot; Baseline: <strong>' + esc(data.baseline_id || "") + '</strong> &middot; Key: <code>' + esc(data.exp_key || "") + '</code></div>' +
                  '<div id="speedrun-req-links" style="display:flex;gap:8px;flex-wrap:wrap;">' +
                    '<a class="btn btn-sm" href="' + esc(data.status_url) + '" target="_blank" rel="noopener">Live Request JSON &#8599;</a>' +
                    '<a class="btn btn-sm" href="/map">Watch on Live /map &rarr;</a>' +
                  '</div>' +
                '</div>';
              const pollUrl = data.status_url;
              const pollTimer = setInterval(async () => {
                try {
                  const pr = await fetch(pollUrl);
                  if (!pr.ok) return;
                  const pd = await pr.json();
                  const b = pd.block || {};
                  const badgeEl = el("speedrun-req-state");
                  if (badgeEl) badgeEl.textContent = "STATUS: " + String(b.status || "queued").toUpperCase();
                  if (b.status === "done" || (pd.receipts && pd.receipts.length > 0)) {
                    clearInterval(pollTimer);
                    const recUrl = (pd.receipts && pd.receipts[0] && pd.receipts[0].receipt_url) || data.receipt_url;
                    const linksEl = el("speedrun-req-links");
                    if (linksEl) {
                      linksEl.innerHTML =
                        '<a class="btn btn-sm btn-primary" href="' + esc(recUrl) + '">Open Published Fast Receipt &rarr;</a>' +
                        '<a class="btn btn-sm" href="' + esc(data.api_receipt_url) + '" target="_blank" rel="noopener">Receipt JSON &#8599;</a>' +
                        '<a class="btn btn-sm" href="/map">View on /map &rarr;</a>';
                    }
                    st.textContent = "Speedrun completed! Public receipt ready.";
                  }
                } catch (_) {}
              }, 4000);
              return;
            }

            const safeHandle = handle || "your-handle";
            const cliCmd = "python client/virtualcell_worker.py --api-url " + API_URL + " --handle " + safeHandle + " --task-id " + data.task_id;
            const tailoredPrompt = buildTaskAgentPrompt(data, handle);

            st.style.color = "var(--emerald)";
            st.textContent = data.created
              ? "Task queued (" + data.task_id + ") — ready to run!"
              : "Matching task already queued (" + data.task_id + ") — ready to run!";

            const notice = data.wetlab_notice && data.wetlab_notice.tier === "related_catalog" ? data.wetlab_notice : null;
            const relatedNoticeHtml = notice
              ? '<div class="card" style="border-color:rgba(251,191,36,0.52);background:rgba(251,191,36,0.08);margin-bottom:14px;padding:12px 14px;">' +
                  '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">' +
                    '<div>' +
                      '<span class="badge badge-baseline" style="margin-bottom:4px;">Related Catalog Mention &middot; Unmeasured Dose/Context Allowed</span>' +
                      '<div style="font-size:0.86rem;color:#fde68a;">' + esc(notice.message) + '</div>' +
                    '</div>' +
                    '<a class="btn btn-sm" style="border-color:rgba(251,191,36,0.55);color:var(--amber);" href="' + esc(notice.coverage_url || "/coverage") + '">Check /coverage &rarr;</a>' +
                  '</div>' +
                '</div>'
              : "";

            box.style.display = "block";
            box.innerHTML =
              relatedNoticeHtml +
              '<div class="card" style="border-color:rgba(52,211,153,0.50);margin-bottom:14px;">' +
                '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:10px;">' +
                  '<div>' +
                    '<span class="badge badge-consensus">' + (data.created ? "New Custom Task Queued" : "Existing Queued Task") + '</span> ' +
                    '<span class="badge badge-baseline">+' + esc(data.reward_points || 5) + ' pts on publish</span>' +
                  '</div>' +
                  '<span class="mono muted" style="font-size:0.80rem;">task_id: <strong>' + esc(data.task_id) + '</strong></span>' +
                '</div>' +
                '<h3 style="margin:0 0 4px;">' + esc(data.label) + '</h3>' +
                '<div class="mono muted" style="font-size:0.80rem;margin-bottom:14px;">' + esc(data.dataset) + ' / ' + esc(data.cell_context) + ' · ' + esc(data.perturbation_type) + ' · status: ' + esc(data.status) + '</div>' +
                '<div class="grid grid-2">' +
                  '<div class="card" style="background:rgba(4,8,18,0.82);border-color:rgba(52,211,153,0.35);">' +
                    '<div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:8px;">' +
                      '<strong style="font-size:0.94rem;">Option A: AI Agent Prompt</strong>' +
                      '<button type="button" class="btn btn-sm btn-primary" id="btn-copy-task-prompt">Copy Prompt for My AI Agent</button>' +
                    '</div>' +
                    '<pre class="code-block" style="white-space:pre-wrap;font-size:0.75rem;margin:0;">' + esc(tailoredPrompt) + '</pre>' +
                  '</div>' +
                  '<div class="card" style="background:rgba(4,8,18,0.82);border-color:rgba(56,189,248,0.35);">' +
                    '<div style="display:flex;justify-content:space-between;align-items:center;gap:8px;margin-bottom:8px;">' +
                      '<strong style="font-size:0.94rem;">Option B: 1-Line GPU Command</strong>' +
                      '<button type="button" class="btn btn-sm" id="btn-copy-task-cli" style="border-color:rgba(56,189,248,0.55);color:var(--cyan);">Copy 1-Line GPU Command</button>' +
                    '</div>' +
                    '<pre class="code-block" style="white-space:pre-wrap;font-size:0.78rem;margin:0 0 10px;">' + esc(cliCmd) + '</pre>' +
                    '<div class="muted" style="font-size:0.78rem;">Publishes immediately live to the In Silico Atlas as soon as your GPU submits the ~8 KB Stage-1 receipt.</div>' +
                  '</div>' +
                '</div>' +
              '</div>';

            attachCopy("btn-copy-task-prompt", tailoredPrompt);
            attachCopy("btn-copy-task-cli", cliCmd);
          } catch (err) {
            st.style.color = "var(--rose)";
            st.textContent = "Network error: " + String(err);
          }
        });

        // Support prefilling from /coverage ("Open in /run" or zero-match Gap Lookup Helper)
        const urlParams = new URLSearchParams(location.search);
        const qMode = urlParams.get("mode");
        const qDataset = urlParams.get("dataset");
        const qCell = urlParams.get("cell");
        const qPrefill = (urlParams.get("prefill") || urlParams.get("q") || "").trim();
        const qDrugB = (urlParams.get("drug_b") || "").trim();
        const qGeneB = (urlParams.get("gene_b") || "").trim();

        if (qDataset) {
          const matchCtx = CONTEXTS.find(
            c => c.dataset.toLowerCase() === qDataset.toLowerCase() && (!qCell || c.cell_context.toLowerCase() === qCell.toLowerCase())
          ) || CONTEXTS.find(c => c.dataset.toLowerCase() === qDataset.toLowerCase());
          if (matchCtx) {
            el("run-context").value = matchCtx.value;
            updateContextBanner();
          }
        }

        if (qMode && ["single_drug", "drug_combo", "single_crispr", "dual_crispr"].includes(qMode)) {
          setMode(qMode);
        } else if (qPrefill) {
          // Heuristic: uppercase short gene symbol vs drug name
          const looksLikeGene = /^[A-Z0-9-]{2,12}$/.test(qPrefill) && (GENE_ALIASES[qPrefill] || !CURATED_DRUGS[qPrefill.toLowerCase()]);
          if (looksLikeGene && qPrefill === qPrefill.toUpperCase() && !/\s/.test(qPrefill)) {
            setMode("single_crispr");
          } else {
            setMode("single_drug");
          }
        }

        if (qPrefill) {
          if (currentMode === "single_drug") {
            el("sd-drug").value = qPrefill;
            verifyDrugInput("sd-drug", "sd-drug-badge", "single");
          } else if (currentMode === "drug_combo") {
            el("dc-drug-a").value = qPrefill;
            verifyDrugInput("dc-drug-a", "dc-drug-a-badge", "a");
            if (qDrugB) {
              el("dc-drug-b").value = qDrugB;
              verifyDrugInput("dc-drug-b", "dc-drug-b-badge", "b");
            }
          } else if (currentMode === "single_crispr") {
            el("sc-gene").value = qPrefill.toUpperCase();
            verifyGeneInput("sc-gene", "sc-gene-badge");
          } else if (currentMode === "dual_crispr") {
            el("gc-gene-a").value = qPrefill.toUpperCase();
            verifyGeneInput("gc-gene-a", "gc-gene-a-badge");
            if (qGeneB) {
              el("gc-gene-b").value = qGeneB.toUpperCase();
              verifyGeneInput("gc-gene-b", "gc-gene-b-badge");
            }
          }
        }
      })();
    </script>
  `;

  return renderPage({ title: "Run / Pick Task", activeNav: "run", openboundsUrl, bodyHtml });
}

export function renderFeedbackPage(openboundsUrl: string): string {
  const bodyHtml = `
    <div style="max-width:740px;margin:0 auto;">
      <span class="eyebrow" style="margin-bottom:8px;">COMMUNITY FEEDBACK &middot; @advancedsuperintelligence</span>
      <h1 style="font-family:var(--font-display);margin:0 0 6px;">Send Feedback</h1>
      <p class="muted" style="margin:0 0 18px;">
        Report a bug, request a feature or new wet-lab dataset/decoder, or flag a biological anomaly in a published in silico prediction.
      </p>

      <div class="card">
        <form id="feedback-form" class="grid" style="gap:14px;">
          <div class="grid grid-2">
            <div>
              <label for="fb-category">Category</label>
              <select id="fb-category" name="category" required>
                <option value="bug">Bug Report</option>
                <option value="feature">Feature Request</option>
                <option value="dataset">Dataset or Decoder Request</option>
                <option value="anomaly">Biological Anomaly</option>
              </select>
            </div>
            <div>
              <label for="fb-handle">Handle (optional, public — no PII)</label>
              <input id="fb-handle" name="handle" placeholder="anonymous" maxlength="39" />
            </div>
          </div>
          <div>
            <label for="fb-page">Page or Task URL (optional)</label>
            <input id="fb-page" name="page_url" placeholder="e.g. /atlas?task=tahoe-venetoclax-a549" maxlength="300" />
          </div>
          <div>
            <label for="fb-message">Message (10–2000 characters)</label>
            <textarea id="fb-message" name="message" rows="5" minlength="10" maxlength="2000" placeholder="Describe the issue, request, or biological observation clearly..." required></textarea>
          </div>
          <div style="display:flex;align-items:center;gap:12px;flex-wrap:wrap;">
            <button type="submit" class="btn btn-primary" id="fb-submit">Submit Feedback</button>
            <span id="fb-status" class="mono" style="font-size:0.84rem;"></span>
          </div>
        </form>
      </div>
    </div>

    <script>
      (function () {
        const params = new URLSearchParams(location.search);
        const qCat = params.get("category");
        const qCtx = params.get("context");
        if (qCat && ["bug", "feature", "dataset", "anomaly"].includes(qCat)) {
          const catEl = document.getElementById("fb-category");
          if (catEl) catEl.value = qCat;
        }
        if (qCtx) {
          const msgEl = document.getElementById("fb-message");
          if (msgEl && !msgEl.value) {
            msgEl.value = "Priority request: Please onboard the public baseline control vector for CellGemma decoder [" + qCtx + "].";
          }
        }
        const refInput = document.getElementById("fb-page");
        if (refInput && document.referrer && document.referrer.startsWith(location.origin)) {
          refInput.value = document.referrer.slice(location.origin.length) || "/";
        }
        document.getElementById("feedback-form").addEventListener("submit", async (ev) => {
          ev.preventDefault();
          const st = document.getElementById("fb-status");
          st.style.color = "var(--muted)";
          st.textContent = "Submitting feedback...";
          const fd = new FormData(ev.target);
          try {
            const resp = await fetch("/api/feedback", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({
                category: fd.get("category"),
                handle: fd.get("handle"),
                page_url: fd.get("page_url"),
                message: fd.get("message"),
              }),
            });
            const data = await resp.json();
            if (resp.ok) {
              st.style.color = "var(--emerald)";
              st.textContent = "Thank you! Feedback #" + data.id + " recorded.";
              ev.target.reset();
            } else {
              st.style.color = "var(--rose)";
              st.textContent = data.error || "Could not submit feedback";
            }
          } catch (err) {
            st.style.color = "var(--rose)";
            st.textContent = "Network error: " + String(err);
          }
        });
      })();
    </script>
  `;

  return renderPage({ title: "Feedback", activeNav: "feedback", openboundsUrl, bodyHtml });
}

function normalizeDoiUrl(doiOrUrl: string | null | undefined, fallbackUrl: string): string {
  if (!doiOrUrl) return fallbackUrl;
  const trimmed = doiOrUrl.trim();
  if (!trimmed) return fallbackUrl;
  if (/^https?:\/\//i.test(trimmed)) return trimmed;
  return `https://doi.org/${trimmed}`;
}

function inferModalityFromTask(dataset: string, perturbationType: string, jsonStr: string): CoverageModality {
  const ds = dataset.toLowerCase();
  if (ds === "tisch") return "Clinical";
  if (ds === "parse" || ds === "dong") return "Cytokine";
  let obj: Record<string, unknown> = {};
  try {
    obj = JSON.parse(jsonStr) as Record<string, unknown>;
  } catch {
    // ignore
  }
  const hasTargets = Array.isArray(obj.targets) && obj.targets.length > 0;
  const hasDrugs = Array.isArray(obj.drugs) && obj.drugs.length > 1;
  if (hasTargets) {
    return (obj.targets as unknown[]).length > 1 || perturbationType === "combo" ? "Dual-CRISPR" : "CRISPR";
  }
  if (hasDrugs || ds === "emeraldbay") return "Drug Combo";
  if (perturbationType === "crispr") return "CRISPR";
  if (perturbationType === "combo") {
    const label = String(obj.label ?? "");
    if (/crispr/i.test(label)) return "Dual-CRISPR";
    return "Drug Combo";
  }
  return "Drug";
}

function inferModalityFromExclusion(row: ExclusionRow): CoverageModality {
  const ds = row.dataset.toLowerCase();
  if (ds === "tisch") return "Clinical";
  if (ds === "parse" || ds === "dong") return "Cytokine";
  if (ds === "norman") return "Dual-CRISPR";
  if (ds === "emeraldbay") return "Drug Combo";
  if (row.perturbation_type === "crispr") return "CRISPR";
  if (row.perturbation_type === "combo") {
    return row.perturbation_key.includes("+") && /^[A-Z0-9+-]+$/.test(row.perturbation_key)
      ? "Dual-CRISPR"
      : "Drug Combo";
  }
  return "Drug";
}

function extractGeneTargets(jsonStr: string | undefined, perturbationType?: string): string[] {
  if (!jsonStr) return [];
  try {
    const obj = JSON.parse(jsonStr) as Record<string, unknown>;
    const genes: string[] = [];
    if (Array.isArray(obj.targets)) {
      for (const g of obj.targets) {
        if (typeof g === "string" && g.trim()) genes.push(g.trim().toUpperCase());
      }
    }
    if (typeof obj.gene === "string" && obj.gene.trim()) {
      genes.push(obj.gene.trim().toUpperCase());
    }
    if (genes.length === 0 && perturbationType === "crispr" && typeof obj.label === "string") {
      const cleaned = obj.label.replace(/\([^)]*\)/g, "").replace(/crispr[ia]?/gi, "").trim();
      if (cleaned) genes.push(cleaned.toUpperCase());
    }
    return Array.from(new Set(genes));
  } catch {
    return [];
  }
}

function formatExclusionLabel(row: ExclusionRow): { label: string; drugs: string[]; genes: string[] } {
  const key = row.perturbation_key.trim();
  if (row.perturbation_type === "crispr" || (row.perturbation_type === "combo" && /^[A-Z0-9+_-]+$/.test(key) && !key.includes("|"))) {
    const genes = key.split("+").map((g) => g.trim().toUpperCase()).filter(Boolean);
    return {
      label: genes.length > 1 ? `${genes.join(" + ")} (Dual-CRISPR)` : genes[0] || key,
      drugs: [],
      genes,
    };
  }
  if (key.includes("|")) {
    const [rawName, dose] = key.split("|").map((s) => s.trim());
    const prettyName = rawName ? rawName.charAt(0).toUpperCase() + rawName.slice(1) : key;
    const isBaseline = rawName.toLowerCase() === "baseline";
    return {
      label: dose ? `${prettyName} (${dose})` : prettyName,
      drugs: isBaseline ? [] : [prettyName],
      genes: [],
    };
  }
  return { label: key, drugs: [], genes: [] };
}

function derivePriorityTier(task: TaskRow): string {
  if (task.id.startsWith("custom-")) return "Priority 4 · Custom (+5 pts)";
  if (task.campaign_id === "fda-repurposing-tahoe") return "Priority 1 · FDA Repurposing (+25 pts)";
  if (task.campaign_id === "open-biologist-bounties" || task.perturbation_type === "bounty") {
    return "Priority 2 · Biologist Bounty (+25 pts)";
  }
  if (task.campaign_id === "dual-crispr-k562" || task.perturbation_type === "combo") {
    return "Priority 3 · Combinatorial (+25 pts)";
  }
  return "Priority 1 · Frontier Queue (+25 pts)";
}

function buildRunPrefillUrl(task: TaskRow, drugs: string[], genes: string[]): string {
  const params = new URLSearchParams();
  params.set("dataset", task.dataset);
  params.set("cell", task.cell_context);
  params.set("task", task.id);
  if (genes.length > 1) {
    params.set("mode", "dual_crispr");
    params.set("prefill", genes[0]);
    params.set("gene_b", genes[1]);
  } else if (genes.length === 1) {
    params.set("mode", "single_crispr");
    params.set("prefill", genes[0]);
  } else if (drugs.length > 1) {
    params.set("mode", "drug_combo");
    params.set("prefill", drugs[0]);
    params.set("drug_b", drugs[1]);
  } else if (drugs.length === 1) {
    params.set("mode", "single_drug");
    params.set("prefill", drugs[0]);
  } else {
    params.set("prefill", perturbationLabel(task.perturbation_json, task.id));
  }
  return `/run?${params.toString()}`;
}

export function buildCoverageCatalog(
  exclusionRows: ExclusionRow[],
  publishedTasks: TaskRow[],
  queuedTasks: TaskRow[]
): CoverageCatalog {
  const datasetMap = new Map<string, WetLabDatasetRef>();
  for (const ds of WET_LAB_DATASETS) {
    datasetMap.set(ds.id.toLowerCase(), ds);
  }

  const normalizeDatasetBucket = (ds: string): string => {
    const low = ds.toLowerCase();
    if (low === "k562" || low === "rpe1" || low === "hepg2" || low === "jurkat") return "replogle/nadig";
    return low;
  };

  const counts = new Map<string, { wetlab: number; published: number; queued: number }>();
  for (const ds of WET_LAB_DATASETS) {
    counts.set(ds.id.toLowerCase(), { wetlab: 0, published: 0, queued: 0 });
  }
  const inc = (ds: string, field: "wetlab" | "published" | "queued") => {
    const bucket = normalizeDatasetBucket(ds);
    const c = counts.get(bucket);
    if (c) c[field]++;
  };

  const entries: CoverageEntry[] = [];

  // 1. Published VirtualCellAtHome In Silico Predictions
  for (const t of publishedTasks) {
    const label = perturbationLabel(t.perturbation_json, t.id);
    const drugs = extractDrugNames(t.perturbation_json, t.perturbation_type);
    const genes = extractGeneTargets(t.perturbation_json, t.perturbation_type);
    const modality = inferModalityFromTask(t.dataset, t.perturbation_type, t.perturbation_json);
    const atlasUrl = `/atlas?task=${encodeURIComponent(t.id)}`;
    inc(t.dataset, "published");
    entries.push({
      id: t.id,
      status: "published",
      status_label: "VirtualCellAtHome In Silico",
      label,
      dataset: t.dataset,
      cell_context: t.cell_context,
      modality,
      perturbation_type: t.perturbation_type,
      drugs,
      genes,
      campaign_id: t.campaign_id,
      provenance: `VirtualCellAtHome In Silico Atlas (${t.campaign_id})`,
      provenance_url: atlasUrl,
      action_url: atlasUrl,
      consensus_at: t.consensus_at,
    });
  }

  // 2. Queued Unmapped Gaps
  for (const t of queuedTasks) {
    const label = perturbationLabel(t.perturbation_json, t.id);
    const drugs = extractDrugNames(t.perturbation_json, t.perturbation_type);
    const genes = extractGeneTargets(t.perturbation_json, t.perturbation_type);
    const modality = inferModalityFromTask(t.dataset, t.perturbation_type, t.perturbation_json);
    const tier = derivePriorityTier(t);
    const runUrl = buildRunPrefillUrl(t, drugs, genes);
    inc(t.dataset, "queued");
    entries.push({
      id: t.id,
      status: "queued",
      status_label: "Unmapped Gap (Queued)",
      label,
      dataset: t.dataset,
      cell_context: t.cell_context,
      modality,
      perturbation_type: t.perturbation_type,
      drugs,
      genes,
      campaign_id: t.campaign_id,
      priority_tier: tier,
      provenance: `${tier} · ${t.campaign_id}`,
      provenance_url: runUrl,
      action_url: runUrl,
    });
  }

  // 3. Published Wet-Lab Literature Measured Entries (exclusion_index)
  exclusionRows.forEach((row, idx) => {
    const dsRef = datasetMap.get(row.dataset.toLowerCase());
    const parsed = formatExclusionLabel(row);
    const provenanceUrl = normalizeDoiUrl(row.source_doi, dsRef?.url ?? "https://huggingface.co/datasets");
    inc(row.dataset, "wetlab");
    entries.push({
      id: `wetlab-${idx + 1}-${row.dataset}-${row.perturbation_key}`.replace(/[^a-zA-Z0-9_-]/g, "_"),
      status: "wetlab",
      status_label: "Wet-Lab Ground Truth",
      label: parsed.label,
      dataset: row.dataset,
      cell_context: row.cell_context,
      modality: inferModalityFromExclusion(row),
      perturbation_type: row.perturbation_type,
      drugs: parsed.drugs,
      genes: parsed.genes,
      provenance: row.source_paper,
      provenance_url: provenanceUrl,
      action_url: provenanceUrl,
      wet_lab_n_cells: row.wet_lab_n_cells,
    });
  });

  const datasets: CoverageDatasetSummary[] = WET_LAB_DATASETS.map((ds) => {
    const c = counts.get(ds.id.toLowerCase()) ?? { wetlab: 0, published: 0, queued: 0 };
    return {
      ...ds,
      wetlab_entries: c.wetlab,
      published_predictions: c.published,
      queued_gaps: c.queued,
    };
  });

  return {
    epistemic_notice: "In Silico Research Prediction Only — Not Medical Advice",
    summary: {
      wetlab_datasets_count: WET_LAB_DATASETS.length,
      wetlab_measured_entries: exclusionRows.length,
      wetlab_catalog_perturbations: 2679,
      wetlab_viewable_a549_profiles: 35,
      summary_label: `${WET_LAB_DATASETS.length} Wet-Lab Datasets · 2,679+ Catalog Perturbations · 35 Viewable A549 Profiles`,
      published_predictions: publishedTasks.length,
      queued_gaps: queuedTasks.length,
      total_entries: entries.length,
    },
    datasets,
    entries,
  };
}

export function renderCoveragePage(catalog: CoverageCatalog, openboundsUrl: string): string {
  const datasetOptions = Array.from(
    new Set([
      ...WET_LAB_DATASETS.map((d) => d.id),
      ...catalog.entries.map((e) => e.dataset),
    ])
  )
    .map((ds) => `<option value="${escHtml(ds)}">${escHtml(ds)}</option>`)
    .join("");

  const datasetMatrixRows = catalog.datasets
    .map(
      (d) => `<tr>
        <td class="mono">
          <a href="${escHtml(d.url)}" target="_blank" rel="noopener"><strong>${escHtml(d.id)}</strong></a>
          <div class="muted" style="font-size:0.78rem;">${escHtml(d.name)}</div>
        </td>
        <td>
          <span class="badge badge-wetlab">${escHtml(d.modalityTag)}</span>
          <div class="muted" style="font-size:0.78rem;margin-top:4px;">${escHtml(d.assay)}</div>
        </td>
        <td style="font-size:0.84rem;color:#cbd5e1;">${escHtml(d.measured)}</td>
        <td class="mono" style="font-size:0.78rem;white-space:nowrap;">
          <span style="color:var(--cyan);" data-ds-wetlab="${escHtml(d.id.toLowerCase())}">${d.wetlab_entries} wet-lab</span> &middot;
          <span style="color:var(--emerald);">${d.published_predictions} atlas</span> &middot;
          <span style="color:var(--amber);">${d.queued_gaps} queued</span>
        </td>
        <td>
          <button type="button" class="btn btn-sm cov-ds-btn" data-ds="${escHtml(d.id)}">Filter &darr;</button>
        </td>
      </tr>`
    )
    .join("");

  const initialRowsHtml = catalog.entries
    .slice(0, 120)
    .map((e) => {
      const badgeCls =
        e.status === "wetlab"
          ? "badge-wetlab"
          : e.status === "published"
            ? "badge-consensus"
            : "badge-baseline";
      const drugHtml = e.drugs.length ? renderDrugPillsHtml(e.drugs) : "";
      const geneHtml = e.genes
        .map((g) => `<a class="gene-chip" href="/gene/${encodeURIComponent(g)}">${escHtml(g)}</a>`)
        .join(" ");
      const chips = [drugHtml, geneHtml].filter(Boolean).join(" ");
      const actionHtml =
        e.status === "published"
          ? `<a class="btn btn-sm btn-primary" href="${escHtml(e.action_url)}">Inspect Atlas &rarr;</a>`
          : e.status === "queued"
            ? `<a class="btn btn-sm" style="border-color:rgba(251,191,36,0.55);color:var(--amber);" href="${escHtml(e.action_url)}">Open in /run &rarr;</a>`
            : `<a class="btn btn-sm" href="${escHtml(e.action_url)}" target="_blank" rel="noopener">Paper / Dataset &#8599;</a>`;
      return `<tr>
        <td><span class="badge ${badgeCls}">${escHtml(e.status_label)}</span></td>
        <td>
          <strong>${escHtml(e.label)}</strong>
          ${chips ? `<div style="margin-top:4px;display:flex;gap:4px;flex-wrap:wrap;">${chips}</div>` : ""}
        </td>
        <td class="mono" style="font-size:0.80rem;">
          <div>${escHtml(e.cell_context)}</div>
          <span class="badge" style="margin-top:4px;font-size:0.70rem;">${escHtml(e.modality)}</span>
        </td>
        <td style="font-size:0.82rem;">
          <div class="mono" style="color:var(--cyan);">${escHtml(e.dataset)}</div>
          <div class="muted" style="font-size:0.78rem;">${escHtml(e.provenance)}</div>
        </td>
        <td style="white-space:nowrap;">${actionHtml}</td>
      </tr>`;
    })
    .join("");

  const bodyHtml = `
    <section class="hero" style="padding:26px 28px;">
      <span class="eyebrow">UNIFIED LITERATURE + IN SILICO COVERAGE &amp; GAP EXPLORER</span>
      <h1>What Science Measured vs. What Remains Unmapped</h1>
      <p class="lead">
        Search across all <strong>10 canonical public wet-lab perturbation datasets</strong> (2,679+ real measured perturbations across Tahoe-100M, Replogle-Nadig, SciPlex 3, Parse 10M &amp; Dong),
        every live <strong>VirtualCellAtHome in silico prediction</strong>, and our <strong>queued frontier gaps</strong> in one place.
        Never waste a volunteer GPU cycle recomputing a pair already measured in a wet lab.
      </p>
      <div class="btn-row">
        <a class="btn btn-primary" href="/run">Validate &amp; Queue a New Experiment &rarr;</a>
        <a class="btn" href="/atlas">Open Interactive Atlas &rarr;</a>
        <a class="btn" href="/api/coverage" target="_blank" rel="noopener">Raw JSON (GET /api/coverage)</a>
        <a class="btn" href="/guide">How Coverage &amp; Exclusion Work &rarr;</a>
      </div>
    </section>

    <div class="card" style="margin-bottom:14px;padding:10px 16px;border-color:rgba(56,189,248,0.32);background:rgba(14,165,233,0.06);display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
      <span class="mono" style="font-size:0.84rem;color:var(--text);">
        <strong style="color:var(--cyan);">${catalog.summary.wetlab_datasets_count}</strong> Wet-Lab Datasets &middot;
        <strong style="color:var(--cyan);" id="cov-strip-catalog-count">2,679+</strong> Catalog Perturbations &middot;
        <strong style="color:var(--cyan);" id="cov-strip-profile-count">${catalog.summary.wetlab_viewable_a549_profiles}</strong> Viewable A549 Profiles
      </span>
      <span class="muted" style="font-size:0.78rem;">Exact conditions return HTTP 409; related catalog mentions remain runnable for novel doses/contexts</span>
    </div>

    <section class="grid grid-4" style="margin-bottom:22px;">
      <div class="card">
        <div class="stat-label">Wet-Lab Datasets</div>
        <div class="stat-val" style="color:var(--cyan);">${catalog.summary.wetlab_datasets_count}</div>
        <div class="muted" style="font-size:0.78rem;">Canonical CellGemma training &amp; exclusion atlases</div>
      </div>
      <div class="card">
        <div class="stat-label">Catalog Perturbations &middot; Viewable A549 Profiles</div>
        <div class="stat-val" id="cov-stat-wetlab-count" style="color:var(--cyan);">2,679+</div>
        <div class="muted" id="cov-stat-wetlab-sub" style="font-size:0.78rem;">35 Viewable A549 Profiles &middot; ${catalog.summary.wetlab_measured_entries} D1 exact-condition index rows</div>
      </div>
      <div class="card">
        <div class="stat-label">Published In Silico Atlas</div>
        <div class="stat-val" style="color:var(--emerald);">${catalog.summary.published_predictions}</div>
        <div class="muted" style="font-size:0.78rem;">Live predictions in <code>/atlas</code></div>
      </div>
      <div class="card">
        <div class="stat-label">Queued Unmapped Gaps</div>
        <div class="stat-val" style="color:var(--amber);">${catalog.summary.queued_gaps}</div>
        <div class="muted" style="font-size:0.78rem;">Ready to lease or open in <code>/run</code></div>
      </div>
    </section>

    <div class="section-title">
      <span>Search &amp; Filter Unified Coverage Matrix</span>
      <span id="cov-result-count" class="mono muted" style="font-size:0.82rem;">Showing ${Math.min(120, catalog.entries.length)} of ${catalog.entries.length} entries</span>
    </div>

    <section class="card" style="margin-bottom:18px;">
      <div class="grid" style="grid-template-columns:minmax(220px,2fr) minmax(160px,1fr) minmax(160px,1fr);gap:12px;margin-bottom:12px;">
        <div>
          <label for="cov-search">Search Drug, Gene Symbol, Cell Line, MoA, or Dataset</label>
          <input id="cov-search" type="search" placeholder="e.g. Bortezomib, Abemaciclib, Venetoclax, TP53, MYC, A549, tahoe..." />
        </div>
        <div>
          <label for="cov-dataset">Dataset</label>
          <select id="cov-dataset">
            <option value="all">All Datasets</option>
            ${datasetOptions}
          </select>
        </div>
        <div>
          <label for="cov-modality">Modality</label>
          <select id="cov-modality">
            <option value="all">All Modalities</option>
            <option value="Drug">Drug</option>
            <option value="Drug Combo">Drug Combo</option>
            <option value="CRISPR">CRISPR</option>
            <option value="Dual-CRISPR">Dual-CRISPR</option>
            <option value="Cytokine">Cytokine</option>
            <option value="Clinical">Clinical</option>
          </select>
        </div>
      </div>

      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px;">
        <div class="filter-pills" id="cov-status-pills" role="group" aria-label="Coverage Status Filter">
          <button type="button" class="filter-pill active" data-status="all">All</button>
          <button type="button" class="filter-pill" data-status="wetlab">Measured in Wet-Lab Literature</button>
          <button type="button" class="filter-pill" data-status="wetlab_profile">Viewable Wet-Lab Profiles (35)</button>
          <button type="button" class="filter-pill" data-status="published">Predicted by VirtualCellAtHome</button>
          <button type="button" class="filter-pill" data-status="queued">Queued Unmapped Gap</button>
        </div>
        <button type="button" class="btn btn-sm" id="cov-reset">Reset Filters</button>
      </div>
    </section>

    <div id="cov-gap-banner" style="display:none;margin-bottom:18px;"></div>

    <section class="card" style="overflow-x:auto;margin-bottom:26px;">
      <table>
        <thead>
          <tr>
            <th>Coverage Status</th>
            <th>Perturbation (Drug / Gene)</th>
            <th>Cell Context &amp; Modality</th>
            <th>Dataset &amp; Provenance</th>
            <th>Action</th>
          </tr>
        </thead>
        <tbody id="cov-table-body">${initialRowsHtml}</tbody>
      </table>
    </section>

    <div class="section-title" id="wetlab-datasets">
      <span>10 Canonical Public Wet-Lab Literature Datasets</span>
      <span class="mono muted" style="font-size:0.80rem;">Click any dataset to filter the unified table above</span>
    </div>
    <section class="card" style="overflow-x:auto;">
      <table>
        <thead>
          <tr>
            <th>Dataset</th>
            <th>Modality &amp; Assay</th>
            <th>Approximate Wet-Lab Measured Scale</th>
            <th>Indexed Coverage</th>
            <th>Filter</th>
          </tr>
        </thead>
        <tbody>${datasetMatrixRows}</tbody>
      </table>
    </section>

    <script>
      (function () {
        const ENTRIES = ${JSON.stringify(catalog.entries).replace(/</g, "\\u003c")};
        const PAGE_SIZE = 120;
        let renderLimit = PAGE_SIZE;
        let activeStatus = "all";

        const searchEl = document.getElementById("cov-search");
        const datasetEl = document.getElementById("cov-dataset");
        const modalityEl = document.getElementById("cov-modality");
        const tbody = document.getElementById("cov-table-body");
        const countEl = document.getElementById("cov-result-count");
        const gapBanner = document.getElementById("cov-gap-banner");
        const statWetlabCount = document.getElementById("cov-stat-wetlab-count");
        const statWetlabSub = document.getElementById("cov-stat-wetlab-sub");

        function esc(s) {
          return String(s == null ? "" : s)
            .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
        }

        function normalizeConcQuery(str) {
          return String(str || "")
            .toLowerCase()
            .replace(/µ/g, "u")
            .replace(/(\\d+(?:\\.\\d+)?)\\s*nm\\b/g, function (_, num) {
              const um = parseFloat(num) / 1000;
              return String(Number(um.toFixed(6))) + " um";
            })
            .replace(/(\\d+(?:\\.\\d+)?)\\s*mm\\b/g, function (_, num) {
              const um = parseFloat(num) * 1000;
              return String(Number(um.toFixed(6))) + " um";
            })
            .replace(/(\\d+(?:\\.\\d+)?)\\s*um\\b/g, function (_, num) {
              return String(Number(parseFloat(num).toFixed(6))) + " um";
            })
            .replace(/\\s+/g, " ")
            .trim();
        }

        function buildHaystack(e) {
          const raw = [
            e.label, e.dataset, e.cell_context, e.modality, e.provenance,
            (e.drugs || []).join(" "), (e.genes || []).join(" "), e.id
          ].join(" ").toLowerCase();
          return raw + " " + normalizeConcQuery(raw);
        }

        function syncCoverageUrl() {
          try {
            const params = new URLSearchParams();
            const q = (searchEl.value || "").trim();
            if (q) params.set("q", q);
            if (activeStatus && activeStatus !== "all") params.set("status", activeStatus);
            if (datasetEl.value && datasetEl.value !== "all") params.set("dataset", datasetEl.value);
            if (modalityEl.value && modalityEl.value !== "all") params.set("modality", modalityEl.value);
            const qs = params.toString();
            const nextUrl = window.location.pathname + (qs ? "?" + qs : "");
            window.history.replaceState(null, "", nextUrl);
          } catch (_) {}
        }

        for (const e of ENTRIES) {
          e._hay = buildHaystack(e);
        }

        async function loadWetLabAssets() {
          try {
            const [catResp, profResp] = await Promise.all([
              fetch("/assets/data/wetlab_catalog.json"),
              fetch("/assets/data/wetlab_profiles.json"),
            ]);
            const cat = catResp.ok ? await catResp.json() : null;
            const profData = profResp.ok ? await profResp.json() : null;
            const profiles = Array.isArray(profData && profData.profiles) ? profData.profiles : [];

            const profileByDrug = new Map();
            for (const p of profiles) {
              if (p && p.drug && p.id) {
                profileByDrug.set(String(p.drug).trim().toLowerCase(), p);
              }
            }

            // Enrich any existing D1 wet-lab exclusion entries with matching viewable profiles
            for (const e of ENTRIES) {
              if (e.status === "wetlab" && Array.isArray(e.drugs)) {
                for (const d of e.drugs) {
                  const prof = profileByDrug.get(String(d).trim().toLowerCase());
                  if (prof) {
                    e.wetlab_profile_id = prof.id;
                    e.action_url = "/atlas?task=" + encodeURIComponent(prof.id);
                    break;
                  }
                }
              }
            }

            if (cat) {
              const sources = cat.sources || {};
              const tahoeUrl = (sources.tahoe_100m && sources.tahoe_100m.url) || "https://huggingface.co/datasets/tahoebio/Tahoe-100M";
              const replogleUrl = (sources.replogle_nadig && sources.replogle_nadig.url) || "https://huggingface.co/datasets/AlphaSlayer/sc-perturb-collection";
              const sciplexUrl = (sources.sciplex3 && sources.sciplex3.url) || "https://huggingface.co/datasets/AlphaSlayer/sc-perturb-collection";
              const parseUrl = (sources.parse_10m_pbmc && sources.parse_10m_pbmc.url) || "https://huggingface.co/datasets/AlphaSlayer/sc-perturb-collection";
              const dongUrl = (sources.dong && sources.dong.url) || "https://huggingface.co/datasets/AlphaSlayer/sc-perturb-collection";

              const addedProfileIds = new Set();
              const wetlabWithProfiles = [];
              const wetlabCatalogOnly = [];

              // 1. Tahoe-100M drugs (379)
              const tahoeDrugs = Array.isArray(cat.tahoe_drugs) ? cat.tahoe_drugs : [];
              for (let i = 0; i < tahoeDrugs.length; i++) {
                const d = tahoeDrugs[i];
                if (!d || !d.name) continue;
                const prof = profileByDrug.get(String(d.name).trim().toLowerCase()) || null;
                if (prof) addedProfileIds.add(prof.id);
                const targets = d.targets ? String(d.targets).split(/[,;]+/).map(s => s.trim()).filter(Boolean) : [];
                const moaPart = d.moa && d.moa !== "unclear" ? (" · " + d.moa) : "";
                const entry = {
                  id: prof ? prof.id : ("wetlab-tahoe-" + i + "-" + d.name.toLowerCase().replace(/[^a-z0-9]+/g, "-")),
                  status: "wetlab",
                  status_label: prof ? "Wet-Lab Ground Truth · Profile" : "Wet-Lab Ground Truth",
                  label: prof ? prof.label : d.name,
                  dataset: "tahoe",
                  cell_context: prof ? (prof.cell_context + " (+49 cancer lines)") : "50 cancer lines (A549, HCT116, MCF-7...)",
                  modality: "Drug",
                  perturbation_type: "drug",
                  drugs: [d.name],
                  genes: targets,
                  provenance: "Tahoe-100M (Zhang et al., 2025)" + moaPart,
                  provenance_url: tahoeUrl,
                  action_url: prof ? ("/atlas?task=" + encodeURIComponent(prof.id)) : tahoeUrl,
                  wetlab_profile_id: prof ? prof.id : null,
                };
                entry._hay = buildHaystack(entry);
                if (prof) wetlabWithProfiles.push(entry);
                else wetlabCatalogOnly.push(entry);
              }

              // Ensure any distilled profile whose drug name wasn't matched verbatim is still included
              for (const p of profiles) {
                if (!p || !p.id || addedProfileIds.has(p.id)) continue;
                const targets = p.targets ? String(p.targets).split(/[,;]+/).map(s => s.trim()).filter(Boolean) : [];
                const entry = {
                  id: p.id,
                  status: "wetlab",
                  status_label: "Wet-Lab Ground Truth · Profile",
                  label: p.label || (p.drug + " (" + p.dose + ") in " + p.cell_context),
                  dataset: p.dataset || "tahoe",
                  cell_context: p.cell_context || "A549",
                  modality: "Drug",
                  perturbation_type: "drug",
                  drugs: p.drug ? [p.drug] : [],
                  genes: targets,
                  provenance: (p.source_paper || "Tahoe-100M (Zhang et al., 2025)") + (p.moa ? (" · " + p.moa) : ""),
                  provenance_url: p.source_url || tahoeUrl,
                  action_url: "/atlas?task=" + encodeURIComponent(p.id),
                  wetlab_profile_id: p.id,
                };
                entry._hay = buildHaystack(entry);
                wetlabWithProfiles.push(entry);
              }

              // 2. SciPlex 3 drugs (188)
              const sciplexDrugs = Array.isArray(cat.sciplex_drugs) ? cat.sciplex_drugs : [];
              for (let i = 0; i < sciplexDrugs.length; i++) {
                const name = sciplexDrugs[i];
                if (!name) continue;
                const prof = profileByDrug.get(String(name).trim().toLowerCase()) || null;
                const entry = {
                  id: "wetlab-sciplex-" + i + "-" + String(name).toLowerCase().replace(/[^a-z0-9]+/g, "-"),
                  status: "wetlab",
                  status_label: "Wet-Lab Ground Truth",
                  label: String(name),
                  dataset: "sciplex",
                  cell_context: "A549, K562, MCF7",
                  modality: "Drug",
                  perturbation_type: "drug",
                  drugs: [String(name)],
                  genes: [],
                  provenance: "SciPlex 3 Dose-Response Screen (762,795 cells)",
                  provenance_url: sciplexUrl,
                  action_url: prof ? ("/atlas?task=" + encodeURIComponent(prof.id)) : sciplexUrl,
                  wetlab_profile_id: prof ? prof.id : null,
                };
                entry._hay = buildHaystack(entry);
                wetlabCatalogOnly.push(entry);
              }

              // 3. Parse 10M PBMC cytokines (90)
              const parseCyt = Array.isArray(cat.parse_cytokines) ? cat.parse_cytokines : [];
              for (let i = 0; i < parseCyt.length; i++) {
                const name = parseCyt[i];
                if (!name) continue;
                const entry = {
                  id: "wetlab-parse-" + i + "-" + String(name).toLowerCase().replace(/[^a-z0-9]+/g, "-"),
                  status: "wetlab",
                  status_label: "Wet-Lab Ground Truth",
                  label: String(name) + " (Cytokine)",
                  dataset: "parse",
                  cell_context: "PBMC (18 immune cell types)",
                  modality: "Cytokine",
                  perturbation_type: "cytokine",
                  drugs: [],
                  genes: [],
                  provenance: "Parse 10M PBMC Cytokine Atlas (9.7M cells)",
                  provenance_url: parseUrl,
                  action_url: parseUrl,
                  wetlab_profile_id: null,
                };
                entry._hay = buildHaystack(entry);
                wetlabCatalogOnly.push(entry);
              }

              // 4. Dong cytokines (9)
              const dongCyt = Array.isArray(cat.dong_cytokines) ? cat.dong_cytokines : [];
              for (let i = 0; i < dongCyt.length; i++) {
                const name = dongCyt[i];
                if (!name) continue;
                const entry = {
                  id: "wetlab-dong-" + i + "-" + String(name).toLowerCase().replace(/[^a-z0-9]+/g, "-"),
                  status: "wetlab",
                  status_label: "Wet-Lab Ground Truth",
                  label: String(name) + " (Cytokine)",
                  dataset: "dong",
                  cell_context: "PBMC (7 immune cell types)",
                  modality: "Cytokine",
                  perturbation_type: "cytokine",
                  drugs: [],
                  genes: [],
                  provenance: "Dong Cytokine Response PBMC (103,518 cells)",
                  provenance_url: dongUrl,
                  action_url: dongUrl,
                  wetlab_profile_id: null,
                };
                entry._hay = buildHaystack(entry);
                wetlabCatalogOnly.push(entry);
              }

              // 5. Replogle-Nadig CRISPRi genes (2,023)
              const replogleGenes = Array.isArray(cat.replogle_genes) ? cat.replogle_genes : [];
              for (let i = 0; i < replogleGenes.length; i++) {
                const gene = replogleGenes[i];
                if (!gene) continue;
                const entry = {
                  id: "wetlab-replogle-" + String(gene).toLowerCase(),
                  status: "wetlab",
                  status_label: "Wet-Lab Ground Truth",
                  label: String(gene) + " CRISPRi",
                  dataset: "replogle/nadig",
                  cell_context: "K562, RPE1, HepG2, Jurkat",
                  modality: "CRISPR",
                  perturbation_type: "crispr",
                  drugs: [],
                  genes: [String(gene)],
                  provenance: "Replogle-Nadig Genome-Scale Perturb-seq (643,413 cells)",
                  provenance_url: replogleUrl,
                  action_url: replogleUrl,
                  wetlab_profile_id: null,
                };
                entry._hay = buildHaystack(entry);
                wetlabCatalogOnly.push(entry);
              }

              // Insert viewable wet-lab profiles right after published & queued so they are immediately discoverable
              const nonWetlabCount = ENTRIES.filter(e => e.status !== "wetlab").length;
              ENTRIES.splice(nonWetlabCount, 0, ...wetlabWithProfiles);
              for (const e of wetlabCatalogOnly) ENTRIES.push(e);

              // Dynamically update summary counter card & dataset matrix counts
              const counts = cat.counts || {};
              const totalUnique = Number(counts.total_unique_perturbations || 0) || (tahoeDrugs.length + replogleGenes.length + sciplexDrugs.length + parseCyt.length + dongCyt.length);
              if (statWetlabCount) {
                statWetlabCount.textContent = totalUnique.toLocaleString() + "+";
              }
              if (statWetlabSub) {
                statWetlabSub.innerHTML =
                  'Tahoe-100M, Replogle-Nadig, SciPlex 3, Parse 10M &amp; Dong &middot; <strong style="color:var(--cyan);">' +
                  profiles.length + ' viewable Wet-Lab Ground-Truth profiles</strong>';
              }
              const dsCounts = {
                "tahoe": tahoeDrugs.length,
                "replogle/nadig": replogleGenes.length,
                "sciplex": sciplexDrugs.length,
                "parse": parseCyt.length,
                "dong": dongCyt.length,
              };
              document.querySelectorAll("[data-ds-wetlab]").forEach(span => {
                const key = span.getAttribute("data-ds-wetlab");
                if (key && dsCounts[key] != null) {
                  span.textContent = dsCounts[key].toLocaleString() + " wet-lab";
                }
              });
            }

            renderRows();
          } catch (_) {
            if (statWetlabSub) {
              statWetlabSub.textContent = "Indexed in exclusion_index";
            }
          }
        }

        function renderRows() {
          const q = (searchEl.value || "").trim();
          const qLow = q.toLowerCase();
          const qNorm = normalizeConcQuery(q);
          const ds = datasetEl.value;
          const mod = modalityEl.value;
          const hasActiveFilters = activeStatus !== "all" || ds !== "all" || mod !== "all";
          syncCoverageUrl();

          function matchesSearch(e) {
            if (!qLow) return true;
            return e._hay.includes(qLow) || (qNorm && e._hay.includes(qNorm));
          }

          const unfilteredMatches = [];
          const filtered = [];
          for (let i = 0; i < ENTRIES.length; i++) {
            const e = ENTRIES[i];
            if (!matchesSearch(e)) continue;
            unfilteredMatches.push(e);
            if (activeStatus === "wetlab_profile") {
              if (!e.wetlab_profile_id) continue;
            } else if (activeStatus !== "all" && e.status !== activeStatus) {
              continue;
            }
            if (ds !== "all" && e.dataset.toLowerCase() !== ds.toLowerCase()) continue;
            if (mod !== "all" && e.modality !== mod) continue;
            filtered.push(e);
          }

          const shown = filtered.slice(0, renderLimit);
          if (filtered.length > shown.length) {
            countEl.textContent =
              "Showing " + shown.length.toLocaleString() + " of " + filtered.length.toLocaleString() +
              " matches — type in search to narrow (" + ENTRIES.length.toLocaleString() + " total indexed)";
          } else {
            countEl.textContent =
              "Showing " + filtered.length.toLocaleString() + " of " + ENTRIES.length.toLocaleString() + " entries";
          }

          if (filtered.length === 0 && q && hasActiveFilters && unfilteredMatches.length > 0) {
            gapBanner.style.display = "block";
            gapBanner.innerHTML =
              '<div class="card" data-state="MATCH_HIDDEN_BY_FILTERS" style="border-color:rgba(251,191,36,0.55);background:rgba(251,191,36,0.09);">' +
                '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:12px;">' +
                  '<div>' +
                    '<span class="badge" style="margin-bottom:6px;border-color:rgba(251,191,36,0.6);color:var(--amber);">MATCH_HIDDEN_BY_FILTERS</span>' +
                    '<div style="font-size:0.96rem;font-weight:600;color:var(--text);">Found <strong>' + unfilteredMatches.length.toLocaleString() + '</strong> match(es) for <code>' + esc(q) + '</code> hidden by your current status/dataset/modality filters.</div>' +
                    '<div class="muted" style="font-size:0.82rem;margin-top:4px;">This perturbation is already in our catalog or atlas &mdash; reset filters to inspect it before queuing a duplicate GPU run.</div>' +
                  '</div>' +
                  '<button type="button" class="btn btn-primary" id="cov-unhide-btn">Reset Filters to Show ' + unfilteredMatches.length.toLocaleString() + ' Match(es)</button>' +
                '</div>' +
              '</div>';
            const unhideBtn = document.getElementById("cov-unhide-btn");
            if (unhideBtn) {
              unhideBtn.addEventListener("click", () => {
                datasetEl.value = "all";
                modalityEl.value = "all";
                activeStatus = "all";
                renderLimit = PAGE_SIZE;
                document.querySelectorAll("#cov-status-pills .filter-pill").forEach(b => {
                  b.classList.toggle("active", b.getAttribute("data-status") === "all");
                });
                renderRows();
              });
            }
          } else if (filtered.length === 0 && q) {
            const runUrl = "/run?q=" + encodeURIComponent(q);
            gapBanner.style.display = "block";
            gapBanner.innerHTML =
              '<div class="card" style="border-color:rgba(52,211,153,0.55);background:linear-gradient(135deg,rgba(16,185,129,0.12),rgba(14,165,233,0.10));">' +
                '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:12px;">' +
                  '<div>' +
                    '<span class="badge badge-consensus" style="margin-bottom:6px;">Unmapped Frontier Discovery Opportunity</span>' +
                    '<div style="font-size:0.98rem;font-weight:600;color:var(--text);">Not yet documented in our wet-lab index or VirtualCellAtHome atlas &mdash; click here to validate &amp; run <code>' + esc(q) + '</code> on /run!</div>' +
                    '<div class="muted" style="font-size:0.82rem;margin-top:4px;">We will verify the canonical compound SMILES (NIH PubChem) or HGNC gene symbol and let you queue it for immediate single-run publishing.</div>' +
                  '</div>' +
                  '<a class="btn btn-primary" href="' + runUrl + '">Validate &amp; Run ' + esc(q) + ' on /run &rarr;</a>' +
                '</div>' +
              '</div>';
          } else {
            gapBanner.style.display = "none";
            gapBanner.innerHTML = "";
          }

          if (filtered.length === 0) {
            tbody.innerHTML = '<tr><td colspan="5" class="muted" style="text-align:center;padding:24px;">No matching entries for the current filters.</td></tr>';
            return;
          }

          const rowsHtml = shown.map(e => {
            const badgeCls = e.status === "wetlab" ? "badge-wetlab" : e.status === "published" ? "badge-consensus" : "badge-baseline";
            const drugChips = (e.drugs || []).map(d => '<a class="drug-chip" href="/drug/' + encodeURIComponent(d) + '">' + esc(d) + '</a>').join(" ");
            const geneChips = (e.genes || []).slice(0, 6).map(g => '<a class="gene-chip" href="/gene/' + encodeURIComponent(g) + '">' + esc(g) + '</a>').join(" ");
            const chips = [drugChips, geneChips].filter(Boolean).join(" ");
            let actionHtml;
            if (e.status === "published") {
              actionHtml = '<a class="btn btn-sm btn-primary" href="' + esc(e.action_url) + '">Inspect Atlas &rarr;</a>';
            } else if (e.status === "queued") {
              actionHtml = '<a class="btn btn-sm" style="border-color:rgba(251,191,36,0.55);color:var(--amber);" href="' + esc(e.action_url) + '">Open in /run &rarr;</a>';
            } else if (e.wetlab_profile_id) {
              actionHtml = '<a class="btn btn-sm" style="background:rgba(56,189,248,0.16);border-color:rgba(56,189,248,0.65);color:#38bdf8;font-weight:600;" href="/atlas?task=' + encodeURIComponent(e.wetlab_profile_id) + '">View Wet-Lab Profile &rarr;</a>';
            } else {
              actionHtml = '<a class="btn btn-sm" href="' + esc(e.action_url) + '" target="_blank" rel="noopener">Paper / Dataset &#8599;</a>';
            }
            const doseNote = (e.wetlab_profile_id && /0\\.05\\s*(?:uM|µM)/i.test(String(e.label || "")))
              ? ' <span class="badge" style="font-size:0.66rem;border-color:rgba(251,191,36,0.5);color:var(--amber);" title="Tahoe-100M A549 ground-truth profile is at 0.05 uM (50 nM) — 100x lower than the 5 uM in silico panel">0.05 uM (100x vs 5 uM)</span>'
              : "";
            return '<tr>' +
              '<td><span class="badge ' + badgeCls + '">' + esc(e.status_label) + '</span></td>' +
              '<td><strong>' + esc(e.label) + '</strong>' + doseNote + (chips ? '<div style="margin-top:4px;display:flex;gap:4px;flex-wrap:wrap;">' + chips + '</div>' : '') + '</td>' +
              '<td class="mono" style="font-size:0.80rem;"><div>' + esc(e.cell_context) + '</div><span class="badge" style="margin-top:4px;font-size:0.70rem;">' + esc(e.modality) + '</span></td>' +
              '<td style="font-size:0.82rem;"><div class="mono" style="color:var(--cyan);">' + esc(e.dataset) + '</div><div class="muted" style="font-size:0.78rem;">' + esc(e.provenance) + '</div></td>' +
              '<td style="white-space:nowrap;">' + actionHtml + '</td>' +
            '</tr>';
          }).join("");

          const moreRow = filtered.length > shown.length
            ? '<tr><td colspan="5" style="text-align:center;padding:14px;">' +
                '<span class="mono muted" style="font-size:0.80rem;margin-right:12px;">Showing ' + shown.length.toLocaleString() + ' of ' + filtered.length.toLocaleString() + ' matches — type in search to narrow</span>' +
                '<button type="button" class="btn btn-sm" id="cov-load-more">Show ' + Math.min(PAGE_SIZE, filtered.length - shown.length) + ' More &darr;</button>' +
              '</td></tr>'
            : "";

          tbody.innerHTML = rowsHtml + moreRow;

          const moreBtn = document.getElementById("cov-load-more");
          if (moreBtn) {
            moreBtn.addEventListener("click", () => {
              renderLimit += PAGE_SIZE;
              renderRows();
            });
          }
        }

        document.querySelectorAll("#cov-status-pills .filter-pill").forEach(btn => {
          btn.addEventListener("click", () => {
            activeStatus = btn.getAttribute("data-status") || "all";
            renderLimit = PAGE_SIZE;
            document.querySelectorAll("#cov-status-pills .filter-pill").forEach(b => b.classList.toggle("active", b === btn));
            renderRows();
          });
        });

        document.querySelectorAll(".cov-ds-btn").forEach(btn => {
          btn.addEventListener("click", () => {
            datasetEl.value = btn.getAttribute("data-ds") || "all";
            renderLimit = PAGE_SIZE;
            renderRows();
            searchEl.scrollIntoView({ behavior: "smooth", block: "center" });
          });
        });

        searchEl.addEventListener("input", () => { renderLimit = PAGE_SIZE; renderRows(); });
        datasetEl.addEventListener("change", () => { renderLimit = PAGE_SIZE; renderRows(); });
        modalityEl.addEventListener("change", () => { renderLimit = PAGE_SIZE; renderRows(); });
        document.getElementById("cov-reset").addEventListener("click", () => {
          searchEl.value = "";
          datasetEl.value = "all";
          modalityEl.value = "all";
          activeStatus = "all";
          renderLimit = PAGE_SIZE;
          document.querySelectorAll("#cov-status-pills .filter-pill").forEach(b => {
            b.classList.toggle("active", b.getAttribute("data-status") === "all");
          });
          renderRows();
        });

        const initParams = new URLSearchParams(window.location.search);
        const initialQuery = initParams.get("q");
        const initialStatus = initParams.get("status");
        const initialDs = initParams.get("dataset");
        const initialMod = initParams.get("modality");
        if (initialQuery && searchEl) searchEl.value = initialQuery;
        if (initialStatus) {
          activeStatus = initialStatus;
          document.querySelectorAll("#cov-status-pills .filter-pill").forEach(b => {
            b.classList.toggle("active", b.getAttribute("data-status") === activeStatus);
          });
        }
        if (initialDs && datasetEl) datasetEl.value = initialDs;
        if (initialMod && modalityEl) modalityEl.value = initialMod;
        if (initialQuery || initialStatus || initialDs || initialMod) {
          renderRows();
        }
        loadWetLabAssets();
      })();
    </script>
  `;

  return renderPage({ title: "Coverage & Gap Explorer", activeNav: "coverage", openboundsUrl, bodyHtml });
}

export function renderGuidePage(openboundsUrl: string): string {
  return renderPage({ title: "How It Works Guide", activeNav: "guide", openboundsUrl, bodyHtml: renderGuideContent() });
}

export function renderFindingsPage(openboundsUrl: string): string {
  return renderPage({ title: "What We Learned — Cohort Findings", activeNav: "findings", openboundsUrl, bodyHtml: renderFindingsContent() });
}

export function renderPdacPanelPage(openboundsUrl: string): string {
  return renderPage({ title: "ADULT_PDAC 3-Drug Benchmark Panel", activeNav: "findings", openboundsUrl, bodyHtml: renderPdacPanelContent() });
}

export function renderCoopMapPage(openboundsUrl: string): string {
  return renderPage({
    title: "Live 3-Tier Co-op Search-Space Map",
    activeNav: "map",
    openboundsUrl,
    bodyHtml: renderCoopMapContent(renderModelRealityBanner("map")),
  });
}

export function renderDiOmicsPage(openboundsUrl: string): string {
  return renderPage({ title: "di-omics K562 20-Knockdown Benchmark", activeNav: "findings", openboundsUrl, bodyHtml: renderDiOmicsBenchmarkContent() });
}

export function renderStudioPage(openboundsUrl = ""): string {
  return renderPage({ title: "Native Interactive Cell Studio", activeNav: "studio", openboundsUrl, bodyHtml: renderStudioContent() });
}

export function renderDeskPage(openboundsUrl = "", apiUrl = PUBLIC_API_URL): string {
  return renderPage({ title: "Open Biology Problem Desk", activeNav: "desk", openboundsUrl, bodyHtml: renderDeskContent(apiUrl) });
}

export function renderResultsPage(openboundsUrl = ""): string {
  return renderPage({ title: "All Results — Search by Certainty", activeNav: "results", openboundsUrl, bodyHtml: renderResultsContent() });
}
