import { CAMPAIGN_DRUGS, CAMPAIGN_LINES } from "./map";
/**
 * VirtualCellAtHome — Cloudflare Worker Edge Control Plane & Dark-Lab Web App
 * Public Identity: @advancedsuperintelligence
 * License: 0BSD (code) / CC0-1.0 (data)
 */

import {
  ActiveLeaseRecord,
  CUSTOM_POINTS,
  PRIORITY_POINTS,
  evaluateSingleRunPublish,
  extractSubmitItems,
  normalizeSubmitItem,
  parseLeaseBatchSize,
  parseStringFilterList,
  pointsForTaskId,
  selectTasksForLease,
} from "./consensus";
import {
  BLOCK_COMPLETION_POINTS,
  BlockRow,
  INITIAL_SEED_BLOCKS,
  LOGIT_SCREEN_SCHEMA,
  LeasedBlockWithDrugs,
  ScreenEntryRow,
  buildScreenExpKey,
  calculateBlockSubmitPoints,
  populateBlockDrugs,
  resolveBlockLeasePlan,
  validateLogitScreenPayload,
} from "./blocks";
import {
  CELLGEMMA_CONTEXTS,
  GENE_SYMBOL_RE,
  VERIFIED_BASELINES,
  VerifiedBaselineSpec,
  fetchGeneInfo,
  fetchPubChemDrugInfo,
  resolveCanonicalDrug,
  resolveCanonicalGene,
  resolveVerifiedBaseline,
} from "./validation";
import {
  decodeStage1Entries,
  packStage1Base64,
  unpackStage1Base64,
  OfficialExpressionDecoderJson,
  Stage1GeneEntry,
  UnpackStage1Options,
} from "./decoder";
import { scorePathwayFingerprint } from "./pathways";
import { ensureSeeded } from "./seed";
import {
  buildDeskSnapshot,
  formatGpuWithAgent,
  handleDeskNext,
  handleDeskNote,
  handleDeskProblemDetail,
  handleDeskRelease,
} from "./desk";
import {
  BountyRow,
  CampaignRow,
  ContributorRow,
  DrugTaskSummary,
  ExclusionRow,
  PUBLIC_API_URL,
  ReverseGeneHit,
  SiteTelemetry,
  TaskRow,
  buildCoverageCatalog,
  extractDrugNames,
  perturbationLabel,
  renderAtlasPage,
  renderBountiesPage,
  renderContributePage,
  renderCoopMapPage,
  renderCoveragePage,
  renderDeskPage,
  renderDiOmicsPage,
  renderDrugPage,
  renderFeedbackPage,
  renderFindingsPage,
  renderGenePage,
  renderGuidePage,
  renderHomePage,
  renderPdacPanelPage,
  renderProfilePage,
  renderResultsPage,
  renderRunPage,
  renderStudioPage,
} from "./ui";

export interface Env {
  DB: D1Database;
  ATLAS_BUCKET?: R2Bucket;
  ASSETS?: Fetcher;
  GITHUB_REPO?: string;
  OPENBOUNDS_URL?: string;
  CALIBRATION_SECRET?: string;
  HF_TOKEN?: string;
}

const DEFAULT_OPENBOUNDS_URL = "https://openbounds.advancedsuperintelligence.workers.dev";
const LEASE_TTL_MS = 30 * 60 * 1000; // 30 minutes
const DEFAULT_LEASE_BATCH = 8;
const MAX_LEASE_BATCH = 50;
const HANDLE_RE = /^[A-Za-z0-9](?:[A-Za-z0-9_-]{0,38})$/;
const MCP_PROTOCOL_VERSION = "2025-03-26";
const PUBLISHED_STATUS_SQL = "status IN ('published', 'consensus_3')";

export const ALLOWED_RUNTIME_PRECISIONS = [
  "pytorch-bf16",
  "mlx-8bit-ple-safe",
  "llamacpp-q8-bf16ffn",
  "hosted-zerogpu-1024tok",
  "other-unbenchmarked",
] as const;

export type RuntimePrecision = (typeof ALLOWED_RUNTIME_PRECISIONS)[number];

export function normalizeRuntimePrecision(raw: unknown): RuntimePrecision {
  if (typeof raw !== "string") return "pytorch-bf16";
  const cleaned = raw.trim().toLowerCase();
  if (!cleaned) return "pytorch-bf16";
  if ((ALLOWED_RUNTIME_PRECISIONS as readonly string[]).includes(cleaned)) {
    return cleaned as RuntimePrecision;
  }
  return "other-unbenchmarked";
}

export function evaluateOodCollapseGate(
  decodedGeneCount: number,
  perturbation: Record<string, unknown> | null,
  runtimePrecision: string
): {
  status: "collapsed_unassessed" | "truncated_8192_cap" | "ok";
  estimated_tokens: number;
  threshold_tokens: number;
  reason: string;
} {
  const explicitTok = Number(perturbation?.total_tokens ?? perturbation?.emitted_tokens ?? NaN);
  const estimatedTokens = Number.isFinite(explicitTok) && explicitTok > 0 ? Math.round(explicitTok) : decodedGeneCount * 2;
  const isHostedCap = runtimePrecision === "hosted-zerogpu-1024tok";
  if (!isHostedCap && estimatedTokens < 500) {
    return {
      status: "collapsed_unassessed",
      estimated_tokens: estimatedTokens,
      threshold_tokens: 500,
      reason:
        "Premature-EOS collapse (<500 tokens): treat this run as UNASSESSED rather than 'safe' or 'no effect' (Garibaldi 2026 / HLTH-20515 OOD collapse gate).",
    };
  }
  if (Boolean(perturbation?.is_truncated) || estimatedTokens >= 8192) {
    return {
      status: "truncated_8192_cap",
      estimated_tokens: estimatedTokens,
      threshold_tokens: 8192,
      reason: "Output reached the 8,192-token generation cap (possible repetition loop; check Stage-2 tail stability).",
    };
  }
  return {
    status: "ok",
    estimated_tokens: estimatedTokens,
    threshold_tokens: 500,
    reason: "Token length passed >=500-token OOD collapse gate.",
  };
}

function isPublishedStatus(status: string): boolean {
  return status === "published" || status === "consensus_3";
}

const SECURITY_HEADERS: Record<string, string> = {
  "X-Content-Type-Options": "nosniff",
  "Referrer-Policy": "strict-origin-when-cross-origin",
  "X-Frame-Options": "DENY",
};

function jsonResponse(data: unknown, status = 200, extraHeaders?: Record<string, string>): Response {
  return new Response(JSON.stringify(data, null, 2), {
    status,
    headers: {
      "Content-Type": "application/json; charset=utf-8",
      ...SECURITY_HEADERS,
      ...(extraHeaders ?? {}),
    },
  });
}

function htmlResponse(html: string, status = 200, cacheControl = "public, max-age=15"): Response {
  return new Response(html, {
    status,
    headers: {
      "Content-Type": "text/html; charset=utf-8",
      "Cache-Control": cacheControl,
      ...SECURITY_HEADERS,
    },
  });
}

function textResponse(text: string, status = 200, contentType = "text/plain; charset=utf-8"): Response {
  return new Response(text, {
    status,
    headers: {
      "Content-Type": contentType,
      "Cache-Control": "public, max-age=60",
      ...SECURITY_HEADERS,
    },
  });
}

function computeMedallionTier(points: number): string {
  if (points >= 1000) return "Diamond";
  if (points >= 300) return "Gold";
  if (points >= 150) return "Silver";
  return "Bronze";
}

function randomId(prefix: string): string {
  const bytes = new Uint8Array(8);
  crypto.getRandomValues(bytes);
  const hex = Array.from(bytes, (b) => b.toString(16).padStart(2, "0")).join("");
  return `${prefix}_${hex}`;
}

export async function sha256Hex(input: string): Promise<string> {
  const data = new TextEncoder().encode(input);
  const hashBuf = await crypto.subtle.digest("SHA-256", data);
  return Array.from(new Uint8Array(hashBuf), (b) => b.toString(16).padStart(2, "0")).join("");
}

/**
 * Hash CF-Connecting-IP (SHA-256 truncated to 16 hex chars). Never stores raw IPs!
 */
export async function hashRequestIp(request: Request): Promise<string> {
  const rawIp =
    request.headers.get("CF-Connecting-IP")?.trim() ||
    request.headers.get("X-Forwarded-For")?.split(",")[0]?.trim() ||
    "local-dev";
  const fullHash = await sha256Hex(`vcah-ip-v1:${rawIp}`);
  return fullHash.slice(0, 16);
}

let schemaUpgradePromise: Promise<void> | null = null;

/**
 * Gracefully upgrades existing remote/local D1 schemas without requiring manual migration:
 * - Adds `submissions.ip_hash` if missing
 * - Creates `feedback`, `blocks`, and `screen_entries` tables if missing
 * - Seeds 8 initial queued fast-logit-screen blocks if `blocks` is empty
 * - Cleans up legacy campaign descriptions
 */
async function ensureSchemaUpgrades(db: D1Database): Promise<void> {
  if (schemaUpgradePromise) return schemaUpgradePromise;
  schemaUpgradePromise = (async () => {
    try {
      await db.prepare("ALTER TABLE submissions ADD COLUMN ip_hash TEXT").run();
    } catch {
      // Column already exists or submissions table not created yet
    }
    try {
      await db.prepare("ALTER TABLE submissions ADD COLUMN runtime_precision TEXT DEFAULT 'pytorch-bf16'").run();
    } catch {
      // Column already exists or submissions table not created yet
    }
    try {
      await db.prepare("ALTER TABLE tasks ADD COLUMN runtime_precision TEXT DEFAULT 'pytorch-bf16'").run();
    } catch {
      // Column already exists or tasks table not created yet
    }
    try {
      await db.prepare("ALTER TABLE submissions ADD COLUMN attempt_id TEXT").run();
    } catch {
      // Column already exists or submissions table not created yet
    }
    try {
      await db
        .prepare("CREATE UNIQUE INDEX IF NOT EXISTS idx_submissions_attempt_id ON submissions(attempt_id) WHERE attempt_id IS NOT NULL")
        .run();
    } catch {
      // Ignore if table not ready
    }
    try {
      await db
        .prepare(
          `CREATE TABLE IF NOT EXISTS gene_postings (
             gene TEXT NOT NULL,
             direction TEXT NOT NULL CHECK (direction IN ('up', 'down')),
             task_id TEXT NOT NULL,
             rank INTEGER NOT NULL,
             predicted_lfc REAL NOT NULL,
             predicted_expr REAL NOT NULL,
             ctrl_expr REAL NOT NULL,
             PRIMARY KEY (gene, direction, task_id)
           )`
        )
        .run();
      await db
        .prepare("CREATE INDEX IF NOT EXISTS idx_gene_postings_lookup ON gene_postings(gene, rank, task_id)")
        .run();
    } catch {
      schemaUpgradePromise = null;
    }
    try {
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_submissions_task_ip ON submissions(task_id, ip_hash)").run();
    } catch {
      // Ignore if table not ready
    }
    try {
      await db
        .prepare(
          `UPDATE campaigns
           SET description = 'Academic and independent biologists nominate unmeasured drug combinations, rare-disease knockdowns, and cell-state switches for open in silico virtual screening.'
           WHERE id = 'open-biologist-bounties' AND description LIKE '%3/3%'`
        )
        .run();
    } catch {
      // Ignore if campaigns table not ready
    }
    try {
      await db
        .prepare(
          `CREATE TABLE IF NOT EXISTS feedback (
             id INTEGER PRIMARY KEY AUTOINCREMENT,
             category TEXT NOT NULL CHECK (category IN ('bug', 'feature', 'dataset', 'anomaly')),
             handle TEXT NOT NULL,
             message TEXT NOT NULL,
             page_url TEXT,
             ip_hash TEXT,
             created_at TEXT NOT NULL
           )`
        )
        .run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_feedback_created ON feedback(created_at DESC)").run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_feedback_ip_created ON feedback(ip_hash, created_at DESC)").run();
    } catch {
      schemaUpgradePromise = null;
    }
    try {
      await db
        .prepare(
          `CREATE TABLE IF NOT EXISTS blocks (
             block_id TEXT PRIMARY KEY,
             mode TEXT NOT NULL DEFAULT 'logit_screen_v1',
             cell_depmap_id TEXT NOT NULL,
             cell_name TEXT NOT NULL,
             drug_start_idx INTEGER NOT NULL,
             drug_count INTEGER NOT NULL,
             status TEXT NOT NULL DEFAULT 'queued' CHECK (status IN ('queued', 'leased', 'done')),
             lease_id TEXT,
             leased_by TEXT,
             lease_expires_at TEXT,
             entry_count INTEGER NOT NULL DEFAULT 0,
             packed_bytes INTEGER NOT NULL DEFAULT 0,
             source_credit TEXT,
             source_license TEXT DEFAULT 'CC0-1.0',
             completed_at TEXT,
             created_at TEXT NOT NULL,
             updated_at TEXT NOT NULL
           )`
        )
        .run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_blocks_status_cell ON blocks(status, cell_depmap_id, block_id)").run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_blocks_lease_expires ON blocks(status, lease_expires_at)").run();

      await db
        .prepare(
          `CREATE TABLE IF NOT EXISTS screen_entries (
             exp_key TEXT PRIMARY KEY,
             block_id TEXT,
             mode TEXT NOT NULL DEFAULT 'logit_screen_v1',
             cell_depmap_id TEXT NOT NULL,
             cell_name TEXT NOT NULL,
             drug_name TEXT NOT NULL,
             pubchem_cid INTEGER,
             dose_um REAL NOT NULL DEFAULT 0.5,
             pathway_12_json TEXT NOT NULL,
             compact_genes_json TEXT NOT NULL,
             worker_handle TEXT NOT NULL,
             source_credit TEXT,
             source_license TEXT NOT NULL DEFAULT 'CC0-1.0',
             created_at TEXT NOT NULL
           )`
        )
        .run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_screen_entries_cell ON screen_entries(cell_name, created_at DESC)").run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_screen_entries_drug ON screen_entries(drug_name, created_at DESC)").run();
      await db.prepare("CREATE INDEX IF NOT EXISTS idx_screen_entries_block ON screen_entries(block_id)").run();

      for (const alterSql of [
        "ALTER TABLE screen_entries ADD COLUMN baseline_id TEXT",
        "ALTER TABLE screen_entries ADD COLUMN baseline_sha256 TEXT",
        "ALTER TABLE screen_entries ADD COLUMN baseline_file_sha256 TEXT",
        "ALTER TABLE screen_entries ADD COLUMN model_sha TEXT",
        "ALTER TABLE screen_entries ADD COLUMN campaign_id TEXT",
        "ALTER TABLE screen_entries ADD COLUMN repeat_count INTEGER NOT NULL DEFAULT 1",
        "ALTER TABLE blocks ADD COLUMN campaign_id TEXT",
        "ALTER TABLE blocks ADD COLUMN bounty_id INTEGER",
        "ALTER TABLE blocks ADD COLUMN dataset TEXT",
        "ALTER TABLE blocks ADD COLUMN baseline_id TEXT",
        "ALTER TABLE blocks ADD COLUMN baseline_asset TEXT",
        "ALTER TABLE blocks ADD COLUMN baseline_sha256 TEXT",
        "ALTER TABLE blocks ADD COLUMN baseline_file_sha256 TEXT",
        "ALTER TABLE blocks ADD COLUMN dose_um REAL",
        "ALTER TABLE blocks ADD COLUMN model_revision TEXT",
        "ALTER TABLE blocks ADD COLUMN manifest_sha256 TEXT",
        "ALTER TABLE blocks ADD COLUMN drugs_json TEXT",
      ]) {
        try {
          await db.prepare(alterSql).run();
        } catch {
          // Column already exists
        }
      }

      const blockCountRow = await db.prepare("SELECT COUNT(*) AS cnt FROM blocks").first<{ cnt: number }>();
      if (Number(blockCountRow?.cnt ?? 0) === 0) {
        const nowIso = new Date().toISOString();
        const seedStmts = INITIAL_SEED_BLOCKS.map((b) =>
          db
            .prepare(
              `INSERT OR IGNORE INTO blocks
               (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status,
                lease_id, leased_by, lease_expires_at, entry_count, packed_bytes, source_credit,
                source_license, completed_at, created_at, updated_at)
               VALUES (?, ?, ?, ?, ?, ?, 'queued', NULL, NULL, NULL, 0, 0, NULL, 'CC0-1.0', NULL, ?, ?)`
            )
            .bind(b.block_id, b.mode, b.cell_depmap_id, b.cell_name, b.drug_start_idx, b.drug_count, nowIso, nowIso)
        );
        await db.batch(seedStmts);
      }
    } catch {
      schemaUpgradePromise = null;
    }
  })();
  return schemaUpgradePromise;
}

async function getTelemetry(db: D1Database): Promise<SiteTelemetry> {
  const [tasksAgg, volRow, exclRow, bountyRow] = await Promise.all([
    db
      .prepare(
        `SELECT
           SUM(CASE WHEN ${PUBLISHED_STATUS_SQL} THEN 1 ELSE 0 END) AS published_tasks,
           SUM(CASE WHEN status = 'queued' THEN 1 ELSE 0 END) AS queued_tasks,
           SUM(CASE WHEN status = 'queued' AND UPPER(cell_context) IN ('A549', 'K562') THEN 1 ELSE 0 END) AS runnable_a549_k562_queued
         FROM tasks`
      )
      .first<{ published_tasks: number; queued_tasks: number; runnable_a549_k562_queued: number }>(),
    db.prepare("SELECT COUNT(*) AS cnt FROM contributors").first<{ cnt: number }>(),
    db.prepare("SELECT COUNT(*) AS cnt FROM exclusion_index").first<{ cnt: number }>(),
    db.prepare("SELECT COUNT(*) AS cnt FROM bounties").first<{ cnt: number }>(),
  ]);

  return {
    published_tasks: Number(tasksAgg?.published_tasks ?? 0),
    queued_tasks: Number(tasksAgg?.queued_tasks ?? 0),
    runnable_a549_k562_queued: Number(tasksAgg?.runnable_a549_k562_queued ?? 0),
    volunteers: Number(volRow?.cnt ?? 0),
    exclusion_entries: Number(exclRow?.cnt ?? 0),
    bounties_count: Number(bountyRow?.cnt ?? 0),
  };
}

async function getCampaignsWithCounts(db: D1Database): Promise<CampaignRow[]> {
  const res = await db
    .prepare(
      `SELECT c.*,
         COALESCE(SUM(CASE WHEN t.status IN ('published', 'consensus_3') THEN 1 ELSE 0 END), 0) AS published_count,
         COALESCE(SUM(CASE WHEN t.status = 'queued' THEN 1 ELSE 0 END), 0) AS queued_count
       FROM campaigns c
       LEFT JOIN tasks t ON t.campaign_id = c.id
       GROUP BY c.id
       ORDER BY c.priority DESC, c.id ASC`
    )
    .all<CampaignRow>();
  return res.results ?? [];
}

const datasetVocabCache = new Map<string, Promise<UnpackStage1Options>>();

function normalizeDatasetAssetKey(dataset: string): "tahoe" | "k562" {
  const ds = dataset.toLowerCase();
  if (ds.includes("k562") || ds.includes("replogle") || ds.includes("norman")) return "k562";
  return "tahoe";
}

function extractTaskBaselineMeta(task: Pick<TaskRow, "dataset" | "cell_context" | "perturbation_json">): VerifiedBaselineSpec {
  let pert: Record<string, unknown> = {};
  try {
    pert = JSON.parse(task.perturbation_json || "{}");
  } catch {
    pert = {};
  }
  const reqId = typeof pert.baseline_id === "string" ? pert.baseline_id : null;
  const reqSha = typeof pert.baseline_sha256 === "string" ? pert.baseline_sha256 : null;
  const resolved = resolveVerifiedBaseline(task.dataset, task.cell_context, reqId, reqSha);
  if (resolved.ok) return resolved.spec;
  // Fallback for legacy rows (A549/K562)
  const fallback = resolveVerifiedBaseline(task.dataset, "");
  if (fallback.ok) return fallback.spec;
  return VERIFIED_BASELINES[0];
}

async function loadDatasetUnpackOptions(
  env: Env,
  origin: string,
  dataset: string,
  baselineSpec?: VerifiedBaselineSpec | null
): Promise<UnpackStage1Options> {
  const key = normalizeDatasetAssetKey(dataset);
  const baselineAsset = baselineSpec?.baseline_asset || `/assets/data/${key}_baseline_0.json`;
  const expectedSha = baselineSpec?.baseline_sha256 || null;
  const cacheKey = `${key}|${baselineAsset}|${expectedSha || ""}`;
  const existing = datasetVocabCache.get(cacheKey);
  if (existing) return existing;

  const p = (async (): Promise<UnpackStage1Options> => {
    if (!env.ASSETS) return { dataset: key };
    try {
      const [genesResp, baseResp, decResp] = await Promise.all([
        env.ASSETS.fetch(new Request(`${origin}/assets/data/${key}_genes.json`)),
        env.ASSETS.fetch(new Request(`${origin}${baselineAsset}`)),
        env.ASSETS.fetch(new Request(`${origin}/assets/data/${key}_decoder.json`)),
      ]);
      const genes = genesResp.ok ? ((await genesResp.json()) as string[]) : undefined;
      const baseJson = baseResp.ok
        ? ((await baseResp.json()) as { ctrl_expr?: number[]; baseline?: number[]; baseline_sha256?: string; baseline_id?: string })
        : undefined;
      if (
        expectedSha &&
        (!baseJson || String(baseJson.baseline_sha256 || "").toLowerCase() !== expectedSha.toLowerCase())
      ) {
        throw new Error(
          `Server baseline SHA-256 mismatch for ${baselineAsset}: expected ${expectedSha}, got ${baseJson?.baseline_sha256}`
        );
      }
      const decoder = decResp.ok
        ? ((await decResp.json()) as OfficialExpressionDecoderJson)
        : undefined;
      return {
        dataset: key,
        genes,
        baselineCtrlExpr: Array.isArray(baseJson?.ctrl_expr) ? baseJson.ctrl_expr : undefined,
        baselineExpr: Array.isArray(baseJson?.baseline) ? baseJson.baseline : undefined,
        decoder: decoder && decoder.bn && Array.isArray(decoder.layers) ? decoder : undefined,
      };
    } catch (err) {
      if (expectedSha) throw err;
      return { dataset: key };
    }
  })();

  datasetVocabCache.set(cacheKey, p);
  return p;
}

const INFO_CACHE_TTL_SECONDS = 30 * 24 * 60 * 60; // 30 days
const FALLBACK_CACHE_TTL_SECONDS = 300; // 5 minutes

let hgncVocabSetPromise: Promise<Set<string> | null> | null = null;

async function loadHgncVocabSet(env: Env, origin: string): Promise<Set<string> | null> {
  if (hgncVocabSetPromise) return hgncVocabSetPromise;
  hgncVocabSetPromise = (async () => {
    const opts = await loadDatasetUnpackOptions(env, origin, "tahoe");
    if (Array.isArray(opts.genes) && opts.genes.length > 0) {
      return new Set(opts.genes.map((g) => String(g).trim().toUpperCase()));
    }
    return null;
  })();
  return hgncVocabSetPromise;
}

export interface WetlabCatalogData {
  tahoe_drugs?: Array<{ name?: string } | string>;
  replogle_genes?: string[];
  sciplex_drugs?: string[];
  parse_cytokines?: string[];
  dong_cytokines?: string[];
}

export interface WetlabCatalogIndex {
  tahoeDrugs: Map<string, string>;
  replogleGenes: Map<string, string>;
  sciplexDrugs: Map<string, string>;
  parseCytokines: Map<string, string>;
  dongCytokines: Map<string, string>;
  totalIndexed: number;
}

export type WetlabMatchTier = "exact_condition" | "related_catalog" | "unmeasured_gap";

export interface WetlabCatalogExclusionHit {
  tier: "related_catalog";
  dataset: "tahoe" | "replogle" | "sciplex" | "parse" | "dong";
  dataset_label: string;
  matched_name: string;
  message: string;
  coverage_url: string;
}

export interface WetlabProfileEntry {
  id: string;
  dataset?: string;
  cell_context?: string;
  drug?: string;
  dose?: string;
  label?: string;
  source_paper?: string;
  n_cells_trt?: number;
}

function addCatalogEntry(map: Map<string, string>, rawName: string, stripParenthetical: boolean): void {
  const display = rawName.trim();
  if (!display) return;
  const lower = display.toLowerCase();
  if (!map.has(lower)) map.set(lower, display);
  if (stripParenthetical) {
    // Strip trailing salt/alias parentheticals like "Panobinostat (LBH589)" -> "panobinostat"
    // while keeping leading stereochemical prefixes like "(R)-Verapamil".
    const parenIdx = display.indexOf(" (");
    if (parenIdx >= 3) {
      const base = display.slice(0, parenIdx).trim().toLowerCase();
      if (base.length >= 3 && !map.has(base)) {
        map.set(base, display);
      }
    }
  }
}

export function buildWetlabCatalogIndex(data: WetlabCatalogData): WetlabCatalogIndex {
  const tahoeDrugs = new Map<string, string>();
  const replogleGenes = new Map<string, string>();
  const sciplexDrugs = new Map<string, string>();
  const parseCytokines = new Map<string, string>();
  const dongCytokines = new Map<string, string>();

  for (const entry of data.tahoe_drugs ?? []) {
    const name = typeof entry === "string" ? entry : entry?.name ?? "";
    addCatalogEntry(tahoeDrugs, name, true);
  }
  for (const gene of data.replogle_genes ?? []) {
    addCatalogEntry(replogleGenes, String(gene), false);
  }
  for (const drug of data.sciplex_drugs ?? []) {
    addCatalogEntry(sciplexDrugs, String(drug), true);
  }
  for (const cyto of data.parse_cytokines ?? []) {
    addCatalogEntry(parseCytokines, String(cyto), false);
  }
  for (const cyto of data.dong_cytokines ?? []) {
    addCatalogEntry(dongCytokines, String(cyto), false);
  }

  return {
    tahoeDrugs,
    replogleGenes,
    sciplexDrugs,
    parseCytokines,
    dongCytokines,
    totalIndexed:
      (data.tahoe_drugs?.length ?? 0) +
      (data.replogle_genes?.length ?? 0) +
      (data.sciplex_drugs?.length ?? 0) +
      (data.parse_cytokines?.length ?? 0) +
      (data.dong_cytokines?.length ?? 0),
  };
}

export function checkWetlabCatalogExclusion(
  index: WetlabCatalogIndex | null,
  opts: {
    dataset: string;
    cellContext?: string;
    mode: string;
    candidates: string[];
  }
): WetlabCatalogExclusionHit | null {
  if (!index || !opts.candidates.length) return null;
  const ds = opts.dataset.trim().toLowerCase();
  const ctx = (opts.cellContext ?? "").trim().toLowerCase();
  const mode = opts.mode.trim().toLowerCase();
  const keys = Array.from(
    new Set(
      opts.candidates
        .map((c) => c.trim().toLowerCase())
        .filter(Boolean)
    )
  );
  if (!keys.length) return null;

  const lookup = (map: Map<string, string>): string | null => {
    for (const k of keys) {
      const hit = map.get(k);
      if (hit) return hit;
    }
    return null;
  };

  if (mode === "single_drug") {
    if (ds === "tahoe") {
      const hit = lookup(index.tahoeDrugs);
      if (hit) {
        return {
          tier: "related_catalog",
          dataset: "tahoe",
          dataset_label: "Tahoe-100M",
          matched_name: hit,
          message: `Compound appears in Tahoe-100M (379-drug catalog: ${hit}); check /coverage for measured conditions before running.`,
          coverage_url: `/coverage?q=${encodeURIComponent(hit)}`,
        };
      }
    }
    if (ds === "sciplex" || ctx === "a549" || ctx === "k562" || ctx === "mcf7") {
      const hit = lookup(index.sciplexDrugs);
      if (hit) {
        return {
          tier: "related_catalog",
          dataset: "sciplex",
          dataset_label: "sci-Plex3",
          matched_name: hit,
          message: `Compound appears in sci-Plex3 (188-drug catalog: ${hit}); check /coverage for measured conditions before running.`,
          coverage_url: `/coverage?q=${encodeURIComponent(hit)}`,
        };
      }
    }
  } else if (mode === "single_crispr") {
    if (
      ds === "k562" ||
      ds === "replogle" ||
      ds === "rpe1" ||
      ds === "hepg2" ||
      ds === "jurkat" ||
      ctx === "k562" ||
      ctx === "rpe1" ||
      ctx === "hepg2" ||
      ctx === "jurkat"
    ) {
      const hit = lookup(index.replogleGenes);
      if (hit) {
        return {
          tier: "related_catalog",
          dataset: "replogle",
          dataset_label: "Replogle-Nadig CRISPRi",
          matched_name: hit,
          message: `Gene appears in Replogle-Nadig CRISPRi (2,023-gene catalog: ${hit}); check /coverage for measured conditions before running.`,
          coverage_url: `/coverage?q=${encodeURIComponent(hit)}`,
        };
      }
    }
  } else if (mode === "cytokine" || ds === "parse" || ds === "dong") {
    if (ds === "parse" || ctx.includes("pbmc")) {
      const hit = lookup(index.parseCytokines);
      if (hit) {
        return {
          tier: "related_catalog",
          dataset: "parse",
          dataset_label: "Parse 10M PBMC",
          matched_name: hit,
          message: `Cytokine appears in Parse 10M PBMC (wet-lab catalog: ${hit}); check /coverage for measured conditions before running.`,
          coverage_url: `/coverage?q=${encodeURIComponent(hit)}`,
        };
      }
    }
    if (ds === "dong" || ctx.includes("pbmc")) {
      const hit = lookup(index.dongCytokines);
      if (hit) {
        return {
          tier: "related_catalog",
          dataset: "dong",
          dataset_label: "Dong PBMC Cytokine",
          matched_name: hit,
          message: `Cytokine appears in Dong PBMC Cytokine (wet-lab catalog: ${hit}); check /coverage for measured conditions before running.`,
          coverage_url: `/coverage?q=${encodeURIComponent(hit)}`,
        };
      }
    }
  }

  return null;
}

export function findExactWetlabProfileMatch(
  profiles: readonly WetlabProfileEntry[] | null,
  opts: { cellContext: string; candidates: string[]; dose?: string }
): WetlabProfileEntry | null {
  if (!profiles || !profiles.length || !opts.candidates.length) return null;
  const ctxNorm = opts.cellContext.trim().toLowerCase();
  const doseNorm = (opts.dose ?? "").trim().toLowerCase().replace(/\s+/g, "");
  const candSet = new Set(opts.candidates.map((c) => c.trim().toLowerCase()).filter(Boolean));
  if (!candSet.size) return null;

  for (const p of profiles) {
    if (!p || !p.id || !p.drug) continue;
    const pCtx = String(p.cell_context ?? "").trim().toLowerCase();
    const pDrug = String(p.drug).trim().toLowerCase();
    const pDose = String(p.dose ?? "").trim().toLowerCase().replace(/\s+/g, "");
    if (pCtx !== ctxNorm) continue;
    if (!candSet.has(pDrug)) continue;
    if (!doseNorm || !pDose || pDose !== doseNorm) continue;
    return p;
  }
  return null;
}

let wetlabProfilesPromise: Promise<WetlabProfileEntry[] | null> | null = null;

export async function loadWetlabProfiles(env: Env, origin: string): Promise<WetlabProfileEntry[] | null> {
  if (wetlabProfilesPromise) return wetlabProfilesPromise;
  wetlabProfilesPromise = (async () => {
    if (!env.ASSETS) return null;
    try {
      const resp = await env.ASSETS.fetch(new Request(`${origin}/assets/data/wetlab_profiles.json`));
      if (!resp.ok) return null;
      const data = (await resp.json()) as { profiles?: WetlabProfileEntry[] };
      return Array.isArray(data?.profiles) ? data.profiles : null;
    } catch {
      wetlabProfilesPromise = null;
      return null;
    }
  })();
  return wetlabProfilesPromise;
}

let wetlabCatalogPromise: Promise<WetlabCatalogIndex | null> | null = null;

export async function loadWetlabCatalog(env: Env, origin: string): Promise<WetlabCatalogIndex | null> {
  if (wetlabCatalogPromise) return wetlabCatalogPromise;
  wetlabCatalogPromise = (async () => {
    if (!env.ASSETS) return null;
    try {
      const resp = await env.ASSETS.fetch(new Request(`${origin}/assets/data/wetlab_catalog.json`));
      if (!resp.ok) return null;
      const data = (await resp.json()) as WetlabCatalogData;
      return buildWetlabCatalogIndex(data);
    } catch {
      wetlabCatalogPromise = null;
      return null;
    }
  })();
  return wetlabCatalogPromise;
}

async function handleGeneInfo(
  rawSymbol: string,
  cache: Cache | null,
  ctx: ExecutionContext
): Promise<Response> {
  const symbol = rawSymbol.trim().toUpperCase();
  if (!GENE_SYMBOL_RE.test(symbol)) {
    return jsonResponse({ error: "Invalid gene symbol", verified: false }, 400);
  }
  const payload = await fetchGeneInfo(symbol, cache, ctx);
  return jsonResponse(payload, 200, {
    "Cache-Control": `public, max-age=${payload.verified ? INFO_CACHE_TTL_SECONDS : FALLBACK_CACHE_TTL_SECONDS}`,
  });
}

async function handleDrugInfo(
  rawName: string,
  cache: Cache | null,
  ctx: ExecutionContext
): Promise<Response> {
  const name = rawName.trim();
  if (!name || name.length > 80) {
    return jsonResponse({ error: "Invalid drug name", verified: false }, 400);
  }
  const payload = await fetchPubChemDrugInfo(name, cache, ctx);
  return jsonResponse(payload, 200, {
    "Cache-Control": `public, max-age=${payload.verified ? INFO_CACHE_TTL_SECONDS : FALLBACK_CACHE_TTL_SECONDS}`,
  });
}

export interface GenePostingRow {
  gene: string;
  direction: "up" | "down";
  task_id: string;
  rank: number;
  predicted_lfc: number;
  predicted_expr: number;
  ctrl_expr: number;
}

/**
 * Extract compact top-N per-direction gene postings for the indexed D1 `gene_postings` table
 * so reverse-gene lookups (`GET /gene/:symbol`, `GET /api/genes/:symbol`) never hit a 500-task scan ceiling.
 */
export function extractGenePostingsFromDecoded(
  taskId: string,
  decoded: Array<{
    gene: string;
    direction: "up" | "down";
    rank: number;
    predicted_lfc: number;
    predicted_expr: number;
    ctrl_expr: number;
  }>,
  maxPerDirection = 200
): GenePostingRow[] {
  const upSeen = new Set<string>();
  const dnSeen = new Set<string>();
  const out: GenePostingRow[] = [];
  for (const row of decoded) {
    const sym = String(row.gene || "").trim().toUpperCase();
    if (!sym) continue;
    if (row.direction === "up") {
      if (upSeen.size >= maxPerDirection || upSeen.has(sym)) continue;
      upSeen.add(sym);
    } else {
      if (dnSeen.size >= maxPerDirection || dnSeen.has(sym)) continue;
      dnSeen.add(sym);
    }
    out.push({
      gene: sym,
      direction: row.direction,
      task_id: taskId,
      rank: row.rank,
      predicted_lfc: row.predicted_lfc,
      predicted_expr: row.predicted_expr,
      ctrl_expr: row.ctrl_expr,
    });
  }
  return out;
}

async function upsertGenePostings(db: D1Database, postings: GenePostingRow[]): Promise<void> {
  if (postings.length === 0) return;
  const CHUNK = 80;
  for (let i = 0; i < postings.length; i += CHUNK) {
    const slice = postings.slice(i, i + CHUNK);
    const stmts = slice.map((p) =>
      db
        .prepare(
          `INSERT OR REPLACE INTO gene_postings
           (gene, direction, task_id, rank, predicted_lfc, predicted_expr, ctrl_expr)
           VALUES (?, ?, ?, ?, ?, ?, ?)`
        )
        .bind(p.gene, p.direction, p.task_id, p.rank, p.predicted_lfc, p.predicted_expr, p.ctrl_expr)
    );
    await db.batch(stmts);
  }
}

async function searchReverseGene(
  env: Env,
  origin: string,
  rawSymbol: string
): Promise<ReverseGeneHit[]> {
  const target = rawSymbol.trim().toUpperCase();
  if (!target) return [];

  // 1. Primary path: indexed D1 `gene_postings` JOIN `tasks` (zero 500-receipt ceiling)
  try {
    const idxCount = await env.DB.prepare("SELECT COUNT(*) AS cnt FROM gene_postings").first<{ cnt: number }>();
    if (Number(idxCount?.cnt ?? 0) > 0) {
      const joined = await env.DB.prepare(
        `SELECT gp.task_id, gp.direction, gp.rank, gp.predicted_lfc, gp.predicted_expr, gp.ctrl_expr,
                t.campaign_id, t.dataset, t.cell_context, t.perturbation_type, t.perturbation_json,
                t.mean_rbo, t.consensus_at
         FROM gene_postings gp
         JOIN tasks t ON t.id = gp.task_id
         WHERE gp.gene = ? AND t.${PUBLISHED_STATUS_SQL}
         ORDER BY ABS(gp.predicted_lfc) DESC, gp.rank ASC`
      )
        .bind(target)
        .all<{
          task_id: string;
          direction: "up" | "down";
          rank: number;
          predicted_lfc: number;
          predicted_expr: number;
          ctrl_expr: number;
          campaign_id: string;
          dataset: string;
          cell_context: string;
          perturbation_type: string;
          perturbation_json: string;
          mean_rbo: number | null;
          consensus_at: string | null;
        }>();

      const indexedHits: ReverseGeneHit[] = (joined.results ?? []).map((r) => ({
        task_id: r.task_id,
        campaign_id: r.campaign_id,
        dataset: r.dataset,
        cell_context: r.cell_context,
        perturbation_label: perturbationLabel(r.perturbation_json, r.task_id),
        perturbation_type: r.perturbation_type,
        perturbation_json: r.perturbation_json,
        direction: r.direction,
        rank: r.rank,
        predicted_lfc: r.predicted_lfc,
        predicted_expr: r.predicted_expr,
        ctrl_expr: r.ctrl_expr,
        mean_rbo: r.mean_rbo,
        consensus_at: r.consensus_at,
      }));
      if (indexedHits.length > 0) {
        return indexedHits;
      }
    }
  } catch {
    // Fall through to legacy scan if gene_postings not yet initialized
  }

  // 2. Cold-start fallback before postings backfill completes
  const res = await env.DB.prepare(
    `SELECT id, campaign_id, dataset, cell_context, perturbation_type, perturbation_json,
            mean_rbo, consensus_stage1_b64, consensus_at
     FROM tasks
     WHERE ${PUBLISHED_STATUS_SQL} AND consensus_stage1_b64 IS NOT NULL
     ORDER BY consensus_at DESC
     LIMIT 500`
  ).all<TaskRow>();

  const hits: ReverseGeneHit[] = [];
  for (const t of res.results ?? []) {
    if (!t.consensus_stage1_b64) continue;
    try {
      const unpackOpts = await loadDatasetUnpackOptions(env, origin, t.dataset);
      const unpacked = await unpackStage1Base64(t.consensus_stage1_b64, unpackOpts);
      const decoded = decodeStage1Entries(unpacked.entries);
      for (const row of decoded) {
        if (row.gene.toUpperCase() === target) {
          hits.push({
            task_id: t.id,
            campaign_id: t.campaign_id,
            dataset: t.dataset,
            cell_context: t.cell_context,
            perturbation_label: perturbationLabel(t.perturbation_json, t.id),
            perturbation_type: t.perturbation_type,
            perturbation_json: t.perturbation_json,
            direction: row.direction,
            rank: row.rank,
            predicted_lfc: row.predicted_lfc,
            predicted_expr: row.predicted_expr,
            ctrl_expr: row.ctrl_expr,
            mean_rbo: t.mean_rbo,
            consensus_at: t.consensus_at,
          });
          break;
        }
      }
    } catch {
      // skip malformed payload
    }
  }

  hits.sort((a, b) => Math.abs(b.predicted_lfc) - Math.abs(a.predicted_lfc));
  return hits;
}

async function findDrugPublishedTasks(
  env: Env,
  origin: string,
  rawDrugName: string
): Promise<DrugTaskSummary[]> {
  const needle = rawDrugName.trim().toLowerCase();
  if (!needle) return [];

  const res = await env.DB.prepare(
    `SELECT * FROM tasks
     WHERE ${PUBLISHED_STATUS_SQL}
     ORDER BY consensus_at DESC
     LIMIT 200`
  ).all<TaskRow>();

  const matches: DrugTaskSummary[] = [];
  for (const t of res.results ?? []) {
    const label = perturbationLabel(t.perturbation_json, t.id);
    const drugs = extractDrugNames(t.perturbation_json, t.perturbation_type);
    const matchesDrug =
      drugs.some((d) => d.toLowerCase() === needle || d.toLowerCase().includes(needle)) ||
      label.toLowerCase().includes(needle);
    if (!matchesDrug) continue;

    let fingerprint = null;
    if (t.consensus_stage1_b64) {
      try {
        const unpackOpts = await loadDatasetUnpackOptions(env, origin, t.dataset);
        const unpacked = await unpackStage1Base64(t.consensus_stage1_b64, unpackOpts);
        const decoded = decodeStage1Entries(unpacked.entries);
        fingerprint = scorePathwayFingerprint(decoded);
      } catch {
        // leave fingerprint null
      }
    }
    matches.push({ task: t, label, drugs, fingerprint });
  }
  return matches;
}

async function handleLease(
  db: D1Database,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const handle = typeof body.worker_handle === "string" ? body.worker_handle.trim() : "";
  if (!HANDLE_RE.test(handle)) {
    return { status: 400, payload: { error: "Invalid worker_handle (alphanumeric, -, _, max 39 chars)" } };
  }
  const n = parseLeaseBatchSize(body, DEFAULT_LEASE_BATCH, MAX_LEASE_BATCH);
  const campaignFilter = typeof body.campaign_id === "string" && body.campaign_id.trim() ? body.campaign_id.trim() : null;
  const specificTaskId = typeof body.task_id === "string" && body.task_id.trim() ? body.task_id.trim() : null;
  const includeOptIn = body.include_opt_in === true || body.include_opt_in === "true";
  const evidencePrioritized = !specificTaskId && !campaignFilter && !includeOptIn;
  const supportedContexts = parseStringFilterList(body.supported_contexts);
  const supportedDatasets = parseStringFilterList(body.supported_datasets);
  const workerCapabilities = new Set(
    (parseStringFilterList(body.capabilities) ?? []).map((c) => c.toLowerCase())
  );
  const supportsPerLineBaselines = workerCapabilities.has("per_line_baselines_v1");

  const now = new Date();
  const nowIso = now.toISOString();
  const expiresAt = new Date(now.getTime() + LEASE_TTL_MS).toISOString();

  // Fetch non-expired active leases so different volunteer GPUs don't duplicate the same queued task
  const activeLeaseRows = (
    await db
      .prepare("SELECT worker_handle, task_ids_json FROM leases WHERE expires_at > ?")
      .bind(nowIso)
      .all<{ worker_handle: string; task_ids_json: string }>()
  ).results ?? [];

  const activeLeases: ActiveLeaseRecord[] = [];
  for (const r of activeLeaseRows) {
    try {
      const ids = JSON.parse(r.task_ids_json);
      if (Array.isArray(ids)) {
        activeLeases.push({ worker_handle: r.worker_handle, task_ids: ids.map(String) });
      }
    } catch {
      // ignore malformed lease json
    }
  }

  let poolRows: TaskRow[] = [];
  if (specificTaskId) {
    const specific = await db
      .prepare(
        `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256, created_at
         FROM tasks
         WHERE id = ?
           AND status = 'queued'
         LIMIT 1`
      )
      .bind(specificTaskId)
      .all<TaskRow>();
    poolRows = specific.results ?? [];
  } else {
    // Evidence-prioritized default queue (2026-12-06): Wet-Lab Calibration (35 A549 0.05 uM RDKit) ->
    // Cancer Kinase High-Signal Panel (18 A549 FDA TKIs) -> In-distribution user custom-* tasks.
    // Low-signal / unvalidated campaigns (e.g. dual-crispr-k562) remain opt-in via explicit campaign_id or include_opt_in=true.
    const hasFilter = Boolean(supportedContexts?.length || supportedDatasets?.length);
    const poolLimit = hasFilter ? Math.min(500, Math.max(n * 8, 120)) : Math.min(300, Math.max(n * 4, 60));
    const sql = campaignFilter
      ? `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256, created_at
         FROM tasks
         WHERE status = 'queued'
           AND campaign_id = ?
         ORDER BY CASE WHEN id LIKE 'custom-%' THEN 1 ELSE 0 END ASC,
                  created_at ASC
         LIMIT ?`
      : evidencePrioritized
      ? `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256, created_at
         FROM tasks
         WHERE status = 'queued'
           AND (
             campaign_id IN ('wetlab-calibration-a549-v2', 'kinase-signal-a549-v2')
             OR (id LIKE 'custom-%' AND UPPER(cell_context) IN ('A549', 'PANC-1', 'MIA PACA-2', 'ASPC-1', 'A-427'))
           )
         ORDER BY CASE
                    WHEN campaign_id = 'wetlab-calibration-a549-v2' THEN 0
                    WHEN campaign_id = 'kinase-signal-a549-v2' THEN 1
                    ELSE 2
                  END ASC,
                  created_at ASC
         LIMIT ?`
      : `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256, created_at
         FROM tasks
         WHERE status = 'queued'
         ORDER BY CASE WHEN id LIKE 'custom-%' THEN 1 ELSE 0 END ASC,
                  created_at ASC
         LIMIT ?`;
    const stmt = campaignFilter
      ? db.prepare(sql).bind(campaignFilter, poolLimit)
      : db.prepare(sql).bind(poolLimit);
    poolRows = (await stmt.all<TaskRow>()).results ?? [];
  }

  // Capability gate: only workers advertising `per_line_baselines_v1` may lease per-line baseline tasks
  const capabilityFilteredPool = poolRows.filter((t) => {
    const bSpec = extractTaskBaselineMeta(t);
    if (bSpec.requires_capability && !supportsPerLineBaselines) {
      return false;
    }
    return true;
  });

  const candidates = selectTasksForLease(capabilityFilteredPool, {
    workerHandle: handle,
    limit: specificTaskId ? 1 : n,
    activeLeases,
    supportedContexts: specificTaskId ? undefined : supportedContexts,
    supportedDatasets: specificTaskId ? undefined : supportedDatasets,
    evidencePrioritized,
  });

  const leaseId = randomId("lease");
  const taskIds = candidates.map((t) => t.id);

  if (taskIds.length > 0) {
    await db
      .prepare(
        `INSERT INTO leases (lease_id, worker_handle, task_ids_json, expires_at, created_at)
         VALUES (?, ?, ?, ?, ?)`
      )
      .bind(leaseId, handle, JSON.stringify(taskIds), expiresAt, nowIso)
      .run();
  }

  return {
    status: 200,
    payload: {
      lease_id: leaseId,
      worker_handle: handle,
      expires_at: expiresAt,
      count: candidates.length,
      dispatch_policy: evidencePrioritized
        ? "evidence_prioritized_calibration_and_kinase_v2"
        : "explicit_opt_in_single_run",
      dispatch_note: evidencePrioritized
        ? "Default volunteer GPUs prioritize exact 0.05 uM RDKit wet-lab calibration (A549) and cancer kinase inhibitors (the narrow domain showing above-chance wet-lab signal). Low-signal queues like dual-crispr-k562 are opt-in via campaign_id or include_opt_in=true."
        : "Explicit task_id, campaign_id, or include_opt_in filter applied.",
      tasks: candidates.map((t) => {
        const bSpec = extractTaskBaselineMeta(t);
        return {
          id: t.id,
          campaign_id: t.campaign_id,
          status: t.status,
          dataset: t.dataset,
          cell_context: t.cell_context,
          depmap_id: bSpec.depmap_id,
          cellosaur_id: bSpec.cellosaur_id,
          baseline_id: bSpec.baseline_id,
          baseline_sha256: bSpec.baseline_sha256,
          baseline_asset: bSpec.baseline_asset,
          perturbation_type: t.perturbation_type,
          perturbation: JSON.parse(t.perturbation_json),
          prompt_sha256: t.prompt_sha256,
          reward_points: pointsForTaskId(t.id),
        };
      }),
    },
  };
}

async function handleSubmit(
  env: Env,
  origin: string,
  request: Request,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const handle = typeof body.worker_handle === "string" ? body.worker_handle.trim() : "";
  const gpuModel = formatGpuWithAgent(body.gpu_model, body.agent_client, "Unknown GPU");
  const modelSha = typeof body.model_sha === "string" && body.model_sha.trim() ? body.model_sha.trim().slice(0, 64) : "cellgemma-bf16";
  const defaultRuntimePrecision = normalizeRuntimePrecision(body.runtime_precision);

  if (!HANDLE_RE.test(handle)) {
    return { status: 400, payload: { error: "Invalid worker_handle" } };
  }

  const rawItems = extractSubmitItems(body);

  if (rawItems.length === 0 || rawItems.length > MAX_LEASE_BATCH) {
    return { status: 400, payload: { error: `Provide between 1 and ${MAX_LEASE_BATCH} submissions` } };
  }

  const ipHash = await hashRequestIp(request);
  const nowIso = new Date().toISOString();
  const results: Record<string, unknown>[] = [];

  // Ensure contributor row exists
  await env.DB.prepare(
    `INSERT INTO contributors (handle, gpu_model, tasks_submitted, consensus_matches, points, medallion_tier, last_seen_at)
     VALUES (?, ?, 0, 0, 0, 'Bronze', ?)
     ON CONFLICT(handle) DO UPDATE SET gpu_model = excluded.gpu_model, last_seen_at = excluded.last_seen_at`
  )
    .bind(handle, gpuModel, nowIso)
    .run();

  for (const item of rawItems) {
    const normalized = normalizeSubmitItem(item);
    const taskId = normalized.taskId;
    if (!taskId) {
      results.push({ ok: false, error: "Missing task_id" });
      continue;
    }

    const task = await env.DB.prepare("SELECT * FROM tasks WHERE id = ?").bind(taskId).first<TaskRow>();
    if (!task) {
      results.push({ task_id: taskId, ok: false, error: "Task not found" });
      continue;
    }

    const taskBaseline = extractTaskBaselineMeta(task);
    if (taskBaseline.requires_capability) {
      const subBaseId = typeof item.baseline_id === "string" ? item.baseline_id.trim() : "";
      const subBaseSha = typeof item.baseline_sha256 === "string" ? item.baseline_sha256.trim() : "";
      if (!subBaseId || subBaseId !== taskBaseline.baseline_id) {
        results.push({
          task_id: taskId,
          ok: false,
          error: `Baseline ID mismatch: task requires '${taskBaseline.baseline_id}', got '${subBaseId || "missing"}'.`,
        });
        continue;
      }
      if (
        taskBaseline.baseline_sha256 &&
        (!subBaseSha || subBaseSha.toLowerCase() !== taskBaseline.baseline_sha256.toLowerCase())
      ) {
        results.push({
          task_id: taskId,
          ok: false,
          error: `Baseline SHA-256 mismatch: task requires '${taskBaseline.baseline_sha256}', got '${subBaseSha || "missing"}'.`,
        });
        continue;
      }
    }

    const unpackOpts = await loadDatasetUnpackOptions(env, origin, task.dataset, taskBaseline);
    let stage1B64 = normalized.stage1B64;
    let entries: Stage1GeneEntry[] = [];
    let nUp = 0;
    let nDown = 0;

    if (stage1B64) {
      try {
        const unpacked = await unpackStage1Base64(stage1B64, unpackOpts);
        entries = unpacked.entries;
        nUp = unpacked.n_up;
        nDown = unpacked.n_down;
      } catch (err) {
        results.push({ task_id: taskId, ok: false, error: `Invalid stage1 payload: ${String(err)}` });
        continue;
      }
    } else if (Array.isArray(item.entries)) {
      entries = (item.entries as Stage1GeneEntry[]).filter(
        (e) => e && typeof e.gene === "string" && (e.direction === "up" || e.direction === "down")
      );
      if (entries.length === 0) {
        results.push({ task_id: taskId, ok: false, error: "Empty entries array" });
        continue;
      }
      stage1B64 = packStage1Base64(entries);
      nUp = entries.filter((e) => e.direction === "up").length;
      nDown = entries.filter((e) => e.direction === "down").length;
    } else {
      results.push({ task_id: taskId, ok: false, error: "Must provide stage1_b64, stage1_int16_gz_b64, receipt_b64, or entries[]" });
      continue;
    }

    const evaluation = evaluateSingleRunPublish(
      { worker_handle: handle, gpu_model: gpuModel, model_sha: modelSha, entries },
      taskId
    );
    if (evaluation.status !== "published") {
      results.push({ task_id: taskId, ok: false, error: evaluation.reason });
      continue;
    }

    const packedBytes = Math.ceil((stage1B64.length * 3) / 4);
    const r2Key = `receipts/${taskId}/${handle}.vcah.b64`;
    const runtimePrecision =
      item.runtime_precision != null
        ? normalizeRuntimePrecision(item.runtime_precision)
        : defaultRuntimePrecision;

    if (env.ATLAS_BUCKET) {
      try {
        await env.ATLAS_BUCKET.put(r2Key, stage1B64, {
          customMetadata: {
            task_id: taskId,
            worker_handle: handle,
            model_sha: modelSha,
            runtime_precision: runtimePrecision,
          },
        });
      } catch {
        // Non-fatal in local dev without R2 credentials
      }
    }

    const attemptIdRaw =
      typeof item.attempt_id === "string" && item.attempt_id.trim()
        ? item.attempt_id.trim().slice(0, 64)
        : typeof body.attempt_id === "string" && body.attempt_id.trim()
          ? `${body.attempt_id.trim().slice(0, 48)}:${taskId.slice(0, 15)}`
          : null;

    if (attemptIdRaw) {
      const existingAttempt = await env.DB.prepare(
        "SELECT task_id, worker_handle FROM submissions WHERE attempt_id = ? LIMIT 1"
      )
        .bind(attemptIdRaw)
        .first<{ task_id: string; worker_handle: string }>();
      if (existingAttempt) {
        results.push({
          task_id: taskId,
          ok: true,
          idempotent_replay: true,
          attempt_id: attemptIdRaw,
          status: "published",
          public_visible: true,
          reward_points: 0,
          atlas_url: `/atlas?task=${encodeURIComponent(taskId)}`,
          reason: "Idempotent replay: attempt_id already committed (zero duplicate credit).",
        });
        continue;
      }
    }

    const alreadyPublished = isPublishedStatus(task.status);

    if (alreadyPublished) {
      // Record replicate submission on already-published task (0 duplicate publish credit)
      try {
        await env.DB.batch([
          env.DB.prepare(
            `INSERT INTO submissions
             (task_id, worker_handle, gpu_model, model_sha, r2_receipt_key, n_up, n_down, packed_bytes, stage1_b64, ip_hash, runtime_precision, attempt_id, created_at)
             VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`
          ).bind(
            taskId,
            handle,
            gpuModel,
            modelSha,
            r2Key,
            nUp,
            nDown,
            packedBytes,
            stage1B64,
            ipHash,
            runtimePrecision,
            attemptIdRaw,
            nowIso
          ),
          env.DB.prepare(
            "UPDATE contributors SET tasks_submitted = tasks_submitted + 1, last_seen_at = ? WHERE handle = ?"
          ).bind(nowIso, handle),
        ]);
      } catch {
        results.push({
          task_id: taskId,
          ok: true,
          status: "published",
          already_published: true,
          public_visible: true,
          reward_points: 0,
          atlas_url: `/atlas?task=${encodeURIComponent(taskId)}`,
          reason: "Task was already published by this handle.",
        });
        continue;
      }
      results.push({
        task_id: taskId,
        ok: true,
        status: "published",
        already_published: true,
        public_visible: true,
        reward_points: 0,
        atlas_url: `/atlas?task=${encodeURIComponent(taskId)}`,
        reason: "Task was already published; replicate submission recorded.",
      });
      continue;
    }

    // Immediate single-run publish!
    const publishedR2Key = `published/${task.dataset}/${taskId}.vcah`;
    if (env.ATLAS_BUCKET) {
      try {
        await env.ATLAS_BUCKET.put(publishedR2Key, stage1B64, {
          customMetadata: {
            task_id: taskId,
            worker_handle: handle,
            model_sha: modelSha,
            runtime_precision: runtimePrecision,
          },
        });
      } catch {
        // non-fatal
      }
    }

    const rewardPoints = evaluation.awarded_points;
    const cur = await env.DB.prepare("SELECT points FROM contributors WHERE handle = ?")
      .bind(handle)
      .first<{ points: number }>();
    const nextPts = Number(cur?.points ?? 0) + rewardPoints;
    const tier = computeMedallionTier(nextPts);

    // Single atomic D1 batch: submission insert + task publish + contributor credit ledger
    const buildPublishBatch = (targetStatus: "published" | "consensus_3"): D1PreparedStatement[] => [
      env.DB.prepare(
        `INSERT INTO submissions
         (task_id, worker_handle, gpu_model, model_sha, r2_receipt_key, n_up, n_down, packed_bytes, stage1_b64, ip_hash, runtime_precision, attempt_id, created_at)
         VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`
      ).bind(
        taskId,
        handle,
        gpuModel,
        modelSha,
        r2Key,
        nUp,
        nDown,
        packedBytes,
        stage1B64,
        ipHash,
        runtimePrecision,
        attemptIdRaw,
        nowIso
      ),
      env.DB.prepare(
        `UPDATE tasks
         SET status = ?,
             r2_consensus_key = ?,
             mean_rbo = NULL,
             mean_pearson_r = NULL,
             top_up_preview = ?,
             top_down_preview = ?,
             consensus_stage1_b64 = ?,
             consensus_at = ?,
             runtime_precision = ?,
             updated_at = ?
         WHERE id = ?`
      ).bind(
        targetStatus,
        publishedR2Key,
        JSON.stringify(evaluation.decoded_preview_up),
        JSON.stringify(evaluation.decoded_preview_down),
        stage1B64,
        nowIso,
        runtimePrecision,
        nowIso,
        taskId
      ),
      env.DB.prepare(
        `UPDATE contributors
         SET tasks_submitted = tasks_submitted + 1,
             consensus_matches = consensus_matches + 1,
             points = ?,
             medallion_tier = ?,
             last_seen_at = ?
         WHERE handle = ?`
      ).bind(nextPts, tier, nowIso, handle),
    ];

    try {
      await env.DB.batch(buildPublishBatch("published"));
    } catch (err) {
      if (String(err).includes("CHECK constraint")) {
        await env.DB.batch(buildPublishBatch("consensus_3"));
      } else if (String(err).includes("UNIQUE constraint")) {
        results.push({
          task_id: taskId,
          ok: true,
          idempotent_replay: true,
          attempt_id: attemptIdRaw,
          status: "published",
          public_visible: true,
          reward_points: 0,
          atlas_url: `/atlas?task=${encodeURIComponent(taskId)}`,
          reason: "Duplicate submission or attempt_id ignored atomically.",
        });
        continue;
      } else {
        throw err;
      }
    }

    // Index top-200 up/down genes into `gene_postings` for O(log N) reverse-gene queries
    try {
      const decodedForIndex = decodeStage1Entries(entries);
      const postings = extractGenePostingsFromDecoded(taskId, decodedForIndex, 200);
      await upsertGenePostings(env.DB, postings);
    } catch {
      // Non-fatal: fallback scan still serves the task
    }

    results.push({
      task_id: taskId,
      ok: true,
      attempt_id: attemptIdRaw,
      status: "published",
      public_visible: true,
      runtime_precision: runtimePrecision,
      reward_points: rewardPoints,
      atlas_url: `/atlas?task=${encodeURIComponent(taskId)}`,
      reason: evaluation.reason,
    });
  }

  return {
    status: 200,
    payload: {
      worker_handle: handle,
      accepted: results.filter((r) => r.ok).length,
      results,
    },
  };
}

function slugifyPart(s: string): string {
  return s
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "-")
    .replace(/^-+|-+$/g, "")
    .slice(0, 24);
}

function compactDose(dose: string): string {
  return dose.trim().replace(/\s+/g, "").toLowerCase();
}

const SPEEDRUN_BASELINE_FILES: Readonly<Record<string, string | undefined>> = {
  "tahoe-default-a549-v1": "f464ac8b20936bbfa2eb69bc99cfc00c2fa6740f756052a51f649169db259382",
  "tahoe-plate5-dmso-ach-000164-v2": "75df4918d2645bdf753feda2c227fa0c4b7747c676cdf40131fd93a379a13980",
  "tahoe-plate5-dmso-ach-000222-v2": "9cf5d79ec0bbbd0d9e666234583e0e8f77ff02a8c09d6ca12761ffe76763523a",
  "tahoe-plate5-dmso-ach-000601-v2": "29e296902e49878533e893966049775492e5733f29027aafbe2078c4bbfd0cb1",
  "tahoe-plate5-dmso-ach-000757-v2": "503323e5c2b833b202e51bdff69f92c6d3fc429f8fc442cf9775dfde0fc3bb26",
};

const GOOGLE_HF_SPACE_BASE = "https://google-cellgemma.hf.space";
const GOOGLE_DEMO_URL = "https://gemma.ai/models/cellgemma/demo/";

function parseHostedRawGenes(rawText: string): Stage1GeneEntry[] {
  const seen = new Set<string>();
  const out: Stage1GeneEntry[] = [];
  let upRank = 0;
  let dnRank = 0;
  const re = /([+-])([A-Za-z0-9][A-Za-z0-9._-]{0,24})/g;
  let m: RegExpExecArray | null;
  while ((m = re.exec(rawText)) !== null) {
    const dir: "up" | "down" = m[1] === "+" ? "up" : "down";
    const gene = m[2].toUpperCase();
    const k = `${dir}:${gene}`;
    if (seen.has(k)) continue;
    seen.add(k);
    const rank = dir === "up" ? ++upRank : ++dnRank;
    const mag = Number(Math.max(0.25, 2.5 / Math.sqrt(rank)).toFixed(3));
    out.push({
      gene,
      direction: dir,
      score: dir === "up" ? mag : -mag,
      ctrl_expr: 1.0,
    });
  }
  return out;
}

async function handleHostedSpaceRun(
  env: Env,
  origin: string,
  request: Request,
  body: Record<string, unknown>,
  cache: Cache | null,
  ctx: ExecutionContext
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const cellRaw = typeof body.cell_context === "string" && body.cell_context.trim() ? body.cell_context.trim() : "A549";
  if (cellRaw.toUpperCase() !== "A549" && cellRaw.toUpperCase() !== "ACH-000681") {
    return {
      status: 422,
      payload: {
        error: `Google's hosted CellGemma Space only supports upstream A549 (Cell #0) up to 1,024 tokens. For ${cellRaw} (custom per-line baseline) or full 8,192-token / Speedrun runs, queue a volunteer GPU at /run.`,
        eligible: false,
        fallback_run_url: `/run?cell=${encodeURIComponent(cellRaw)}`,
        demo_url: GOOGLE_DEMO_URL,
      },
    };
  }

  const rawDrug = typeof body.drug === "string" ? body.drug.trim().slice(0, 80) : "";
  if (!rawDrug) {
    return { status: 400, payload: { error: "Please enter a drug name (e.g. Panobinostat, Caffeine, Furosemide)." } };
  }

  const doseNum = Number(String(body.dose ?? "0.5").replace(/[^\d.eE+-]/g, ""));
  if (!Number.isFinite(doseNum) || doseNum < 0.001 || doseNum > 100) {
    return { status: 400, payload: { error: "Dose must be between 0.001 and 100 uM for Google's hosted Space." } };
  }
  const doseStr = `${doseNum} uM`;
  const maxTokens = Math.max(128, Math.min(1024, Math.round(Number(body.max_new_tokens ?? 512) || 512)));
  const temp = Math.max(0, Math.min(1.5, Number(body.temperature ?? 0.0) || 0.0));
  const requestedBy = typeof body.requested_by === "string" ? body.requested_by.trim().slice(0, 39) : "web-visitor";

  const resolved = await resolveCanonicalDrug(rawDrug, { cache, ctx });
  if (!resolved.ok || !resolved.canonical_name || !resolved.canonical_smiles) {
    return {
      status: 400,
      payload: { error: resolved.error || `Unrecognized drug '${rawDrug}'. Check spelling or pick from the verified catalog.` },
    };
  }
  const drug = resolved.canonical_name;
  const smiles = resolved.canonical_smiles;
  const taskId = `hosted-hf-tahoe-a549-${slugifyPart(drug)}-${slugifyPart(doseStr)}-t${maxTokens}`;
  const studioUrl = `/studio?cell=A549&drug=${encodeURIComponent(drug)}&dose=${encodeURIComponent(String(doseNum))}&tier=full`;
  const atlasUrl = `/atlas?task=${encodeURIComponent(taskId)}`;

  // 1. Return existing published hosted receipt immediately (0 Space compute)
  const existing = await env.DB.prepare("SELECT id, status, consensus_at FROM tasks WHERE id = ? LIMIT 1")
    .bind(taskId)
    .first<{ id: string; status: string; consensus_at: string | null }>();
  if (existing && isPublishedStatus(existing.status)) {
    return {
      status: 200,
      payload: {
        ok: true,
        cached: true,
        task_id: taskId,
        drug,
        cell_context: "A549",
        dose_um: doseNum,
        max_new_tokens: maxTokens,
        runtime_precision: "hosted-zerogpu-1024tok",
        atlas_url: atlasUrl,
        studio_url: studioUrl,
        demo_url: GOOGLE_DEMO_URL,
        message: "Loaded existing saved hosted Space receipt (0 GPU calls).",
      },
    };
  }

  // 2. Call Google's public CellGemma Space Gradio /predict endpoint
  const reqPayload = {
    dataset: "tahoe",
    cell_idx: 0,
    kind: "drug",
    drug_name: drug,
    smiles,
    concentration_um: doseNum,
    gene: "",
    max_new_tokens: maxTokens,
    temperature: temp,
  };

  const hfHeaders: Record<string, string> = {
    "User-Agent": "VirtualCellAtHome-HostedBridge/1.0",
  };
  if (env.HF_TOKEN && env.HF_TOKEN.trim()) {
    hfHeaders.Authorization = `Bearer ${env.HF_TOKEN.trim()}`;
  }

  let eventId = "";
  try {
    const initRes = await fetch(`${GOOGLE_HF_SPACE_BASE}/gradio_api/call/predict`, {
      method: "POST",
      headers: { "Content-Type": "application/json", ...hfHeaders },
      body: JSON.stringify({ data: [JSON.stringify(reqPayload)] }),
    });
    if (!initRes.ok) {
      return {
        status: 503,
        payload: {
          error: `Google CellGemma Space returned HTTP ${initRes.status} (ZeroGPU may be busy). Open the standalone demo or queue on volunteer GPUs instead.`,
          demo_url: GOOGLE_DEMO_URL,
          fallback_run_url: `/run?cell=A549&q=${encodeURIComponent(drug)}`,
        },
      };
    }
    const initJson = (await initRes.json()) as { event_id?: string };
    eventId = String(initJson.event_id || "").trim();
    if (!eventId) throw new Error("Missing event_id from Gradio Space");
  } catch (err) {
    return {
      status: 503,
      payload: {
        error: `Could not reach Google's CellGemma Space (${String(err).slice(0, 120)}). Try the standalone demo or queue on volunteer GPUs.`,
        demo_url: GOOGLE_DEMO_URL,
        fallback_run_url: `/run?cell=A549&q=${encodeURIComponent(drug)}`,
      },
    };
  }

  let completeEvt: Record<string, unknown> | null = null;
  let spaceErr = "";
  try {
    const sseRes = await fetch(`${GOOGLE_HF_SPACE_BASE}/gradio_api/call/predict/${encodeURIComponent(eventId)}`, {
      headers: { Accept: "text/event-stream", ...hfHeaders },
    });
    if (!sseRes.ok || !sseRes.body) {
      throw new Error(`SSE stream HTTP ${sseRes.status}`);
    }
    const text = await sseRes.text();
    let curEvent = "";
    for (const rawLine of text.split(/\r?\n/)) {
      const line = rawLine.trim();
      if (line.startsWith("event:")) {
        curEvent = line.slice(6).trim();
      } else if (line.startsWith("data:")) {
        const dataStr = line.slice(5).trim();
        if (curEvent === "error") {
          try {
            const errObj = JSON.parse(dataStr) as { error?: string; message?: string };
            spaceErr = String(errObj?.error || errObj?.message || dataStr).trim();
          } catch {
            spaceErr = dataStr;
          }
        } else if (curEvent === "complete") {
          const parsedArr = JSON.parse(dataStr);
          const inner = Array.isArray(parsedArr) && typeof parsedArr[0] === "string" ? JSON.parse(parsedArr[0]) : parsedArr;
          if (inner && typeof inner === "object") {
            completeEvt = inner as Record<string, unknown>;
          }
        }
      }
    }
  } catch (err) {
    return {
      status: 504,
      payload: {
        error: `Hosted Space stream interrupted (${String(err).slice(0, 120)}). Try Google's standalone demo or queue on volunteer GPUs.`,
        demo_url: GOOGLE_DEMO_URL,
        fallback_run_url: `/run?cell=A549&q=${encodeURIComponent(drug)}`,
      },
    };
  }

  if (!completeEvt || completeEvt.type === "error" || spaceErr) {
    const rawErr = String(completeEvt?.message || spaceErr || "");
    const isQuota = /zerogpu quota|exceeded.*quota|try again in/i.test(rawErr);
    const retryMatch = rawErr.match(/Try again in\s+([0-9:hm\s]+)/i);
    const retryHint = retryMatch ? ` (resets in ${retryMatch[1].trim()})` : "";
    const friendlyErr = isQuota
      ? `Google's free public ZeroGPU Space hit its shared daily quota${retryHint}. Use Button 1 above to run this exact tile on your own GPU, or open Google's standalone CellGemma Demo signed in with your own Hugging Face account.`
      : rawErr.slice(0, 260) || "Google's ZeroGPU Space did not return a completed prediction (quota may be busy).";
    return {
      status: isQuota ? 429 : 503,
      payload: {
        error: friendlyErr,
        quota_exceeded: isQuota,
        demo_url: GOOGLE_DEMO_URL,
        fallback_run_url: `/run?cell=A549&q=${encodeURIComponent(drug)}`,
      },
    };
  }

  const rawText = String(completeEvt.raw_text || "");
  const entries = parseHostedRawGenes(rawText);
  if (entries.length === 0) {
    return {
      status: 502,
      payload: {
        error: "Hosted Space returned zero parseable +/- gene tokens.",
        demo_url: GOOGLE_DEMO_URL,
      },
    };
  }

  const stage1B64 = packStage1Base64(entries);
  const nUp = entries.filter((e) => e.direction === "up").length;
  const nDown = entries.filter((e) => e.direction === "down").length;
  const packedBytes = Math.ceil((stage1B64.length * 3) / 4);
  const nowIso = new Date().toISOString();
  const handle = "google-hf-space";
  const runtimePrecision = "hosted-zerogpu-1024tok";
  const stateObj = (completeEvt.state && typeof completeEvt.state === "object") ? (completeEvt.state as Record<string, unknown>) : {};
  const isTruncated = Boolean(stateObj.is_truncated);
  const elapsedS = Number(completeEvt.elapsed_s ?? 0);

  const pertObj = {
    source: "google-cellgemma-hf-space",
    hosted_space: "google/cellgemma",
    label: `${drug} (${doseStr} · Hosted ≤${maxTokens} tok)`,
    drug,
    drugs: [drug],
    dose: doseStr,
    doses: [doseStr],
    smiles,
    pubchem_cid: resolved.cid ?? null,
    depmap_id: "ACH-000681",
    cellosaur_id: "CVCL_0023",
    baseline_id: "tahoe-default-a549-v1",
    baseline_asset: "/assets/data/tahoe_baseline_0.json",
    baseline_file_sha256: "f464ac8b20936bbfa2eb69bc99cfc00c2fa6740f756052a51f649169db259382",
    max_new_tokens: maxTokens,
    temperature: temp,
    is_truncated: isTruncated,
    elapsed_s: elapsedS,
    requested_by: requestedBy,
  };

  const evaluation = evaluateSingleRunPublish(
    { worker_handle: handle, gpu_model: String(completeEvt.device || "Google HF ZeroGPU"), model_sha: "google/cellgemma-space", entries },
    taskId
  );
  const attemptId = `hf_${slugifyPart(eventId).slice(0, 24)}`;
  const ipHash = await hashRequestIp(request);
  const promptSha256 = await sha256Hex(String(completeEvt.prompt || JSON.stringify(reqPayload)));
  const publishedR2Key = `published/tahoe/${taskId}.vcah`;
  const r2Key = `receipts/${taskId}/${handle}.vcah.b64`;

  // Ensure hosted campaign & contributor rows exist (separate from volunteer personal handles)
  await env.DB.batch([
    env.DB.prepare(
      `INSERT OR IGNORE INTO campaigns
       (id, slug, title, subtitle, description, dataset, perturbation_type, target_tasks, priority, status, created_at)
       VALUES ('hosted-google-space', 'hosted-google-space', 'Hosted Google CellGemma Space',
               'No-GPU upstream A549 runs via google-cellgemma.hf.space (<=1,024 tokens)',
               'On-demand upstream CellGemma A549 predictions fetched from Google''s public ZeroGPU Space and saved under explicit hosted provenance.',
               'tahoe', 'drug', 500, 40, 'active', ?)`
    ).bind(nowIso),
    env.DB.prepare(
      `INSERT INTO contributors (handle, gpu_model, tasks_submitted, consensus_matches, points, medallion_tier, last_seen_at)
       VALUES (?, 'Google HF ZeroGPU Space', 0, 0, 0, 'Bronze', ?)
       ON CONFLICT(handle) DO UPDATE SET last_seen_at = excluded.last_seen_at`
    ).bind(handle, nowIso),
  ]);

  const buildHostedBatch = (targetStatus: "published" | "consensus_3"): D1PreparedStatement[] => [
    env.DB.prepare(
      `INSERT OR REPLACE INTO tasks
       (id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256,
        r2_consensus_key, top_up_preview, top_down_preview, consensus_stage1_b64, consensus_at, runtime_precision, created_at, updated_at)
       VALUES (?, 'hosted-google-space', ?, 'tahoe', 'A549', 'drug', ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`
    ).bind(
      taskId,
      targetStatus,
      JSON.stringify(pertObj),
      promptSha256,
      publishedR2Key,
      JSON.stringify(evaluation.decoded_preview_up),
      JSON.stringify(evaluation.decoded_preview_down),
      stage1B64,
      nowIso,
      runtimePrecision,
      nowIso,
      nowIso
    ),
    env.DB.prepare(
      `INSERT OR IGNORE INTO submissions
       (task_id, worker_handle, gpu_model, model_sha, r2_receipt_key, n_up, n_down, packed_bytes, stage1_b64, ip_hash, runtime_precision, attempt_id, created_at)
       VALUES (?, ?, ?, 'google/cellgemma-space', ?, ?, ?, ?, ?, ?, ?, ?, ?)`
    ).bind(
      taskId,
      handle,
      String(completeEvt.device || "Google HF ZeroGPU"),
      r2Key,
      nUp,
      nDown,
      packedBytes,
      stage1B64,
      ipHash,
      runtimePrecision,
      attemptId,
      nowIso
    ),
  ];

  try {
    await env.DB.batch(buildHostedBatch("published"));
  } catch (err) {
    if (String(err).includes("CHECK constraint")) {
      await env.DB.batch(buildHostedBatch("consensus_3"));
    } else {
      throw err;
    }
  }

  try {
    const decodedForIndex = decodeStage1Entries(entries);
    const postings = extractGenePostingsFromDecoded(taskId, decodedForIndex, 200);
    await upsertGenePostings(env.DB, postings);
  } catch {
    // Non-fatal
  }

  return {
    status: 200,
    payload: {
      ok: true,
      cached: false,
      task_id: taskId,
      drug,
      cell_context: "A549",
      dose_um: doseNum,
      max_new_tokens: maxTokens,
      is_truncated: isTruncated,
      elapsed_s: elapsedS,
      n_up: nUp,
      n_down: nDown,
      runtime_precision: runtimePrecision,
      atlas_url: atlasUrl,
      studio_url: studioUrl,
      demo_url: GOOGLE_DEMO_URL,
    },
  };
}

async function handleCustomTask(
  env: Env,
  origin: string,
  body: Record<string, unknown>,
  cache: Cache | null,
  ctx: ExecutionContext
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const db = env.DB;
  const datasetRaw = typeof body.dataset === "string" ? body.dataset.trim().toLowerCase() : "tahoe";
  const cellContextRaw = typeof body.cell_context === "string" ? body.cell_context.trim() : "";

  const matchedCtx = CELLGEMMA_CONTEXTS.find((c) => c.dataset.toLowerCase() === datasetRaw);
  if (matchedCtx && !matchedCtx.active) {
    return {
      status: 400,
      payload: {
        error: `${matchedCtx.label}'s ~22 KB decoder is already in google/cellgemma-e4b and is onboarding its public baseline control vector. Upvote or request priority at /feedback?category=dataset&context=${encodeURIComponent(
          matchedCtx.dataset
        )}.`,
        onboarding: true,
        feedback_url: `/feedback?category=dataset&context=${encodeURIComponent(matchedCtx.dataset)}`,
      },
    };
  }

  const requestedBaselineId = typeof body.baseline_id === "string" ? body.baseline_id.trim() : null;
  const requestedBaselineSha256 = typeof body.baseline_sha256 === "string" ? body.baseline_sha256.trim() : null;
  const resolvedBase = resolveVerifiedBaseline(datasetRaw, cellContextRaw, requestedBaselineId, requestedBaselineSha256);
  if (!resolvedBase.ok) {
    return { status: 400, payload: { error: resolvedBase.error } };
  }
  const baselineSpec = resolvedBase.spec;
  const dataset = baselineSpec.dataset;
  const cellContext = baselineSpec.cell_context;

  const mode = typeof body.mode === "string" ? body.mode.trim().toLowerCase() : "single_drug";
  let perturbationType: "drug" | "crispr" | "combo";
  let label = "";
  let slugBase = "";
  let perturbationObj: Record<string, unknown>;
  const exclusionKeys: string[] = [];
  const catalogCandidates: string[] = [];
  let singleDrugDose = "";

  if (mode === "single_drug") {
    const rawDrug = typeof body.drug === "string" ? body.drug.trim().slice(0, 80) : "";
    const dose = typeof body.dose === "string" && body.dose.trim() ? body.dose.trim().slice(0, 32) : "5 uM";
    singleDrugDose = dose;
    if (!rawDrug) {
      return { status: 400, payload: { error: "Please enter a drug name." } };
    }
    const resolved = await resolveCanonicalDrug(rawDrug, { cache, ctx });
    if (!resolved.ok || !resolved.canonical_name || !resolved.canonical_smiles) {
      return {
        status: 400,
        payload: {
          error:
            resolved.error ||
            `Unrecognized drug '${rawDrug}'. Check spelling or select from the verified FDA catalog.`,
        },
      };
    }
    const drug = resolved.canonical_name;
    const canonicalSmiles = resolved.canonical_smiles;
    perturbationType = "drug";
    label = `${drug} (${dose})`;
    slugBase = `${dataset}-${slugifyPart(cellContext)}-${slugifyPart(drug)}-${slugifyPart(dose)}`;
    perturbationObj = {
      source: "user-custom",
      label,
      drug,
      drugs: [drug],
      dose,
      doses: [dose],
      smiles: canonicalSmiles,
      ...(resolved.cid ? { pubchem_cid: resolved.cid } : {}),
      ...(resolved.molecular_formula ? { molecular_formula: resolved.molecular_formula } : {}),
      drug_verified_source: resolved.source,
    };
    exclusionKeys.push(`${drug.toLowerCase()}|${compactDose(dose)}`);
    exclusionKeys.push(`${drug.toLowerCase()}|${dose.toLowerCase()}`);
    catalogCandidates.push(drug, rawDrug);
    if (rawDrug.toLowerCase() !== drug.toLowerCase()) {
      exclusionKeys.push(`${rawDrug.toLowerCase()}|${compactDose(dose)}`);
    }
  } else if (mode === "drug_combo") {
    const rawDrugA = typeof body.drug_a === "string" ? body.drug_a.trim().slice(0, 80) : "";
    const rawDrugB = typeof body.drug_b === "string" ? body.drug_b.trim().slice(0, 80) : "";
    const doseA = typeof body.dose_a === "string" && body.dose_a.trim() ? body.dose_a.trim().slice(0, 32) : "1 uM";
    const doseB = typeof body.dose_b === "string" && body.dose_b.trim() ? body.dose_b.trim().slice(0, 32) : "1 uM";
    if (!rawDrugA || !rawDrugB) {
      return { status: 400, payload: { error: "Please enter both Drug A and Drug B." } };
    }
    const [resA, resB] = await Promise.all([
      resolveCanonicalDrug(rawDrugA, { cache, ctx }),
      resolveCanonicalDrug(rawDrugB, { cache, ctx }),
    ]);
    if (!resA.ok || !resA.canonical_name || !resA.canonical_smiles) {
      return {
        status: 400,
        payload: {
          error:
            resA.error ||
            `Unrecognized drug '${rawDrugA}'. Check spelling or select from the verified FDA catalog.`,
        },
      };
    }
    if (!resB.ok || !resB.canonical_name || !resB.canonical_smiles) {
      return {
        status: 400,
        payload: {
          error:
            resB.error ||
            `Unrecognized drug '${rawDrugB}'. Check spelling or select from the verified FDA catalog.`,
        },
      };
    }
    const drugA = resA.canonical_name;
    const drugB = resB.canonical_name;
    if (drugA.toLowerCase() === drugB.toLowerCase()) {
      return { status: 400, payload: { error: "Drug A and Drug B must be two different compounds." } };
    }
    perturbationType = "combo";
    label = `${drugA} (${doseA}) + ${drugB} (${doseB})`;
    const pairSorted = [slugifyPart(drugA), slugifyPart(drugB)].sort();
    slugBase = `${dataset}-${slugifyPart(cellContext)}-${pairSorted[0]}-${pairSorted[1]}`;
    perturbationObj = {
      source: "user-custom",
      label,
      drugs: [drugA, drugB],
      doses: [doseA, doseB],
      smiles: [resA.canonical_smiles, resB.canonical_smiles],
      pubchem_cids: [resA.cid ?? null, resB.cid ?? null],
      drug_verified_sources: [resA.source, resB.source],
    };
    exclusionKeys.push(`${drugA.toLowerCase()}+${drugB.toLowerCase()}`);
    exclusionKeys.push(`${drugB.toLowerCase()}+${drugA.toLowerCase()}`);
  } else if (mode === "single_crispr") {
    const rawGene = typeof body.gene === "string" ? body.gene.trim() : "";
    const modality = typeof body.modality === "string" && body.modality.trim() ? body.modality.trim().slice(0, 24) : "CRISPRi";
    const hgncVocab = await loadHgncVocabSet(env, origin);
    const resGene = await resolveCanonicalGene(rawGene, { hgncVocab, cache, ctx });
    if (!resGene.ok || !resGene.symbol) {
      return {
        status: 400,
        payload: {
          error:
            resGene.error ||
            `Unrecognized HGNC gene symbol '${rawGene}'. Check spelling or select from the 19,720-gene HGNC autocomplete.`,
        },
      };
    }
    const gene = resGene.symbol;
    perturbationType = "crispr";
    label = `${gene} (${modality})`;
    slugBase = `${dataset}-${slugifyPart(cellContext)}-${slugifyPart(gene)}-${slugifyPart(modality)}`;
    perturbationObj = {
      source: "user-custom",
      label,
      targets: [gene],
      modality,
      ...(resGene.resolved_from ? { resolved_from: resGene.resolved_from } : {}),
    };
    exclusionKeys.push(gene.toLowerCase());
    catalogCandidates.push(gene, rawGene);
  } else if (mode === "dual_crispr") {
    const rawGeneA = typeof body.gene_a === "string" ? body.gene_a.trim() : "";
    const rawGeneB = typeof body.gene_b === "string" ? body.gene_b.trim() : "";
    const modality = typeof body.modality === "string" && body.modality.trim() ? body.modality.trim().slice(0, 24) : "CRISPRi";
    const hgncVocab = await loadHgncVocabSet(env, origin);
    const [resA, resB] = await Promise.all([
      resolveCanonicalGene(rawGeneA, { hgncVocab, cache, ctx }),
      resolveCanonicalGene(rawGeneB, { hgncVocab, cache, ctx }),
    ]);
    if (!resA.ok || !resA.symbol) {
      return {
        status: 400,
        payload: {
          error:
            resA.error ||
            `Unrecognized HGNC gene symbol '${rawGeneA}'. Check spelling or select from the 19,720-gene HGNC autocomplete.`,
        },
      };
    }
    if (!resB.ok || !resB.symbol) {
      return {
        status: 400,
        payload: {
          error:
            resB.error ||
            `Unrecognized HGNC gene symbol '${rawGeneB}'. Check spelling or select from the 19,720-gene HGNC autocomplete.`,
        },
      };
    }
    const geneA = resA.symbol;
    const geneB = resB.symbol;
    if (geneA === geneB) {
      return { status: 400, payload: { error: "Gene A and Gene B must be two different genes." } };
    }
    perturbationType = "combo";
    label = `${geneA} + ${geneB} Dual-${modality}`;
    const pairSorted = [geneA, geneB].sort();
    slugBase = `${dataset}-${slugifyPart(cellContext)}-${slugifyPart(pairSorted[0])}-${slugifyPart(pairSorted[1])}`;
    perturbationObj = {
      source: "user-custom",
      label,
      targets: [geneA, geneB],
      modality,
      ...(resA.resolved_from || resB.resolved_from
        ? {
            resolved_from: {
              ...(resA.resolved_from ? { [resA.resolved_from]: geneA } : {}),
              ...(resB.resolved_from ? { [resB.resolved_from]: geneB } : {}),
            },
          }
        : {}),
    };
    exclusionKeys.push(`${geneA.toLowerCase()}+${geneB.toLowerCase()}`);
    exclusionKeys.push(`${geneB.toLowerCase()}+${geneA.toLowerCase()}`);
  } else {
    return { status: 400, payload: { error: "Unsupported mode. Use single_drug, drug_combo, single_crispr, or dual_crispr." } };
  }

  // 1a. Check exact (drug, cell_context, dose) match in viewable wetlab_profiles.json -> HTTP 409 with direct /atlas link
  const wetlabProfiles = catalogCandidates.length > 0 ? await loadWetlabProfiles(env, origin) : null;
  if (mode === "single_drug" && catalogCandidates.length > 0 && wetlabProfiles) {
    const exactProfile = findExactWetlabProfileMatch(wetlabProfiles, {
      cellContext,
      candidates: catalogCandidates,
      dose: singleDrugDose,
    });
    if (exactProfile) {
      const wetlabUrl = `/atlas?task=${encodeURIComponent(exactProfile.id)}`;
      return {
        status: 409,
        payload: {
          error: `Exact wet-lab ground-truth profile already exists (${exactProfile.label || exactProfile.id}) — inspect it directly in /atlas instead of re-running.`,
          match_tier: "exact_condition" as WetlabMatchTier,
          wetlab_url: wetlabUrl,
          exclusion: {
            dataset: exactProfile.dataset || "tahoe",
            cell_context: exactProfile.cell_context || cellContext,
            perturbation_key: `${exactProfile.drug || ""}|${exactProfile.dose || ""}`,
            source_paper: exactProfile.source_paper || "Tahoe-100M (Zhang et al., 2025)",
            wet_lab_n_cells: exactProfile.n_cells_trt ?? 0,
            wetlab_profile_id: exactProfile.id,
          },
        },
      };
    }
  }

  // 1b. Check exact condition match in D1 10-dataset wet-lab exclusion_index -> HTTP 409
  const uniqKeys = Array.from(new Set(exclusionKeys.filter(Boolean)));
  if (uniqKeys.length > 0) {
    const placeholders = uniqKeys.map(() => "?").join(", ");
    const excl = await db
      .prepare(
        `SELECT * FROM exclusion_index
         WHERE LOWER(cell_context) = LOWER(?)
           AND LOWER(perturbation_key) IN (${placeholders})
         LIMIT 1`
      )
      .bind(cellContext, ...uniqKeys)
      .first<ExclusionRow>();

    if (excl) {
      const matchingProf = wetlabProfiles
        ? findExactWetlabProfileMatch(wetlabProfiles, {
            cellContext,
            candidates: catalogCandidates,
            dose: singleDrugDose || undefined,
          })
        : null;
      const wetlabUrl = matchingProf
        ? `/atlas?task=${encodeURIComponent(matchingProf.id)}`
        : `/coverage?q=${encodeURIComponent(excl.perturbation_key)}`;
      return {
        status: 409,
        payload: {
          error: `Exact condition already measured in wet-lab dataset '${excl.dataset}' (${excl.source_paper}) — inspect existing data instead of re-running.`,
          match_tier: "exact_condition" as WetlabMatchTier,
          wetlab_url: wetlabUrl,
          exclusion: excl,
        },
      };
    }
  }

  // 1c. Check 2,679-entry wetlab_catalog.json -> related_catalog notice (DO NOT hard-block unmeasured doses/cell lines!)
  let wetlabNotice: {
    tier: "related_catalog";
    dataset: string;
    dataset_label: string;
    matched_name: string;
    message: string;
    coverage_url: string;
  } | null = null;
  if (catalogCandidates.length > 0) {
    const wetlabCatalog = await loadWetlabCatalog(env, origin);
    const catalogHit = checkWetlabCatalogExclusion(wetlabCatalog, {
      dataset,
      cellContext,
      mode,
      candidates: catalogCandidates,
    });
    if (catalogHit) {
      wetlabNotice = {
        tier: "related_catalog",
        dataset: catalogHit.dataset,
        dataset_label: catalogHit.dataset_label,
        matched_name: catalogHit.matched_name,
        message: catalogHit.message,
        coverage_url: catalogHit.coverage_url,
      };
    }
  }
  const wetlabMatchTier: WetlabMatchTier = wetlabNotice ? "related_catalog" : "unmeasured_gap";

  // Attach verified per-line baseline provenance to perturbationObj
  perturbationObj = {
    ...perturbationObj,
    depmap_id: baselineSpec.depmap_id,
    cellosaur_id: baselineSpec.cellosaur_id,
    baseline_id: baselineSpec.baseline_id,
    baseline_sha256: baselineSpec.baseline_sha256,
    baseline_asset: baselineSpec.baseline_asset,
  };

  const canonicalPrompt = baselineSpec.requires_capability
    ? `${dataset}|${cellContext.toUpperCase()}|${baselineSpec.baseline_id}|${baselineSpec.baseline_sha256 || ""}|${perturbationType}|${label.toLowerCase()}`
    : `${dataset}|${cellContext.toUpperCase()}|${perturbationType}|${label.toLowerCase()}`;
  const promptSha = await sha256Hex(canonicalPrompt);
  const digestSuffix = baselineSpec.requires_capability && baselineSpec.baseline_sha256
    ? `-${baselineSpec.baseline_sha256.slice(0, 8)}`
    : "";
  const taskId = `custom-${slugBase}${digestSuffix}`.slice(0, 64);

  // 2. Check existing tasks (by id, prompt_sha256, or matching dataset + cell_context + label)
  const existingRows = (
    await db
      .prepare(
        `SELECT id, status, dataset, cell_context, perturbation_type, perturbation_json, prompt_sha256
         FROM tasks
         WHERE id = ? OR prompt_sha256 = ? OR (LOWER(dataset) = LOWER(?) AND LOWER(cell_context) = LOWER(?))
         LIMIT 200`
      )
      .bind(taskId, promptSha, dataset, cellContext)
      .all<TaskRow>()
  ).results ?? [];

  const matchedExisting = existingRows.find((t) => {
    if (t.id === taskId || t.prompt_sha256 === promptSha) return true;
    const sameBaseline = extractTaskBaselineMeta(t).baseline_id === baselineSpec.baseline_id;
    return sameBaseline && perturbationLabel(t.perturbation_json, t.id).toLowerCase() === label.toLowerCase();
  });

  const execTier = String(body.execution_tier ?? body.tier ?? "").trim().toLowerCase();
  const wantsSpeedrun = perturbationType === "drug" && ["logit_screen_v1", "speedrun", "fast"].includes(execTier);
  if (matchedExisting && !wantsSpeedrun) {
    if (isPublishedStatus(matchedExisting.status)) {
      return {
        status: 200,
        payload: {
          ok: true,
          already_published: true,
          already_consensus: true,
          created: false,
          task_id: matchedExisting.id,
          status: "published",
          dataset: matchedExisting.dataset,
          cell_context: matchedExisting.cell_context,
          perturbation_type: matchedExisting.perturbation_type,
          label: perturbationLabel(matchedExisting.perturbation_json, matchedExisting.id),
          atlas_url: `/atlas?task=${encodeURIComponent(matchedExisting.id)}`,
          message: "Already published in the In Silico Atlas — no GPU power needed!",
        },
      };
    }
    return {
      status: 200,
      payload: {
        ok: true,
        already_published: false,
        already_consensus: false,
        already_queued: true,
        created: false,
        task_id: matchedExisting.id,
        status: matchedExisting.status,
        reward_points: pointsForTaskId(matchedExisting.id),
        dataset: matchedExisting.dataset,
        cell_context: matchedExisting.cell_context,
        perturbation_type: matchedExisting.perturbation_type,
        label: perturbationLabel(matchedExisting.perturbation_json, matchedExisting.id),
        perturbation: JSON.parse(matchedExisting.perturbation_json),
        wetlab_match_tier: wetlabMatchTier,
        ...(wetlabNotice ? { wetlab_notice: wetlabNotice } : {}),
      },
    };
  }

  // 2b. Optional Speedrun (Fast Logit Screen) dispatch for single-drug requests on /run
  if (wantsSpeedrun) {
    const nowIso = new Date().toISOString();
    const drugName = String(perturbationObj.drug ?? body.drug ?? "").trim();
    const drugSmiles = String(perturbationObj.smiles ?? "").trim();
    const drugCid = typeof perturbationObj.pubchem_cid === "number" ? perturbationObj.pubchem_cid : null;
    const doseMatch = String(perturbationObj.dose ?? "").trim().match(/^([0-9]+(?:\.[0-9]+)?)\s*(?:u|µ|μ)M$/i);
    if (!doseMatch || !Number.isFinite(Number(doseMatch[1]))) {
      return { status: 400, payload: { error: "Specify the Speedrun concentration in micromolar (µM)." } };
    }
    const doseUm = Number(doseMatch[1]);

    // The public screen key currently identifies one protocol per line.
    // Only a registered baseline with a pinned file digest may use that key.
    const fileSha = SPEEDRUN_BASELINE_FILES[baselineSpec.baseline_id];
    if (dataset !== "tahoe" || !baselineSpec.depmap_id || !fileSha) {
      return { status: 400, payload: { error: "Speedrun is unavailable for this baseline. Select a supported Tahoe baseline or request full decoding." } };
    }
    const lineInfo = {
      depmap: baselineSpec.depmap_id,
      baseline_id: baselineSpec.baseline_id,
      baseline_asset: baselineSpec.baseline_asset,
      baseline_sha256: baselineSpec.baseline_sha256 || fileSha,
      baseline_file_sha256: fileSha,
    };
    const expKey = buildScreenExpKey("logit_screen_v1", lineInfo.depmap, drugCid, doseUm, drugName);

    // Check if an exact Speedrun receipt already exists
    const existingScreen = await db
      .prepare("SELECT exp_key, block_id, created_at FROM screen_entries WHERE exp_key = ?")
      .bind(expKey)
      .first<{ exp_key: string; block_id: string | null; created_at: string }>();
    if (existingScreen) {
      return {
        status: 200,
        payload: {
          ok: true,
          mode: "logit_screen_v1",
          execution_tier: "logit_screen_v1",
          already_published: true,
          status: "done",
          exp_key: existingScreen.exp_key,
          block_id: existingScreen.block_id,
          receipt_url: `/screen/${encodeURIComponent(existingScreen.exp_key)}`,
          api_receipt_url: `/api/screens/${encodeURIComponent(existingScreen.exp_key)}`,
          task_id: existingScreen.block_id || existingScreen.exp_key,
          atlas_url: `/screen/${encodeURIComponent(existingScreen.exp_key)}`,
        },
      };
    }

    const reqSlug = `${cellContext}-${drugName}-${doseUm}um`.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, "").slice(0, 48);
    const blockId = `run-speedrun-${reqSlug}-${Date.now().toString(36).slice(-4)}`;
    const drugsPayload = [
      {
        drug_name: drugName,
        smiles: drugSmiles,
        pubchem_cid: drugCid,
        dose_um: doseUm,
        dataset: "tahoe",
        cell_context: cellContext,
        cell_depmap_id: lineInfo.depmap,
        baseline_id: lineInfo.baseline_id,
        baseline_asset: lineInfo.baseline_asset,
        baseline_sha256: lineInfo.baseline_sha256,
        baseline_file_sha256: lineInfo.baseline_file_sha256,
        model_revision: "6212145e0131",
        campaign_id: "user-run-speedrun",
      },
    ];
    await db
      .prepare(
        `INSERT INTO blocks
          (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
           source_credit, source_license, created_at, updated_at, campaign_id, dataset,
           baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, drugs_json)
         VALUES (?, 'logit_screen_v1', ?, ?, 0, 1, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, 'user-run-speedrun', 'tahoe', ?, ?, ?, ?, ?, '6212145e0131', ?)`
      )
      .bind(
        blockId,
        lineInfo.depmap,
        cellContext,
        nowIso,
        nowIso,
        lineInfo.baseline_id,
        lineInfo.baseline_asset,
        lineInfo.baseline_sha256,
        lineInfo.baseline_file_sha256,
        doseUm,
        JSON.stringify(drugsPayload)
      )
      .run();

    return {
      status: 201,
      payload: {
        ok: true,
        mode: "logit_screen_v1",
        execution_tier: "logit_screen_v1",
        status: "queued",
        request_id: blockId,
        block_id: blockId,
        task_id: blockId,
        exp_key: expKey,
        status_url: `/api/blocks/${encodeURIComponent(blockId)}`,
        receipt_url: `/screen/${encodeURIComponent(expKey)}`,
        api_receipt_url: `/api/screens/${encodeURIComponent(expKey)}`,
        atlas_url: `/screen/${encodeURIComponent(expKey)}`,
        dataset: "tahoe",
        cell_context: cellContext,
        baseline_id: lineInfo.baseline_id,
        label: `${drugName} (${doseUm} uM) Speedrun`,
      },
    };
  }

  // 3. Insert new queued custom task (+5 pts upon immediate publish)
  const nowIso = new Date().toISOString();
  await db
    .prepare(
      `INSERT INTO tasks
       (id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json,
        prompt_sha256, r2_consensus_key, mean_rbo, mean_pearson_r, top_up_preview, top_down_preview,
        consensus_stage1_b64, consensus_at, created_at, updated_at)
       VALUES (?, 'open-biologist-bounties', 'queued', ?, ?, ?, ?, ?, NULL, NULL, NULL, NULL, NULL, NULL, NULL, ?, ?)`
    )
    .bind(
      taskId,
      dataset,
      cellContext,
      perturbationType,
      JSON.stringify(perturbationObj),
      promptSha,
      nowIso,
      nowIso
    )
    .run();

  return {
    status: 201,
    payload: {
      ok: true,
      already_published: false,
      already_consensus: false,
      created: true,
      task_id: taskId,
      campaign_id: "open-biologist-bounties",
      source: "user-custom",
      status: "queued",
      reward_points: CUSTOM_POINTS,
      priority_queue_points: PRIORITY_POINTS,
      dataset,
      cell_context: cellContext,
      perturbation_type: perturbationType,
      label,
      perturbation: perturbationObj,
      wetlab_match_tier: wetlabMatchTier,
      ...(wetlabNotice ? { wetlab_notice: wetlabNotice } : {}),
    },
  };
}

const FEEDBACK_CATEGORIES = new Set(["bug", "feature", "dataset", "anomaly"]);
const FEEDBACK_RATE_LIMIT_PER_HOUR = 5;

async function handleFeedback(
  db: D1Database,
  request: Request,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const category = typeof body.category === "string" ? body.category.trim().toLowerCase() : "";
  if (!FEEDBACK_CATEGORIES.has(category)) {
    return {
      status: 400,
      payload: { error: "Invalid category. Use one of: bug, feature, dataset, anomaly." },
    };
  }

  const message = typeof body.message === "string" ? body.message.trim() : "";
  if (message.length < 10 || message.length > 2000) {
    return {
      status: 400,
      payload: { error: "Message must be between 10 and 2000 characters." },
    };
  }

  const rawHandle = typeof body.handle === "string" ? body.handle.trim() : "";
  const handle = rawHandle || "anonymous";
  if (rawHandle && !HANDLE_RE.test(rawHandle)) {
    return {
      status: 400,
      payload: { error: "Invalid handle (alphanumeric, -, _, max 39 chars)." },
    };
  }

  const pageUrl =
    typeof body.page_url === "string" && body.page_url.trim()
      ? body.page_url.trim().slice(0, 300)
      : null;

  const ipHash = await hashRequestIp(request);
  const oneHourAgo = new Date(Date.now() - 60 * 60 * 1000).toISOString();
  const recent = await db
    .prepare("SELECT COUNT(*) AS cnt FROM feedback WHERE ip_hash = ? AND created_at >= ?")
    .bind(ipHash, oneHourAgo)
    .first<{ cnt: number }>();

  if (Number(recent?.cnt ?? 0) >= FEEDBACK_RATE_LIMIT_PER_HOUR) {
    return {
      status: 429,
      payload: { error: "Rate limit exceeded (max 5 feedback submissions per hour). Please try again later." },
    };
  }

  const nowIso = new Date().toISOString();
  const ins = await db
    .prepare(
      `INSERT INTO feedback (category, handle, message, page_url, ip_hash, created_at)
       VALUES (?, ?, ?, ?, ?, ?)`
    )
    .bind(category, handle, message, pageUrl, ipHash, nowIso)
    .run();

  return {
    status: 201,
    payload: {
      ok: true,
      id: ins.meta.last_row_id,
      category,
      handle,
      created_at: nowIso,
    },
  };
}

async function reclaimExpiredBlockLeases(db: D1Database, nowIso: string): Promise<number> {
  const res = await db
    .prepare(
      `UPDATE blocks
       SET status = 'queued',
           lease_id = NULL,
           leased_by = NULL,
           lease_expires_at = NULL,
           updated_at = ?
       WHERE status = 'leased'
         AND lease_expires_at IS NOT NULL
         AND lease_expires_at < ?`
    )
    .bind(nowIso, nowIso)
    .run();
  return Number(res.meta.changes ?? 0);
}

interface PdacBreadthManifest {
  campaign: string;
  mode: string;
  model_id: string;
  model_revision: string;
  target_batch_seconds: number;
  cell_lines: Array<{
    dataset: string;
    cell_context: string;
    cell_depmap_id: string;
    baseline_asset: string;
    baseline_id: string;
    baseline_sha256: string;
    baseline_file_sha256: string;
  }>;
  compounds: Array<{
    drug_name: string;
    pubchem_cid: number;
    smiles: string;
    source?: string;
    group?: string;
  }>;
  conditions: Array<{
    cell_depmap_id: string;
    pubchem_cid: number;
    dose_um: number;
  }>;
}

const PDAC_BREADTH_MANIFEST_SHA256 = "69a9c569d824dcc16b9d72eff68c0fc4c033ec1d387b5ed6599097c824070f06";
const PDAC_BOUNTY_BY_DEPMAP: Record<string, number> = {
  "ACH-000164": 3,
  "ACH-000601": 4,
  "ACH-000222": 5,
};
const PDAC_CHUNK_SIZE = 112;
let cachedPdacManifest: PdacBreadthManifest | null = null;

interface MultiLineCampaignCfg {
  campaign: string;
  assetPath: string;
  manifestSha: string;
  bountyByDep: Record<string, number>;
  blockPrefix: string;
  doseUm: number;
}
const PDAC001_CFG: MultiLineCampaignCfg = {
  campaign: "PDAC-BREADTH-001",
  assetPath: "/assets/data/pdac_breadth_001.json",
  manifestSha: PDAC_BREADTH_MANIFEST_SHA256,
  bountyByDep: PDAC_BOUNTY_BY_DEPMAP,
  blockPrefix: "pdac-b001",
  doseUm: 0.5,
};
const PDAC004_CFG: MultiLineCampaignCfg = {
  campaign: "PDAC-DOSE-COMPARISON-004",
  assetPath: "/assets/data/pdac_dose_comparison_004.json",
  manifestSha: "9f404ec575479835eb3102cc5ebc8f182c30c73f59c0728555a7c882b820d42d",
  bountyByDep: { "ACH-000164": 8, "ACH-000601": 9, "ACH-000222": 10 },
  blockPrefix: "pdac-d004",
  doseUm: 0.05,
};
const multiLineManifestCache = new Map<string, PdacBreadthManifest>();

async function loadPdacBreadthManifest(env: Env, origin: string, cfg: MultiLineCampaignCfg = PDAC001_CFG): Promise<PdacBreadthManifest | null> {
  const hit = multiLineManifestCache.get(cfg.assetPath);
  if (hit) return hit;
  if (!env.ASSETS) return null;
  try {
    const res = await env.ASSETS.fetch(new Request(new URL(cfg.assetPath, origin).toString()));
    if (!res.ok) return null;
    const m = (await res.json()) as PdacBreadthManifest;
    multiLineManifestCache.set(cfg.assetPath, m);
    return m;
  } catch {
    return null;
  }
}

type CommittedScreenKeys = { cidKeys: Set<string>; nameKeys: Set<string> };

async function getCommittedScreenKeys(db: D1Database): Promise<CommittedScreenKeys> {
  const rows = (
    await db
      .prepare("SELECT cell_depmap_id, pubchem_cid, drug_name, dose_um FROM screen_entries")
      .all<{ cell_depmap_id: string; pubchem_cid: number | null; drug_name: string; dose_um: number }>()
  ).results ?? [];
  const cidKeys = new Set<string>();
  const nameKeys = new Set<string>();
  for (const r of rows) {
    const cell = (r.cell_depmap_id || "").trim().toUpperCase();
    const dose = Number(r.dose_um ?? 0.5).toFixed(4);
    if (r.pubchem_cid != null && Number.isFinite(Number(r.pubchem_cid))) {
      cidKeys.add(`${cell}|${Number(r.pubchem_cid)}|${dose}`);
    }
    const nm = (r.drug_name || "").trim().toLowerCase();
    if (nm) {
      nameKeys.add(`${cell}|${nm}|${dose}`);
    }
  }
  return { cidKeys, nameKeys };
}

async function ensurePdacBreadthQueue(
  env: Env,
  origin: string,
  { cidKeys, nameKeys }: CommittedScreenKeys,
  cfg: MultiLineCampaignCfg = PDAC001_CFG
): Promise<{
  eligible_total: number;
  screened_unique: number;
  remaining_eligible: number;
  queued_chunks: number;
  by_line: Record<string, { cell_context: string; bounty_id: number; screened: number; eligible: number }>;
}> {
  const db = env.DB;
  const nowIso = new Date().toISOString();

  // 1. Retire any legacy queued blocks that resolve to 0 runnable drugs (e.g. offsets >= 250)
  const legacyQueued = (
    await db
      .prepare("SELECT * FROM blocks WHERE status = 'queued' AND drugs_json IS NULL")
      .all<BlockRow>()
  ).results ?? [];
  const emptyLegacyIds: string[] = [];
  for (const b of legacyQueued) {
    if (populateBlockDrugs(b).length === 0) {
      emptyLegacyIds.push(b.block_id);
    }
  }
  if (emptyLegacyIds.length > 0) {
    await db.batch(
      emptyLegacyIds.map((id) =>
        db
          .prepare("UPDATE blocks SET status = 'done', completed_at = ?, updated_at = ? WHERE block_id = ? AND status = 'queued'")
          .bind(nowIso, nowIso, id)
      )
    );
  }

  const manifest = await loadPdacBreadthManifest(env, origin, cfg);
  if (!manifest) {
    return { eligible_total: 1344, screened_unique: 0, remaining_eligible: 1344, queued_chunks: 0, by_line: {} };
  }

  const compByCid = new Map<number, (typeof manifest.compounds)[number]>();
  for (const c of manifest.compounds) {
    compByCid.set(Number(c.pubchem_cid), c);
  }

  // Compute real committed coverage per line
  const byLine: Record<string, { cell_context: string; bounty_id: number; screened: number; eligible: number }> = {};
  const uncoveredByLine = new Map<string, Array<{ cell_depmap_id: string; pubchem_cid: number; dose_um: number; drug_name: string; smiles: string }>>();
  let totalScreened = 0;
  let totalEligible = 0;

  for (const ln of manifest.cell_lines) {
    const dep = ln.cell_depmap_id.toUpperCase();
    byLine[dep] = {
      cell_context: ln.cell_context,
      bounty_id: cfg.bountyByDep[dep] ?? 0,
      screened: 0,
      eligible: 0,
    };
    uncoveredByLine.set(dep, []);
  }

  for (const cond of manifest.conditions) {
    const dep = cond.cell_depmap_id.toUpperCase();
    const cid = Number(cond.pubchem_cid);
    const doseNum = Number(cond.dose_um ?? 0.5);
    const doseKey = doseNum.toFixed(4);
    const comp = compByCid.get(cid);
    if (!comp || !byLine[dep]) continue;
    totalEligible++;
    byLine[dep].eligible++;
    const isCovered =
      cidKeys.has(`${dep}|${cid}|${doseKey}`) ||
      nameKeys.has(`${dep}|${comp.drug_name.trim().toLowerCase()}|${doseKey}`);
    if (isCovered) {
      totalScreened++;
      byLine[dep].screened++;
    } else {
      uncoveredByLine.get(dep)!.push({
        cell_depmap_id: dep,
        pubchem_cid: cid,
        dose_um: doseNum,
        drug_name: comp.drug_name,
        smiles: comp.smiles,
      });
    }
  }

  // Check active queued/leased PDAC-BREADTH-001 blocks and collect already-scheduled CIDs
  const activePdacBlocks = (
    await db
      .prepare("SELECT * FROM blocks WHERE campaign_id = ? AND status IN ('queued', 'leased')")
      .bind(cfg.campaign)
      .all<BlockRow>()
  ).results ?? [];
  const scheduledKeys = new Set<string>();
  let queuedCount = 0;
  for (const b of activePdacBlocks) {
    if (b.status === "queued") queuedCount++;
    if (b.drugs_json) {
      try {
        const arr = JSON.parse(b.drugs_json) as Array<{ pubchem_cid?: number; dose_um?: number }>;
        const dep = (b.cell_depmap_id || "").toUpperCase();
        for (const item of arr) {
          if (item.pubchem_cid != null) {
            scheduledKeys.add(`${dep}|${Number(item.pubchem_cid)}|${Number(item.dose_um ?? 0.5).toFixed(4)}`);
          }
        }
      } catch {
        // ignore malformed json
      }
    }
  }

  // Refill when under 6 genuinely runnable chunks, aiming for 12 rotating #3 PANC-1 -> #4 MIA PaCa-2 -> #5 AsPC-1
  if (queuedCount < 6) {
    const targetToCreate = 12 - queuedCount;
    const lineOrder = ["ACH-000164", "ACH-000601", "ACH-000222"];
    const lineMetaByDep = new Map(manifest.cell_lines.map((l) => [l.cell_depmap_id.toUpperCase(), l]));
    const unscheduledByLine = new Map<string, Array<{ cell_depmap_id: string; pubchem_cid: number; dose_um: number; drug_name: string; smiles: string }>>();
    for (const dep of lineOrder) {
      const rem = (uncoveredByLine.get(dep) || []).filter(
        (c) => !scheduledKeys.has(`${dep}|${c.pubchem_cid}|${c.dose_um.toFixed(4)}`)
      );
      unscheduledByLine.set(dep, rem);
    }

    const existingCountRow = await db
      .prepare("SELECT COUNT(*) AS cnt FROM blocks WHERE campaign_id = ?")
      .bind(cfg.campaign)
      .first<{ cnt: number }>();
    let seq = Number(existingCountRow?.cnt ?? 0);

    const insertStmts: D1PreparedStatement[] = [];
    let created = 0;
    let round = 0;
    while (created < targetToCreate) {
      let progressedThisRound = false;
      round++;
      for (const dep of lineOrder) {
        if (created >= targetToCreate) break;
        const pool = unscheduledByLine.get(dep) || [];
        if (pool.length === 0) continue;
        const slice = pool.splice(0, PDAC_CHUNK_SIZE);
        if (slice.length === 0) continue;
        progressedThisRound = true;
        seq++;
        const ln = lineMetaByDep.get(dep)!;
        const bountyId = cfg.bountyByDep[dep] ?? 3;
        const blockId = `${cfg.blockPrefix}-s${String(seq).padStart(3, "0")}-p${bountyId}`;
        const drugsPayload = slice.map((item) => ({
          drug_name: item.drug_name,
          smiles: item.smiles,
          pubchem_cid: item.pubchem_cid,
          dose_um: item.dose_um,
          dataset: ln.dataset,
          cell_context: ln.cell_context,
          cell_depmap_id: dep,
          baseline_id: ln.baseline_id,
          baseline_asset: ln.baseline_asset,
          baseline_sha256: ln.baseline_sha256,
          baseline_file_sha256: ln.baseline_file_sha256,
          model_revision: manifest.model_revision,
          campaign_id: manifest.campaign,
          bounty_id: bountyId,
        }));
        insertStmts.push(
          db
            .prepare(
              `INSERT OR IGNORE INTO blocks
                (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
                 source_credit, source_license, created_at, updated_at, campaign_id, bounty_id, dataset,
                 baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256, drugs_json)
               VALUES (?, 'logit_screen_v1', ?, ?, ?, ?, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`
            )
            .bind(
              blockId,
              dep,
              ln.cell_context,
              (round - 1) * PDAC_CHUNK_SIZE,
              slice.length,
              nowIso,
              nowIso,
              manifest.campaign,
              bountyId,
              ln.dataset,
              ln.baseline_id,
              ln.baseline_asset,
              ln.baseline_sha256,
              ln.baseline_file_sha256,
              cfg.doseUm,
              manifest.model_revision,
              cfg.manifestSha,
              JSON.stringify(drugsPayload)
            )
        );
        created++;
      }
      if (!progressedThisRound) break;
    }

    if (insertStmts.length > 0) {
      await db.batch(insertStmts);
      queuedCount += insertStmts.length;
    }
  }

  return {
    eligible_total: totalEligible,
    screened_unique: totalScreened,
    remaining_eligible: Math.max(0, totalEligible - totalScreened),
    queued_chunks: queuedCount,
    by_line: byLine,
  };
}

interface A549BreadthManifest {
  campaign: string;
  execution_tier: string;
  dataset: string;
  cell_context: string;
  model_sha: string;
  baseline_id: string;
  baseline_asset: string;
  baseline_file_sha256: string;
  conditions: Array<{
    drug_name: string;
    pubchem_cid: number;
    smiles: string;
    source?: string;
    group?: string;
    cell_depmap_id: string;
    dose_um: number;
  }>;
}

const A549_BREADTH_MANIFEST_SHA256 = "edd34b942778ef3f999aa65376f9e814a4ab671d94a0543c87ff7b223e640d3e";
const A549_COMP003_MANIFEST_SHA256 = "2209dfc14973031df56b08e6e8b546316b5defac30494fdf01bcd45b98c08a8c";
const A427_BREADTH_005_MANIFEST_SHA256 = "1cc58cc8be1d693a9c312e3172a921026b1a0b5868ce2137deb508b0ec31b047";
const A427_BASELINE_SHA256 = "fd3983a747c42d3579f2643947440361a3167a3a7ab9596f2e62dc4dc0efe143";
const A549_CHUNK_SIZE = 112;
let cachedA549Manifest: A549BreadthManifest | null = null;
let cachedA549Comp003Manifest: A549BreadthManifest | null = null;
let cachedA427Manifest: A549BreadthManifest | null = null;

async function loadA427Breadth005Manifest(env: Env, origin: string): Promise<A549BreadthManifest | null> {
  if (cachedA427Manifest) return cachedA427Manifest;
  if (!env.ASSETS) return null;
  try {
    const res = await env.ASSETS.fetch(new Request(new URL("/assets/data/a427_breadth_005_manifest.json", origin).toString()));
    if (!res.ok) return null;
    cachedA427Manifest = (await res.json()) as A549BreadthManifest;
    return cachedA427Manifest;
  } catch {
    return null;
  }
}

async function ensureA427Breadth005Queue(
  env: Env,
  origin: string,
  { cidKeys, nameKeys }: CommittedScreenKeys
): Promise<{
  campaign: string;
  bounty_id: number;
  cell_context: string;
  cell_depmap_id: string;
  dose_um: number;
  eligible_total: number;
  screened_unique: number;
  remaining_eligible: number;
  queued_chunks: number;
}> {
  const db = env.DB;
  const nowIso = new Date().toISOString();
  const manifest = await loadA427Breadth005Manifest(env, origin);
  if (!manifest) {
    return {
      campaign: "A427-BREADTH-005",
      bounty_id: 12,
      cell_context: "A-427",
      cell_depmap_id: "ACH-000757",
      dose_um: 0.5,
      eligible_total: 448,
      screened_unique: 0,
      remaining_eligible: 448,
      queued_chunks: 0,
    };
  }

  const uncovered: A549BreadthManifest["conditions"] = [];
  let screened = 0;
  for (const cond of manifest.conditions) {
    const dep = (cond.cell_depmap_id || "ACH-000757").toUpperCase();
    const cid = Number(cond.pubchem_cid);
    const doseKey = Number(cond.dose_um ?? 0.5).toFixed(4);
    const isCovered =
      cidKeys.has(`${dep}|${cid}|${doseKey}`) ||
      nameKeys.has(`${dep}|${cond.drug_name.trim().toLowerCase()}|${doseKey}`);
    if (isCovered) {
      screened++;
    } else {
      uncovered.push(cond);
    }
  }

  const activeBlocks = (
    await db
      .prepare("SELECT * FROM blocks WHERE campaign_id = 'A427-BREADTH-005' AND status IN ('queued', 'leased')")
      .all<BlockRow>()
  ).results ?? [];
  const scheduledKeys = new Set<string>();
  let queuedCount = 0;
  for (const b of activeBlocks) {
    if (b.status === "queued") queuedCount++;
    if (b.drugs_json) {
      try {
        const arr = JSON.parse(b.drugs_json) as Array<{ pubchem_cid?: number; dose_um?: number }>;
        for (const item of arr) {
          if (item.pubchem_cid != null) {
            scheduledKeys.add(`ACH-000757|${Number(item.pubchem_cid)}|${Number(item.dose_um ?? 0.5).toFixed(4)}`);
          }
        }
      } catch {
        // ignore
      }
    }
  }

  const smokeCid = 168312271;
  const smokeKey = buildScreenExpKey("logit_screen_v1", "ACH-000757", smokeCid, 0.5);
  const smokeReady = await db.prepare(
    "SELECT 1 AS verified FROM screen_entries WHERE exp_key = ? AND baseline_id = ? AND baseline_sha256 = ? AND baseline_file_sha256 = ? AND model_sha = ?"
  ).bind(smokeKey, manifest.baseline_id, A427_BASELINE_SHA256, manifest.baseline_file_sha256,
    manifest.model_sha || "6212145e0131").first();
  const unscheduled = uncovered.filter(
    (c) => !scheduledKeys.has(`ACH-000757|${Number(c.pubchem_cid)}|${Number(c.dose_um ?? 0.5).toFixed(4)}`)
  );
  const smokeItem = unscheduled.find((c) => Number(c.pubchem_cid) === smokeCid);
  if (!smokeReady && activeBlocks.length === 0 && smokeItem) {
    const drugsPayload = [{
      drug_name: smokeItem.drug_name,
      smiles: smokeItem.smiles,
      pubchem_cid: Number(smokeItem.pubchem_cid),
      dose_um: Number(smokeItem.dose_um ?? 0.5),
      dataset: manifest.dataset || "tahoe",
      cell_context: manifest.cell_context || "A-427",
      cell_depmap_id: (smokeItem.cell_depmap_id || "ACH-000757").toUpperCase(),
      baseline_id: manifest.baseline_id,
      baseline_asset: manifest.baseline_asset,
      baseline_sha256: A427_BASELINE_SHA256,
      baseline_file_sha256: manifest.baseline_file_sha256,
      model_revision: manifest.model_sha || "6212145e0131",
      campaign_id: manifest.campaign,
      bounty_id: 12,
    }];
    await db
      .prepare(
        `INSERT OR IGNORE INTO blocks
          (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
           source_credit, source_license, created_at, updated_at, campaign_id, bounty_id, dataset,
           baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256, drugs_json)
         VALUES ('a427-b005-s000-smoke-p12', 'logit_screen_v1', 'ACH-000757', 'A-427', 0, 1, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, 'A427-BREADTH-005', 12, 'tahoe', ?, ?, ?, ?, 0.5, ?, ?, ?)`
      )
      .bind(
        nowIso,
        nowIso,
        manifest.baseline_id,
        manifest.baseline_asset,
        A427_BASELINE_SHA256,
        manifest.baseline_file_sha256,
        manifest.model_sha || "6212145e0131",
        A427_BREADTH_005_MANIFEST_SHA256,
        JSON.stringify(drugsPayload)
      )
      .run();
    queuedCount += 1;
  } else if (smokeReady && queuedCount < 6 && unscheduled.length > 0) {
    const remaining = new Set(unscheduled);
    const panel = manifest.conditions.filter((c) => Number(c.pubchem_cid) !== smokeCid);
    const insertStmts: D1PreparedStatement[] = [];
    for (let off = 0; off < panel.length; off += A549_CHUNK_SIZE) {
      const slice = panel.slice(off, off + A549_CHUNK_SIZE).filter((c) => remaining.has(c));
      if (!slice.length) continue;
      // Match existing block IDs and make concurrent refills target the same primary key.
      const seq = 2 + off / A549_CHUNK_SIZE;
      const blockId = `a427-b005-s${String(seq).padStart(3, "0")}-p12`;
      const drugsPayload = slice.map((item) => ({
        drug_name: item.drug_name,
        smiles: item.smiles,
        pubchem_cid: Number(item.pubchem_cid),
        dose_um: Number(item.dose_um ?? 0.5),
        dataset: manifest.dataset || "tahoe",
        cell_context: manifest.cell_context || "A-427",
        cell_depmap_id: (item.cell_depmap_id || "ACH-000757").toUpperCase(),
        baseline_id: manifest.baseline_id,
        baseline_asset: manifest.baseline_asset,
        baseline_sha256: A427_BASELINE_SHA256,
        baseline_file_sha256: manifest.baseline_file_sha256,
        model_revision: manifest.model_sha || "6212145e0131",
        campaign_id: manifest.campaign,
        bounty_id: 12,
      }));
      insertStmts.push(
        db
          .prepare(
            `INSERT OR IGNORE INTO blocks
              (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
               source_credit, source_license, created_at, updated_at, campaign_id, bounty_id, dataset,
               baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256, drugs_json)
             VALUES (?, 'logit_screen_v1', 'ACH-000757', 'A-427', ?, ?, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, 'A427-BREADTH-005', 12, 'tahoe', ?, ?, ?, ?, 0.5, ?, ?, ?)`
          )
          .bind(
            blockId,
            off + 1,
            slice.length,
            nowIso,
            nowIso,
            manifest.baseline_id,
            manifest.baseline_asset,
            A427_BASELINE_SHA256,
            manifest.baseline_file_sha256,
            manifest.model_sha || "6212145e0131",
            A427_BREADTH_005_MANIFEST_SHA256,
            JSON.stringify(drugsPayload)
          )
      );
    }
    if (insertStmts.length > 0) {
      const writes = await db.batch(insertStmts);
      queuedCount += writes.reduce((n, r) => n + Number(r.meta.changes || 0), 0);
    }
  }

  return {
    campaign: manifest.campaign,
    bounty_id: 12,
    cell_context: manifest.cell_context || "A-427",
    cell_depmap_id: "ACH-000757",
    dose_um: 0.5,
    eligible_total: manifest.conditions.length,
    screened_unique: screened,
    remaining_eligible: Math.max(0, manifest.conditions.length - screened),
    queued_chunks: queuedCount,
  };
}

async function loadA549Comp003Manifest(env: Env, origin: string): Promise<A549BreadthManifest | null> {
  if (cachedA549Comp003Manifest) return cachedA549Comp003Manifest;
  if (!env.ASSETS) return null;
  try {
    const res = await env.ASSETS.fetch(new Request(new URL("/assets/data/a549_pdac_comparison_003.json", origin).toString()));
    if (!res.ok) return null;
    cachedA549Comp003Manifest = (await res.json()) as A549BreadthManifest;
    return cachedA549Comp003Manifest;
  } catch {
    return null;
  }
}

async function ensureA549Comp003Queue(
  env: Env,
  origin: string,
  { cidKeys, nameKeys }: CommittedScreenKeys
): Promise<{
  campaign: string;
  bounty_id: number;
  cell_context: string;
  cell_depmap_id: string;
  dose_um: number;
  eligible_total: number;
  screened_unique: number;
  remaining_eligible: number;
  queued_chunks: number;
}> {
  const db = env.DB;
  const nowIso = new Date().toISOString();
  const manifest = await loadA549Comp003Manifest(env, origin);
  if (!manifest) {
    return {
      campaign: "A549-PDAC-COMPARISON-003",
      bounty_id: 7,
      cell_context: "A549",
      cell_depmap_id: "ACH-000681",
      dose_um: 0.5,
      eligible_total: 448,
      screened_unique: 0,
      remaining_eligible: 448,
      queued_chunks: 0,
    };
  }

  const uncovered: A549BreadthManifest["conditions"] = [];
  let screened = 0;
  for (const cond of manifest.conditions) {
    const dep = (cond.cell_depmap_id || "ACH-000681").toUpperCase();
    const cid = Number(cond.pubchem_cid);
    const doseKey = Number(cond.dose_um ?? 0.5).toFixed(4);
    const isCovered =
      cidKeys.has(`${dep}|${cid}|${doseKey}`) ||
      nameKeys.has(`${dep}|${cond.drug_name.trim().toLowerCase()}|${doseKey}`);
    if (isCovered) {
      screened++;
    } else {
      uncovered.push(cond);
    }
  }

  const activeBlocks = (
    await db
      .prepare("SELECT * FROM blocks WHERE campaign_id = 'A549-PDAC-COMPARISON-003' AND status IN ('queued', 'leased')")
      .all<BlockRow>()
  ).results ?? [];
  const scheduledKeys = new Set<string>();
  let queuedCount = 0;
  for (const b of activeBlocks) {
    if (b.status === "queued") queuedCount++;
    if (b.drugs_json) {
      try {
        const arr = JSON.parse(b.drugs_json) as Array<{ pubchem_cid?: number; dose_um?: number }>;
        for (const item of arr) {
          if (item.pubchem_cid != null) {
            scheduledKeys.add(`ACH-000681|${Number(item.pubchem_cid)}|${Number(item.dose_um ?? 0.5).toFixed(4)}`);
          }
        }
      } catch {
        // ignore
      }
    }
  }

  if (queuedCount < 6 && uncovered.length > 0) {
    const unscheduled = uncovered.filter(
      (c) => !scheduledKeys.has(`ACH-000681|${Number(c.pubchem_cid)}|${Number(c.dose_um ?? 0.5).toFixed(4)}`)
    );
    if (unscheduled.length > 0) {
      const existingCountRow = await db
        .prepare("SELECT COUNT(*) AS cnt FROM blocks WHERE campaign_id = 'A549-PDAC-COMPARISON-003'")
        .first<{ cnt: number }>();
      let seq = Number(existingCountRow?.cnt ?? 0);
      const insertStmts: D1PreparedStatement[] = [];
      for (let off = 0; off < unscheduled.length; off += A549_CHUNK_SIZE) {
        const slice = unscheduled.slice(off, off + A549_CHUNK_SIZE);
        if (slice.length === 0) continue;
        seq++;
        const blockId = `a549-c003-s${String(seq).padStart(3, "0")}-p7`;
        const drugsPayload = slice.map((item) => ({
          drug_name: item.drug_name,
          smiles: item.smiles,
          pubchem_cid: Number(item.pubchem_cid),
          dose_um: Number(item.dose_um ?? 0.5),
          dataset: manifest.dataset || "tahoe",
          cell_context: manifest.cell_context || "A549",
          cell_depmap_id: (item.cell_depmap_id || "ACH-000681").toUpperCase(),
          baseline_id: manifest.baseline_id,
          baseline_asset: manifest.baseline_asset,
          baseline_sha256: manifest.baseline_file_sha256,
          baseline_file_sha256: manifest.baseline_file_sha256,
          model_revision: manifest.model_sha || "6212145e0131",
          campaign_id: manifest.campaign,
          bounty_id: 7,
        }));
        insertStmts.push(
          db
            .prepare(
              `INSERT OR IGNORE INTO blocks
                (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
                 source_credit, source_license, created_at, updated_at, campaign_id, bounty_id, dataset,
                 baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256, drugs_json)
               VALUES (?, 'logit_screen_v1', 'ACH-000681', 'A549', ?, ?, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, 'A549-PDAC-COMPARISON-003', 7, 'tahoe', ?, ?, ?, ?, 0.5, ?, ?, ?)`
            )
            .bind(
              blockId,
              off,
              slice.length,
              nowIso,
              nowIso,
              manifest.baseline_id,
              manifest.baseline_asset,
              manifest.baseline_file_sha256,
              manifest.baseline_file_sha256,
              manifest.model_sha || "6212145e0131",
              A549_COMP003_MANIFEST_SHA256,
              JSON.stringify(drugsPayload)
            )
        );
      }
      if (insertStmts.length > 0) {
        await db.batch(insertStmts);
        queuedCount += insertStmts.length;
      }
    }
  }

  return {
    campaign: manifest.campaign,
    bounty_id: 7,
    cell_context: manifest.cell_context || "A549",
    cell_depmap_id: "ACH-000681",
    dose_um: 0.5,
    eligible_total: manifest.conditions.length,
    screened_unique: screened,
    remaining_eligible: Math.max(0, manifest.conditions.length - screened),
    queued_chunks: queuedCount,
  };
}

async function loadA549BreadthManifest(env: Env, origin: string): Promise<A549BreadthManifest | null> {
  if (cachedA549Manifest) return cachedA549Manifest;
  if (!env.ASSETS) return null;
  try {
    const res = await env.ASSETS.fetch(new Request(new URL("/assets/data/a549_breadth_002.json", origin).toString()));
    if (!res.ok) return null;
    cachedA549Manifest = (await res.json()) as A549BreadthManifest;
    return cachedA549Manifest;
  } catch {
    return null;
  }
}

async function ensureA549BreadthQueue(
  env: Env,
  origin: string,
  { cidKeys, nameKeys }: CommittedScreenKeys
): Promise<{
  campaign: string;
  bounty_id: number;
  cell_context: string;
  cell_depmap_id: string;
  dose_um: number;
  eligible_total: number;
  screened_unique: number;
  remaining_eligible: number;
  queued_chunks: number;
}> {
  const db = env.DB;
  const nowIso = new Date().toISOString();
  const manifest = await loadA549BreadthManifest(env, origin);
  if (!manifest) {
    return {
      campaign: "A549-BREADTH-002",
      bounty_id: 6,
      cell_context: "A549",
      cell_depmap_id: "ACH-000681",
      dose_um: 0.05,
      eligible_total: 448,
      screened_unique: 0,
      remaining_eligible: 448,
      queued_chunks: 0,
    };
  }

  const uncovered: A549BreadthManifest["conditions"] = [];
  let screened = 0;
  for (const cond of manifest.conditions) {
    const dep = (cond.cell_depmap_id || "ACH-000681").toUpperCase();
    const cid = Number(cond.pubchem_cid);
    const doseKey = Number(cond.dose_um ?? 0.05).toFixed(4);
    const isCovered =
      cidKeys.has(`${dep}|${cid}|${doseKey}`) ||
      nameKeys.has(`${dep}|${cond.drug_name.trim().toLowerCase()}|${doseKey}`);
    if (isCovered) {
      screened++;
    } else {
      uncovered.push(cond);
    }
  }

  const activeBlocks = (
    await db
      .prepare("SELECT * FROM blocks WHERE campaign_id = 'A549-BREADTH-002' AND status IN ('queued', 'leased')")
      .all<BlockRow>()
  ).results ?? [];
  const scheduledKeys = new Set<string>();
  let queuedCount = 0;
  for (const b of activeBlocks) {
    if (b.status === "queued") queuedCount++;
    if (b.drugs_json) {
      try {
        const arr = JSON.parse(b.drugs_json) as Array<{ pubchem_cid?: number; dose_um?: number }>;
        for (const item of arr) {
          if (item.pubchem_cid != null) {
            scheduledKeys.add(`ACH-000681|${Number(item.pubchem_cid)}|${Number(item.dose_um ?? 0.05).toFixed(4)}`);
          }
        }
      } catch {
        // ignore
      }
    }
  }

  if (queuedCount < 6 && uncovered.length > 0) {
    const unscheduled = uncovered.filter(
      (c) => !scheduledKeys.has(`ACH-000681|${Number(c.pubchem_cid)}|${Number(c.dose_um ?? 0.05).toFixed(4)}`)
    );
    if (unscheduled.length > 0) {
      const existingCountRow = await db
        .prepare("SELECT COUNT(*) AS cnt FROM blocks WHERE campaign_id = 'A549-BREADTH-002'")
        .first<{ cnt: number }>();
      let seq = Number(existingCountRow?.cnt ?? 0);
      const insertStmts: D1PreparedStatement[] = [];
      for (let off = 0; off < unscheduled.length; off += A549_CHUNK_SIZE) {
        const slice = unscheduled.slice(off, off + A549_CHUNK_SIZE);
        if (slice.length === 0) continue;
        seq++;
        const blockId = `a549-b002-s${String(seq).padStart(3, "0")}-p6`;
        const drugsPayload = slice.map((item) => ({
          drug_name: item.drug_name,
          smiles: item.smiles,
          pubchem_cid: Number(item.pubchem_cid),
          dose_um: Number(item.dose_um ?? 0.05),
          dataset: manifest.dataset || "tahoe",
          cell_context: manifest.cell_context || "A549",
          cell_depmap_id: (item.cell_depmap_id || "ACH-000681").toUpperCase(),
          baseline_id: manifest.baseline_id,
          baseline_asset: manifest.baseline_asset,
          baseline_sha256: manifest.baseline_file_sha256,
          baseline_file_sha256: manifest.baseline_file_sha256,
          model_revision: manifest.model_sha || "6212145e0131",
          campaign_id: manifest.campaign,
          bounty_id: 6,
        }));
        insertStmts.push(
          db
            .prepare(
              `INSERT OR IGNORE INTO blocks
                (block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, entry_count, packed_bytes,
                 source_credit, source_license, created_at, updated_at, campaign_id, bounty_id, dataset,
                 baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256, drugs_json)
               VALUES (?, 'logit_screen_v1', 'ACH-000681', 'A549', ?, ?, 'queued', 0, 0, NULL, 'CC0-1.0', ?, ?, 'A549-BREADTH-002', 6, 'tahoe', ?, ?, ?, ?, 0.05, ?, ?, ?)`
            )
            .bind(
              blockId,
              off,
              slice.length,
              nowIso,
              nowIso,
              manifest.baseline_id,
              manifest.baseline_asset,
              manifest.baseline_file_sha256,
              manifest.baseline_file_sha256,
              manifest.model_sha || "6212145e0131",
              A549_BREADTH_MANIFEST_SHA256,
              JSON.stringify(drugsPayload)
            )
        );
      }
      if (insertStmts.length > 0) {
        await db.batch(insertStmts);
        queuedCount += insertStmts.length;
      }
    }
  }

  return {
    campaign: manifest.campaign,
    bounty_id: 6,
    cell_context: manifest.cell_context || "A549",
    cell_depmap_id: "ACH-000681",
    dose_um: 0.05,
    eligible_total: manifest.conditions.length,
    screened_unique: screened,
    remaining_eligible: Math.max(0, manifest.conditions.length - screened),
    queued_chunks: queuedCount,
  };
}

async function refreshBreadthQueues(env: Env, origin: string) {
  const covered = await getCommittedScreenKeys(env.DB);
  return Promise.all([
    ensurePdacBreadthQueue(env, origin, covered),
    ensureA549BreadthQueue(env, origin, covered),
    ensureA549Comp003Queue(env, origin, covered),
    ensurePdacBreadthQueue(env, origin, covered, PDAC004_CFG),
    ensureA427Breadth005Queue(env, origin, covered),
  ]);
}

async function handleGetBlocks(env: Env, origin: string): Promise<Response> {
  const db = env.DB;
  const nowIso = new Date().toISOString();
  await reclaimExpiredBlockLeases(db, nowIso);
  const [pdacStats, a549Stats, a549CompStats, pdac004Stats, a427Stats] = await refreshBreadthQueues(env, origin);

  const [agg, screenCnt, rowsRes] = await Promise.all([
    db
      .prepare(
        `SELECT
           SUM(CASE WHEN status = 'queued' THEN 1 ELSE 0 END) AS queued,
           SUM(CASE WHEN status = 'leased' THEN 1 ELSE 0 END) AS leased,
           SUM(CASE WHEN status = 'done' THEN 1 ELSE 0 END) AS done,
           COUNT(*) AS total_blocks
         FROM blocks`
      )
      .first<{ queued: number; leased: number; done: number; total_blocks: number }>(),
    db.prepare("SELECT COUNT(*) AS cnt FROM screen_entries").first<{ cnt: number }>(),
    db.prepare("SELECT block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, lease_id, leased_by, lease_expires_at, entry_count, packed_bytes, source_credit, source_license, completed_at, created_at, updated_at, campaign_id, bounty_id, dataset, baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256 FROM blocks ORDER BY block_id ASC LIMIT 500").all<BlockRow>(),
  ]);

  return jsonResponse(
    {
      summary: {
        queued: Number(agg?.queued ?? 0),
        leased: Number(agg?.leased ?? 0),
        done: Number(agg?.done ?? 0),
        total_blocks: Number(agg?.total_blocks ?? 0),
        total_screen_entries: Number(screenCnt?.cnt ?? 0),
      },
      pdac_breadth_001: pdacStats,
      a549_breadth_002: a549Stats,
      a549_pdac_comparison_003: a549CompStats,
      pdac_dose_comparison_004: pdac004Stats,
      blocks: rowsRes.results ?? [],
    },
    200,
    { "Cache-Control": "public, max-age=5" }
  );
}

async function handleGetBlockById(db: D1Database, blockId: string): Promise<Response> {
  const block = await db
    .prepare("SELECT block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status, lease_id, leased_by, lease_expires_at, entry_count, packed_bytes, source_credit, source_license, completed_at, created_at, updated_at, campaign_id, bounty_id, dataset, baseline_id, baseline_asset, baseline_sha256, baseline_file_sha256, dose_um, model_revision, manifest_sha256 FROM blocks WHERE block_id = ?")
    .bind(blockId)
    .first<BlockRow>();
  if (!block) {
    return jsonResponse({ ok: false, error: "Block not found" }, 404);
  }
  const entries = (
    await db
      .prepare("SELECT exp_key, cell_name, drug_name, pubchem_cid, dose_um, baseline_id, baseline_sha256, baseline_file_sha256, model_sha, repeat_count, worker_handle, created_at FROM screen_entries WHERE block_id = ? ORDER BY created_at DESC LIMIT 250")
      .bind(blockId)
      .all<Record<string, unknown>>()
  ).results ?? [];

  return jsonResponse(
    {
      ok: true,
      block,
      receipt_count: entries.length,
      receipts: entries.map((e) => ({
        ...e,
        receipt_url: `/screen/${encodeURIComponent(String(e.exp_key))}`,
        api_url: `/api/screens/${encodeURIComponent(String(e.exp_key))}`,
      })),
    },
    200,
    { "Cache-Control": "no-store" }
  );
}

async function handleLeaseBlocks(
  env: Env,
  origin: string,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const db = env.DB;
  const handle = typeof body.worker_handle === "string" ? body.worker_handle.trim() : "";
  if (!HANDLE_RE.test(handle)) {
    return { status: 400, payload: { error: "Invalid worker_handle (alphanumeric, -, _, max 39 chars)" } };
  }

  const plan = resolveBlockLeasePlan(body);
  const cellDepmapIds = parseStringFilterList(body.cell_depmap_ids);

  const now = new Date();
  const nowIso = now.toISOString();
  const expiresAt = new Date(now.getTime() + plan.ttlMs).toISOString();
  const leaseId = randomId("blklease");

  // 1. Atomically reclaim expired block leases & ensure durable campaign queues are populated
  await reclaimExpiredBlockLeases(db, nowIso);
  await refreshBreadthQueues(env, origin);

  const campaignFilter = typeof body.campaign_id === "string" && body.campaign_id.trim() ? body.campaign_id.trim().slice(0, 64) : null;
  const includeOptIn = body.include_opt_in === true || body.include_opt_in === "true";
  const fetchLimit = Math.min(64, plan.count * 3 + 6);

  // 2. Evidence-prioritized block dispatch: clean RDKit Wet-Lab Calibration (WETLAB-CAL-007) ->
  // explicit /run Speedrun requests -> active cancer-line breadth campaigns.
  // Legacy unversioned K562 blocks are opt-in only (not auto-dispatched to default volunteers).
  const orderSql = `ORDER BY
    CASE
      WHEN campaign_id = 'WETLAB-CAL-007' THEN 0
      WHEN block_id LIKE 'run-speedrun-%' THEN 1
      WHEN campaign_id = 'PDAC-BREADTH-001' THEN 2
      WHEN campaign_id = 'A549-BREADTH-002' THEN 3
      WHEN campaign_id = 'A549-PDAC-COMPARISON-003' THEN 4
      WHEN campaign_id = 'PDAC-DOSE-COMPARISON-004' THEN 5
      WHEN campaign_id = 'A427-BREADTH-005' THEN 6
      WHEN campaign_id = 'CROSS-LINE-DOSE-006' THEN 7
      ELSE 8
    END ASC,
    block_id ASC`;

  let candidates: BlockRow[] = [];
  if (cellDepmapIds && cellDepmapIds.length > 0) {
    const upperCells = Array.from(new Set(cellDepmapIds.map((c) => c.toUpperCase())));
    const placeholders = upperCells.map(() => "?").join(", ");
    const campClause = campaignFilter ? "AND (campaign_id IN (?, 'WETLAB-CAL-007', 'A549-BREADTH-002', 'A549-PDAC-COMPARISON-003', 'PDAC-DOSE-COMPARISON-004', 'A427-BREADTH-005') OR block_id LIKE 'run-speedrun-%')" : "";
    const binds = campaignFilter ? [...upperCells, campaignFilter, fetchLimit] : [...upperCells, fetchLimit];
    const res = await db
      .prepare(
        `SELECT * FROM blocks
         WHERE status = 'queued'
           AND UPPER(cell_depmap_id) IN (${placeholders})
           ${campClause}
         ${orderSql}
         LIMIT ?`
      )
      .bind(...binds)
      .all<BlockRow>();
    candidates = res.results ?? [];
  } else {
    const campClause = campaignFilter
      ? "AND (campaign_id IN (?, 'WETLAB-CAL-007', 'A549-BREADTH-002', 'A549-PDAC-COMPARISON-003', 'PDAC-DOSE-COMPARISON-004', 'A427-BREADTH-005') OR block_id LIKE 'run-speedrun-%')"
      : includeOptIn
      ? ""
      : "AND dataset IS NOT NULL AND UPPER(cell_name) != 'K562'";
    const binds = campaignFilter ? [campaignFilter, fetchLimit] : [fetchLimit];
    const res = await db
      .prepare(
        `SELECT * FROM blocks
         WHERE status = 'queued'
           ${campClause}
         ${orderSql}
         LIMIT ?`
      )
      .bind(...binds)
      .all<BlockRow>();
    candidates = res.results ?? [];
  }

  if (candidates.length === 0) {
    return {
      status: 200,
      payload: {
        ok: true,
        lease_id: leaseId,
        worker_handle: handle,
        duration: plan.duration,
        ttl_minutes: plan.ttlMinutes,
        lease_expires_at: expiresAt,
        dispatch_policy: "evidence_prioritized_blocks_v2",
        count: 0,
        blocks: [],
      },
    };
  }

  // 3. Filter out empty candidate slices BEFORE claiming (never reserve a worker for 0 uncovered drugs!)
  const { cidKeys, nameKeys } = await getCommittedScreenKeys(db);
  const hasRdkitV2Block = candidates.some((b) => b.mode === "logit_screen_v2_rdkit" || b.campaign_id === "WETLAB-CAL-007");
  const rdkitV2CidKeys = new Set<string>();
  const rdkitV2NameKeys = new Set<string>();
  if (hasRdkitV2Block) {
    const v2Rows = (
      await db
        .prepare("SELECT cell_depmap_id, pubchem_cid, drug_name, dose_um FROM screen_entries WHERE mode = 'logit_screen_v2_rdkit'")
        .all<{ cell_depmap_id: string; pubchem_cid: number | null; drug_name: string; dose_um: number }>()
    ).results ?? [];
    for (const r of v2Rows) {
      const cell = (r.cell_depmap_id || "").trim().toUpperCase();
      const dose = Number(r.dose_um ?? 0.05).toFixed(4);
      if (r.pubchem_cid != null && Number.isFinite(Number(r.pubchem_cid))) {
        rdkitV2CidKeys.add(`${cell}|${Number(r.pubchem_cid)}|${dose}`);
      }
      const nm = (r.drug_name || "").trim().toLowerCase();
      if (nm) rdkitV2NameKeys.add(`${cell}|${nm}|${dose}`);
    }
  }
  const hasLegacyA549 = candidates.some((b) => !b.drugs_json && (b.cell_name || "").trim().toUpperCase() === "A549");
  const wetlabCatalog = hasLegacyA549 ? await loadWetlabCatalog(env, origin) : null;

  const runnablePairs: Array<{ block: BlockRow; drugs: Record<string, unknown>[] }> = [];
  const emptyBlockIds: string[] = [];

  for (const b of candidates) {
    if (runnablePairs.length >= plan.count) break;
    let drugs: Record<string, unknown>[] = [];
    if (b.drugs_json) {
      try {
        const parsed = JSON.parse(b.drugs_json) as Array<Record<string, unknown>>;
        const dep = (b.cell_depmap_id || "").trim().toUpperCase();
        const useV2Keys = b.mode === "logit_screen_v2_rdkit" || b.campaign_id === "WETLAB-CAL-007";
        const activeCidKeys = useV2Keys ? rdkitV2CidKeys : cidKeys;
        const activeNameKeys = useV2Keys ? rdkitV2NameKeys : nameKeys;
        drugs = parsed.filter((d) => {
          const cid = d.pubchem_cid != null ? Number(d.pubchem_cid) : null;
          const nm = String(d.drug_name || d.drug || "").trim().toLowerCase();
          const doseKey = Number(d.dose_um ?? b.dose_um ?? 0.5).toFixed(4);
          if (cid != null && activeCidKeys.has(`${dep}|${cid}|${doseKey}`)) return false;
          if (nm && activeNameKeys.has(`${dep}|${nm}|${doseKey}`)) return false;
          return true;
        });
      } catch {
        drugs = [];
      }
    } else {
      drugs = populateBlockDrugs(b, {
        tahoeMeasuredDrugs: wetlabCatalog?.tahoeDrugs ?? null,
      }) as unknown as Record<string, unknown>[];
    }

    if (drugs.length === 0) {
      emptyBlockIds.push(b.block_id);
      continue;
    }
    runnablePairs.push({ block: b, drugs });
  }

  if (emptyBlockIds.length > 0) {
    await db.batch(
      emptyBlockIds.map((id) =>
        db
          .prepare("UPDATE blocks SET status = 'done', completed_at = ?, updated_at = ? WHERE block_id = ? AND status = 'queued'")
          .bind(nowIso, nowIso, id)
      )
    );
  }

  if (runnablePairs.length === 0) {
    return {
      status: 200,
      payload: {
        ok: true,
        lease_id: leaseId,
        worker_handle: handle,
        duration: plan.duration,
        ttl_minutes: plan.ttlMinutes,
        lease_expires_at: expiresAt,
        count: 0,
        blocks: [],
      },
    };
  }

  // 4. Atomically claim each runnable block guarded by `status = 'queued'`
  const claimStmts = runnablePairs.map(({ block }) =>
    db
      .prepare(
        `UPDATE blocks
         SET status = 'leased',
             lease_id = ?,
             leased_by = ?,
             lease_expires_at = ?,
             updated_at = ?
         WHERE block_id = ?
           AND status = 'queued'`
      )
      .bind(leaseId, handle, expiresAt, nowIso, block.block_id)
  );
  const claimResults = await db.batch(claimStmts);

  const claimedBlocks: Array<Record<string, unknown>> = [];
  for (let i = 0; i < runnablePairs.length; i++) {
    if (Number(claimResults[i]?.meta?.changes ?? 0) > 0) {
      const { block, drugs } = runnablePairs[i];
      const { drugs_json: _omit, ...blockClean } = block;
      claimedBlocks.push({
        ...blockClean,
        status: "leased",
        lease_id: leaseId,
        leased_by: handle,
        lease_expires_at: expiresAt,
        updated_at: nowIso,
        drug_count: drugs.length,
        drugs,
      });
    }
  }

  const catalogFingerprint = claimedBlocks
    .map((b) => `${b.block_id}:${((b.drugs as Array<Record<string, unknown>>) || []).map((d) => `${d.drug_name}=${d.smiles}`).join(",")}`)
    .join("|");
  const catalogSha256 = (await sha256Hex(catalogFingerprint)).slice(0, 16);

  return {
    status: 200,
    payload: {
      ok: true,
      lease_id: leaseId,
      worker_handle: handle,
      duration: plan.duration,
      ttl_minutes: plan.ttlMinutes,
      lease_expires_at: expiresAt,
      dispatch_policy: "evidence_prioritized_blocks_v2",
      dispatch_note: "Default Tier-1 blocks prioritize exact 0.05 uM RDKit wet-lab calibration (WETLAB-CAL-007) and active cancer-line queues; legacy unversioned K562 blocks are opt-in only.",
      count: claimedBlocks.length,
      catalog_sha256: catalogSha256,
      ...(claimedBlocks.length > 0 ? { block: claimedBlocks[0] } : {}),
      blocks: claimedBlocks,
    },
  };
}

async function handleSubmitBlocks(
  db: D1Database,
  body: Record<string, unknown>,
  rawByteLength: number
): Promise<{ status: number; payload: Record<string, unknown> }> {
  const validated = validateLogitScreenPayload(body);
  if (!validated.ok) {
    return { status: 400, payload: { ok: false, error: validated.error } };
  }

  const nowIso = new Date().toISOString();
  const packedBytes = rawByteLength > 0 ? rawByteLength : JSON.stringify(body).length;

  // Ensure contributor row exists
  await db
    .prepare(
      `INSERT INTO contributors (handle, gpu_model, tasks_submitted, consensus_matches, points, medallion_tier, last_seen_at)
       VALUES (?, ?, 0, 0, 0, 'Bronze', ?)
       ON CONFLICT(handle) DO UPDATE SET gpu_model = excluded.gpu_model, last_seen_at = excluded.last_seen_at`
    )
    .bind(validated.worker_handle, validated.gpu_model, nowIso)
    .run();

  // Deduplicated batch insert via INSERT OR IGNORE on deterministic exp_key;
  // replays increment `repeat_count` ONLY (visible replication credit, never inflating unique coverage).
  const reqBaselineId = typeof body.baseline_id === "string" && body.baseline_id.trim() ? body.baseline_id.trim().slice(0, 80) : null;
  const reqBaselineSha = typeof body.baseline_sha256 === "string" && body.baseline_sha256.trim() ? body.baseline_sha256.trim().slice(0, 80) : null;
  const reqBaselineFileSha = typeof body.baseline_file_sha256 === "string" && body.baseline_file_sha256.trim() ? body.baseline_file_sha256.trim().slice(0, 80) : null;
  const reqModelSha = typeof body.model_sha === "string" && body.model_sha.trim() ? body.model_sha.trim().slice(0, 64) : null;
  const reqCampaignId = typeof body.campaign_id === "string" && body.campaign_id.trim() ? body.campaign_id.trim().slice(0, 64) : null;
  const isPartialCheckpoint = body.partial === true;

  let inserted = 0;
  let skippedDuplicates = validated.intra_batch_duplicates;
  const attempted = validated.entries.length + validated.intra_batch_duplicates;
  const CHUNK_SIZE = 50;

  for (let offset = 0; offset < validated.entries.length; offset += CHUNK_SIZE) {
    const chunk = validated.entries.slice(offset, offset + CHUNK_SIZE);
    const stmts = chunk.map((e) =>
      db
        .prepare(
          `INSERT OR IGNORE INTO screen_entries
           (exp_key, block_id, mode, cell_depmap_id, cell_name, drug_name, pubchem_cid, dose_um,
            pathway_12_json, compact_genes_json, worker_handle, source_credit, source_license,
            baseline_id, baseline_sha256, baseline_file_sha256, model_sha, campaign_id, repeat_count, created_at)
           VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 1, ?)`
        )
        .bind(
          e.exp_key,
          validated.block_id,
          e.mode,
          e.cell_depmap_id,
          e.cell_name,
          e.drug_name,
          e.pubchem_cid,
          e.dose_um,
          JSON.stringify(e.pathway_12),
          JSON.stringify(e.compact_genes),
          validated.worker_handle,
          validated.source_credit,
          validated.source_license,
          reqBaselineId,
          reqBaselineSha,
          reqBaselineFileSha,
          reqModelSha,
          reqCampaignId,
          nowIso
        )
    );
    const batchRes = await db.batch(stmts);
    const replayKeys: string[] = [];
    for (let i = 0; i < batchRes.length; i++) {
      if (Number(batchRes[i].meta.changes ?? 0) > 0) {
        inserted++;
      } else {
        skippedDuplicates++;
        replayKeys.push(chunk[i].exp_key);
      }
    }
    if (replayKeys.length > 0) {
      await db.batch(
        replayKeys.map((k) =>
          db
            .prepare(
              `UPDATE screen_entries
               SET repeat_count = COALESCE(repeat_count, 1) + 1,
                   baseline_id = COALESCE(baseline_id, ?),
                   baseline_sha256 = COALESCE(baseline_sha256, ?),
                   baseline_file_sha256 = COALESCE(baseline_file_sha256, ?),
                   model_sha = COALESCE(model_sha, ?),
                   campaign_id = COALESCE(campaign_id, ?)
               WHERE exp_key = ?`
            )
            .bind(reqBaselineId, reqBaselineSha, reqBaselineFileSha, reqModelSha, reqCampaignId, k)
        )
      );
    }
  }

  // Mark block done if block_id was provided and exists (unless partial checkpoint)
  let blockStatus: string | null = null;
  let blockTransitionedToDone = false;

  if (validated.block_id) {
    const existingBlock = await db
      .prepare("SELECT block_id, status FROM blocks WHERE block_id = ?")
      .bind(validated.block_id)
      .first<{ block_id: string; status: string }>();

    if (existingBlock) {
      if (isPartialCheckpoint && existingBlock.status !== "done") {
        await db
          .prepare(
            `UPDATE blocks
             SET entry_count = entry_count + ?,
                 packed_bytes = packed_bytes + ?,
                 updated_at = ?
             WHERE block_id = ?`
          )
          .bind(inserted, packedBytes, nowIso, validated.block_id)
          .run();
        blockStatus = existingBlock.status;
      } else if (existingBlock.status !== "done") {
        await db
          .prepare(
            `UPDATE blocks
             SET status = 'done',
                 lease_id = NULL,
                 leased_by = ?,
                 lease_expires_at = NULL,
                 entry_count = entry_count + ?,
                 packed_bytes = packed_bytes + ?,
                 source_credit = COALESCE(?, source_credit),
                 source_license = ?,
                 completed_at = ?,
                 updated_at = ?
             WHERE block_id = ?`
          )
          .bind(
            validated.worker_handle,
            inserted,
            packedBytes,
            validated.source_credit,
            validated.source_license,
            nowIso,
            nowIso,
            validated.block_id
          )
          .run();
        blockTransitionedToDone = true;
        blockStatus = "done";
      } else if (inserted > 0) {
        await db
          .prepare(
            `UPDATE blocks
             SET entry_count = entry_count + ?,
                 packed_bytes = packed_bytes + ?,
                 updated_at = ?
             WHERE block_id = ?`
          )
          .bind(inserted, packedBytes, nowIso, validated.block_id)
          .run();
        blockStatus = "done";
      } else {
        blockStatus = "done";
      }
    } else {
      blockStatus = "external_import";
    }
  }

  const rewardPoints = calculateBlockSubmitPoints({
    hasBlockId: Boolean(validated.block_id),
    blockTransitionedToDone,
    insertedCount: inserted,
  });

  if (rewardPoints > 0 || inserted > 0) {
    const cur = await db
      .prepare("SELECT points FROM contributors WHERE handle = ?")
      .bind(validated.worker_handle)
      .first<{ points: number }>();
    const nextPts = Number(cur?.points ?? 0) + rewardPoints;
    const tier = computeMedallionTier(nextPts);
    await db
      .prepare(
        `UPDATE contributors
         SET tasks_submitted = tasks_submitted + ?,
             consensus_matches = consensus_matches + ?,
             points = ?,
             medallion_tier = ?,
             last_seen_at = ?
         WHERE handle = ?`
      )
      .bind(
        blockTransitionedToDone ? 1 : inserted > 0 ? 1 : 0,
        blockTransitionedToDone ? 1 : 0,
        nextPts,
        tier,
        nowIso,
        validated.worker_handle
      )
      .run();
  }

  return {
    status: 200,
    payload: {
      ok: true,
      schema: LOGIT_SCREEN_SCHEMA,
      worker_handle: validated.worker_handle,
      block_id: validated.block_id,
      block_status: blockStatus,
      partial: isPartialCheckpoint,
      attempted,
      accepted_new: inserted,
      duplicate_replays: skippedDuplicates,
      inserted,
      skipped_duplicates: skippedDuplicates,
      reward_points: rewardPoints,
      receipt_urls: validated.entries.slice(0, 50).map((e) => `/screen/${encodeURIComponent(e.exp_key)}`),
    },
  };
}

async function handleMapPanel(db: D1Database, url: URL): Promise<Response> {
  const tier = url.searchParams.get("tier");
  const cursor = url.searchParams.get("after") || "";
  const cells = CAMPAIGN_LINES.map(line => line.cell.toLowerCase());
  const drugs = CAMPAIGN_DRUGS.map(drug => drug.toLowerCase());
  const marks = (items: string[]) => items.map(() => "?").join(", ");
  const pageSize = 128;
  if (tier === "fast") {
    const { results } = await db.prepare(
      `SELECT exp_key, cell_name, drug_name, dose_um, pubchem_cid, worker_handle, repeat_count,
              baseline_id, baseline_sha256, created_at FROM screen_entries
       WHERE exp_key > ? AND lower(trim(cell_name)) IN (${marks(cells)})
         AND lower(trim(drug_name)) IN (${marks(drugs)}) AND mode = 'logit_screen_v1'
       ORDER BY exp_key LIMIT ?`
    ).bind(cursor, ...cells, ...drugs, pageSize + 1).all<ScreenEntryRow>();
    const rows = results.slice(0, pageSize).map(r => ({ ...r, receipt_url: "/screen/" + encodeURIComponent(r.exp_key) }));
    return jsonResponse({ rows, next_cursor: results.length > pageSize ? rows[pageSize - 1].exp_key : null }, 200, { "Cache-Control": "public, max-age=8" });
  }
  if (tier !== "full") return jsonResponse({ error: "Choose tier fast or full." }, 400);
  const { results } = await db.prepare(
    `SELECT id, dataset, cell_context, perturbation_type, perturbation_json, consensus_at
     FROM tasks WHERE id > ? AND ${PUBLISHED_STATUS_SQL}
       AND lower(trim(cell_context)) IN (${marks(cells)}) AND perturbation_type IN ('drug','bounty')
     ORDER BY id LIMIT ?`
  ).bind(cursor, ...cells, pageSize + 1).all<TaskRow>();
  const page = results.slice(0, pageSize);
  const rows = page.flatMap(t => {
    const names = extractDrugNames(t.perturbation_json, t.perturbation_type);
    if (names.length !== 1 || !drugs.includes(names[0].toLowerCase())) return [];
    const p = JSON.parse(t.perturbation_json);
    return [{
      id: t.id, dataset: t.dataset, cell_context: t.cell_context, perturbation_type: t.perturbation_type,
      label: perturbationLabel(t.perturbation_json, t.id),
      perturbation: { drug: names[0], dose: p.dose },
      baseline_id: p.baseline_id ?? null, baseline_sha256: p.baseline_sha256 ?? null,
      consensus_at: t.consensus_at,
    }];
  });
  return jsonResponse({ rows, next_cursor: results.length > pageSize ? page[pageSize - 1].id : null }, 200, { "Cache-Control": "public, max-age=8" });
}

async function handleGetResultsScreens(db: D1Database): Promise<Response> {
  // Compact positional array feed of all live Tier 1 Speedruns (<5 ms Worker CPU, edge-cached 60s)
  const rows = (
    await db
      .prepare(
        `SELECT exp_key, drug_name, cell_name, dose_um, pathway_12_json,
                worker_handle, source_credit, source_license, created_at
         FROM screen_entries
         ORDER BY created_at DESC
         LIMIT 10000`
      )
      .all<{
        exp_key: string;
        drug_name: string;
        cell_name: string;
        dose_um: number | null;
        pathway_12_json: string | null;
        worker_handle: string | null;
        source_credit: string | null;
        source_license: string | null;
        created_at: string | null;
      }>()
  ).results ?? [];

  return jsonResponse(
    {
      ok: true,
      total: rows.length,
      fields: ["exp_key", "drug_name", "cell_name", "dose_um", "pathway_12_json", "worker_handle", "source_credit", "source_license", "created_at"],
      rows: rows.map((r) => [
        r.exp_key,
        r.drug_name,
        r.cell_name,
        r.dose_um,
        r.pathway_12_json,
        r.worker_handle,
        r.source_credit,
        r.source_license,
        r.created_at,
      ]),
    },
    200,
    { "Cache-Control": "public, max-age=60" }
  );
}

async function handleGetScreens(db: D1Database, url: URL): Promise<Response> {
  const cellFilter = (url.searchParams.get("cell") || "").trim();
  const drugFilter = (url.searchParams.get("drug") || "").trim();
  const blockFilter = (url.searchParams.get("block_id") || "").trim();
  const rawLimit = Number(url.searchParams.get("limit") ?? 100);
  const limit = Number.isFinite(rawLimit) ? Math.max(1, Math.min(500, Math.floor(rawLimit))) : 100;

  const clauses: string[] = [];
  const binds: unknown[] = [];

  if (cellFilter) {
    clauses.push("(LOWER(cell_name) = LOWER(?) OR LOWER(cell_depmap_id) = LOWER(?))");
    binds.push(cellFilter, cellFilter);
  }
  if (drugFilter) {
    clauses.push("LOWER(drug_name) LIKE LOWER(?)");
    binds.push(`%${drugFilter}%`);
  }
  if (blockFilter) {
    clauses.push("block_id = ?");
    binds.push(blockFilter);
  }

  const whereSql = clauses.length > 0 ? `WHERE ${clauses.join(" AND ")}` : "";
  const rows = (
    await db
      .prepare(
        `SELECT * FROM screen_entries
         ${whereSql}
         ORDER BY created_at DESC
         LIMIT ?`
      )
      .bind(...binds, limit)
      .all<ScreenEntryRow>()
  ).results ?? [];

  const entries = rows.map((r) => {
    let pathway12: number[] = [];
    let compactGenes: Record<string, unknown> = { top_up: [], top_down: [] };
    try {
      pathway12 = JSON.parse(r.pathway_12_json);
    } catch {
      pathway12 = [];
    }
    try {
      compactGenes = JSON.parse(r.compact_genes_json);
    } catch {
      compactGenes = { top_up: [], top_down: [] };
    }
    return {
      exp_key: r.exp_key,
      block_id: r.block_id,
      mode: r.mode,
      cell_depmap_id: r.cell_depmap_id,
      cell_name: r.cell_name,
      drug_name: r.drug_name,
      pubchem_cid: r.pubchem_cid,
      dose_um: r.dose_um,
      pathway_12: pathway12,
      compact_genes: compactGenes,
      worker_handle: r.worker_handle,
      source_credit: r.source_credit,
      source_license: r.source_license,
      baseline_id: r.baseline_id ?? null,
      baseline_sha256: r.baseline_sha256 ?? null,
      baseline_file_sha256: r.baseline_file_sha256 ?? null,
      model_sha: r.model_sha ?? null,
      campaign_id: r.campaign_id ?? null,
      repeat_count: Number(r.repeat_count ?? 1),
      receipt_url: `/screen/${encodeURIComponent(r.exp_key)}`,
      api_receipt_url: `/api/screens/${encodeURIComponent(r.exp_key)}`,
      created_at: r.created_at,
    };
  });

  return jsonResponse(
    {
      count: entries.length,
      epistemic_notice: "In Silico Fast Logit Screen Prediction Only — Not Full 8,192-Token Verification, Not Wet-Lab Ground Truth, Not Medical Advice",
      entries,
    },
    200,
    { "Cache-Control": "public, max-age=15" }
  );
}

async function handleGetScreenByKey(db: D1Database, expKey: string): Promise<Response> {
  const r = await db
    .prepare("SELECT * FROM screen_entries WHERE exp_key = ?")
    .bind(expKey)
    .first<ScreenEntryRow>();
  if (!r) {
    return jsonResponse({ ok: false, error: "Fast screen receipt not found" }, 404);
  }
  let pathway12: number[] = [];
  let compactGenes: Record<string, unknown> = { top_up: [], top_down: [] };
  try { pathway12 = JSON.parse(r.pathway_12_json); } catch { pathway12 = []; }
  try { compactGenes = JSON.parse(r.compact_genes_json); } catch { compactGenes = { top_up: [], top_down: [] }; }
  return jsonResponse(
    {
      ok: true,
      in_silico_prediction: true,
      evidence_tier: "tier1_fast_logit_screen",
      epistemic_notice: "In Silico Fast Logit Screen Prediction Only — Not Full 8,192-Token Verification, Not Wet-Lab Ground Truth, Not Medical Advice",
      units: "Worker gene score in natural-log units: ln P(gene | prompt, +) - ln P(gene | prompt, -)",
      exp_key: r.exp_key,
      block_id: r.block_id,
      campaign_id: r.campaign_id ?? null,
      mode: r.mode,
      cell_depmap_id: r.cell_depmap_id,
      cell_name: r.cell_name,
      drug_name: r.drug_name,
      pubchem_cid: r.pubchem_cid,
      dose_um: r.dose_um,
      pathway_12: pathway12,
      compact_genes: compactGenes,
      worker_handle: r.worker_handle,
      source_credit: r.source_credit,
      source_license: r.source_license,
      baseline_id: r.baseline_id ?? null,
      baseline_sha256: r.baseline_sha256 ?? null,
      baseline_file_sha256: r.baseline_file_sha256 ?? null,
      model_sha: r.model_sha ?? null,
      repeat_count: Number(r.repeat_count ?? 1),
      receipt_url: `/screen/${encodeURIComponent(r.exp_key)}`,
      created_at: r.created_at,
    },
    200,
    { "Cache-Control": "public, max-age=30" }
  );
}

async function handleRenderScreenReceiptPage(db: D1Database, expKey: string): Promise<Response> {
  const r = await db
    .prepare("SELECT * FROM screen_entries WHERE exp_key = ?")
    .bind(expKey)
    .first<ScreenEntryRow>();
  if (!r) {
    return htmlResponse("<!doctype html><html><body style='font-family:sans-serif;background:#020617;color:#e2e8f0;padding:40px;'><h1>Fast Screen Receipt Not Found</h1><p><a href='/map' style='color:#38bdf8;'>Return to /map</a></p></body></html>", 404);
  }
  const escHtml = (s: unknown) =>
    String(s ?? "")
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;")
      .replace(/"/g, "&quot;");
  let compactGenes: { top_up?: Array<{ gene?: string; score?: number } | [string, number]>; top_down?: Array<{ gene?: string; score?: number } | [string, number]> } = {};
  try { compactGenes = JSON.parse(r.compact_genes_json); } catch { compactGenes = {}; }
  const normList = (arr: Array<{ gene?: string; score?: number } | [string, number]> | undefined) =>
    (arr || []).slice(0, 25).map((item, i) => {
      const g = Array.isArray(item) ? item[0] : item.gene;
      const sc = Array.isArray(item) ? item[1] : item.score;
      return `<tr><td style="font-family:monospace;color:#94a3b8;">${i + 1}</td><td><strong>${escHtml(g)}</strong></td><td style="font-family:monospace;">${escHtml(sc)}</td></tr>`;
    }).join("");
  const runFullUrl = `/run?q=${encodeURIComponent(r.drug_name)}&dataset=tahoe&cell=${encodeURIComponent(r.cell_name)}`;
  const html = `<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width,initial-scale=1" />
  <title>Fast Screen Receipt: ${escHtml(r.drug_name)} in ${escHtml(r.cell_name)} (${escHtml(r.dose_um)} uM) — VirtualCellAtHome</title>
  <script>(function(){try{var t=localStorage.getItem("vcah_theme");document.documentElement.dataset.theme=(t==="dark"?"dark":"light");}catch(_){document.documentElement.dataset.theme="light";}})();</script>
  <style>
    :root{--bg:#f8fafc;--card:#ffffff;--border:#cbd5e1;--text:#0f172a;--muted:#475569;--cyan:#0284c7;--amber:#b45309;--emerald:#047857;--rose:#be123c;}
    html[data-theme="dark"]{--bg:#020617;--card:rgba(15,23,42,0.85);--border:rgba(148,163,184,0.22);--text:#e2e8f0;--muted:#94a3b8;--cyan:#38bdf8;--amber:#fbbf24;--emerald:#34d399;--rose:#fb7185;}
    body{margin:0;background:var(--bg);color:var(--text);font-family:system-ui,-apple-system,sans-serif;line-height:1.5;}
    .wrap{max-width:980px;margin:0 auto;padding:28px 18px;}
    .card{background:var(--card);border:1px solid var(--border);border-radius:12px;padding:18px;margin-bottom:16px;}
    .badge{display:inline-block;padding:3px 9px;border-radius:999px;font-size:0.74rem;font-weight:700;border:1px solid rgba(217,119,6,0.55);color:var(--amber);}
    .btn{display:inline-block;padding:8px 14px;border-radius:8px;text-decoration:none;font-weight:600;font-size:0.86rem;border:1px solid var(--border);background:var(--card);color:var(--cyan);margin-right:8px;}
    .btn-primary{background:var(--cyan);color:#ffffff;border-color:var(--cyan);}
    table{width:100%;border-collapse:collapse;font-size:0.86rem;}
    th,td{padding:6px 8px;border-bottom:1px solid var(--border);text-align:left;}
    .grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:16px;}
    .mono{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:0.82rem;}
  </style>
</head>
<body>
  <div class="wrap">
    <div style="margin-bottom:14px;">
      <a class="btn" href="/map">&larr; Back to /map</a>
      <a class="btn btn-primary" href="/studio?cell=${encodeURIComponent(r.cell_name)}&drug=${encodeURIComponent(r.drug_name)}&dose=${encodeURIComponent(String(r.dose_um))}">Open in Cell Studio &rarr;</a>
      <a class="btn" href="${runFullUrl}">Promote to Full 8,192-Token Decoder &rarr;</a>
      <a class="btn" href="/api/screens/${encodeURIComponent(r.exp_key)}">JSON Receipt &#8599;</a>
    </div>
    <div class="card" style="border-color:rgba(217,119,6,0.45);">
      <span class="badge">TIER 1 &middot; IN SILICO FAST LOGIT SCREEN PREDICTION (NOT FULL DECODER, NOT WET-LAB TRUTH)</span>
      <h1 style="margin:10px 0 6px;font-size:1.5rem;">${escHtml(r.drug_name)} in ${escHtml(r.cell_name)} (${escHtml(r.dose_um)} &mu;M)</h1>
      <div class="mono" style="color:var(--muted);">
        exp_key: ${escHtml(r.exp_key)}<br/>
        cell_depmap_id: ${escHtml(r.cell_depmap_id)} &middot; pubchem_cid: ${escHtml(r.pubchem_cid ?? "—")} &middot; block_id: ${escHtml(r.block_id ?? "—")} &middot; campaign: ${escHtml(r.campaign_id ?? "—")}<br/>
        baseline_id: ${escHtml(r.baseline_id ?? "unrecorded")} &middot; baseline_sha256: ${escHtml(r.baseline_sha256 ?? "unrecorded")}<br/>
        baseline_file_sha256: ${escHtml(r.baseline_file_sha256 ?? "unrecorded")} &middot; model_sha: ${escHtml(r.model_sha ?? "unrecorded")}<br/>
        worker: @${escHtml(r.worker_handle)} &middot; repeat_count: ${escHtml(r.repeat_count ?? 1)} &middot; created_at: ${escHtml(r.created_at)}
      </div>
      <p style="margin:10px 0 0;font-size:0.84rem;color:var(--muted);">
        The worker gives the model the same drug and cell twice. It adds a plus sign to one prompt and a minus sign to the other. A positive score means the model more readily names this gene after the plus sign. The score ranks genes for follow-up. <strong>Worker formula:</strong> <span class="mono">ln P(gene | prompt, +) - ln P(gene | prompt, -)</span> for genes represented by one token. Fast Speedrun predictions are exploratory leads only &mdash; not wet-lab measurements and not medical advice.
      </p>
    </div>
    <div class="grid">
      <div class="card">
        <h2 style="margin:0 0 10px;font-size:1.05rem;color:var(--emerald);">Highest Positive Gene Scores (Speedrun)</h2>
        <table><thead><tr><th>#</th><th>Gene</th><th>Logit &Delta;</th></tr></thead><tbody>${normList(compactGenes.top_up)}</tbody></table>
      </div>
      <div class="card">
        <h2 style="margin:0 0 10px;font-size:1.05rem;color:#fb7185;">Most Negative Gene Scores (Speedrun)</h2>
        <table><thead><tr><th>#</th><th>Gene</th><th>Logit &Delta;</th></tr></thead><tbody>${normList(compactGenes.top_down)}</tbody></table>
      </div>
    </div>
  </div>
</body>
</html>`;
  return htmlResponse(html, 200, "public, max-age=30");
}

interface ExternalCollectionPayload {
  schema: string;
  evidence_tier: string;
  attribution: Record<string, unknown>;
  counts: Record<string, number>;
  collections: Record<
    string,
    {
      title: string;
      source_file: string;
      record_type: string;
      total_rows: number;
      rows: Record<string, unknown>[];
    }
  >;
}

let cachedExternalCollections: ExternalCollectionPayload | null = null;

async function handleGetExternalMemeticist(env: Env, url: URL): Promise<Response> {
  if (!cachedExternalCollections) {
    if (!env.ASSETS) {
      return jsonResponse({ ok: false, error: "Static assets binding unavailable" }, 503);
    }
    const assetUrl = new URL("/assets/data/external_memeticist_collections_v1.json", url.origin);
    const assetRes = await env.ASSETS.fetch(new Request(assetUrl.toString()));
    if (!assetRes.ok) {
      return jsonResponse({ ok: false, error: "External collections asset unavailable" }, 503);
    }
    cachedExternalCollections = (await assetRes.json()) as ExternalCollectionPayload;
  }

  const data = cachedExternalCollections;
  const colKey = (url.searchParams.get("collection") || "").trim().toLowerCase();

  if (!colKey) {
    const summary: Record<string, { title: string; source_file: string; record_type: string; total_rows: number }> = {};
    for (const [k, v] of Object.entries(data.collections)) {
      summary[k] = {
        title: v.title,
        source_file: v.source_file,
        record_type: v.record_type,
        total_rows: v.total_rows,
      };
    }
    return jsonResponse(
      {
        ok: true,
        schema: data.schema,
        evidence_tier: data.evidence_tier,
        attribution: data.attribution,
        counts: data.counts,
        collections: summary,
        note: "External cohort rankings and reference panels credited to @TheMemeticist (CC BY 4.0). Kept strictly separate from exact-condition cell-line coverage.",
      },
      200,
      { "Cache-Control": "public, max-age=300" }
    );
  }

  const col = data.collections[colKey];
  if (!col) {
    return jsonResponse(
      {
        ok: false,
        error: `Unknown collection '${colKey}'. Valid collections: ${Object.keys(data.collections).join(", ")}`,
      },
      400
    );
  }

  const q = (url.searchParams.get("q") || "").trim().toLowerCase();
  const rawLimit = Number(url.searchParams.get("limit") ?? 50);
  const limit = Number.isFinite(rawLimit) ? Math.max(1, Math.min(200, Math.floor(rawLimit))) : 50;
  const rawPage = Number(url.searchParams.get("page") ?? 1);
  const page = Number.isFinite(rawPage) ? Math.max(1, Math.floor(rawPage)) : 1;

  const filtered = q
    ? col.rows.filter((row) =>
        Object.values(row).some((val) => val !== null && val !== undefined && String(val).toLowerCase().includes(q))
      )
    : col.rows;

  const totalRows = filtered.length;
  const totalPages = Math.max(1, Math.ceil(totalRows / limit));
  const startIdx = (page - 1) * limit;
  const slice = startIdx < totalRows ? filtered.slice(startIdx, startIdx + limit) : [];

  return jsonResponse(
    {
      ok: true,
      collection: colKey,
      title: col.title,
      source_file: col.source_file,
      record_type: col.record_type,
      evidence_tier: data.evidence_tier,
      attribution: data.attribution,
      page,
      limit,
      total_rows: totalRows,
      source_total_rows: col.total_rows,
      total_pages: totalPages,
      has_prev: page > 1,
      has_next: page < totalPages,
      returned_rows: slice.length,
      rows: slice,
    },
    200,
    { "Cache-Control": "public, max-age=300" }
  );
}

export function buildLlmsTxt(origin: string): string {
  return `# VirtualCellAtHome
> Distributed volunteer GPU compute for open-science single-cell perturbation prediction (@advancedsuperintelligence).
> Code License: 0BSD | Data License: CC0-1.0 | Epistemic Notice: In Silico Research Prediction Only — Not Medical Advice.

## Current Model Reality Check (CellGemma-E4B v1, Updated 2026-12-06)
- Honest empirical status: Across 35 Tahoe-100M A549 wet-lab drugs, raw gene correlation averages r = +0.244 (49.7% direction), collapsing to r = +0.031 (52.7% direction) after subtracting the shared A549 background template. Global DepMap PRISM viability correlation is r = +0.018 (n = 275), and healthy primary non-cancer cells fail near chance (Gamow Labs IMR-90 AUROC 0.52).
- Narrow real signal: Canonical cancer kinase inhibitors (MAPK/FGFR/EGFR/MEK: 60-65% direction, bg-sub r = +0.15 to +0.52) and extreme cancer-killing tails.
- Evidence-prioritized default dispatch: POST /api/lease and POST /api/blocks/lease now route default volunteer GPUs ONLY to (1) exact 0.05 uM RDKit wet-lab calibration (35 A549 drugs) and (2) in-distribution A549 cancer kinase inhibitors (18 FDA TKIs), moving low-signal queues (dual-crispr-k562, non-kinase combos, legacy K562 blocks) to explicit opt-in via campaign_id or include_opt_in=true.

## Endpoints
- Home: ${origin}/
- Interactive Atlas Explorer (12-Gauge Pathway Fingerprint & Drug Twins): ${origin}/atlas
- Unified Literature + Atlas Coverage & Gap Explorer: ${origin}/coverage
- Reverse-Gene Search (20,000 genes, zero top-50 cutoff): ${origin}/gene/{SYMBOL}
- Drug Explainer (NIH PubChem + Published Perturbations): ${origin}/drug/{NAME}
- Interactive Experiment Builder (Run / Pick Task): ${origin}/run
- Open Biologist Bounties: ${origin}/bounties
- Volunteer GPU Guide & Leaderboard: ${origin}/contribute
- Plain-English How It Works Guide: ${origin}/guide
- Community Feedback: ${origin}/feedback
- Health: ${origin}/api/health
- OpenAPI Spec: ${origin}/openapi.json
- Streamable HTTP MCP (${MCP_PROTOCOL_VERSION}): POST ${origin}/mcp

## API Summary
- GET /api/coverage — Unified catalog merging 10 canonical wet-lab literature datasets + exclusion_index + published VirtualCellAtHome predictions + queued unmapped gaps.
- GET /api/atlas — List published Full Stage 1+2 in silico perturbation predictions.
- GET /api/atlas/{task_id} — Fetch a published prediction + packed Stage-1 int16 payload + 12-gauge pathway fingerprint.
- GET /api/map/panel?tier=fast or full — Published receipt metadata for the co-op board. Follow next_cursor in after until null, including pages with no matching rows.
- GET /api/screens — List published Fast Logit Screen (2-Step) entries (filterable by cell, drug, block_id, limit).
- GET /api/blocks — List Block-Partitioned Fast Logit Screen shards (1 Cell Line x 250 Drugs per block) with queued/leased/done summary.
- POST /api/blocks/lease — Atomically lease disjoint Fast Logit Screen blocks by duration ("10m" = 1 block / 30m TTL, "1h" = 8 blocks / 2h TTL, "overnight" = 48 blocks / 14h TTL, or explicit count 1..64) with automatic expired-lease reclamation.
- POST /api/blocks/submit — Upload user-compressed Fast Logit Screen payloads (schema: "${LOGIT_SCREEN_SCHEMA}") packed via client/pack_screen_block.py. Deduplicates deterministically via exp_key (mode|cell_depmap_id|cid|dose_um), marks block done, and awards +${BLOCK_COMPLETION_POINTS} pts per completed block (or +1 pt per 50 imported entries).
- GET /api/gene/{symbol} — Reverse-gene lookup across all published perturbations.
- GET /api/info/gene/{symbol} — Edge-cached (30d) NIH/MyGene.info human gene summary (0 bytes D1 storage).
- GET /api/info/drug/{name} — Edge-cached (30d) NIH PubChem drug description & molecular properties (0 bytes D1 storage).
- GET /api/bounties | POST /api/bounties — List or nominate panels (checked against 10-dataset wet-lab exclusion_index).
- POST /api/custom-task — Strictly validates canonical drug + CanonicalSMILES (FDA catalog / NIH PubChem) and HGNC gene symbols (auto-resolving aliases like P53 -> TP53), checks 10 wet-lab datasets + Published Atlas, and queues unmeasured custom experiments (+5 pts on publish vs +25 pts for Frontier Priority Queue).
- POST /api/hosted-run — No-GPU Google Space hosted fallback for upstream A549 (<= 1,024 tokens, runtime_precision: hosted-zerogpu-1024tok). Use when local machine has < 16 GB RAM / no supported ML GPU or for quick A549 previews.
- GET /desk | GET /api/desk | POST /api/desk/next | POST /api/desk/note | POST /api/desk/release — LeftToSolve-compatible Biology Problem Desk with live finite countdown, hardware-matched problem leasing, shared teamNotes handoffs, and optional agent_client credit alongside @handle + GPU.
- POST /api/feedback — Submit bug report, feature request, dataset/decoder request, or biological anomaly (rate-limited).
- POST /api/lease — Lease up to 50 queued Full Stage 1+2 tasks (Frontier Priority Queue first, then custom-* tasks). Already-published tasks are skipped so GPUs focus 100% on unmapped biology.
- POST /api/submit — Batch upload of packed Stage-1 receipts (optional runtime_precision: pytorch-bf16 | mlx-8bit-ple-safe | llamacpp-q8-bf16ffn | hosted-zerogpu-1024tok | other-unbenchmarked, default pytorch-bf16). Every valid single GPU run is immediately published live to /atlas and awards +25 pts (Frontier) or +5 pts (custom-*) immediately — no multi-GPU wait.

## Hardware-Aware Pre-Flight Check (Run FIRST Before Any Heavy Downloads)
- EVERY AI coding agent MUST run \`python client/detect_hardware.py\` (or \`--json\`, zero GPU memory allocation) FIRST and tell the user in plain English which capabilities their machine unlocks BEFORE downloading multi-GB model weights:
  - cuda_24gb_plus (NVIDIA CUDA >= 24 GB VRAM, pytorch-bf16, VERIFIED): Full capabilities — Tier 1 Speedrun (Batch=4, ~1,980 drugs/hr), Tier 2 Full 8K Decoder, custom baselines & PDAC panels via client/virtualcell_worker.py.
  - cuda_16gb_to_23gb (NVIDIA CUDA 16-23 GB VRAM, pytorch-bf16, VERIFIED): Tier 1 Speedrun (Batch=1-2) + Tier 2 Full 8K Decoder (Batch=1-2) via client/virtualcell_worker.py.
  - apple_silicon_16gb_plus (Apple Silicon >= 16 GB unified RAM, mlx-8bit-ple-safe, COMMUNITY BETA — NEEDS FIRST MAC TESTER): Tier 1 Speedrun via \`python client/speedrun_portable.py --backend mlx --canary-only\` (+ optional slower Tier 2 Full 8K); report Panobinostat 0.5 uM (A549) parity vs pytorch-bf16 at ${origin}/feedback.
  - cpu_16gb_plus (CPU >= 16 GB RAM, llamacpp-q8-bf16ffn, COMMUNITY BETA — NEEDS FIRST CPU TESTER): Tier 1 Speedrun small blocks / single runs (~15-45s/drug) via \`python client/speedrun_portable.py --backend llamacpp --model-path <GGUF> --canary-only\` + No-GPU Google Space hosted runs (A549, <=1,024 tok via POST /api/hosted-run); report parity at ${origin}/feedback.
  - no_local_ml_hardware (< 16 GB RAM & no supported GPU, hosted-zerogpu-1024tok, NO-GPU FALLBACK): Do NOT download weights; use POST /api/hosted-run (A549, <=1,024 tok), submit run requests at ${origin}/run, or run on free Kaggle/Colab GPUs.

## 2-Tier Fast Logit Screen & User-Side Packing
- Tier A (Fast Logit Screen, 2-Step): Lease disjoint 250-drug cell-line blocks via POST /api/blocks/lease, pack Top 50 UP + Top 50 DOWN + pathway markers + 12-gauge pathway scores locally with client/pack_screen_block.py (schema: ${LOGIT_SCREEN_SCHEMA}), and upload via POST /api/blocks/submit. Use client/virtualcell_worker.py --mode logit-screen on NVIDIA CUDA, or client/speedrun_portable.py (--backend mlx | llamacpp, Community Beta) on Apple Silicon / CPU.
- Tier B (Full 8,192-Token Stage 1+2): Lease single tasks via POST /api/lease and upload ~8 KB packed signed-int16 gzip receipts via POST /api/submit.

## Verified Volunteer Runtimes (NVIDIA · Apple Silicon Mac · Windows llama.cpp)
- NVIDIA CUDA (pytorch-bf16, VERIFIED): Official client/virtualcell_worker.py (use_kernels=False, Batch=4 + lossless sign-spec, or --mode logit-screen at 3,038 sims/hr).
- Apple Silicon Mac (mlx-8bit-ple-safe, COMMUNITY BETA — Needs Community Tester): Portable client/speedrun_portable.py --backend mlx; must use PLE-safe 8-bit MLX quantization (keeping token embeddings, Gemma 4 Per-Layer Embeddings, and layer norms in bf16, e.g. pratikgx/cellgemma-e4b-MLX-8bit) + pass startup MYC single-token canary.
- Windows/CPU/Vulkan llama.cpp (llamacpp-q8-bf16ffn, COMMUNITY BETA — Needs Community Tester): Portable client/speedrun_portable.py --backend llamacpp; must retype the ~20k gene tokens to USER_DEFINED (preventing MYC subword splitting) and keep ffn_down in bf16 (preventing Q8_0 NaNs after ~25 tokens).
- Attribution Rule: External dataset imports always ask the contributor's preferred handle and default to their X (Twitter) handle.

## Empirically Proven RTX 4090 Speedup & Reliability Rules (google/cellgemma-e4b)
1. Run Batch=4 (~18.2 GB VRAM, ~4x speedup) or Batch=8 (~20.9 GB VRAM, ~7.4x speedup) instead of Batch=1 (~15.5 GB, 15 tok/s).
2. Use client/virtualcell_worker.py with built-in 100% lossless sign-token speculative decoding (100% accept rate on alternating +/- tokens -> ~115-120 agg tok/s on RTX 4090, ~70s/task).
3. If writing a custom runner: call past.activate_past_recording() right after prefill so Gemma 4's sliding-window cache supports past.crop() cleanly.
4. Always keep bf16, sdpa, temperature=0.7, do_sample=True, max_new_tokens=8192 and upload only the ~8 KB packed signed-int16 gzip Stage-1 receipt (stage1_int16_gz_b64).

## MCP Tools (POST /mcp)
- list_campaigns
- get_consensus_perturbation
- search_reverse_gene
- lease_gpu_batch
`;
}

export function buildOpenApiSpec(origin: string): Record<string, unknown> {
  return {
    openapi: "3.1.0",
    info: {
      title: "VirtualCellAtHome API",
      version: "0.4.0",
      description:
        "Distributed volunteer GPU control plane and open in silico virtual cell perturbation atlas (@advancedsuperintelligence). Supports both Full 8,192-Token Stage 1+2 runs and Block-Partitioned 2-Step Fast Logit Screens (vcah-logit-screen-v1). In Silico Research Prediction Only — Not Medical Advice.",
      license: { name: "0BSD (code) / CC0-1.0 (data)" },
    },
    servers: [{ url: origin }],
    paths: {
      "/api/health": { get: { summary: "Health & telemetry check", responses: { "200": { description: "OK" } } } },
      "/api/coverage": {
        get: {
          summary: "Unified catalog of 10 wet-lab datasets, exclusion_index anchors, published in silico predictions, and queued unmapped gaps",
          responses: { "200": { description: "Unified coverage catalog JSON" } },
        },
      },
      "/api/atlas": { get: { summary: "List published in silico perturbations", responses: { "200": { description: "Published perturbations list" } } } },
      "/api/atlas/{task_id}": {
        get: {
          summary: "Get a published perturbation prediction + Stage-1 payload + 12-gauge pathway fingerprint",
          parameters: [{ name: "task_id", in: "path", required: true, schema: { type: "string" } }],
          responses: {
            "200": { description: "Published task + Stage-1 payload" },
            "404": { description: "Not found or not yet published" },
          },
        },
      },
      "/api/blocks": {
        get: {
          summary: "List Block-Partitioned Fast Logit Screen shards (1 Cell Line x 250 Drugs) and summary counts",
          responses: { "200": { description: "Block summary and shard list" } },
        },
      },
      "/api/blocks/lease": {
        post: {
          summary: "Atomically lease disjoint queued Fast Logit Screen blocks by duration (10m | 1h | overnight) or explicit count (1..64)",
          responses: {
            "200": { description: "Disjoint leased blocks" },
            "400": { description: "Invalid worker_handle" },
          },
        },
      },
      "/api/blocks/submit": {
        post: {
          summary: "Upload user-compressed Fast Logit Screen entries (vcah-logit-screen-v1, packed via client/pack_screen_block.py) with deterministic exp_key deduplication (+15 pts/block or +1 pt/50 imported entries)",
          responses: {
            "200": { description: "Deduplicated upload receipt" },
            "400": { description: "Schema validation error" },
          },
        },
      },
      "/api/map/panel": {
        get: {
          summary: "Page through receipt metadata for the co-op board",
          parameters: [
            { name: "tier", in: "query", required: true, schema: { type: "string", enum: ["fast", "full"] } },
            { name: "after", in: "query", schema: { type: "string" } },
          ],
          responses: { "200": { description: "rows and next_cursor; continue until next_cursor is null" } },
        },
      },
      "/api/screens": {
        get: {
          summary: "List published Fast Logit Screen (2-Step) entries filterable by cell, drug, block_id, and limit",
          parameters: [
            { name: "cell", in: "query", required: false, schema: { type: "string" } },
            { name: "drug", in: "query", required: false, schema: { type: "string" } },
            { name: "block_id", in: "query", required: false, schema: { type: "string" } },
            { name: "limit", in: "query", required: false, schema: { type: "integer", minimum: 1, maximum: 500 } },
          ],
          responses: { "200": { description: "Published screen_entries list" } },
        },
      },
      "/api/gene/{symbol}": {
        get: {
          summary: "Reverse-gene lookup across all published perturbations",
          parameters: [{ name: "symbol", in: "path", required: true, schema: { type: "string" } }],
          responses: { "200": { description: "Matching perturbations" } },
        },
      },
      "/api/info/gene/{symbol}": {
        get: {
          summary: "Edge-cached NIH/MyGene.info human gene explainer (30d TTL, 0 B D1)",
          parameters: [{ name: "symbol", in: "path", required: true, schema: { type: "string" } }],
          responses: { "200": { description: "Gene summary and external links" } },
        },
      },
      "/api/info/drug/{name}": {
        get: {
          summary: "Edge-cached NIH PubChem drug explainer (30d TTL, 0 B D1)",
          parameters: [{ name: "name", in: "path", required: true, schema: { type: "string" } }],
          responses: { "200": { description: "Drug description and molecular properties" } },
        },
      },
      "/api/bounties": {
        get: { summary: "List biologist panel bounties", responses: { "200": { description: "Bounties list" } } },
        post: {
          summary: "Nominate a panel (checked against 10-dataset wet-lab exclusion_index)",
          responses: {
            "201": { description: "Bounty queued" },
            "409": { description: "Already measured in wet-lab exclusion_index" },
          },
        },
      },
      "/api/custom-task": {
        post: {
          summary: "Check wet-lab exclusion_index & Published Atlas and create a custom user task (+5 pts on publish)",
          responses: {
            "200": { description: "Already published (returns atlas_url) or already queued" },
            "201": { description: "Custom task queued" },
            "409": { description: "Already measured in 10 wet-lab datasets" },
          },
        },
      },
      "/api/feedback": {
        post: {
          summary: "Submit community feedback (bug, feature, dataset, anomaly; rate-limited)",
          responses: {
            "201": { description: "Feedback recorded" },
            "400": { description: "Validation error" },
            "429": { description: "Rate limit exceeded" },
          },
        },
      },
      "/api/lease": { post: { summary: "Claim a batch micro-lease of queued tasks (1..50 tasks or specific task_id)", responses: { "200": { description: "Leased tasks" } } } },
      "/api/submit": { post: { summary: "Upload packed Stage-1 receipts — immediately publishes live to /atlas and awards points (optional agent_client credit)", responses: { "200": { description: "Submission receipts" } } } },
      "/api/desk": { get: { summary: "Live Biology Problem Desk countdown, claimable tickets, and recent teamNotes", responses: { "200": { description: "Problem desk snapshot" } } } },
      "/api/desk/next": { post: { summary: "LeftToSolve-compatible lease for next open Biology problem matching agent hardware_tier + prior teamNotes", responses: { "200": { description: "Leased problem + teamNotes" } } } },
      "/api/desk/note": { post: { summary: "Post a teamNotes handoff/finding note on any Biology desk problem", responses: { "201": { description: "Created note" } } } },
      "/api/desk/release": { post: { summary: "Cleanly release an active desk lease with optional reason note", responses: { "200": { description: "Release confirmation" } } } },
      "/mcp": { post: { summary: `Streamable HTTP MCP (${MCP_PROTOCOL_VERSION})`, responses: { "200": { description: "JSON-RPC 2.0 response" } } } },
    },
  };
}

async function handleMcpRequest(env: Env, request: Request): Promise<Response> {
  let msg: { jsonrpc?: string; id?: unknown; method?: string; params?: Record<string, unknown> };
  try {
    msg = (await request.json()) as typeof msg;
  } catch {
    return jsonResponse({ jsonrpc: "2.0", id: null, error: { code: -32700, message: "Parse error" } }, 400);
  }

  const id = msg.id ?? null;
  const method = msg.method ?? "";
  const params = msg.params ?? {};

  if (method === "initialize") {
    return jsonResponse({
      jsonrpc: "2.0",
      id,
      result: {
        protocolVersion: MCP_PROTOCOL_VERSION,
        capabilities: { tools: {} },
        serverInfo: { name: "virtualcellathome", version: "0.1.0" },
      },
    });
  }

  if (method === "tools/list") {
    return jsonResponse({
      jsonrpc: "2.0",
      id,
      result: {
        tools: [
          {
            name: "list_campaigns",
            description: "List active VirtualCellAtHome frontier campaigns with published and queued task counts.",
            inputSchema: { type: "object", properties: {}, additionalProperties: false },
          },
          {
            name: "get_consensus_perturbation",
            description: "Fetch a published in silico perturbation prediction and decoded gene table.",
            inputSchema: {
              type: "object",
              properties: { task_id: { type: "string", description: "Task ID (e.g. tahoe-panobinostat-a549)" } },
              required: ["task_id"],
              additionalProperties: false,
            },
          },
          {
            name: "search_reverse_gene",
            description: "Search all published perturbations for a target HGNC gene symbol (zero top-50 cutoff).",
            inputSchema: {
              type: "object",
              properties: { symbol: { type: "string", description: "HGNC gene symbol (e.g. CDKN1A, MYC, DUSP6)" } },
              required: ["symbol"],
              additionalProperties: false,
            },
          },
          {
            name: "lease_gpu_batch",
            description: "Claim a batch micro-lease of queued perturbation tasks for a volunteer GPU worker.",
            inputSchema: {
              type: "object",
              properties: {
                worker_handle: { type: "string", description: "Volunteer handle" },
                n: { type: "integer", minimum: 1, maximum: 50, description: "Batch size (default 8)" },
                campaign_id: { type: "string", description: "Optional campaign filter" },
              },
              required: ["worker_handle"],
              additionalProperties: false,
            },
          },
        ],
      },
    });
  }

  if (method === "tools/call") {
    const toolName = String(params.name ?? "");
    const args = (params.arguments ?? {}) as Record<string, unknown>;

    if (toolName === "list_campaigns") {
      const campaigns = await getCampaignsWithCounts(env.DB);
      return jsonResponse({
        jsonrpc: "2.0",
        id,
        result: { content: [{ type: "text", text: JSON.stringify({ campaigns }, null, 2) }] },
      });
    }

    if (toolName === "get_consensus_perturbation") {
      const taskId = String(args.task_id ?? "").trim();
      const task = await env.DB.prepare("SELECT * FROM tasks WHERE id = ?").bind(taskId).first<TaskRow>();
      if (!task) {
        return jsonResponse({
          jsonrpc: "2.0",
          id,
          result: { isError: true, content: [{ type: "text", text: `Task ${taskId} not found` }] },
        });
      }
      if (!isPublishedStatus(task.status)) {
        return jsonResponse({
          jsonrpc: "2.0",
          id,
          result: {
            isError: true,
            content: [{ type: "text", text: `Task ${taskId} is not published yet (current status: ${task.status}).` }],
          },
        });
      }
      const reqOrigin = new URL(request.url).origin;
      const unpackOpts = await loadDatasetUnpackOptions(env, reqOrigin, task.dataset);
      const unpacked = task.consensus_stage1_b64
        ? await unpackStage1Base64(task.consensus_stage1_b64, unpackOpts)
        : null;
      const decoded = unpacked ? decodeStage1Entries(unpacked.entries) : [];
      const fingerprint = decoded.length > 0 ? scorePathwayFingerprint(decoded) : null;
      return jsonResponse({
        jsonrpc: "2.0",
        id,
        result: {
          content: [
            {
              type: "text",
              text: JSON.stringify(
                {
                  task_id: task.id,
                  status: task.status,
                  dataset: task.dataset,
                  cell_context: task.cell_context,
                  runtime_precision: normalizeRuntimePrecision(task.runtime_precision),
                  lfc_method: unpacked?.lfc_method ?? "rank_estimate_fallback",
                  decoder_id: unpacked?.decoder_id ?? null,
                  expression_units: "log1p_normalized_delta",
                  mean_rbo: task.mean_rbo,
                  mean_pearson_r: task.mean_pearson_r,
                  pathway_fingerprint: fingerprint,
                  decoded_genes: decoded,
                },
                null,
                2
              ),
            },
          ],
        },
      });
    }

    if (toolName === "search_reverse_gene") {
      const symbol = String(args.symbol ?? "").trim();
      const hits = await searchReverseGene(env, new URL(request.url).origin, symbol);
      return jsonResponse({
        jsonrpc: "2.0",
        id,
        result: { content: [{ type: "text", text: JSON.stringify({ symbol: symbol.toUpperCase(), hits }, null, 2) }] },
      });
    }

    if (toolName === "lease_gpu_batch") {
      const leased = await handleLease(env.DB, args);
      return jsonResponse({
        jsonrpc: "2.0",
        id,
        result: {
          isError: leased.status >= 400,
          content: [{ type: "text", text: JSON.stringify(leased.payload, null, 2) }],
        },
      });
    }

    return jsonResponse({
      jsonrpc: "2.0",
      id,
      error: { code: -32601, message: `Unknown tool: ${toolName}` },
    });
  }

  return jsonResponse({
    jsonrpc: "2.0",
    id,
    error: { code: -32601, message: `Method not found: ${method}` },
  });
}

/**
 * Bounded hourly cron: expires stale leases (max 200/run), requeues leased tasks back to queued,
 * and logs compaction stats to cron_runs.
 */
async function runHourlyCron(env: Env): Promise<{ expired_leases: number; requeued_tasks: number; duration_ms: number }> {
  const t0 = Date.now();
  const nowIso = new Date().toISOString();

  const expired = await env.DB.prepare(
    "SELECT lease_id, task_ids_json FROM leases WHERE expires_at <= ? ORDER BY expires_at ASC LIMIT 200"
  )
    .bind(nowIso)
    .all<{ lease_id: string; task_ids_json: string }>();

  const rows = expired.results ?? [];
  const stmts: D1PreparedStatement[] = [];
  let requeuedTasks = 0;

  for (const r of rows) {
    stmts.push(env.DB.prepare("DELETE FROM leases WHERE lease_id = ?").bind(r.lease_id));
    try {
      const ids = JSON.parse(r.task_ids_json) as string[];
      for (const tid of ids) {
        stmts.push(
          env.DB.prepare("UPDATE tasks SET status = 'queued', updated_at = ? WHERE id = ? AND status = 'leased'")
            .bind(nowIso, tid)
        );
        requeuedTasks++;
      }
    } catch {
      // ignore malformed json
    }
  }

  if (stmts.length > 0) {
    await env.DB.batch(stmts);
  }

  const reclaimedBlocks = await reclaimExpiredBlockLeases(env.DB, nowIso);

  const durationMs = Date.now() - t0;
  await env.DB.prepare(
    "INSERT INTO cron_runs (ran_at, expired_leases, requeued_tasks, duration_ms, notes) VALUES (?, ?, ?, ?, ?)"
  )
    .bind(nowIso, rows.length + reclaimedBlocks, requeuedTasks, durationMs, "Hourly bounded lease reaper (tasks + blocks)")
    .run();

  return { expired_leases: rows.length + reclaimedBlocks, requeued_tasks: requeuedTasks, duration_ms: durationMs };
}

async function loadCoverageCatalog(db: D1Database) {
  const [exclRes, pubRes, queuedRes] = await Promise.all([
    db.prepare("SELECT * FROM exclusion_index ORDER BY id ASC LIMIT 500").all<ExclusionRow>(),
    db
      .prepare(
        `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type,
                perturbation_json, prompt_sha256, r2_consensus_key, mean_rbo, mean_pearson_r,
                top_up_preview, top_down_preview, NULL AS consensus_stage1_b64, consensus_at
         FROM tasks WHERE ${PUBLISHED_STATUS_SQL}
         ORDER BY consensus_at DESC LIMIT 500`
      )
      .all<TaskRow>(),
    db
      .prepare(
        `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type,
                perturbation_json, prompt_sha256, r2_consensus_key, mean_rbo, mean_pearson_r,
                top_up_preview, top_down_preview, NULL AS consensus_stage1_b64, consensus_at
         FROM tasks WHERE status = 'queued'
         ORDER BY created_at ASC LIMIT 500`
      )
      .all<TaskRow>(),
  ]);

  return buildCoverageCatalog(
    exclRes.results ?? [],
    pubRes.results ?? [],
    queuedRes.results ?? []
  );
}

const A549_STEREO_PILOT_001_ARTIFACTS = [
  {
    arm_id: "A549-STEREO-PILOT-001-443939-historical",
    pubchem_cid: 443939,
    drug_name: "Doxorubicin (hydrochloride)",
    variant: "historical",
    stereochemistry_provenance: "stereochemistry unspecified (historical manifest)",
    prompt_sha256: "570572453f2241b72638b427730ff6ffe919257cbbf5dea8fc4a94f22e1d3481",
    token_ids_sha256: "6c1408a2864c8a9b49d860c96fabfe5bc60f6de0edc751c9fd7e381b731eb535",
    artifact_url: "/assets/data/pilots/a549-stereo-pilot-001/A549-STEREO-PILOT-001-443939-historical__570572453f22.json",
    n_genes_scored: 19720,
  },
  {
    arm_id: "A549-STEREO-PILOT-001-443939-pubchem_stereo",
    pubchem_cid: 443939,
    drug_name: "Doxorubicin (hydrochloride)",
    variant: "pubchem_stereo",
    stereochemistry_provenance: "PubChem isomeric SMILES",
    prompt_sha256: "caf202e9dd528611ecc7d8ecd5110e444f3bf6788d1017588a674edce96884d1",
    token_ids_sha256: "a98c017cf206ac9f3690f9e02340406997b3520796b8922227bc169bab14cd9b",
    artifact_url: "/assets/data/pilots/a549-stereo-pilot-001/A549-STEREO-PILOT-001-443939-pubchem_stereo__caf202e9dd52.json",
    n_genes_scored: 19720,
  },
  {
    arm_id: "A549-STEREO-PILOT-001-65348-historical",
    pubchem_cid: 65348,
    drug_name: "Epirubicin (hydrochloride)",
    variant: "historical",
    stereochemistry_provenance: "stereochemistry unspecified (historical manifest)",
    prompt_sha256: "981afb526e56cb7be35b603620f0888282ef1168164569cbc497276ee300a471",
    token_ids_sha256: "a2f2b1ae99761f6b7900e773e7120aa5280349f062219cfeeacc1438ce294a0b",
    artifact_url: "/assets/data/pilots/a549-stereo-pilot-001/A549-STEREO-PILOT-001-65348-historical__981afb526e56.json",
    n_genes_scored: 19720,
  },
  {
    arm_id: "A549-STEREO-PILOT-001-65348-pubchem_stereo",
    pubchem_cid: 65348,
    drug_name: "Epirubicin (hydrochloride)",
    variant: "pubchem_stereo",
    stereochemistry_provenance: "PubChem isomeric SMILES",
    prompt_sha256: "3b01a07a2de394e45955b738ceb0a073a46738b58c1e596c433ddba064373a95",
    token_ids_sha256: "b9856d80a148b291a807dbe5122048fdaea9b8758d5654a6c3dde1ad90b5fc87",
    artifact_url: "/assets/data/pilots/a549-stereo-pilot-001/A549-STEREO-PILOT-001-65348-pubchem_stereo__3b01a07a2de3.json",
    n_genes_scored: 19720,
  },
] as const;

function enrichBounty11(b: BountyRow): BountyRow & { screened_unique?: number; eligible_total?: number } {
  if (Number(b.id) === 11) {
    return {
      ...b,
      status: "completed",
      screened_unique: 4,
      eligible_total: 4,
      results_url: "/assets/data/pilots/a549-stereo-pilot-001/index.json",
      pilot_artifacts: [...A549_STEREO_PILOT_001_ARTIFACTS],
    };
  }
  return b;
}

export default {
  async fetch(request: Request, env: Env, ctx: ExecutionContext): Promise<Response> {
    const url = new URL(request.url);
    const path = url.pathname;
    const method = request.method.toUpperCase();
    const openboundsUrl = env.OPENBOUNDS_URL || DEFAULT_OPENBOUNDS_URL;

    // Serve static assets (e.g. /assets/decoder.js, /favicon.svg) if ASSETS binding is configured
    if (method === "GET" && (path.startsWith("/assets/") || path === "/favicon.svg") && env.ASSETS) {
      return env.ASSETS.fetch(request);
    }

    // Ensure schema upgrades (ip_hash, feedback table) & frontier queued tasks exist on local or remote D1
    await ensureSchemaUpgrades(env.DB);
    await ensureSeeded(env.DB);

    // Check caches.default for safe GET endpoints
    const isCacheableGet =
      method === "GET" &&
      (path === "/llms.txt" ||
        path === "/openapi.json" ||
        path === "/api/health" ||
        path === "/api/atlas" ||
        path === "/api/coverage");
    const cfCaches = typeof caches !== "undefined" ? (caches as unknown as { default?: Cache }) : null;
    const cache = cfCaches?.default ?? null;
    if (isCacheableGet && cache) {
      const cached = await cache.match(request);
      if (cached) return cached;
    }

    let response: Response;

    try {
      // ---------- Discovery & Health ----------
      if (method === "GET" && path === "/api/health") {
        const telemetry = await getTelemetry(env.DB);
        response = jsonResponse(
          {
            ok: true,
            service: "virtualcellathome",
            identity: "@advancedsuperintelligence",
            license: { code: "0BSD", data: "CC0-1.0" },
            publish_mode: "immediate_single_run",
            points: { frontier: PRIORITY_POINTS, custom: CUSTOM_POINTS },
            telemetry,
            timestamp: new Date().toISOString(),
          },
          200,
          { "Cache-Control": "public, max-age=15" }
        );
      } else if (method === "GET" && path === "/llms.txt") {
        response = textResponse(buildLlmsTxt(url.origin));
      } else if (method === "GET" && path === "/openapi.json") {
        response = jsonResponse(buildOpenApiSpec(url.origin), 200, { "Cache-Control": "public, max-age=60" });
      } else if (method === "POST" && path === "/mcp") {
        response = await handleMcpRequest(env, request);
      }
      // ---------- REST API ----------
      else if (method === "GET" && path === "/api/blocks") {
        response = await handleGetBlocks(env, url.origin);
      } else if (method === "GET" && path.startsWith("/api/blocks/")) {
        const blkId = decodeURIComponent(path.slice("/api/blocks/".length));
        response = await handleGetBlockById(env.DB, blkId);
      } else if (method === "POST" && path === "/api/blocks/lease") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleLeaseBlocks(env, url.origin, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/blocks/submit") {
        const rawText = await request.text();
        let body: Record<string, unknown> = {};
        try {
          body = JSON.parse(rawText) as Record<string, unknown>;
        } catch {
          body = {};
        }
        const res = await handleSubmitBlocks(env.DB, body, new TextEncoder().encode(rawText).byteLength);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "GET" && path === "/api/map/panel") {
        response = await handleMapPanel(env.DB, url);
      } else if (method === "GET" && path === "/api/results/screens") {
        response = await handleGetResultsScreens(env.DB);
      } else if (method === "GET" && path === "/results") {
        response = htmlResponse(renderResultsPage(openboundsUrl), 200, "public, max-age=60");
      } else if (method === "GET" && path === "/api/screens") {
        response = await handleGetScreens(env.DB, url);
      } else if (method === "GET" && path.startsWith("/api/screens/")) {
        const expKey = decodeURIComponent(path.slice("/api/screens/".length));
        response = await handleGetScreenByKey(env.DB, expKey);
      } else if (method === "GET" && path.startsWith("/screen/")) {
        const expKey = decodeURIComponent(path.slice("/screen/".length));
        response = await handleRenderScreenReceiptPage(env.DB, expKey);
      } else if (method === "GET" && path === "/api/external/memeticist") {
        response = await handleGetExternalMemeticist(env, url);
      } else if (method === "GET" && path === "/api/di-omics") {
        if (!env.ASSETS) {
          response = jsonResponse({ ok: false, error: "Static assets unavailable" }, 503);
        } else {
          const assetRes = await env.ASSETS.fetch(new Request(new URL("/assets/data/di_omics_k562_v1.json", url.origin).toString()));
          response = new Response(assetRes.body, {
            status: assetRes.status,
            headers: { "Content-Type": "application/json; charset=utf-8", "Cache-Control": "public, max-age=300", "Access-Control-Allow-Origin": "*" },
          });
        }
      } else if (method === "GET" && path === "/di-omics") {
        response = htmlResponse(renderDiOmicsPage(openboundsUrl), 200, "public, max-age=60");
      } else if (method === "GET" && path === "/studio") {
        response = htmlResponse(renderStudioPage(openboundsUrl), 200, "public, max-age=60");
      } else if (method === "GET" && path === "/desk") {
        response = htmlResponse(renderDeskPage(openboundsUrl, url.origin), 200, "public, max-age=30");
      } else if (method === "GET" && path === "/api/desk") {
        const snap = await buildDeskSnapshot(env.DB);
        response = jsonResponse({ ok: true, ...snap }, 200, { "Cache-Control": "no-store" });
      } else if (method === "GET" && path.startsWith("/api/desk/problem/")) {
        const pid = decodeURIComponent(path.slice("/api/desk/problem/".length));
        const res = await handleDeskProblemDetail(env.DB, pid);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/desk/next") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleDeskNext(env.DB, url.origin, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/desk/note") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleDeskNote(env.DB, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/desk/release") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleDeskRelease(env.DB, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/lease") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleLease(env.DB, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/submit") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleSubmit(env, url.origin, request, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/custom-task") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleCustomTask(env, url.origin, body, cache, ctx);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/hosted-run") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleHostedSpaceRun(env, url.origin, request, body, cache, ctx);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "POST" && path === "/api/feedback") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const res = await handleFeedback(env.DB, request, body);
        response = jsonResponse(res.payload, res.status);
      } else if (method === "GET" && path.startsWith("/api/info/gene/")) {
        const sym = decodeURIComponent(path.slice("/api/info/gene/".length));
        response = await handleGeneInfo(sym, cache, ctx);
      } else if (method === "GET" && path.startsWith("/api/info/drug/")) {
        const drugName = decodeURIComponent(path.slice("/api/info/drug/".length));
        response = await handleDrugInfo(drugName, cache, ctx);
      } else if (method === "GET" && path === "/api/coverage") {
        const catalog = await loadCoverageCatalog(env.DB);
        response = jsonResponse(catalog, 200, { "Cache-Control": "public, max-age=15" });
      } else if (method === "GET" && path === "/api/atlas") {
        const campaign = url.searchParams.get("campaign");
        const dataset = url.searchParams.get("dataset");
        const ptype = url.searchParams.get("type");
        const clauses = [PUBLISHED_STATUS_SQL];
        const binds: string[] = [];
        if (campaign) {
          clauses.push("campaign_id = ?");
          binds.push(campaign);
        }
        if (dataset) {
          clauses.push("dataset = ?");
          binds.push(dataset);
        }
        if (ptype) {
          clauses.push("perturbation_type = ?");
          binds.push(ptype);
        }
        const sql = `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type,
                            perturbation_json, mean_rbo, mean_pearson_r, top_up_preview, top_down_preview,
                            r2_consensus_key, consensus_at, runtime_precision,
                            (SELECT worker_handle FROM submissions s WHERE s.task_id = tasks.id ORDER BY s.created_at DESC LIMIT 1) AS worker_handle
                     FROM tasks WHERE ${clauses.join(" AND ")}
                     ORDER BY consensus_at DESC LIMIT 500`;
        const rows = (await env.DB.prepare(sql).bind(...binds).all<TaskRow & { worker_handle?: string | null }>()).results ?? [];
        response = jsonResponse(
          {
            count: rows.length,
            epistemic_notice: "In Silico Research Prediction Only — Not Medical Advice",
            tasks: rows.map((t) => ({
              id: t.id,
              campaign_id: t.campaign_id,
              status: t.status,
              dataset: t.dataset,
              cell_context: t.cell_context,
              perturbation_type: t.perturbation_type,
              runtime_precision: normalizeRuntimePrecision(t.runtime_precision),
              worker_handle: t.worker_handle || null,
              label: perturbationLabel(t.perturbation_json, t.id),
              perturbation: JSON.parse(t.perturbation_json),
              mean_rbo: t.mean_rbo,
              mean_pearson_r: t.mean_pearson_r,
              top_up_preview: t.top_up_preview ? JSON.parse(t.top_up_preview) : [],
              top_down_preview: t.top_down_preview ? JSON.parse(t.top_down_preview) : [],
              r2_consensus_key: t.r2_consensus_key,
              consensus_at: t.consensus_at,
            })),
          },
          200,
          { "Cache-Control": "public, max-age=15" }
        );
      } else if (method === "GET" && path.startsWith("/api/atlas/")) {
        const taskId = decodeURIComponent(path.slice("/api/atlas/".length));
        const task = await env.DB.prepare("SELECT * FROM tasks WHERE id = ?").bind(taskId).first<TaskRow>();
        if (!task) {
          response = jsonResponse({ error: "Task not found" }, 404);
        } else if (!isPublishedStatus(task.status)) {
          response = jsonResponse(
            {
              error: `Task is not published yet (current status: ${task.status}).`,
              task_id: task.id,
              status: task.status,
            },
            404
          );
        } else {
          const taskBaseline = extractTaskBaselineMeta(task);
          const unpackOpts = await loadDatasetUnpackOptions(env, url.origin, task.dataset, taskBaseline);
          const unpacked = task.consensus_stage1_b64
            ? await unpackStage1Base64(task.consensus_stage1_b64, unpackOpts)
            : null;
          const decoded = unpacked ? decodeStage1Entries(unpacked.entries) : [];
          const fingerprint = decoded.length > 0 ? scorePathwayFingerprint(decoded) : null;
          const parsedPert = JSON.parse(task.perturbation_json) as Record<string, unknown>;
          const normPrec = normalizeRuntimePrecision(task.runtime_precision);
          const collapseGate = evaluateOodCollapseGate(decoded.length, parsedPert, normPrec);
          response = jsonResponse({
            id: task.id,
            campaign_id: task.campaign_id,
            status: task.status,
            dataset: task.dataset,
            cell_context: task.cell_context,
            depmap_id: taskBaseline.depmap_id,
            cellosaur_id: taskBaseline.cellosaur_id,
            baseline_id: taskBaseline.baseline_id,
            baseline_sha256: taskBaseline.baseline_sha256,
            baseline_asset: taskBaseline.baseline_asset,
            perturbation_type: task.perturbation_type,
            runtime_precision: normPrec,
            lfc_method: unpacked?.lfc_method ?? "rank_estimate_fallback",
            decoder_id: unpacked?.decoder_id ?? null,
            expression_units: "log1p_normalized_delta",
            label: perturbationLabel(task.perturbation_json, task.id),
            perturbation: parsedPert,
            collapse_gate: collapseGate,
            mean_rbo: task.mean_rbo,
            mean_pearson_r: task.mean_pearson_r,
            r2_consensus_key: task.r2_consensus_key,
            consensus_stage1_b64: task.consensus_stage1_b64,
            consensus_at: task.consensus_at,
            epistemic_notice: "In Silico Research Prediction Only — Not Medical Advice",
            pathway_fingerprint: fingerprint,
            decoded_genes: decoded,
          });
        }
      } else if (method === "GET" && path.startsWith("/api/gene/")) {
        const symbol = decodeURIComponent(path.slice("/api/gene/".length)).trim().toUpperCase();
        const hits = await searchReverseGene(env, url.origin, symbol);
        response = jsonResponse({
          symbol,
          count: hits.length,
          epistemic_notice: "In Silico Research Prediction Only — Not Medical Advice",
          hits,
        });
      } else if (method === "GET" && path === "/api/bounties") {
        const [rowsRes, [pdacStats, a549Stats, a549CompStats, pdac004Stats, a427Stats], dose006Res] = await Promise.all([
          env.DB.prepare("SELECT * FROM bounties ORDER BY created_at DESC LIMIT 100").all<BountyRow>(),
          refreshBreadthQueues(env, url.origin),
          env.DB
            .prepare(
              `SELECT UPPER(cell_depmap_id) AS dep, dose_um, COUNT(DISTINCT pubchem_cid) AS cnt
               FROM screen_entries
               WHERE pubchem_cid IS NOT NULL
                 AND ((UPPER(cell_depmap_id) IN ('ACH-000164','ACH-000601','ACH-000222') AND ABS(dose_um - 5.0) < 0.001)
                   OR (UPPER(cell_depmap_id) = 'ACH-000757' AND ABS(dose_um - 0.05) < 0.0001))
               GROUP BY UPPER(cell_depmap_id), dose_um`
            )
            .all<{ dep: string; dose_um: number; cnt: number }>(),
        ]);
        const dose006ByDep: Record<string, number> = {};
        for (const r of dose006Res.results ?? []) {
          dose006ByDep[r.dep] = (dose006ByDep[r.dep] ?? 0) + Number(r.cnt ?? 0);
        }
        const rows = (rowsRes.results ?? []).map((b) => {
          const id = Number(b.id);
          if (id === 3 || id === 4 || id === 5) {
            const dep = id === 3 ? "ACH-000164" : id === 4 ? "ACH-000601" : "ACH-000222";
            const st = pdacStats.by_line[dep];
            const screened = st ? st.screened : 0;
            const eligible = st ? st.eligible : 448;
            const derivedStatus = screened >= eligible ? "completed" : screened > 0 ? "active" : b.status;
            return {
              ...b,
              status: derivedStatus,
              screened_unique: screened,
              eligible_total: eligible,
              results_url: `/api/screens?cell=${encodeURIComponent(b.cell_context)}&limit=500`,
            };
          }
          if (id === 6) {
            const screened = a549Stats.screened_unique;
            const eligible = a549Stats.eligible_total;
            const derivedStatus = screened >= eligible ? "completed" : (screened > 0 || a549Stats.queued_chunks > 0) ? "active" : b.status;
            return {
              ...b,
              status: derivedStatus,
              screened_unique: screened,
              eligible_total: eligible,
              results_url: `/api/screens?cell=A549&limit=500`,
            };
          }
          if (id === 8 || id === 9 || id === 10) {
            const dep = id === 8 ? "ACH-000164" : id === 9 ? "ACH-000601" : "ACH-000222";
            const st = pdac004Stats.by_line[dep];
            const screened = st ? st.screened : 0;
            const eligible = st ? st.eligible : 448;
            const derivedStatus = screened >= eligible ? "completed" : (screened > 0 || pdac004Stats.queued_chunks > 0) ? "active" : b.status;
            return { ...b, status: derivedStatus, screened_unique: screened, eligible_total: eligible, results_url: `/api/screens?cell=${encodeURIComponent(b.cell_context)}&limit=500` };
          }
          if (id === 7) {
            const screened = a549CompStats.screened_unique;
            const eligible = a549CompStats.eligible_total;
            const derivedStatus = screened >= eligible ? "completed" : (screened > 0 || a549CompStats.queued_chunks > 0) ? "active" : b.status;
            return {
              ...b,
              status: derivedStatus,
              screened_unique: screened,
              eligible_total: eligible,
              results_url: `/api/screens?cell=A549&limit=500`,
            };
          }
          if (id === 11) {
            return enrichBounty11(b);
          }
          if (id === 12) {
            const screened = a427Stats.screened_unique;
            const eligible = a427Stats.eligible_total;
            const derivedStatus = screened >= eligible ? "completed" : screened > 0 ? "active" : a427Stats.queued_chunks > 0 ? "baseline_prepared" : b.status;
            return {
              ...b,
              status: derivedStatus,
              screened_unique: screened,
              eligible_total: eligible,
              results_url: `/api/screens?cell=A-427&limit=500`,
            };
          }
          if (id === 13 || id === 14 || id === 15 || id === 16) {
            const targetDep = id === 13 ? "ACH-000164" : id === 14 ? "ACH-000601" : id === 15 ? "ACH-000222" : "ACH-000757";
            const screened = Math.min(dose006ByDep[targetDep] ?? 0, 448);
            const eligible = 448;
            const derivedStatus = screened >= eligible ? "completed" : "active";
            return {
              ...b,
              status: derivedStatus,
              screened_unique: screened,
              eligible_total: eligible,
              results_url: `/api/screens?cell=${encodeURIComponent(b.cell_context)}&limit=500`,
            };
          }
          return b;
        });
        response = jsonResponse({ count: rows.length, bounties: rows });
      } else if (method === "POST" && path === "/api/bounties") {
        const body = (await request.json().catch(() => ({}))) as Record<string, unknown>;
        const title = typeof body.title === "string" ? body.title.trim() : "";
        const requester = typeof body.requester_handle === "string" ? body.requester_handle.trim() : "";
        const dataset = typeof body.dataset === "string" ? body.dataset.trim().toLowerCase() : "";
        const cellContext = typeof body.cell_context === "string" ? body.cell_context.trim() : "";
        const ptype = typeof body.perturbation_type === "string" ? body.perturbation_type.trim() : "drug";
        const pKey = typeof body.perturbation_key === "string" ? body.perturbation_key.trim() : "";
        const rationale = typeof body.rationale === "string" ? body.rationale.trim() : "";

        if (!title || !HANDLE_RE.test(requester) || !dataset || !cellContext || !rationale) {
          response = jsonResponse(
            { error: "Missing or invalid required fields (title, requester_handle, dataset, cell_context, rationale)" },
            400
          );
        } else {
          // Check 10-dataset wet-lab exclusion_index before accepting
          const excl = pKey
            ? await env.DB.prepare(
                `SELECT * FROM exclusion_index
                 WHERE LOWER(dataset) = LOWER(?) AND LOWER(perturbation_key) = LOWER(?)
                 LIMIT 1`
              )
                .bind(dataset, pKey)
                .first<ExclusionRow>()
            : null;

          if (excl) {
            response = jsonResponse(
              {
                error: "Already measured in wet-lab exclusion_index; skipping redundant in silico screening.",
                exclusion: excl,
              },
              409
            );
          } else {
            const pJson = JSON.stringify(body.perturbation_json ?? { label: pKey || title });
            const nowIso = new Date().toISOString();
            const ins = await env.DB.prepare(
              `INSERT INTO bounties
               (title, requester_handle, dataset, cell_context, perturbation_type, perturbation_json, rationale, status, exclusion_checked, created_at)
               VALUES (?, ?, ?, ?, ?, ?, ?, 'pending_review', 1, ?)`
            )
              .bind(title, requester, dataset, cellContext, ptype, pJson, rationale, nowIso)
              .run();

            response = jsonResponse(
              {
                ok: true,
                id: ins.meta.last_row_id,
                status: "pending_review",
                exclusion_checked: true,
              },
              201
            );
          }
        }
      }
      // ---------- Dark-Lab Web Pages ----------
      else if (method === "GET" && path === "/") {
        const [telemetry, campaigns, recent] = await Promise.all([
          getTelemetry(env.DB),
          getCampaignsWithCounts(env.DB),
          env.DB.prepare(
            `SELECT * FROM tasks WHERE ${PUBLISHED_STATUS_SQL} ORDER BY consensus_at DESC LIMIT 10`
          ).all<TaskRow>(),
        ]);
        response = htmlResponse(
          renderHomePage(telemetry, campaigns, recent.results ?? [], openboundsUrl)
        );
      } else if (method === "GET" && path === "/run") {
        response = htmlResponse(renderRunPage(openboundsUrl, PUBLIC_API_URL));
      } else if (method === "GET" && path === "/coverage") {
        const catalog = await loadCoverageCatalog(env.DB);
        response = htmlResponse(renderCoveragePage(catalog, openboundsUrl));
      } else if (method === "GET" && path === "/guide") {
        response = htmlResponse(renderGuidePage(openboundsUrl), 200, "public, max-age=60");
      } else if (method === "GET" && path === "/findings") {
        response = htmlResponse(renderFindingsPage(openboundsUrl), 200, "public, max-age=60");
      } else if (method === "GET" && path === "/pdac") {
        response = htmlResponse(renderPdacPanelPage(openboundsUrl), 200, "public, max-age=30");
      } else if (method === "GET" && path === "/map") {
        response = htmlResponse(renderCoopMapPage(openboundsUrl), 200, "public, max-age=30");
      } else if (method === "GET" && path === "/api/external/memeticist") {
        if (env.ASSETS) {
          const assetResp = await env.ASSETS.fetch(new Request(new URL("/assets/data/external_memeticist_v1.json", url.origin)));
          if (assetResp.ok) {
            const body = await assetResp.text();
            response = new Response(body, {
              status: 200,
              headers: {
                "Content-Type": "application/json; charset=utf-8",
                "Cache-Control": "public, max-age=300",
                ...SECURITY_HEADERS,
              },
            });
          } else {
            response = jsonResponse({ error: "External fast-screen asset not found" }, 404);
          }
        } else {
          response = jsonResponse({ error: "Assets binding unavailable" }, 503);
        }
      } else if (method === "GET" && path === "/api/pdac") {
        if (env.ASSETS) {
          const assetResp = await env.ASSETS.fetch(new Request(new URL("/assets/data/pdac_panel.json", url.origin)));
          if (assetResp.ok) {
            const body = await assetResp.text();
            response = new Response(body, {
              status: 200,
              headers: {
                "Content-Type": "application/json; charset=utf-8",
                "Cache-Control": "public, max-age=30",
                ...SECURITY_HEADERS,
              },
            });
          } else {
            response = jsonResponse({ error: "PDAC panel asset not found" }, 404);
          }
        } else {
          response = jsonResponse({ error: "Assets binding unavailable" }, 503);
        }
      } else if (method === "GET" && path === "/api/findings") {
        if (env.ASSETS) {
          const assetResp = await env.ASSETS.fetch(new Request(new URL("/assets/data/cohort_findings.json", url.origin)));
          if (assetResp.ok) {
            const body = await assetResp.text();
            response = new Response(body, {
              status: 200,
              headers: {
                "Content-Type": "application/json; charset=utf-8",
                "Cache-Control": "public, max-age=60",
                ...SECURITY_HEADERS,
              },
            });
          } else {
            response = jsonResponse({ error: "Cohort findings asset not found" }, 404);
          }
        } else {
          response = jsonResponse({ error: "Assets binding unavailable" }, 503);
        }
      } else if (method === "GET" && path === "/feedback") {
        response = htmlResponse(renderFeedbackPage(openboundsUrl));
      } else if (method === "GET" && path === "/atlas") {
        const [tasksRes, campaigns] = await Promise.all([
          env.DB.prepare(
            `SELECT * FROM tasks WHERE ${PUBLISHED_STATUS_SQL} ORDER BY consensus_at DESC LIMIT 200`
          ).all<TaskRow>(),
          getCampaignsWithCounts(env.DB),
        ]);
        response = htmlResponse(
          renderAtlasPage(
            tasksRes.results ?? [],
            campaigns,
            url.searchParams.get("task"),
            url.searchParams.get("campaign"),
            openboundsUrl
          )
        );
      } else if (method === "GET" && (path === "/gene" || path.startsWith("/gene/"))) {
        const symFromPath = path.startsWith("/gene/") ? decodeURIComponent(path.slice("/gene/".length)) : "";
        const symbol = (symFromPath || url.searchParams.get("symbol") || "").trim();
        const hits = symbol ? await searchReverseGene(env, url.origin, symbol) : [];
        response = htmlResponse(renderGenePage(symbol || null, hits, openboundsUrl));
      } else if (method === "GET" && path.startsWith("/drug/")) {
        const drugName = decodeURIComponent(path.slice("/drug/".length)).trim();
        if (!drugName) {
          response = jsonResponse({ error: "Missing drug name" }, 400);
        } else {
          const matchingTasks = await findDrugPublishedTasks(env, url.origin, drugName);
          response = htmlResponse(renderDrugPage(drugName, matchingTasks, openboundsUrl));
        }
      } else if (method === "GET" && path === "/bounties") {
        const [bountiesRes, exclRes] = await Promise.all([
          env.DB.prepare("SELECT * FROM bounties ORDER BY created_at DESC LIMIT 100").all<BountyRow>(),
          env.DB.prepare("SELECT * FROM exclusion_index ORDER BY id ASC LIMIT 20").all<ExclusionRow>(),
        ]);
        response = htmlResponse(
          renderBountiesPage((bountiesRes.results ?? []).map(enrichBounty11), exclRes.results ?? [], openboundsUrl)
        );
      } else if (method === "GET" && path === "/contribute") {
        const contributors = (
          await env.DB.prepare("SELECT * FROM contributors ORDER BY points DESC, consensus_matches DESC LIMIT 100").all<ContributorRow>()
        ).results ?? [];
        response = htmlResponse(renderContributePage(contributors, openboundsUrl));
      } else if (method === "GET" && path.startsWith("/a/")) {
        const handle = decodeURIComponent(path.slice("/a/".length)).trim();
        const contributor = await env.DB.prepare("SELECT * FROM contributors WHERE handle = ?")
          .bind(handle)
          .first<ContributorRow>();
        response = htmlResponse(
          renderProfilePage(contributor ?? null, handle, openboundsUrl, url.origin),
          contributor ? 200 : 404
        );
      } else {
        response = jsonResponse({ error: "Not found", path }, 404);
      }
    } catch (err) {
      response = jsonResponse({ error: "Internal server error", detail: String(err) }, 500);
    }

    if (isCacheableGet && cache && response.status === 200) {
      ctx.waitUntil(cache.put(request, response.clone()));
    }
    return response;
  },

  async scheduled(_controller: ScheduledController, env: Env, _ctx: ExecutionContext): Promise<void> {
    await runHourlyCron(env);
  },
};
