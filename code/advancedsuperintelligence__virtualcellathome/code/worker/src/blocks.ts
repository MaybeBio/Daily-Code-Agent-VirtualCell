/**
 * VirtualCellAtHome — Block-Partitioned 2-Tier Fast Logit Screen Helpers
 * Pure, deterministic logic for disjoint block leasing, canonical exp_key deduplication,
 * and vcah-logit-screen-v1 payload validation.
 * Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)
 */

import { CANONICAL_PATHWAYS } from "./pathways";
import { CURATED_FDA_DRUGS } from "./validation";

export type BlockStatus = "queued" | "leased" | "done";
export type BlockDuration = "10m" | "1h" | "overnight";

export interface BlockDrugItem {
  drug_name: string;
  smiles: string;
  pubchem_cid: number;
  dose_um: number;
}

export interface LeasedBlockWithDrugs extends BlockRow {
  drugs: BlockDrugItem[];
}

export interface BlockRow {
  block_id: string;
  mode: string;
  cell_depmap_id: string;
  cell_name: string;
  drug_start_idx: number;
  drug_count: number;
  status: BlockStatus;
  lease_id: string | null;
  leased_by: string | null;
  lease_expires_at: string | null;
  entry_count: number;
  packed_bytes: number;
  source_credit: string | null;
  source_license: string | null;
  completed_at: string | null;
  created_at: string;
  updated_at: string;
  campaign_id?: string | null;
  bounty_id?: number | null;
  dataset?: string | null;
  baseline_id?: string | null;
  baseline_asset?: string | null;
  baseline_sha256?: string | null;
  baseline_file_sha256?: string | null;
  dose_um?: number | null;
  model_revision?: string | null;
  manifest_sha256?: string | null;
  drugs_json?: string | null;
}

export interface ScreenEntryRow {
  exp_key: string;
  block_id: string | null;
  mode: string;
  cell_depmap_id: string;
  cell_name: string;
  drug_name: string;
  pubchem_cid: number | null;
  dose_um: number;
  pathway_12_json: string;
  compact_genes_json: string;
  worker_handle: string;
  source_credit: string | null;
  source_license: string;
  baseline_id?: string | null;
  baseline_sha256?: string | null;
  baseline_file_sha256?: string | null;
  model_sha?: string | null;
  campaign_id?: string | null;
  repeat_count?: number;
  created_at: string;
}

export interface CompactGeneHit {
  gene: string;
  score: number;
}

export interface CompactGenesPayload {
  top_up: CompactGeneHit[];
  top_down: CompactGeneHit[];
  pathway_markers?: CompactGeneHit[];
}

export interface NormalizedScreenEntry {
  exp_key: string;
  mode: string;
  cell_depmap_id: string;
  cell_name: string;
  drug_name: string;
  pubchem_cid: number | null;
  dose_um: number;
  pathway_12: number[];
  compact_genes: CompactGenesPayload;
}

export interface BlockLeasePlan {
  duration: BlockDuration;
  count: number;
  ttlMs: number;
  ttlMinutes: number;
}

export interface ValidatedLogitScreenSubmit {
  ok: true;
  schema: "vcah-logit-screen-v1";
  worker_handle: string;
  gpu_model: string;
  block_id: string | null;
  mode: string;
  source_credit: string | null;
  source_license: string;
  entries: NormalizedScreenEntry[];
  intra_batch_duplicates: number;
}

export interface InvalidLogitScreenSubmit {
  ok: false;
  error: string;
}

export const BLOCK_COMPLETION_POINTS = 15;
export const IMPORT_ENTRIES_PER_POINT = 50;
export const MAX_IMPORT_POINTS_PER_BATCH = 50;
export const MAX_BLOCKS_PER_LEASE = 64;
export const MAX_ENTRIES_PER_SUBMIT = 1000;
export const MAX_COMPACT_TOP_GENES = 50;
export const MAX_COMPACT_MARKER_GENES = 150;
export const DEFAULT_SCREEN_MODE = "logit_screen_v1";
export const LOGIT_SCREEN_SCHEMA = "vcah-logit-screen-v1";

const HANDLE_RE = /^[A-Za-z0-9](?:[A-Za-z0-9_-]{0,38})$/;

export const DURATION_PRESETS: Record<BlockDuration, { count: number; ttlMs: number; ttlMinutes: number }> = {
  "10m": { count: 1, ttlMs: 30 * 60 * 1000, ttlMinutes: 30 },
  "1h": { count: 8, ttlMs: 2 * 60 * 60 * 1000, ttlMinutes: 120 },
  overnight: { count: 48, ttlMs: 14 * 60 * 60 * 1000, ttlMinutes: 840 },
};

export interface SeedBlockSpec {
  block_id: string;
  mode: string;
  cell_depmap_id: string;
  cell_name: string;
  drug_start_idx: number;
  drug_count: number;
}

/**
 * 8 initial queued blocks (4 x 250 drugs for A549 / ACH-000681, 4 x 250 drugs for K562 / ACH-000551)
 * seeded idempotently when the `blocks` table is empty.
 */
export const INITIAL_SEED_BLOCKS: SeedBlockSpec[] = [
  { block_id: "logit-ACH-000681-b001", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000681", cell_name: "A549", drug_start_idx: 0, drug_count: 250 },
  { block_id: "logit-ACH-000681-b002", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000681", cell_name: "A549", drug_start_idx: 250, drug_count: 250 },
  { block_id: "logit-ACH-000681-b003", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000681", cell_name: "A549", drug_start_idx: 500, drug_count: 250 },
  { block_id: "logit-ACH-000681-b004", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000681", cell_name: "A549", drug_start_idx: 750, drug_count: 250 },
  { block_id: "logit-ACH-000551-b001", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000551", cell_name: "K562", drug_start_idx: 0, drug_count: 250 },
  { block_id: "logit-ACH-000551-b002", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000551", cell_name: "K562", drug_start_idx: 250, drug_count: 250 },
  { block_id: "logit-ACH-000551-b003", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000551", cell_name: "K562", drug_start_idx: 500, drug_count: 250 },
  { block_id: "logit-ACH-000551-b004", mode: DEFAULT_SCREEN_MODE, cell_depmap_id: "ACH-000551", cell_name: "K562", drug_start_idx: 750, drug_count: 250 },
];

/**
 * Maps duration ("10m" | "1h" | "overnight") and optional explicit count (1..64)
 * into a concrete block count and lease TTL.
 */
export function resolveBlockLeasePlan(body: { duration?: unknown; count?: unknown }): BlockLeasePlan {
  const rawDur = typeof body.duration === "string" ? body.duration.trim().toLowerCase() : "";
  const explicitCountRaw = body.count !== undefined && body.count !== null ? Number(body.count) : NaN;
  const hasExplicitCount = Number.isFinite(explicitCountRaw);

  let duration: BlockDuration = "10m";
  if (rawDur === "10m" || rawDur === "1h" || rawDur === "overnight") {
    duration = rawDur;
  } else if (hasExplicitCount) {
    if (explicitCountRaw > 8) duration = "overnight";
    else if (explicitCountRaw > 1) duration = "1h";
    else duration = "10m";
  }

  const preset = DURATION_PRESETS[duration];
  const count = hasExplicitCount
    ? Math.max(1, Math.min(MAX_BLOCKS_PER_LEASE, Math.floor(explicitCountRaw)))
    : preset.count;

  return {
    duration,
    count,
    ttlMs: preset.ttlMs,
    ttlMinutes: preset.ttlMinutes,
  };
}

/**
 * Pure selector for disjoint queued (or expired-lease reclaimed) blocks.
 * Guarantees an active non-expired lease is never double-assigned.
 */
export function selectDisjointBlocksForLease(
  blocks: BlockRow[],
  opts: {
    nowIso: string;
    count: number;
    cellDepmapIds?: string[];
  }
): BlockRow[] {
  const cellSet =
    opts.cellDepmapIds && opts.cellDepmapIds.length > 0
      ? new Set(opts.cellDepmapIds.map((c) => c.trim().toUpperCase()).filter(Boolean))
      : null;

  const eligible = blocks.filter((b) => {
    if (cellSet && !cellSet.has(b.cell_depmap_id.trim().toUpperCase())) return false;
    if (b.status === "queued") return true;
    if (b.status === "leased" && b.lease_expires_at && b.lease_expires_at < opts.nowIso) return true;
    return false;
  });

  eligible.sort((a, b) => a.block_id.localeCompare(b.block_id));
  return eligible.slice(0, Math.max(0, Math.min(MAX_BLOCKS_PER_LEASE, opts.count)));
}

/**
 * Deterministically slices runnable small-molecule drugs from `CURATED_FDA_DRUGS`
 * (with verified PubChem SMILES and `pubchem_cid`) for a leased Fast Logit Screen block.
 * When `cell_name` is A549 and `tahoeMeasuredDrugs` is provided, excludes already-measured
 * Tahoe-100M drugs so volunteer GPUs focus on unmeasured compounds first.
 */
export function populateBlockDrugs(
  block: Pick<BlockRow, "cell_name" | "drug_start_idx" | "drug_count">,
  opts?: {
    tahoeMeasuredDrugs?: Map<string, string> | Set<string> | Iterable<string> | null;
    doseUm?: number;
  }
): BlockDrugItem[] {
  const doseUm = opts?.doseUm !== undefined && Number.isFinite(opts.doseUm) && opts.doseUm >= 0 ? opts.doseUm : 5.0;
  const isA549 = (block.cell_name || "").trim().toUpperCase() === "A549";

  let excluded: Set<string> | null = null;
  if (isA549 && opts?.tahoeMeasuredDrugs) {
    excluded = new Set<string>();
    if (opts.tahoeMeasuredDrugs instanceof Map) {
      for (const k of opts.tahoeMeasuredDrugs.keys()) {
        excluded.add(k.trim().toLowerCase());
      }
    } else {
      for (const item of opts.tahoeMeasuredDrugs) {
        const norm = String(item || "").trim().toLowerCase();
        if (norm) excluded.add(norm);
      }
    }
  }

  let pool = CURATED_FDA_DRUGS.filter((d) => {
    if (!d.canonical_smiles || !d.cid) return false;
    if (!excluded) return true;
    if (excluded.has(d.name.trim().toLowerCase())) return false;
    if (d.aliases && d.aliases.some((a) => excluded!.has(a.trim().toLowerCase()))) return false;
    return true;
  });

  // Safety fallback so a leased block never returns 0 runnable items
  if (pool.length === 0) {
    pool = CURATED_FDA_DRUGS.filter((d) => Boolean(d.canonical_smiles && d.cid));
  }
  if (pool.length === 0) return [];

  const n = pool.length;
  const requested = Number.isFinite(block.drug_count) && block.drug_count > 0 ? Math.floor(block.drug_count) : n;
  const rawStart = Number.isFinite(block.drug_start_idx) && block.drug_start_idx >= 0 ? Math.floor(block.drug_start_idx) : 0;
  // Strict disjoint slicing (NO modulo wrap-around so b002 never silently replays b001!)
  if (rawStart >= n) return [];

  const slice = pool.slice(rawStart, Math.min(n, rawStart + requested));
  return slice.map((d) => ({
    drug_name: d.name,
    smiles: d.canonical_smiles,
    pubchem_cid: d.cid,
    dose_um: doseUm,
  }));
}

/**
 * Formats dose_um canonically so 0.5, 0.50, and 0.5000 produce the exact same key.
 */
export function normalizeDoseUm(doseUm: number): string {
  if (!Number.isFinite(doseUm) || doseUm < 0) return "0.5";
  const rounded = Number(doseUm.toFixed(6));
  return String(rounded);
}

/**
 * Deterministic canonical coordinate key: `mode|cell_depmap_id|cid|dose_um`.
 * Falls back to normalized drug name when pubchem_cid is absent.
 */
export function buildScreenExpKey(
  mode: string,
  cellDepmapId: string,
  pubchemCid: number | null | undefined,
  doseUm: number,
  drugName?: string
): string {
  const normMode = (mode || DEFAULT_SCREEN_MODE).trim().toLowerCase();
  const normCell = cellDepmapId.trim().toUpperCase();
  const cidNum = pubchemCid != null ? Number(pubchemCid) : NaN;
  const normCid =
    Number.isFinite(cidNum) && cidNum > 0
      ? String(Math.trunc(cidNum))
      : `name:${(drugName || "unknown").trim().toLowerCase().replace(/\s+/g, "_")}`;
  const normDose = normalizeDoseUm(doseUm);
  return `${normMode}|${normCell}|${normCid}|${normDose}`;
}

function clampScore(v: number): number {
  const clamped = Math.max(-100, Math.min(100, v));
  return Number(clamped.toFixed(2));
}

function normalizePathway12(raw: unknown): number[] | null {
  if (Array.isArray(raw)) {
    if (raw.length !== 12) return null;
    const out: number[] = [];
    for (const v of raw) {
      const n = Number(v);
      if (!Number.isFinite(n)) return null;
      out.push(clampScore(n));
    }
    return out;
  }
  if (raw && typeof raw === "object") {
    const rec = raw as Record<string, unknown>;
    let matched = 0;
    const out = CANONICAL_PATHWAYS.map((p) => {
      const val = rec[p.id];
      if (val !== undefined && val !== null && Number.isFinite(Number(val))) {
        matched++;
        return clampScore(Number(val));
      }
      return 0;
    });
    return matched > 0 ? out : null;
  }
  return null;
}

function normalizeCompactGeneList(raw: unknown, maxLen: number): CompactGeneHit[] {
  if (!Array.isArray(raw)) return [];
  const out: CompactGeneHit[] = [];
  const seen = new Set<string>();
  for (const item of raw) {
    if (out.length >= maxLen) break;
    let gene = "";
    let score = 0;
    if (typeof item === "string") {
      gene = item.trim().toUpperCase();
      score = 0;
    } else if (Array.isArray(item) && item.length >= 1) {
      gene = String(item[0] ?? "").trim().toUpperCase();
      score = Number(item[1] ?? 0);
    } else if (item && typeof item === "object") {
      const obj = item as Record<string, unknown>;
      gene = String(obj.gene ?? obj.symbol ?? "").trim().toUpperCase();
      const rawScore = obj.score ?? obj.predicted_lfc ?? obj.lfc ?? obj.logit ?? 0;
      score = Number(rawScore);
    }
    if (!gene || gene.length > 32 || seen.has(gene)) continue;
    if (!Number.isFinite(score)) score = 0;
    seen.add(gene);
    out.push({ gene, score: Number(score.toFixed(4)) });
  }
  return out;
}

/**
 * Validates and normalizes a `vcah-logit-screen-v1` block/import submission payload.
 */
export function validateLogitScreenPayload(
  body: Record<string, unknown>
): ValidatedLogitScreenSubmit | InvalidLogitScreenSubmit {
  const schema = typeof body.schema === "string" ? body.schema.trim() : LOGIT_SCREEN_SCHEMA;
  if (schema !== LOGIT_SCREEN_SCHEMA) {
    return { ok: false, error: `Unsupported schema '${schema}'. Expected '${LOGIT_SCREEN_SCHEMA}'.` };
  }

  const handle = typeof body.worker_handle === "string" ? body.worker_handle.trim() : "";
  if (!HANDLE_RE.test(handle)) {
    return { ok: false, error: "Invalid worker_handle (alphanumeric, -, _, max 39 chars)" };
  }

  const rawGpu =
    typeof body.gpu_model === "string" && body.gpu_model.trim()
      ? body.gpu_model.trim().slice(0, 64)
      : "Fast Logit Screen";
  const agentClient =
    typeof body.agent_client === "string" && body.agent_client.trim()
      ? body.agent_client.trim().slice(0, 32)
      : "";
  const gpuModel =
    agentClient && !rawGpu.toLowerCase().includes(agentClient.toLowerCase())
      ? `${rawGpu} · ${agentClient}`.slice(0, 80)
      : rawGpu.slice(0, 80);
  const blockId =
    typeof body.block_id === "string" && body.block_id.trim()
      ? body.block_id.trim().slice(0, 80)
      : null;
  const mode =
    typeof body.mode === "string" && body.mode.trim()
      ? body.mode.trim().toLowerCase().slice(0, 48)
      : DEFAULT_SCREEN_MODE;
  const sourceCredit =
    typeof body.source_credit === "string" && body.source_credit.trim()
      ? body.source_credit.trim().slice(0, 120)
      : null;
  const sourceLicense =
    typeof body.source_license === "string" && body.source_license.trim()
      ? body.source_license.trim().slice(0, 64)
      : "CC0-1.0";

  if (!Array.isArray(body.entries) || body.entries.length === 0) {
    return { ok: false, error: "entries must be a non-empty array" };
  }
  if (body.entries.length > MAX_ENTRIES_PER_SUBMIT) {
    return { ok: false, error: `Maximum ${MAX_ENTRIES_PER_SUBMIT} entries per submission` };
  }

  const entries: NormalizedScreenEntry[] = [];
  const seenKeys = new Set<string>();
  let intraBatchDuplicates = 0;

  for (let i = 0; i < body.entries.length; i++) {
    const raw = body.entries[i];
    if (!raw || typeof raw !== "object") {
      return { ok: false, error: `entries[${i}] must be an object` };
    }
    const rec = raw as Record<string, unknown>;
    const cellDepmapId = typeof rec.cell_depmap_id === "string" ? rec.cell_depmap_id.trim().toUpperCase().slice(0, 32) : "";
    const cellName = typeof rec.cell_name === "string" ? rec.cell_name.trim().slice(0, 48) : "";
    const drugName = typeof rec.drug_name === "string" ? rec.drug_name.trim().slice(0, 120) : "";
    if (!cellDepmapId || !cellName || !drugName) {
      return { ok: false, error: `entries[${i}] requires cell_depmap_id, cell_name, and drug_name` };
    }

    let pubchemCid: number | null = null;
    if (rec.pubchem_cid !== undefined && rec.pubchem_cid !== null && rec.pubchem_cid !== "") {
      const cidVal = Number(rec.pubchem_cid);
      if (!Number.isFinite(cidVal) || cidVal <= 0 || !Number.isInteger(cidVal)) {
        return { ok: false, error: `entries[${i}].pubchem_cid must be a positive integer or null` };
      }
      pubchemCid = cidVal;
    }

    const doseUm = rec.dose_um !== undefined && rec.dose_um !== null ? Number(rec.dose_um) : 0.5;
    if (!Number.isFinite(doseUm) || doseUm < 0) {
      return { ok: false, error: `entries[${i}].dose_um must be a non-negative number` };
    }

    const pathway12 = normalizePathway12(rec.pathway_12);
    if (!pathway12) {
      return { ok: false, error: `entries[${i}].pathway_12 must be a 12-element numeric array or pathway score map` };
    }

    const topUp = normalizeCompactGeneList(rec.top_up, MAX_COMPACT_TOP_GENES);
    const topDown = normalizeCompactGeneList(rec.top_down, MAX_COMPACT_TOP_GENES);
    const pathwayMarkers = normalizeCompactGeneList(rec.pathway_markers, MAX_COMPACT_MARKER_GENES);
    if (topUp.length === 0 && topDown.length === 0) {
      return { ok: false, error: `entries[${i}] must include at least one gene in top_up or top_down` };
    }

    const entryMode =
      typeof rec.mode === "string" && rec.mode.trim()
        ? rec.mode.trim().toLowerCase().slice(0, 48)
        : mode;
    const expKey = buildScreenExpKey(entryMode, cellDepmapId, pubchemCid, doseUm, drugName);
    if (seenKeys.has(expKey)) {
      intraBatchDuplicates++;
      continue;
    }
    seenKeys.add(expKey);

    const compactGenes: CompactGenesPayload = {
      top_up: topUp,
      top_down: topDown,
      ...(pathwayMarkers.length > 0 ? { pathway_markers: pathwayMarkers } : {}),
    };

    entries.push({
      exp_key: expKey,
      mode: entryMode,
      cell_depmap_id: cellDepmapId,
      cell_name: cellName,
      drug_name: drugName,
      pubchem_cid: pubchemCid,
      dose_um: Number(doseUm.toFixed(6)),
      pathway_12: pathway12,
      compact_genes: compactGenes,
    });
  }

  return {
    ok: true,
    schema: LOGIT_SCREEN_SCHEMA,
    worker_handle: handle,
    gpu_model: gpuModel,
    block_id: blockId,
    mode,
    source_credit: sourceCredit,
    source_license: sourceLicense,
    entries,
    intra_batch_duplicates: intraBatchDuplicates,
  };
}

/**
 * Awards +15 pts per completed block, or +1 pt per 50 newly imported entries (capped at 50 pts/batch).
 */
export function calculateBlockSubmitPoints(opts: {
  hasBlockId: boolean;
  blockTransitionedToDone: boolean;
  insertedCount: number;
}): number {
  if (opts.hasBlockId) {
    return opts.blockTransitionedToDone ? BLOCK_COMPLETION_POINTS : 0;
  }
  if (opts.insertedCount <= 0) return 0;
  return Math.min(MAX_IMPORT_POINTS_PER_BATCH, Math.floor(opts.insertedCount / IMPORT_ENTRIES_PER_POINT));
}
