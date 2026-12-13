/**
 * VirtualCellAtHome — Single-Run Publish & Task Dispatch Engine
 * License: 0BSD (@advancedsuperintelligence)
 *
 * Implements:
 * - Immediate single-run publish validation & preview decoding (+25 pts Frontier, +5 pts custom-*)
 * - Clean Frontier-first queued-task leasing (no 3/3 quorum or distinct-IP restrictions)
 * - Exact Rank-Biased Overlap rbo(list1, list2, p = 0.95), Jaccard, sign-flip rate, and Pearson r
 *   utilities for optional replicate comparison
 */

import { Stage1GeneEntry, decodeStage1Entries, DecodedGenePrediction } from "./decoder";

export const PRIORITY_POINTS = 25;
export const CUSTOM_POINTS = 5;

export function pointsForTaskId(taskId: string): number {
  return taskId.trim().toLowerCase().startsWith("custom-")
    ? CUSTOM_POINTS
    : PRIORITY_POINTS;
}

export interface SubmissionInput {
  worker_handle: string;
  gpu_model: string;
  model_sha: string;
  entries: Stage1GeneEntry[];
}

export interface PublishEvaluation {
  status: "published" | "rejected";
  worker_handle: string;
  published_entries: Stage1GeneEntry[];
  decoded_preview_up: DecodedGenePrediction[];
  decoded_preview_down: DecodedGenePrediction[];
  awarded_points: number;
  mean_rbo: number | null;
  mean_pearson_r: number | null;
  reason: string;
}

/**
 * Exact extrapolated Rank-Biased Overlap (RBO_ext, Webber et al. 2010).
 * Returns a value in [0, 1].
 * - Identical non-empty lists -> 1.0
 * - Disjoint non-empty lists -> 0.0
 */
export function rbo(list1: readonly string[], list2: readonly string[], p = 0.95): number {
  if (p <= 0 || p >= 1) {
    throw new Error(`RBO persistence p must be in (0, 1), got ${p}`);
  }
  const n1 = list1.length;
  const n2 = list2.length;
  if (n1 === 0 && n2 === 0) return 1.0;
  if (n1 === 0 || n2 === 0) return 0.0;

  const shortList = n1 <= n2 ? list1 : list2;
  const longList = n1 <= n2 ? list2 : list1;
  const s = shortList.length;
  const l = longList.length;

  const seenShort = new Set<string>();
  const seenLong = new Set<string>();
  let overlap = 0;
  let overlapAtS = 0;

  let sum1 = 0;
  let sum2 = 0;
  let pPow = 1.0; // p^(d-1)

  for (let d = 1; d <= l; d++) {
    const itemLong = longList[d - 1];
    if (!seenLong.has(itemLong)) {
      seenLong.add(itemLong);
      if (seenShort.has(itemLong)) {
        overlap++;
      }
    }
    if (d <= s) {
      const itemShort = shortList[d - 1];
      if (!seenShort.has(itemShort)) {
        seenShort.add(itemShort);
        if (seenLong.has(itemShort)) {
          overlap++;
        }
      }
      if (d === s) {
        overlapAtS = overlap;
      }
    }

    sum1 += (overlap / d) * pPow;
    if (d > s) {
      sum2 += ((overlapAtS * (d - s)) / (s * d)) * pPow;
    }
    pPow *= p;
  }

  // pPow is now p^l
  const extrapolatedTail = ((overlap - overlapAtS) / l + overlapAtS / s) * pPow;
  const score = (1 - p) * (sum1 + sum2) + extrapolatedTail;
  return Math.max(0, Math.min(1, Number(score.toFixed(6))));
}

/**
 * Exact Jaccard similarity |A ∩ B| / |A ∪ B|.
 */
export function jaccard(list1: readonly string[], list2: readonly string[]): number {
  const set1 = new Set(list1);
  const set2 = new Set(list2);
  if (set1.size === 0 && set2.size === 0) return 1.0;
  let inter = 0;
  for (const x of set1) {
    if (set2.has(x)) inter++;
  }
  const union = set1.size + set2.size - inter;
  return union === 0 ? 0 : Number((inter / union).toFixed(6));
}

/**
 * Fraction of shared genes whose predicted direction ("up" vs "down") disagrees.
 */
export function signFlipRate(
  entries1: readonly Stage1GeneEntry[],
  entries2: readonly Stage1GeneEntry[]
): number {
  const map1 = new Map<string, "up" | "down">();
  for (const e of entries1) map1.set(e.gene, e.direction);

  let shared = 0;
  let flips = 0;
  for (const e of entries2) {
    const dir1 = map1.get(e.gene);
    if (dir1 !== undefined) {
      shared++;
      if (dir1 !== e.direction) flips++;
    }
  }
  return shared === 0 ? 0 : Number((flips / shared).toFixed(6));
}

/**
 * Pearson correlation r across signed scores of shared genes.
 */
export function pearsonR(
  entries1: readonly Stage1GeneEntry[],
  entries2: readonly Stage1GeneEntry[]
): number {
  const map1 = new Map<string, number>();
  for (const e of entries1) {
    map1.set(e.gene, e.direction === "down" ? -Math.abs(e.score) : Math.abs(e.score));
  }
  const xs: number[] = [];
  const ys: number[] = [];
  for (const e of entries2) {
    const v1 = map1.get(e.gene);
    if (v1 !== undefined) {
      xs.push(v1);
      ys.push(e.direction === "down" ? -Math.abs(e.score) : Math.abs(e.score));
    }
  }
  const n = xs.length;
  if (n < 2) return 0;

  let meanX = 0;
  let meanY = 0;
  for (let i = 0; i < n; i++) {
    meanX += xs[i];
    meanY += ys[i];
  }
  meanX /= n;
  meanY /= n;

  let num = 0;
  let denX = 0;
  let denY = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - meanX;
    const dy = ys[i] - meanY;
    num += dx * dy;
    denX += dx * dx;
    denY += dy * dy;
  }
  const denom = Math.sqrt(denX * denY);
  if (denom === 0) return 0;
  return Number(Math.max(-1, Math.min(1, num / denom)).toFixed(6));
}

/**
 * Evaluate a single volunteer GPU submission for immediate live publish to /atlas.
 * - Requires at least 1 valid gene entry with finite score and valid direction.
 * - Immediately returns status = 'published', top-10 up/down previews, and points (+25 Frontier, +5 custom-*).
 */
export function evaluateSingleRunPublish(
  submission: SubmissionInput,
  taskId: string
): PublishEvaluation {
  const validEntries = submission.entries.filter(
    (e) =>
      e &&
      typeof e.gene === "string" &&
      e.gene.trim().length > 0 &&
      (e.direction === "up" || e.direction === "down") &&
      Number.isFinite(e.score)
  );

  if (validEntries.length === 0) {
    return {
      status: "rejected",
      worker_handle: submission.worker_handle,
      published_entries: [],
      decoded_preview_up: [],
      decoded_preview_down: [],
      awarded_points: 0,
      mean_rbo: null,
      mean_pearson_r: null,
      reason: "Rejected: Stage-1 payload contained zero valid gene predictions.",
    };
  }

  const upEntries = validEntries
    .filter((e) => e.direction === "up")
    .sort((a, b) => Math.abs(b.score) - Math.abs(a.score));
  const downEntries = validEntries
    .filter((e) => e.direction === "down")
    .sort((a, b) => Math.abs(b.score) - Math.abs(a.score));
  const publishedEntries = [...upEntries, ...downEntries];

  const decoded = decodeStage1Entries(publishedEntries);
  const decodedUp = decoded.filter((d) => d.direction === "up").slice(0, 10);
  const decodedDown = decoded.filter((d) => d.direction === "down").slice(0, 10);
  const pts = pointsForTaskId(taskId);

  return {
    status: "published",
    worker_handle: submission.worker_handle,
    published_entries: publishedEntries,
    decoded_preview_up: decodedUp,
    decoded_preview_down: decodedDown,
    awarded_points: pts,
    mean_rbo: null,
    mean_pearson_r: null,
    reason: `Published immediately to In Silico Atlas (+${pts} pts to @${submission.worker_handle}).`,
  };
}

export interface LeaseCandidateTask {
  id: string;
  campaign_id?: string;
  status: string;
  created_at?: string;
  cell_context?: string;
  dataset?: string;
}

/**
 * Evidence-prioritized default dispatch tiers (2026-12-06 audit):
 * Tier 0: Exact 0.05 uM RDKit wet-lab calibration against all 35 Tahoe-100M A549 profiles.
 * Tier 1: In-distribution A549 FDA cancer kinase inhibitors (the narrow domain showing above-chance wet-lab signal).
 * Tier 2: Explicit user-queued custom-* runs on in-distribution cancer cell lines.
 * Low-signal / unvalidated campaigns (e.g. dual-crispr-k562, non-kinase fda-repurposing-tahoe, HepG2/HCT116 combos)
 * remain available via explicit campaign_id, task_id, or include_opt_in=true, but are NOT auto-assigned by default.
 */
export const DEFAULT_EVIDENCE_PRIORITY_CAMPAIGNS = [
  "wetlab-calibration-a549-v2",
  "kinase-signal-a549-v2",
] as const;

export const IN_DISTRIBUTION_CANCER_CONTEXTS = new Set<string>([
  "A549",
  "PANC-1",
  "MIA PACA-2",
  "ASPC-1",
  "A-427",
]);

/**
 * Classifies a queued task under the evidence-prioritized default dispatch policy.
 * Returns 0 (wet-lab calibration), 1 (cancer kinase panel), 2 (in-distribution custom task),
 * or null if the task is opt-in only and should not be auto-dispatched to default volunteers.
 */
export function classifyDefaultLeaseTier(task: LeaseCandidateTask): number | null {
  const cid = (task.campaign_id ?? "").trim().toLowerCase();
  if (cid === "wetlab-calibration-a549-v2") return 0;
  if (cid === "kinase-signal-a549-v2") return 1;
  if (task.id.toLowerCase().startsWith("custom-")) {
    const ctx = (task.cell_context ?? "").trim().toUpperCase();
    if (!ctx || IN_DISTRIBUTION_CANCER_CONTEXTS.has(ctx)) return 2;
  }
  return null;
}

export interface ActiveLeaseRecord {
  worker_handle: string;
  task_ids: readonly string[];
}

/**
 * Parse requested lease batch size accepting `batch_size`, `n`, or `count`.
 */
export function parseLeaseBatchSize(
  body: Record<string, unknown>,
  defaultBatch = 8,
  maxBatch = 50
): number {
  const raw = body.batch_size ?? body.n ?? body.count ?? defaultBatch;
  const parsed = Number(raw);
  return Math.max(1, Math.min(maxBatch, Number.isFinite(parsed) ? Math.floor(parsed) : defaultBatch));
}

/**
 * Parse an optional string array filter (e.g., `supported_contexts` or `supported_datasets`).
 */
export function parseStringFilterList(raw: unknown): string[] | undefined {
  if (!Array.isArray(raw)) return undefined;
  const cleaned = raw
    .filter((v): v is string => typeof v === "string" && v.trim().length > 0)
    .map((v) => v.trim());
  return cleaned.length > 0 ? cleaned : undefined;
}

/**
 * Extract submission items from `POST /api/submit` accepting `submissions`, `results`, or a single-item body.
 */
export function extractSubmitItems(body: Record<string, unknown>): Record<string, unknown>[] {
  if (Array.isArray(body.submissions)) {
    return body.submissions as Record<string, unknown>[];
  }
  if (Array.isArray(body.results)) {
    return body.results as Record<string, unknown>[];
  }
  if (typeof body.task_id === "string" || typeof body.id === "string") {
    return [body];
  }
  return [];
}

/**
 * Normalize per-item fields on `POST /api/submit` (`task_id` | `id`, `stage1_b64` | `stage1_int16_gz_b64` | `receipt_b64`).
 */
export function normalizeSubmitItem(item: Record<string, unknown>): {
  taskId: string;
  stage1B64: string;
} {
  const taskId =
    typeof item.task_id === "string" && item.task_id.trim()
      ? item.task_id.trim()
      : typeof item.id === "string" && item.id.trim()
      ? item.id.trim()
      : "";

  const stage1B64 =
    typeof item.stage1_b64 === "string" && item.stage1_b64.trim()
      ? item.stage1_b64.trim()
      : typeof item.stage1_int16_gz_b64 === "string" && item.stage1_int16_gz_b64.trim()
      ? item.stage1_int16_gz_b64.trim()
      : typeof item.receipt_b64 === "string" && item.receipt_b64.trim()
      ? item.receipt_b64.trim()
      : "";

  return { taskId, stage1B64 };
}

/**
 * Clean single-run task selector for POST /api/lease:
 * 1. Leases ONLY `status === 'queued'` tasks (skips already-published tasks so GPUs focus 100% on unmapped gaps).
 * 2. No same-IP blocking and no blind_1/blind_2 quorum-chasing.
 * 3. Skips tasks currently held in an active (non-expired) lease by another worker to avoid redundant compute.
 * 4. Filters by optional case-insensitive `supportedContexts` and `supportedDatasets` if provided.
 * 5. When `evidencePrioritized` is true (default volunteer dispatch), filters out opt-in-only low-signal queues
 *    and orders Wet-Lab Calibration (0) -> Cancer Kinase Panel (1) -> In-Distribution Custom Tasks (2).
 *    Otherwise orders Frontier Priority Queue tasks ahead of `custom-*` tasks, then `created_at` ASC.
 */
export function selectTasksForLease<T extends LeaseCandidateTask>(
  tasks: readonly T[],
  opts: {
    workerHandle: string;
    limit: number;
    activeLeases?: readonly ActiveLeaseRecord[];
    supportedContexts?: readonly string[];
    supportedDatasets?: readonly string[];
    evidencePrioritized?: boolean;
  }
): T[] {
  const handleLower = opts.workerHandle.trim().toLowerCase();

  // Avoid handing two different GPUs the exact same queued task concurrently
  const leasedByOther = new Set<string>();
  for (const lease of opts.activeLeases ?? []) {
    const lh = lease.worker_handle.trim().toLowerCase();
    if (!lh || lh === handleLower) continue;
    for (const tid of lease.task_ids) {
      leasedByOther.add(tid);
    }
  }

  const allowedContexts =
    opts.supportedContexts && opts.supportedContexts.length > 0
      ? new Set(opts.supportedContexts.map((c) => c.trim().toLowerCase()).filter(Boolean))
      : null;
  const allowedDatasets =
    opts.supportedDatasets && opts.supportedDatasets.length > 0
      ? new Set(opts.supportedDatasets.map((d) => d.trim().toLowerCase()).filter(Boolean))
      : null;

  const eligible = tasks.filter((t) => {
    if (t.status !== "queued" || leasedByOther.has(t.id)) return false;
    if (opts.evidencePrioritized && classifyDefaultLeaseTier(t) === null) return false;
    if (allowedContexts && allowedContexts.size > 0) {
      const ctx = typeof t.cell_context === "string" ? t.cell_context.trim().toLowerCase() : "";
      if (!ctx || !allowedContexts.has(ctx)) return false;
    }
    if (allowedDatasets && allowedDatasets.size > 0) {
      const ds = typeof t.dataset === "string" ? t.dataset.trim().toLowerCase() : "";
      if (!ds || !allowedDatasets.has(ds)) return false;
    }
    return true;
  });

  eligible.sort((a, b) => {
    if (opts.evidencePrioritized) {
      const aTier = classifyDefaultLeaseTier(a) ?? 99;
      const bTier = classifyDefaultLeaseTier(b) ?? 99;
      if (aTier !== bTier) return aTier - bTier;
      return (a.created_at ?? "").localeCompare(b.created_at ?? "");
    }
    const aCustom = a.id.toLowerCase().startsWith("custom-") ? 1 : 0;
    const bCustom = b.id.toLowerCase().startsWith("custom-") ? 1 : 0;
    if (aCustom !== bCustom) return aCustom - bCustom;
    return (a.created_at ?? "").localeCompare(b.created_at ?? "");
  });

  return eligible.slice(0, Math.max(0, opts.limit));
}
