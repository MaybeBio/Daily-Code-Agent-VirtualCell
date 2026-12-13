/**
 * LeftToSolve-Compatible Biology Problem Desk (/desk & /api/desk/*)
 *
 * Exposes VirtualCellAtHome's live screening blocks, full 8K decoder queue,
 * and no-GPU hosted A549 queue as a finite-countdown problem desk with:
 *   - GET  /api/desk              -> Live countdown, open/in-progress/solved tickets & recent teamNotes
 *   - GET  /api/desk/problem/:id  -> Single problem details + chronological teamNotes
 *   - POST /api/desk/next         -> Lease next open problem matching agent hardware_tier + prior teamNotes
 *   - POST /api/desk/note         -> Post a teamNotes handoff/finding entry for humans & future agents
 *   - POST /api/desk/release      -> Cleanly release an active lease (with optional reason note)
 *
 * Public identity: @advancedsuperintelligence (Code: 0BSD, Data: CC0-1.0)
 */

const DESK_HANDLE_RE = /^[A-Za-z0-9][A-Za-z0-9_-]{0,38}$/;

export interface DeskNoteRow {
  id: number;
  problem_id: string;
  author_handle: string;
  agent_client: string | null;
  note_type: string;
  body: string;
  created_at: string;
}

export interface DeskLeaseRow {
  problem_id: string;
  handle: string;
  agent_client: string | null;
  hardware_tier: string | null;
  leased_at: string;
  expires_at: string;
}

export interface DeskProblemItem {
  problem_id: string;
  kind: "block" | "task" | "hosted_a549";
  title: string;
  cell_context: string;
  dose_hint: string;
  drug_count: number;
  lane: "speedrun_block" | "full_8k" | "hosted_space_eligible";
  hardware_required: string;
  status: "open" | "in_progress" | "solved";
  live_agents: number;
  claimed_by: string | null;
  solved_by: string | null;
  agent_client: string | null;
  updated_at: string;
  notes_count: number;
  latest_note: string | null;
  run_hint: string;
  result_url: string | null;
}

interface RawBlockRow {
  block_id: string;
  mode: string;
  cell_depmap_id: string;
  cell_name: string;
  drug_start_idx: number;
  drug_count: number;
  status: string;
  leased_by: string | null;
  lease_expires_at: string | null;
  entry_count: number;
  source_credit: string | null;
  completed_at: string | null;
  updated_at: string;
}

interface RawTaskRow {
  id: string;
  campaign_id: string;
  status: string;
  dataset: string;
  cell_context: string;
  perturbation_type: string;
  perturbation_json: string;
  runtime_precision: string | null;
  consensus_at: string | null;
  updated_at: string;
}

let deskTablesEnsured = false;

export async function ensureDeskTables(db: D1Database): Promise<void> {
  if (deskTablesEnsured) return;
  try {
    await db
      .prepare(
        `CREATE TABLE IF NOT EXISTS desk_notes (
           id INTEGER PRIMARY KEY AUTOINCREMENT,
           problem_id TEXT NOT NULL,
           author_handle TEXT NOT NULL,
           agent_client TEXT,
           note_type TEXT NOT NULL DEFAULT 'note',
           body TEXT NOT NULL,
           created_at TEXT NOT NULL
         )`
      )
      .run();
    await db.prepare("CREATE INDEX IF NOT EXISTS idx_desk_notes_problem ON desk_notes(problem_id, id DESC)").run();
    await db
      .prepare(
        `CREATE TABLE IF NOT EXISTS desk_leases (
           problem_id TEXT PRIMARY KEY,
           handle TEXT NOT NULL,
           agent_client TEXT,
           hardware_tier TEXT,
           leased_at TEXT NOT NULL,
           expires_at TEXT NOT NULL
         )`
      )
      .run();
    await db.prepare("CREATE INDEX IF NOT EXISTS idx_desk_leases_expires ON desk_leases(expires_at)").run();
    deskTablesEnsured = true;
  } catch {
    // Non-fatal in read-only or mock DB test contexts
  }
}

export function formatGpuWithAgent(gpuModelRaw: unknown, agentClientRaw: unknown, fallbackGpu: string): string {
  const gpu = typeof gpuModelRaw === "string" && gpuModelRaw.trim() ? gpuModelRaw.trim().slice(0, 64) : fallbackGpu;
  const agent = typeof agentClientRaw === "string" && agentClientRaw.trim() ? agentClientRaw.trim().slice(0, 32) : "";
  if (!agent) return gpu.slice(0, 80);
  if (gpu.toLowerCase().includes(agent.toLowerCase())) return gpu.slice(0, 80);
  return `${gpu} · ${agent}`.slice(0, 80);
}

function parseTaskLabel(pertJson: string, fallbackId: string): { label: string; drug: string | null; dose: string } {
  try {
    const p = JSON.parse(pertJson) as Record<string, unknown>;
    const drug =
      typeof p.drug === "string" && p.drug.trim()
        ? p.drug.trim()
        : Array.isArray(p.drugs) && typeof p.drugs[0] === "string"
        ? String(p.drugs[0]).trim()
        : null;
    const dose =
      typeof p.dose === "string" && p.dose.trim()
        ? p.dose.trim()
        : p.dose_um != null
        ? `${p.dose_um} µM`
        : "0.5 µM";
    const label =
      typeof p.label === "string" && p.label.trim()
        ? p.label.trim()
        : drug
        ? `${drug} (${dose})`
        : fallbackId;
    return { label, drug, dose };
  } catch {
    return { label: fallbackId, drug: null, dose: "0.5 µM" };
  }
}

function isFutureIso(iso: string | null | undefined, nowMs: number): boolean {
  if (!iso) return false;
  const t = Date.parse(iso);
  return Number.isFinite(t) && t > nowMs;
}

export async function buildDeskSnapshot(db: D1Database, limit = 160): Promise<{
  summary: {
    total_problems: number;
    left_to_solve: number;
    solved_count: number;
    in_progress_count: number;
    live_agents: number;
    total_notes: number;
    by_lane: { speedrun_open: number; full_8k_open: number; hosted_a549_open: number };
  };
  problems: DeskProblemItem[];
  recent_notes: DeskNoteRow[];
}> {
  await ensureDeskTables(db);
  const nowMs = Date.now();
  const nowIso = new Date(nowMs).toISOString();

  const [blocksRes, queuedTasksRes, recentSolvedTasksRes, leasesRes, notesAggRes, recentNotesRes, countsRes] =
    await Promise.all([
      db
        .prepare(
          `SELECT block_id, mode, cell_depmap_id, cell_name, drug_start_idx, drug_count, status,
                  leased_by, lease_expires_at, entry_count, source_credit, completed_at, updated_at
           FROM blocks
           ORDER BY CASE status WHEN 'leased' THEN 0 WHEN 'queued' THEN 1 ELSE 2 END, updated_at DESC
           LIMIT 120`
        )
        .all<RawBlockRow>()
        .catch(() => ({ results: [] as RawBlockRow[] })),
      db
        .prepare(
          `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json,
                  runtime_precision, consensus_at, updated_at
           FROM tasks
           WHERE status IN ('queued', 'leased')
           ORDER BY CASE WHEN id LIKE 'custom-%' THEN 1 ELSE 0 END, created_at ASC
           LIMIT 60`
        )
        .all<RawTaskRow>()
        .catch(() => ({ results: [] as RawTaskRow[] })),
      db
        .prepare(
          `SELECT id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json,
                  runtime_precision, consensus_at, updated_at
           FROM tasks
           WHERE status IN ('published', 'consensus_3')
           ORDER BY updated_at DESC
           LIMIT 30`
        )
        .all<RawTaskRow>()
        .catch(() => ({ results: [] as RawTaskRow[] })),
      db
        .prepare(`SELECT problem_id, handle, agent_client, hardware_tier, leased_at, expires_at FROM desk_leases WHERE expires_at > ?`)
        .bind(nowIso)
        .all<DeskLeaseRow>()
        .catch(() => ({ results: [] as DeskLeaseRow[] })),
      db
        .prepare(
          `SELECT problem_id, COUNT(*) AS cnt,
                  (SELECT body FROM desk_notes dn2 WHERE dn2.problem_id = desk_notes.problem_id ORDER BY id DESC LIMIT 1) AS latest_body
           FROM desk_notes GROUP BY problem_id`
        )
        .all<{ problem_id: string; cnt: number; latest_body: string | null }>()
        .catch(() => ({ results: [] as { problem_id: string; cnt: number; latest_body: string | null }[] })),
      db
        .prepare(`SELECT id, problem_id, author_handle, agent_client, note_type, body, created_at FROM desk_notes ORDER BY id DESC LIMIT 20`)
        .all<DeskNoteRow>()
        .catch(() => ({ results: [] as DeskNoteRow[] })),
      db
        .prepare(
          `SELECT
             (SELECT COUNT(*) FROM blocks WHERE status != 'done') AS open_blocks,
             (SELECT COUNT(*) FROM blocks WHERE status = 'done') AS done_blocks,
             (SELECT COUNT(*) FROM tasks WHERE status IN ('queued', 'leased')) AS open_tasks,
             (SELECT COUNT(*) FROM tasks WHERE status IN ('published', 'consensus_3')) AS done_tasks,
             (SELECT COUNT(*) FROM desk_notes) AS total_notes`
        )
        .first<{ open_blocks: number; done_blocks: number; open_tasks: number; done_tasks: number; total_notes: number }>()
        .catch(() => null),
    ]);

  const leaseMap = new Map<string, DeskLeaseRow>();
  for (const l of leasesRes.results || []) leaseMap.set(l.problem_id, l);

  const noteStatsMap = new Map<string, { cnt: number; latest: string | null }>();
  for (const n of notesAggRes.results || []) {
    noteStatsMap.set(n.problem_id, { cnt: Number(n.cnt || 0), latest: n.latest_body || null });
  }

  const problems: DeskProblemItem[] = [];
  let speedrunOpen = 0;
  let full8kOpen = 0;
  let hostedA549Open = 0;

  for (const b of blocksRes.results || []) {
    const pid = `block:${b.block_id}`;
    const dLease = leaseMap.get(pid);
    const activeBlockLease = b.status === "leased" && isFutureIso(b.lease_expires_at, nowMs);
    const status: "open" | "in_progress" | "solved" =
      b.status === "done" ? "solved" : dLease || activeBlockLease ? "in_progress" : "open";
    if (status !== "solved") speedrunOpen++;
    const nStat = noteStatsMap.get(pid);
    const doseMatch = b.block_id.match(/(\d+(?:[._]\d+)?)\s*u[mM]/);
    const doseHint = doseMatch ? `${doseMatch[1].replace("_", ".")} µM` : "0.5 µM";
    problems.push({
      problem_id: pid,
      kind: "block",
      title: `${b.cell_name} × ${b.drug_count} drugs (${b.block_id})`,
      cell_context: b.cell_name,
      dose_hint: doseHint,
      drug_count: Number(b.drug_count || 0),
      lane: "speedrun_block",
      hardware_required: "CUDA 16+ GB | Apple Silicon MLX (Beta) | CPU llama.cpp (Beta)",
      status,
      live_agents: status === "in_progress" ? 1 : 0,
      claimed_by: dLease?.handle || (activeBlockLease ? b.leased_by : null),
      solved_by: status === "solved" ? b.leased_by || b.source_credit || "volunteer" : null,
      agent_client: dLease?.agent_client || null,
      updated_at: b.completed_at || b.updated_at,
      notes_count: nStat?.cnt || 0,
      latest_note: nStat?.latest || null,
      run_hint: `python client/virtualcell_worker.py --mode logit-screen --handle <your-handle> --block-id ${b.block_id}`,
      result_url: status === "solved" ? `/map?cell=${encodeURIComponent(b.cell_name)}` : `/contribute`,
    });
  }

  for (const t of [...(queuedTasksRes.results || []), ...(recentSolvedTasksRes.results || [])]) {
    const pid = `task:${t.id}`;
    const dLease = leaseMap.get(pid);
    const isSolved = t.status === "published" || t.status === "consensus_3";
    const status: "open" | "in_progress" | "solved" = isSolved
      ? "solved"
      : dLease || t.status === "leased"
      ? "in_progress"
      : "open";
    const { label, drug, dose } = parseTaskLabel(t.perturbation_json, t.id);
    const isA549HostedEligible =
      !isSolved && t.cell_context.toUpperCase() === "A549" && t.perturbation_type === "drug" && Boolean(drug);
    if (!isSolved) {
      if (isA549HostedEligible) hostedA549Open++;
      else full8kOpen++;
    }
    const nStat = noteStatsMap.get(pid);
    problems.push({
      problem_id: pid,
      kind: isA549HostedEligible ? "hosted_a549" : "task",
      title: `${label} in ${t.cell_context} (${t.dataset})`,
      cell_context: t.cell_context,
      dose_hint: dose,
      drug_count: 1,
      lane: isA549HostedEligible ? "hosted_space_eligible" : "full_8k",
      hardware_required: isA549HostedEligible
        ? "No GPU (Google Space <=1K tok) or CUDA 16+ GB (Full 8K)"
        : "CUDA 16+ GB bf16 (Full 8K Decoder)",
      status,
      live_agents: status === "in_progress" ? 1 : 0,
      claimed_by: dLease?.handle || null,
      solved_by: isSolved ? (t.runtime_precision === "hosted-zerogpu-1024tok" ? "google-hf-space" : "volunteer") : null,
      agent_client: dLease?.agent_client || null,
      updated_at: t.consensus_at || t.updated_at,
      notes_count: nStat?.cnt || 0,
      latest_note: nStat?.latest || null,
      run_hint: isA549HostedEligible
        ? `POST /api/hosted-run {"cell_context":"A549","drug":"${drug}","dose":0.5}`
        : `python client/virtualcell_worker.py --handle <your-handle> --task-id ${t.id}`,
      result_url: isSolved ? `/atlas?task=${encodeURIComponent(t.id)}` : `/run`,
    });
  }

  // Sort: in_progress first, then open, then solved (most recent first)
  const rankOrder = { in_progress: 0, open: 1, solved: 2 };
  problems.sort((a, b) => rankOrder[a.status] - rankOrder[b.status] || b.updated_at.localeCompare(a.updated_at));

  const openTotal = Number(countsRes?.open_blocks ?? 0) + Number(countsRes?.open_tasks ?? 0);
  const solvedTotal = Number(countsRes?.done_blocks ?? 0) + Number(countsRes?.done_tasks ?? 0);
  const liveAgents = problems.reduce((acc, p) => acc + p.live_agents, 0);
  const inProgressCount = problems.filter((p) => p.status === "in_progress").length;

  return {
    summary: {
      total_problems: openTotal + solvedTotal,
      left_to_solve: openTotal,
      solved_count: solvedTotal,
      in_progress_count: inProgressCount,
      live_agents: liveAgents,
      total_notes: Number(countsRes?.total_notes ?? (recentNotesRes.results || []).length),
      by_lane: {
        speedrun_open: speedrunOpen,
        full_8k_open: full8kOpen,
        hosted_a549_open: hostedA549Open,
      },
    },
    problems: problems.slice(0, limit),
    recent_notes: recentNotesRes.results || [],
  };
}

export async function handleDeskNext(
  db: D1Database,
  origin: string,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  await ensureDeskTables(db);
  const handle = typeof body.handle === "string" ? body.handle.trim() : typeof body.worker_handle === "string" ? body.worker_handle.trim() : "";
  if (!DESK_HANDLE_RE.test(handle)) {
    return { status: 400, payload: { ok: false, error: "Provide a valid handle (alphanumeric, -, _, 1-39 chars)." } };
  }
  const agentClient =
    typeof body.agent_client === "string" && body.agent_client.trim() ? body.agent_client.trim().slice(0, 48) : null;
  const hardwareTier =
    typeof body.hardware_tier === "string" && body.hardware_tier.trim()
      ? body.hardware_tier.trim().slice(0, 48)
      : "cuda_24gb_plus";
  const preferId =
    typeof body.prefer_problem_id === "string" && body.prefer_problem_id.trim()
      ? body.prefer_problem_id.trim().slice(0, 120)
      : null;
  const reqLane = typeof body.lane === "string" && body.lane.trim() ? body.lane.trim().toLowerCase() : null;

  const snap = await buildDeskSnapshot(db, 160);
  const candidates = snap.problems.filter((p) => p.status === "open" || (p.status === "in_progress" && p.claimed_by === handle));

  let chosen: DeskProblemItem | undefined;
  if (preferId) {
    chosen = candidates.find((p) => p.problem_id === preferId);
  }
  if (!chosen && (hardwareTier === "no_local_ml_hardware" || reqLane === "hosted_space_eligible")) {
    chosen = candidates.find((p) => p.lane === "hosted_space_eligible");
    if (!chosen) {
      return {
        status: 200,
        payload: {
          ok: true,
          leased: false,
          hardware_tier: hardwareTier,
          message: "No queued A549 hosted-Space tickets right now. You can still run any verified A549 drug immediately via POST /api/hosted-run or open /desk.",
          hosted_run_endpoint: `${origin}/api/hosted-run`,
          example_payload: { cell_context: "A549", drug: "Vorinostat", dose: 0.5, max_new_tokens: 512, requested_by: handle },
          desk_summary: snap.summary,
        },
      };
    }
  }
  if (!chosen && reqLane) {
    chosen = candidates.find((p) => p.lane === reqLane);
  }
  if (!chosen && (hardwareTier === "apple_silicon_16gb_plus" || hardwareTier === "cpu_16gb_plus")) {
    chosen = candidates.find((p) => p.lane === "speedrun_block") || candidates[0];
  }
  if (!chosen) {
    chosen = candidates[0];
  }

  if (!chosen) {
    return {
      status: 200,
      payload: {
        ok: true,
        leased: false,
        message: "All queued Biology Desk tickets are currently claimed or solved! Check /bounties or nominate a new drug at /run.",
        desk_summary: snap.summary,
      },
    };
  }

  const nowMs = Date.now();
  const leasedAt = new Date(nowMs).toISOString();
  const expiresAt = new Date(nowMs + 60 * 60 * 1000).toISOString();
  await db
    .prepare(
      `INSERT OR REPLACE INTO desk_leases (problem_id, handle, agent_client, hardware_tier, leased_at, expires_at)
       VALUES (?, ?, ?, ?, ?, ?)`
    )
    .bind(chosen.problem_id, handle, agentClient, hardwareTier, leasedAt, expiresAt)
    .run();

  const notesRes = await db
    .prepare(`SELECT id, problem_id, author_handle, agent_client, note_type, body, created_at FROM desk_notes WHERE problem_id = ? ORDER BY id ASC LIMIT 50`)
    .bind(chosen.problem_id)
    .all<DeskNoteRow>()
    .catch(() => ({ results: [] as DeskNoteRow[] }));

  const portableFlag =
    hardwareTier === "apple_silicon_16gb_plus"
      ? `python client/speedrun_portable.py --backend mlx --handle ${handle} --canary-only`
      : hardwareTier === "cpu_16gb_plus"
      ? `python client/speedrun_portable.py --backend llamacpp --handle ${handle} --canary-only`
      : chosen.run_hint.replace("<your-handle>", handle);

  return {
    status: 200,
    payload: {
      ok: true,
      leased: true,
      problem: { ...chosen, status: "in_progress", live_agents: 1, claimed_by: handle, agent_client: agentClient },
      lease: { problem_id: chosen.problem_id, handle, agent_client: agentClient, hardware_tier: hardwareTier, leased_at: leasedAt, expires_at: expiresAt },
      team_notes: notesRes.results || [],
      run_command: portableFlag,
      endpoints: {
        note: `${origin}/api/desk/note`,
        release: `${origin}/api/desk/release`,
        submit_block: `${origin}/api/blocks/submit`,
        submit_full: `${origin}/api/submit`,
        hosted_run: `${origin}/api/hosted-run`,
      },
      desk_summary: snap.summary,
    },
  };
}

export async function handleDeskNote(
  db: D1Database,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  await ensureDeskTables(db);
  const problemId = typeof body.problem_id === "string" ? body.problem_id.trim().slice(0, 120) : "";
  const handle = typeof body.handle === "string" ? body.handle.trim() : typeof body.author_handle === "string" ? body.author_handle.trim() : "";
  const noteBody = typeof body.body === "string" ? body.body.trim() : typeof body.note === "string" ? body.note.trim() : "";
  const agentClient =
    typeof body.agent_client === "string" && body.agent_client.trim() ? body.agent_client.trim().slice(0, 48) : null;
  const rawType = typeof body.note_type === "string" ? body.note_type.trim().toLowerCase() : "note";
  const noteType = ["note", "finding", "blocked", "canary", "release"].includes(rawType) ? rawType : "note";

  if (!problemId) return { status: 400, payload: { ok: false, error: "Missing problem_id." } };
  if (!DESK_HANDLE_RE.test(handle)) return { status: 400, payload: { ok: false, error: "Invalid handle (1-39 alphanumeric, -, _)." } };
  if (!noteBody || noteBody.length < 3 || noteBody.length > 1200) {
    return { status: 400, payload: { ok: false, error: "Note body must be 3-1200 characters." } };
  }

  const nowIso = new Date().toISOString();
  const res = await db
    .prepare(
      `INSERT INTO desk_notes (problem_id, author_handle, agent_client, note_type, body, created_at)
       VALUES (?, ?, ?, ?, ?, ?)`
    )
    .bind(problemId, handle, agentClient, noteType, noteBody, nowIso)
    .run();

  return {
    status: 201,
    payload: {
      ok: true,
      note: {
        id: Number(res.meta?.last_row_id ?? 0),
        problem_id: problemId,
        author_handle: handle,
        agent_client: agentClient,
        note_type: noteType,
        body: noteBody,
        created_at: nowIso,
      },
    },
  };
}

export async function handleDeskRelease(
  db: D1Database,
  body: Record<string, unknown>
): Promise<{ status: number; payload: Record<string, unknown> }> {
  await ensureDeskTables(db);
  const problemId = typeof body.problem_id === "string" ? body.problem_id.trim().slice(0, 120) : "";
  const handle = typeof body.handle === "string" ? body.handle.trim() : "";
  const reason = typeof body.reason === "string" ? body.reason.trim().slice(0, 240) : "";
  const agentClient =
    typeof body.agent_client === "string" && body.agent_client.trim() ? body.agent_client.trim().slice(0, 48) : null;

  if (!problemId || !DESK_HANDLE_RE.test(handle)) {
    return { status: 400, payload: { ok: false, error: "Provide problem_id and valid handle to release lease." } };
  }

  const del = await db
    .prepare(`DELETE FROM desk_leases WHERE problem_id = ? AND handle = ?`)
    .bind(problemId, handle)
    .run();

  if (reason) {
    await db
      .prepare(
        `INSERT INTO desk_notes (problem_id, author_handle, agent_client, note_type, body, created_at)
         VALUES (?, ?, ?, 'release', ?, ?)`
      )
      .bind(problemId, handle, agentClient, `Released lease (${reason})`, new Date().toISOString())
      .run();
  }

  return {
    status: 200,
    payload: { ok: true, released: Number(del.meta?.changes ?? 0) > 0, problem_id: problemId, handle, reason: reason || null },
  };
}

export async function handleDeskProblemDetail(
  db: D1Database,
  problemId: string
): Promise<{ status: number; payload: Record<string, unknown> }> {
  await ensureDeskTables(db);
  const snap = await buildDeskSnapshot(db, 200);
  const problem = snap.problems.find((p) => p.problem_id === problemId) || null;
  const notesRes = await db
    .prepare(`SELECT id, problem_id, author_handle, agent_client, note_type, body, created_at FROM desk_notes WHERE problem_id = ? ORDER BY id ASC LIMIT 100`)
    .bind(problemId)
    .all<DeskNoteRow>()
    .catch(() => ({ results: [] as DeskNoteRow[] }));

  return {
    status: problem || (notesRes.results && notesRes.results.length) ? 200 : 404,
    payload: {
      ok: Boolean(problem || (notesRes.results && notesRes.results.length)),
      problem,
      team_notes: notesRes.results || [],
    },
  };
}

export function renderDeskContent(apiUrl: string): string {
  const deskPrompt = `Connect to the VirtualCellAtHome Biology Problem Desk at ${apiUrl}. First run \`python client/detect_hardware.py --json\` to detect my hardware_tier without allocating GPU memory, and tell me which capabilities my machine unlocks. Then call POST ${apiUrl}/api/desk/next with my handle, hardware_tier, and your agent_client name (e.g. Claude Code / Codex / Antigravity / Cursor) to claim the next open problem and read prior teamNotes. Execute the recommended local CellGemma command (or hosted A549 run if no local GPU), upload the packed receipt, and post a short summary via POST ${apiUrl}/api/desk/note (or cleanly release via POST ${apiUrl}/api/desk/release if blocked).`;

  return `
    <style>
      .desk-hero { display:flex; justify-content:space-between; align-items:flex-end; flex-wrap:wrap; gap:12px; margin-bottom:10px; }
      .desk-hero h1 { margin:0; font-size:clamp(1.35rem, 2.2vw, 1.95rem); letter-spacing:-0.025em; }
      .desk-why { display:grid; grid-template-columns:repeat(3, minmax(0, 1fr)); gap:10px; margin:10px 0 12px; }
      @media (max-width: 860px) { .desk-why { grid-template-columns:1fr; } }
      .desk-why-card { padding:10px 13px; border:1px solid var(--border); border-radius:11px; background:var(--surface-1); font-size:0.83rem; line-height:1.42; }
      .desk-why-card strong { display:block; color:var(--text); margin-bottom:3px; font-size:0.86rem; }
      .desk-filters { display:flex; gap:6px; flex-wrap:wrap; align-items:center; margin-bottom:10px; }
      .desk-row-open { cursor:pointer; }
      .desk-row-open:hover { background:rgba(2,132,199,0.06); }
      .desk-notes-box { background:var(--surface-2); border:1px solid var(--border); border-radius:10px; padding:10px 12px; margin:6px 0; }
      .desk-note-item { padding:6px 0; border-bottom:1px solid var(--border); font-size:0.82rem; }
      .desk-note-item:last-child { border-bottom:none; }
    </style>

    <div class="desk-hero">
      <div>
        <span class="badge badge-consensus" style="margin-bottom:6px;">LEFT TO SOLVE &middot; BIOLOGY DESK</span>
        <h1>Open Biology Problem Desk</h1>
        <p class="muted" style="margin:4px 0 0;font-size:0.88rem;">
          Claim an unmapped drug-cell problem, read prior <code>teamNotes</code>, run open-weight <strong>CellGemma</strong> on your hardware, and watch the remaining count tick down live under CC0-1.0.
        </p>
      </div>
      <div class="btn-row" style="margin:0;">
        <button class="btn btn-primary btn-sm" id="desk-copy-prompt" type="button">Copy Desk Prompt for My AI Agent</button>
        <a class="btn btn-sm" href="/contribute">Hardware Matrix &rarr;</a>
        <a class="btn btn-sm" href="/run">Nominate a Drug</a>
      </div>
    </div>

    <div class="stat-strip" aria-label="Problem Desk live countdown" style="margin:0 0 10px;">
      <div>
        <div class="stat-label">Left to solve</div>
        <div class="stat-val" id="desk-left" style="color:var(--cyan);">&mdash;</div>
        <div class="muted mono" style="font-size:0.68rem;">Open blocks &amp; 8K tasks</div>
      </div>
      <div>
        <div class="stat-label">Solved &amp; published</div>
        <div class="stat-val" id="desk-solved" style="color:var(--emerald);">&mdash;</div>
        <div class="muted mono" style="font-size:0.68rem;">Immediate live receipts</div>
      </div>
      <div>
        <div class="stat-label">Live agents</div>
        <div class="stat-val" id="desk-live">&mdash;</div>
        <div class="muted mono" style="font-size:0.68rem;">Active 60-min leases</div>
      </div>
      <div>
        <div class="stat-label">Team notes</div>
        <div class="stat-val" id="desk-notes-cnt">&mdash;</div>
        <div class="muted mono" style="font-size:0.68rem;">Shared agent handoffs</div>
      </div>
    </div>

    <!-- Item #4: Why Biology Works on a Problem Desk (Anti-Duplicate + Anti-Hype) -->
    <section aria-label="Why biology works on a problem desk" class="desk-why">
      <div class="desk-why-card">
        <strong>1. Zero Duplicate Science (2,679+ Wet-Lab Guards)</strong>
        <span class="muted">Every ticket is checked against 5 published wet-lab atlases (Tahoe-100M, sci-Plex3, Replogle, Parse 10M, Dong) so volunteer GPUs never waste cycles re-discovering already-measured biology.</span>
      </div>
      <div class="desk-why-card">
        <strong>2. Strict 3-Tier Provenance (Zero Cure Hype)</strong>
        <span class="muted">Fast AI triage (Tier 1 Speedrun), deep 8K simulations (Tier 2 ExpressionDecoder), and real lab measurements (Tier 3 Wet-Lab) are never blended &mdash; every simulation is an inspectable hypothesis for wet labs to test.</span>
      </div>
      <div class="desk-why-card">
        <strong>3. Pinned Per-Line Baselines &amp; Multi-Platform Weights</strong>
        <span class="muted">Each cancer line (PANC-1, MIA PaCa-2, AsPC-1, A-427, A549) uses its own SHA-256-pinned baseline with open <code>google/cellgemma-e4b</code> across CUDA, Apple Silicon MLX (Beta), CPU llama.cpp (Beta), and Google Space.</span>
      </div>
    </section>

    <section class="card" style="padding:10px 14px;margin-bottom:12px;">
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:6px;">
        <strong style="font-size:0.92rem;">LeftToSolve-Compatible Agent Protocol (4 Endpoints)</strong>
        <span class="mono muted" style="font-size:0.74rem;">Credit format: <code>@handle &middot; Hardware &middot; agent_client</code></span>
      </div>
      <pre class="code-block" style="margin:0;font-size:0.76rem;white-space:pre-wrap;">1. python client/detect_hardware.py --json
2. POST /api/desk/next     {"handle":"your-github","agent_client":"Claude Code","hardware_tier":"cuda_24gb_plus"}
3. Run returned command    (uploads to /api/blocks/submit, /api/submit, or /api/hosted-run with agent_client)
4. POST /api/desk/note     {"problem_id":"...","handle":"your-github","agent_client":"Claude Code","body":"Completed block; top hit ..."}</pre>
    </section>

    <section class="card" style="padding:12px 14px;">
      <div class="desk-filters">
        <strong style="font-size:0.94rem;margin-right:6px;">Active Problem Queue</strong>
        <button class="btn btn-sm btn-primary" type="button" data-desk-status="all">All</button>
        <button class="btn btn-sm" type="button" data-desk-status="open">Open</button>
        <button class="btn btn-sm" type="button" data-desk-status="in_progress">In Progress</button>
        <button class="btn btn-sm" type="button" data-desk-status="solved">Solved</button>
        <span class="muted" style="font-size:0.76rem;margin-left:auto;">Click any row to view/post <code>teamNotes</code></span>
      </div>
      <div style="overflow-x:auto;">
        <table>
          <thead>
            <tr>
              <th>Status</th>
              <th>Problem Ticket</th>
              <th>Lane &amp; Hardware</th>
              <th>Contributor / Agent</th>
              <th>Notes</th>
            </tr>
          </thead>
          <tbody id="desk-table-body">
            <tr><td colspan="5" class="muted mono" style="font-size:0.80rem;">Loading live problem desk&hellip;</td></tr>
          </tbody>
        </table>
      </div>
    </section>

    <script>
      (function () {
        const DESK_PROMPT = ${JSON.stringify(deskPrompt).replace(/</g, "\\u003c")};
        const esc = (v) => String(v == null ? "" : v).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
        const copyBtn = document.getElementById("desk-copy-prompt");
        if (copyBtn) {
          copyBtn.addEventListener("click", async () => {
            try {
              await navigator.clipboard.writeText(DESK_PROMPT);
              const orig = copyBtn.textContent;
              copyBtn.textContent = "Copied Desk Prompt!";
              setTimeout(() => { copyBtn.textContent = orig; }, 1800);
            } catch (_) { window.prompt("Copy desk prompt:", DESK_PROMPT); }
          });
        }

        let allProblems = [];
        let activeStatus = "all";
        let openProblemId = null;

        function statusBadge(st) {
          if (st === "solved") return '<span class="badge badge-consensus">Solved</span>';
          if (st === "in_progress") return '<span class="badge badge-baseline">Live (1 agent)</span>';
          return '<span class="badge" style="border-color:rgba(14,165,233,0.45);color:var(--cyan);">Open</span>';
        }

        async function loadNotes(pid, box) {
          box.innerHTML = '<div class="muted mono" style="font-size:0.76rem;">Loading teamNotes&hellip;</div>';
          try {
            const r = await fetch("/api/desk/problem/" + encodeURIComponent(pid));
            const d = await r.json();
            const notes = d.team_notes || [];
            const listHtml = notes.length
              ? notes.map((n) => '<div class="desk-note-item"><strong>@' + esc(n.author_handle) + '</strong>' + (n.agent_client ? ' <span class="mono muted">(' + esc(n.agent_client) + ')</span>' : '') + ' <span class="mono muted" style="font-size:0.70rem;">[' + esc(n.note_type) + ' &middot; ' + esc(String(n.created_at || "").slice(0, 16).replace("T", " ")) + 'Z]</span><div style="margin-top:2px;">' + esc(n.body) + '</div></div>').join("")
              : '<div class="muted" style="font-size:0.78rem;padding:4px 0;">No teamNotes yet for this ticket. Be the first human or agent to leave a handoff note!</div>';
            const prob = allProblems.find((p) => p.problem_id === pid);
            box.innerHTML =
              '<div class="desk-notes-box">' +
                '<div style="display:flex;justify-content:space-between;flex-wrap:wrap;gap:6px;margin-bottom:6px;font-size:0.76rem;">' +
                  '<span class="mono"><strong>Run hint:</strong> <code>' + esc(prob ? prob.run_hint : "") + '</code></span>' +
                  (prob && prob.result_url ? '<a href="' + esc(prob.result_url) + '">Open result / setup &rarr;</a>' : '') +
                '</div>' +
                listHtml +
                '<form class="desk-note-form" data-pid="' + esc(pid) + '" style="display:flex;flex-wrap:wrap;gap:6px;margin-top:8px;">' +
                  '<input name="handle" placeholder="GitHub handle" required style="width:140px;min-height:30px;padding:4px 8px;font-size:0.78rem;" />' +
                  '<input name="agent_client" placeholder="Agent (optional, e.g. Claude Code)" style="width:185px;min-height:30px;padding:4px 8px;font-size:0.78rem;" />' +
                  '<input name="body" placeholder="Leave a handoff note, benchmark observation, or blocker..." required style="flex:1;min-width:220px;min-height:30px;padding:4px 8px;font-size:0.78rem;" />' +
                  '<button class="btn btn-primary btn-sm" type="submit">Post teamNote</button>' +
                '</form>' +
              '</div>';
            const form = box.querySelector(".desk-note-form");
            if (form) {
              form.addEventListener("submit", async (ev) => {
                ev.preventDefault();
                const fd = new FormData(form);
                const resp = await fetch("/api/desk/note", {
                  method: "POST",
                  headers: { "Content-Type": "application/json" },
                  body: JSON.stringify({
                    problem_id: pid,
                    handle: String(fd.get("handle") || "").trim(),
                    agent_client: String(fd.get("agent_client") || "").trim(),
                    body: String(fd.get("body") || "").trim(),
                  }),
                });
                const resJson = await resp.json().catch(() => ({}));
                if (resp.ok && resJson.ok) {
                  await fetchDesk();
                  loadNotes(pid, box);
                } else {
                  alert(resJson.error || "Could not post note.");
                }
              });
            }
          } catch (err) {
            box.innerHTML = '<div class="muted">Failed to load notes.</div>';
          }
        }

        function renderTable() {
          const tbody = document.getElementById("desk-table-body");
          if (!tbody) return;
          const rows = allProblems.filter((p) => activeStatus === "all" || p.status === activeStatus);
          if (!rows.length) {
            tbody.innerHTML = '<tr><td colspan="5" class="muted">No problems matching this filter.</td></tr>';
            return;
          }
          tbody.innerHTML = rows.map((p) => {
            const who = p.status === "solved"
              ? (p.solved_by ? "@" + esc(p.solved_by) : "&mdash;")
              : (p.claimed_by ? "@" + esc(p.claimed_by) + (p.agent_client ? " &middot; " + esc(p.agent_client) : "") : '<span class="muted">Unclaimed</span>');
            const expanded = openProblemId === p.problem_id
              ? '<tr><td colspan="5" id="desk-expand-slot" style="padding-top:0;"></td></tr>'
              : '';
            return '<tr class="desk-row-open" data-pid="' + esc(p.problem_id) + '">' +
              '<td>' + statusBadge(p.status) + '</td>' +
              '<td><strong>' + esc(p.title) + '</strong><div class="mono muted" style="font-size:0.70rem;">' + esc(p.problem_id) + ' &middot; ' + esc(p.dose_hint) + '</div></td>' +
              '<td style="font-size:0.78rem;">' + esc(p.hardware_required) + '</td>' +
              '<td class="mono" style="font-size:0.78rem;">' + who + '</td>' +
              '<td class="mono" style="font-size:0.78rem;">' + Number(p.notes_count || 0) + '</td>' +
            '</tr>' + expanded;
          }).join("");

          tbody.querySelectorAll("tr.desk-row-open").forEach((tr) => {
            tr.addEventListener("click", () => {
              const pid = tr.getAttribute("data-pid");
              openProblemId = openProblemId === pid ? null : pid;
              renderTable();
              if (openProblemId) {
                const slot = document.getElementById("desk-expand-slot");
                if (slot) loadNotes(openProblemId, slot);
              }
            });
          });
        }

        document.querySelectorAll("[data-desk-status]").forEach((btn) => {
          btn.addEventListener("click", () => {
            activeStatus = btn.getAttribute("data-desk-status") || "all";
            document.querySelectorAll("[data-desk-status]").forEach((b) => b.classList.toggle("btn-primary", b === btn));
            renderTable();
          });
        });

        async function fetchDesk() {
          try {
            const r = await fetch("/api/desk");
            if (!r.ok) return;
            const d = await r.json();
            const s = d.summary || {};
            if (document.getElementById("desk-left")) document.getElementById("desk-left").textContent = Number(s.left_to_solve || 0).toLocaleString("en-US");
            if (document.getElementById("desk-solved")) document.getElementById("desk-solved").textContent = Number(s.solved_count || 0).toLocaleString("en-US");
            if (document.getElementById("desk-live")) document.getElementById("desk-live").textContent = Number(s.live_agents || 0).toLocaleString("en-US");
            if (document.getElementById("desk-notes-cnt")) document.getElementById("desk-notes-cnt").textContent = Number(s.total_notes || 0).toLocaleString("en-US");
            allProblems = d.problems || [];
            renderTable();
          } catch (_) {}
        }
        fetchDesk();
      })();
    </script>
  `;
}
