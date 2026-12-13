-- VirtualCellAtHome D1 Control Plane Schema (< 500 MB budget)
-- Public identity: @advancedsuperintelligence
-- License: 0BSD (code) / CC0-1.0 (data)

PRAGMA foreign_keys = ON;

-- 1. Frontier Campaigns
CREATE TABLE IF NOT EXISTS campaigns (
  id TEXT PRIMARY KEY,
  slug TEXT NOT NULL UNIQUE,
  title TEXT NOT NULL,
  subtitle TEXT NOT NULL,
  description TEXT NOT NULL,
  dataset TEXT NOT NULL,
  perturbation_type TEXT NOT NULL,
  target_tasks INTEGER NOT NULL DEFAULT 1000,
  priority INTEGER NOT NULL DEFAULT 100,
  status TEXT NOT NULL DEFAULT 'active' CHECK (status IN ('active', 'paused', 'completed')),
  created_at TEXT NOT NULL
);

-- 2. Perturbation Tasks
CREATE TABLE IF NOT EXISTS tasks (
  id TEXT PRIMARY KEY,
  campaign_id TEXT NOT NULL REFERENCES campaigns(id),
  status TEXT NOT NULL DEFAULT 'queued' CHECK (status IN ('queued', 'leased', 'published', 'blind_1', 'blind_2', 'consensus_3', 'disputed')),
  dataset TEXT NOT NULL,
  cell_context TEXT NOT NULL,
  perturbation_type TEXT NOT NULL CHECK (perturbation_type IN ('drug', 'crispr', 'combo', 'bounty')),
  perturbation_json TEXT NOT NULL,
  prompt_sha256 TEXT NOT NULL,
  r2_consensus_key TEXT,
  mean_rbo REAL,
  mean_pearson_r REAL,
  top_up_preview TEXT,
  top_down_preview TEXT,
  consensus_stage1_b64 TEXT,
  consensus_at TEXT,
  runtime_precision TEXT DEFAULT 'pytorch-bf16',
  created_at TEXT NOT NULL,
  updated_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_tasks_status_campaign ON tasks(status, campaign_id);
CREATE INDEX IF NOT EXISTS idx_tasks_dataset_status ON tasks(dataset, status);
CREATE INDEX IF NOT EXISTS idx_tasks_consensus_at ON tasks(consensus_at DESC);

-- 3. Batch Micro-Leases
CREATE TABLE IF NOT EXISTS leases (
  lease_id TEXT PRIMARY KEY,
  worker_handle TEXT NOT NULL,
  task_ids_json TEXT NOT NULL,
  expires_at TEXT NOT NULL,
  created_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_leases_expires ON leases(expires_at);
CREATE INDEX IF NOT EXISTS idx_leases_handle ON leases(worker_handle);

-- 4. Volunteer GPU Submissions (Published immediately on first valid run)
CREATE TABLE IF NOT EXISTS submissions (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  task_id TEXT NOT NULL REFERENCES tasks(id),
  worker_handle TEXT NOT NULL,
  gpu_model TEXT NOT NULL,
  model_sha TEXT NOT NULL,
  r2_receipt_key TEXT,
  n_up INTEGER NOT NULL,
  n_down INTEGER NOT NULL,
  packed_bytes INTEGER NOT NULL,
  stage1_b64 TEXT NOT NULL,
  ip_hash TEXT,
  runtime_precision TEXT DEFAULT 'pytorch-bf16',
  created_at TEXT NOT NULL,
  UNIQUE(task_id, worker_handle)
);

CREATE INDEX IF NOT EXISTS idx_submissions_task ON submissions(task_id);
CREATE INDEX IF NOT EXISTS idx_submissions_handle ON submissions(worker_handle);
CREATE INDEX IF NOT EXISTS idx_submissions_task_ip ON submissions(task_id, ip_hash);

-- 5. 10-Dataset Wet-Lab Exclusion Index (prevents recomputing already-measured wet-lab pairs)
CREATE TABLE IF NOT EXISTS exclusion_index (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  dataset TEXT NOT NULL,
  cell_context TEXT NOT NULL,
  perturbation_type TEXT NOT NULL,
  perturbation_key TEXT NOT NULL,
  source_paper TEXT NOT NULL,
  source_doi TEXT,
  wet_lab_n_cells INTEGER NOT NULL DEFAULT 0,
  created_at TEXT NOT NULL,
  UNIQUE(dataset, cell_context, perturbation_key)
);

CREATE INDEX IF NOT EXISTS idx_exclusion_lookup ON exclusion_index(dataset, perturbation_key);

-- 6. Open Biologist Bounties / Panel Nominations
CREATE TABLE IF NOT EXISTS bounties (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  title TEXT NOT NULL,
  requester_handle TEXT NOT NULL,
  dataset TEXT NOT NULL,
  cell_context TEXT NOT NULL,
  perturbation_type TEXT NOT NULL CHECK (perturbation_type IN ('drug', 'crispr', 'combo')),
  perturbation_json TEXT NOT NULL,
  rationale TEXT NOT NULL,
  status TEXT NOT NULL DEFAULT 'pending_review' CHECK (status IN ('pending_review', 'approved', 'rejected', 'active')),
  exclusion_checked INTEGER NOT NULL DEFAULT 1,
  created_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_bounties_status ON bounties(status, created_at DESC);

-- 7. Volunteer GPU Contributors
CREATE TABLE IF NOT EXISTS contributors (
  handle TEXT PRIMARY KEY,
  gpu_model TEXT NOT NULL,
  tasks_submitted INTEGER NOT NULL DEFAULT 0,
  consensus_matches INTEGER NOT NULL DEFAULT 0,
  points INTEGER NOT NULL DEFAULT 0,
  medallion_tier TEXT NOT NULL DEFAULT 'Bronze',
  last_seen_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_contributors_points ON contributors(points DESC);

-- 8. Bounded Hourly Cron Runs
CREATE TABLE IF NOT EXISTS cron_runs (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  ran_at TEXT NOT NULL,
  expired_leases INTEGER NOT NULL DEFAULT 0,
  requeued_tasks INTEGER NOT NULL DEFAULT 0,
  duration_ms INTEGER NOT NULL DEFAULT 0,
  notes TEXT
);

-- 9. Community Feedback (Bug Reports, Feature Requests, Dataset/Decoder Requests, Biological Anomalies)
CREATE TABLE IF NOT EXISTS feedback (
  id INTEGER PRIMARY KEY AUTOINCREMENT,
  category TEXT NOT NULL CHECK (category IN ('bug', 'feature', 'dataset', 'anomaly')),
  handle TEXT NOT NULL,
  message TEXT NOT NULL,
  page_url TEXT,
  ip_hash TEXT,
  created_at TEXT NOT NULL
);

CREATE INDEX IF NOT EXISTS idx_feedback_created ON feedback(created_at DESC);
CREATE INDEX IF NOT EXISTS idx_feedback_ip_created ON feedback(ip_hash, created_at DESC);

-- 10. Block-Partitioned Fast Logit Screen Shards (1 row per 1 Cell Line x 250 Drugs)
CREATE TABLE IF NOT EXISTS blocks (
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
);

CREATE INDEX IF NOT EXISTS idx_blocks_status_cell ON blocks(status, cell_depmap_id, block_id);
CREATE INDEX IF NOT EXISTS idx_blocks_lease_expires ON blocks(status, lease_expires_at);

-- 11. Compact Fast Logit Screen Entries (Indexed by canonical exp_key for zero duplicates)
CREATE TABLE IF NOT EXISTS screen_entries (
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
);

CREATE INDEX IF NOT EXISTS idx_screen_entries_cell ON screen_entries(cell_name, created_at DESC);
CREATE INDEX IF NOT EXISTS idx_screen_entries_drug ON screen_entries(drug_name, created_at DESC);
CREATE INDEX IF NOT EXISTS idx_screen_entries_block ON screen_entries(block_id);

-- Seed 3 Frontier Campaigns
INSERT OR IGNORE INTO campaigns (id, slug, title, subtitle, description, dataset, perturbation_type, target_tasks, priority, status, created_at)
VALUES
  (
    'fda-repurposing-tahoe',
    'fda-repurposing-tahoe',
    'FDA Repurposing × Tahoe-100M',
    'Unmeasured FDA-approved small molecules across Tahoe solid-tumor cell lines',
    'Systematically screen FDA-approved compounds not yet profiled in Tahoe-100M across epithelial and carcinoma contexts to surface novel transcriptional signatures for wet-lab validation.',
    'tahoe',
    'drug',
    2500,
    100,
    'active',
    '2026-12-01T00:00:00Z'
  ),
  (
    'dual-crispr-k562',
    'dual-crispr-k562',
    'Dual-CRISPR Genetic Interactions (K562)',
    'Synthetic lethality and epistasis mapping across unmeasured double-knockdowns',
    'Explore pairwise CRISPRi combinations in K562 leukemia cells outside Replogle and Norman wet-lab matrices to nominate high-leverage genetic interactions.',
    'k562',
    'combo',
    5000,
    90,
    'active',
    '2026-12-01T00:00:00Z'
  ),
  (
    'open-biologist-bounties',
    'open-biologist-bounties',
    'Open Biologist Bounties',
    'Community-nominated perturbation panels screened against the 10-dataset wet-lab exclusion index',
    'Academic and independent biologists nominate unmeasured drug combinations, rare-disease knockdowns, and cell-state switches for open in silico virtual screening.',
    'multi',
    'bounty',
    1000,
    80,
    'active',
    '2026-12-01T00:00:00Z'
  );

-- Seed 10-Dataset Wet-Lab Exclusion Index Samples (Canonical Training Datasets)
INSERT OR IGNORE INTO exclusion_index (dataset, cell_context, perturbation_type, perturbation_key, source_paper, source_doi, wet_lab_n_cells, created_at)
VALUES
  ('tahoe', 'A549', 'drug', 'trametinib|5uM', 'Tahoe-100M: Giga-Scale Single-Cell Drug Perturbation Atlas (Zhang et al., 2025)', '10.1101/2025.02.20.639398', 4280, '2026-12-01T00:00:00Z'),
  ('l1000', 'MCF7', 'drug', 'vorinostat|10uM', 'LINCS L1000 Connectivity Map (Subramanian et al., Cell 2017)', '10.1016/j.cell.2017.10.049', 1200, '2026-12-01T00:00:00Z'),
  ('emeraldbay', 'K562', 'drug', 'bortezomib|1uM', 'EmeraldBay Single-Cell Chemical Perturbation Reference', 'https://huggingface.co/datasets', 1650, '2026-12-01T00:00:00Z'),
  ('sciplex', 'A549', 'drug', 'panobinostat|10uM', 'sci-Plex3 Massively Multiplex Chemical Transcriptomics (Srivatsan et al., Science 2020)', '10.1126/science.aax6234', 2410, '2026-12-01T00:00:00Z'),
  ('replogle/nadig', 'K562', 'crispr', 'TP53', 'Replogle et al. (Cell 2022) & Nadig et al. (Nature Genetics 2025) Genome-Scale Perturb-seq', '10.1016/j.cell.2022.05.013', 1940, '2026-12-01T00:00:00Z'),
  ('vcc', 'H1-hESC', 'crispr', 'POU5F1', 'Arc Virtual Cell Challenge (VCC) Perturb-seq Reference Benchmark', 'https://virtualcellchallenge.org', 1580, '2026-12-01T00:00:00Z'),
  ('norman', 'K562', 'combo', 'CEBPE+KLF1', 'Norman et al., Science 2019 (Combinatorial Genetic Interaction Manifolds)', '10.1126/science.aax4438', 1105, '2026-12-01T00:00:00Z'),
  ('parse', 'PBMC', 'drug', 'ifng|10ng/mL', 'Parse Biosciences 10M Cytokine-Perturbed PBMC Atlas', 'https://www.parsebiosciences.com', 3120, '2026-12-01T00:00:00Z'),
  ('dong', 'T-cell', 'crispr', 'PDCD1', 'Dong et al. Single-Cell Immunotherapy & CRISPR Screen Reference', '10.1016/j.cell.2019.07.044', 940, '2026-12-01T00:00:00Z'),
  ('tisch', 'Tumor-TME', 'drug', 'baseline|tme', 'TISCH2 Tumor Immune Single-Cell Hub (Han et al., Nucleic Acids Res 2023)', '10.1093/nar/gkac959', 2850, '2026-12-01T00:00:00Z');
