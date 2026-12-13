/**
 * VirtualCellAtHome — Real Structural Metadata & Queued Frontier Tasks Seeder
 * Strictly zero fake contributors, zero fake predictions, zero fake bounties.
 * Only real RTX 4090 / volunteer GPU CellGemma runs populate the live Atlas & contributors.
 * License: 0BSD (code) / CC0-1.0 (data) (@advancedsuperintelligence)
 */

export interface SeedTaskSpec {
  id: string;
  campaign_id: string;
  status: "queued";
  dataset: string;
  cell_context: string;
  perturbation_type: "drug" | "crispr" | "combo" | "bounty";
  perturbation_json: Record<string, unknown>;
  prompt_sha256: string;
}

/**
 * Unmeasured frontier tasks queued for open volunteer GPU screening.
 * Each task publishes immediately to /atlas upon receiving a valid Stage-1 GPU run.
 */
export const SEED_QUEUED_TASKS: SeedTaskSpec[] = [
  {
    id: "tahoe-venetoclax-a549",
    campaign_id: "fda-repurposing-tahoe",
    status: "queued",
    dataset: "tahoe",
    cell_context: "A549",
    perturbation_type: "drug",
    perturbation_json: {
      label: "Venetoclax (2 uM)",
      drug: "Venetoclax",
      dose: "2 uM",
      class: "BCL-2 selective inhibitor",
    },
    prompt_sha256: "11223344556677889900aabbccddeeff11223344556677889900aabbccddeeff",
  },
  {
    id: "tahoe-olaparib-hct116",
    campaign_id: "fda-repurposing-tahoe",
    status: "queued",
    dataset: "tahoe",
    cell_context: "HCT116",
    perturbation_type: "drug",
    perturbation_json: {
      label: "Olaparib (5 uM)",
      drug: "Olaparib",
      dose: "5 uM",
      class: "PARP1/2 inhibitor",
    },
    prompt_sha256: "22334455667788990011bbccddeeff0022334455667788990011bbccddeeff00",
  },
  {
    id: "tahoe-sotorasib-a549",
    campaign_id: "fda-repurposing-tahoe",
    status: "queued",
    dataset: "tahoe",
    cell_context: "A549",
    perturbation_type: "drug",
    perturbation_json: {
      label: "Sotorasib (1 uM)",
      drug: "Sotorasib",
      dose: "1 uM",
      class: "KRAS G12C covalent inhibitor",
    },
    prompt_sha256: "33445566778899001122ccddeeff001133445566778899001122ccddeeff0011",
  },
  {
    id: "k562-myc-brd4-dual",
    campaign_id: "dual-crispr-k562",
    status: "queued",
    dataset: "k562",
    cell_context: "K562",
    perturbation_type: "combo",
    perturbation_json: {
      label: "MYC + BRD4 Dual-CRISPRi",
      targets: ["MYC", "BRD4"],
      modality: "CRISPRi",
      hypothesis: "Super-enhancer transcriptional collapse",
    },
    prompt_sha256: "44556677889900112233ddeeff00112244556677889900112233ddeeff001122",
  },
  {
    id: "k562-ezh2-kdm6a-dual",
    campaign_id: "dual-crispr-k562",
    status: "queued",
    dataset: "k562",
    cell_context: "K562",
    perturbation_type: "combo",
    perturbation_json: {
      label: "EZH2 + KDM6A Dual-CRISPRi",
      targets: ["EZH2", "KDM6A"],
      modality: "CRISPRi",
      hypothesis: "H3K27me3 writer/eraser epistasis",
    },
    prompt_sha256: "55667788990011223344eeff0011223355667788990011223344eeff00112233",
  },
  {
    id: "bounty-rapamycin-metformin-hepg2",
    campaign_id: "open-biologist-bounties",
    status: "queued",
    dataset: "replogle/nadig",
    cell_context: "HepG2",
    perturbation_type: "bounty",
    perturbation_json: {
      label: "Rapamycin (100 nM) + Metformin (1 mM)",
      drugs: ["Rapamycin", "Metformin"],
      doses: ["100 nM", "1 mM"],
      class: "mTORC1 + AMPK metabolic longevity panel",
    },
    prompt_sha256: "66778899001122334455ff001122334466778899001122334455ff0011223344",
  },
];

let seedPromise: Promise<void> | null = null;

/**
 * Idempotently seeds ONLY structural metadata (queued unmeasured tasks; campaigns & 10-dataset
 * exclusion_index are seeded in schema.sql) when the tasks table is completely empty.
 * Never seeds fake contributors, fake scores, fake bounties, or fake consensus rows.
 */
export async function ensureSeeded(db: D1Database): Promise<void> {
  if (seedPromise) return seedPromise;
  seedPromise = (async () => {
    try {
      const row = await db.prepare("SELECT COUNT(*) AS cnt FROM tasks").first<{ cnt: number }>();
      if (row && row.cnt > 0) return;

      const now = new Date().toISOString();
      const stmts: D1PreparedStatement[] = [];

      for (const t of SEED_QUEUED_TASKS) {
        stmts.push(
          db
            .prepare(
              `INSERT OR IGNORE INTO tasks
               (id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json,
                prompt_sha256, r2_consensus_key, mean_rbo, mean_pearson_r, top_up_preview, top_down_preview,
                consensus_stage1_b64, consensus_at, created_at, updated_at)
               VALUES (?, ?, 'queued', ?, ?, ?, ?, ?, NULL, NULL, NULL, NULL, NULL, NULL, NULL, ?, ?)`
            )
            .bind(
              t.id,
              t.campaign_id,
              t.dataset,
              t.cell_context,
              t.perturbation_type,
              JSON.stringify(t.perturbation_json),
              t.prompt_sha256,
              now,
              now
            )
        );
      }

      if (stmts.length > 0) {
        await db.batch(stmts);
      }
    } catch {
      // If schema hasn't been applied yet, allow retry on next request
      seedPromise = null;
    }
  })();
  return seedPromise;
}
