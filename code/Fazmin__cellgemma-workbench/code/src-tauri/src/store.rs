//! Typed queries over the SQLite schema.

use std::collections::HashMap;

use rusqlite::{params, OptionalExtension, Row};
use serde::{Deserialize, Serialize};

use crate::cellgemma::prompt::PertSpec;
use crate::cellgemma::{DatasetCtx, ExpressionDecoder, GeneCall};
use crate::db::{blob_to_f32, now, Db};
use crate::error::{AppError, Result};
use crate::settings::GenParams;

// ───────────────────────────── datasets ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct DatasetInfo {
    pub name: String,
    pub category: String,
    pub title: String,
    pub description: String,
    pub gene_count: i64,
    pub n_controls: i64,
    pub n_builtin: i64,
}

pub fn list_datasets(db: &Db) -> Result<Vec<DatasetInfo>> {
    db.with(|c| {
        let mut st = c.prepare(
            "SELECT d.name, d.category, d.title, d.description, d.gene_count,
                    (SELECT count(*) FROM controls k WHERE k.dataset = d.name),
                    (SELECT count(*) FROM controls k WHERE k.dataset = d.name AND k.source = 'builtin')
             FROM datasets d
             ORDER BY CASE d.category WHEN 'small_molecule' THEN 0 WHEN 'genetic' THEN 1 ELSE 2 END, d.name",
        )?;
        let rows = st.query_map([], |r| {
            Ok(DatasetInfo {
                name: r.get(0)?,
                category: r.get(1)?,
                title: r.get(2)?,
                description: r.get(3)?,
                gene_count: r.get(4)?,
                n_controls: r.get(5)?,
                n_builtin: r.get(6)?,
            })
        })?;
        rows.collect()
    })
}

pub fn load_dataset_ctx(db: &Db, name: &str) -> Result<DatasetCtx> {
    let row = db.with(|c| {
        c.query_row(
            "SELECT genes, decoder_cfg, decoder_w, mean_delta, norm_target FROM datasets WHERE name = ?1",
            [name],
            |r| {
                Ok((
                    r.get::<_, String>(0)?,
                    r.get::<_, String>(1)?,
                    r.get::<_, Vec<u8>>(2)?,
                    r.get::<_, Vec<u8>>(3)?,
                    r.get::<_, Option<f64>>(4)?,
                ))
            },
        )
        .optional()
    })?;
    let (genes, cfg, weights, md, norm) = row.ok_or_else(|| AppError::msg(format!("Unknown dataset {name}")))?;
    let genes: Vec<String> = serde_json::from_str(&genes)?;
    let decoder = ExpressionDecoder::from_bytes(&cfg, &weights)?;
    Ok(DatasetCtx::new(name.to_string(), genes, blob_to_f32(&md), decoder, norm))
}

// ───────────────────────────── controls ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct ControlInfo {
    pub id: i64,
    pub dataset: String,
    pub label: String,
    pub source: String,
    pub cell_line: Option<String>,
    pub cell_id: Option<String>,
    pub n_expressed: i64,
    pub created_at: String,
}

pub fn list_controls(db: &Db, dataset: &str) -> Result<Vec<ControlInfo>> {
    let rows = db.with(|c| {
        let mut st = c.prepare(
            "SELECT id, dataset, label, source, cell_line, cell_id, created_at, expr
             FROM controls WHERE dataset = ?1 ORDER BY source DESC, id",
        )?;
        let rows = st.query_map([dataset], |r| {
            let expr: Vec<u8> = r.get(7)?;
            Ok(ControlInfo {
                id: r.get(0)?,
                dataset: r.get(1)?,
                label: r.get(2)?,
                source: r.get(3)?,
                cell_line: r.get(4)?,
                cell_id: r.get(5)?,
                created_at: r.get(6)?,
                n_expressed: blob_to_f32(&expr).iter().filter(|&&v| v > 0.0).count() as i64,
            })
        })?;
        rows.collect::<rusqlite::Result<Vec<_>>>()
    })?;
    Ok(rows)
}

pub struct ControlData {
    pub dataset: String,
    pub label: String,
    pub expr: Vec<f32>,
    pub sentence: Option<String>,
}

pub fn load_control(db: &Db, id: i64) -> Result<ControlData> {
    db.with(|c| {
        c.query_row("SELECT dataset, label, expr, sentence FROM controls WHERE id = ?1", [id], |r| {
            Ok(ControlData {
                dataset: r.get(0)?,
                label: r.get(1)?,
                expr: blob_to_f32(&r.get::<_, Vec<u8>>(2)?),
                sentence: r.get(3)?,
            })
        })
        .optional()
    })?
    .ok_or_else(|| AppError::msg(format!("Control profile {id} not found")))
}

#[allow(clippy::too_many_arguments)]
pub fn insert_control(
    db: &Db,
    dataset: &str,
    label: &str,
    source: &str,
    cell_line: Option<&str>,
    cell_id: Option<&str>,
    sentence: Option<&str>,
    expr: &[f32],
) -> Result<i64> {
    db.with(|c| {
        c.execute(
            "INSERT INTO controls(dataset, label, source, cell_line, cell_id, sentence, expr, created_at)
             VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)",
            params![dataset, label, source, cell_line, cell_id, sentence, crate::db::f32_to_blob(expr), now()],
        )?;
        Ok(c.last_insert_rowid())
    })
}

pub fn delete_control(db: &Db, id: i64) -> Result<()> {
    let used: i64 = db.with(|c| c.query_row("SELECT count(*) FROM runs WHERE control_id = ?1", [id], |r| r.get(0)))?;
    if used > 0 {
        crate::bail!("This control is used by {used} run(s); delete those runs first");
    }
    db.with(|c| c.execute("DELETE FROM controls WHERE id = ?1 AND source = 'imported'", [id]))?;
    Ok(())
}

// ───────────────────────────── genes ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct GeneHit {
    pub symbol: String,
    pub n_edges: usize,
    pub preview: String,
}

pub fn search_genes(db: &Db, query: &str, limit: u32) -> Result<Vec<GeneHit>> {
    let q = query.trim().to_uppercase();
    if q.is_empty() {
        return Ok(vec![]);
    }
    db.with(|c| {
        let mut st = c.prepare(
            "SELECT symbol, kg FROM genes WHERE symbol LIKE ?1 || '%'
             ORDER BY symbol = ?1 DESC, length(symbol), symbol LIMIT ?2",
        )?;
        let rows = st.query_map(params![q, limit], |r| {
            let symbol: String = r.get(0)?;
            let kg: String = r.get(1)?;
            let edges: Vec<&str> = kg.lines().skip(1).filter(|l| !l.trim().is_empty()).collect();
            let partners: Vec<String> = edges
                .iter()
                .filter_map(|l| {
                    let mut p = l.split_whitespace();
                    let a = p.next()?;
                    let _rel = p.next()?;
                    let b = p.next()?;
                    (a == symbol).then(|| b.to_string())
                })
                .take(8)
                .collect();
            Ok(GeneHit { n_edges: edges.len(), preview: partners.join(", "), symbol })
        })?;
        rows.collect()
    })
}

pub fn gene_kg(db: &Db, symbol: &str) -> Result<Option<String>> {
    db.with(|c| {
        c.query_row("SELECT kg FROM genes WHERE symbol = ?1", [symbol.trim().to_uppercase()], |r| r.get(0)).optional()
    })
}

pub fn kg_lookup(db: &Db, genes: &[String]) -> Result<HashMap<String, String>> {
    let mut out = HashMap::new();
    for g in genes {
        if let Some(s) = gene_kg(db, g)? {
            out.insert(g.clone(), s);
        }
    }
    Ok(out)
}

// ───────────────────────────── runs ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct RunSummary {
    pub id: i64,
    pub screen_id: Option<i64>,
    pub dataset: String,
    pub control_id: i64,
    pub control_label: String,
    pub kind: String,
    pub label: String,
    pub status: String,
    pub starred: bool,
    pub n_up: Option<i64>,
    pub n_down: Option<i64>,
    pub n_tokens: Option<i64>,
    pub duration_ms: Option<i64>,
    pub replicates: u32,
    pub error: Option<String>,
    pub created_at: String,
    pub finished_at: Option<String>,
    pub tags: Vec<String>,
}

const RUN_COLS: &str = "r.id, r.screen_id, r.dataset, r.control_id, COALESCE(k.label, '(deleted)'), r.kind, r.label,
    r.status, r.starred, r.n_up, r.n_down, r.n_tokens, r.duration_ms, r.params, r.error, r.created_at, r.finished_at,
    (SELECT group_concat(tag, char(31)) FROM run_tags t WHERE t.run_id = r.id)";

fn run_summary(r: &Row) -> rusqlite::Result<RunSummary> {
    let params: String = r.get(13)?;
    let replicates = serde_json::from_str::<GenParams>(&params).map(|p| p.replicates).unwrap_or(1);
    let tags: Option<String> = r.get(17)?;
    Ok(RunSummary {
        id: r.get(0)?,
        screen_id: r.get(1)?,
        dataset: r.get(2)?,
        control_id: r.get(3)?,
        control_label: r.get(4)?,
        kind: r.get(5)?,
        label: r.get(6)?,
        status: r.get(7)?,
        starred: r.get::<_, i64>(8)? != 0,
        n_up: r.get(9)?,
        n_down: r.get(10)?,
        n_tokens: r.get(11)?,
        duration_ms: r.get(12)?,
        replicates,
        error: r.get(14)?,
        created_at: r.get(15)?,
        finished_at: r.get(16)?,
        tags: tags.map(|t| t.split('\u{1f}').map(String::from).collect()).unwrap_or_default(),
    })
}

#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub struct RunFilter {
    pub text: Option<String>,
    pub dataset: Option<String>,
    pub kind: Option<String>,
    pub status: Option<String>,
    pub starred: Option<bool>,
    pub tag: Option<String>,
    pub include_screens: bool,
    pub limit: Option<u32>,
    pub offset: Option<u32>,
}

#[derive(Debug, Serialize)]
pub struct RunPage {
    pub total: i64,
    pub runs: Vec<RunSummary>,
}

pub fn list_runs(db: &Db, f: &RunFilter) -> Result<RunPage> {
    let mut wh = vec!["1=1".to_string()];
    let mut args: Vec<rusqlite::types::Value> = vec![];
    if !f.include_screens {
        wh.push("r.screen_id IS NULL".into());
    }
    if let Some(t) = f.text.as_ref().filter(|t| !t.trim().is_empty()) {
        args.push(format!("%{}%", t.trim()).into());
        wh.push(format!("(r.label LIKE ?{0} OR r.notes LIKE ?{0} OR r.pert_text LIKE ?{0})", args.len()));
    }
    for (col, v) in [("r.dataset", &f.dataset), ("r.kind", &f.kind), ("r.status", &f.status)] {
        if let Some(v) = v.as_ref().filter(|v| !v.is_empty()) {
            args.push(v.clone().into());
            wh.push(format!("{col} = ?{}", args.len()));
        }
    }
    if f.starred == Some(true) {
        wh.push("r.starred = 1".into());
    }
    if let Some(tag) = f.tag.as_ref().filter(|t| !t.is_empty()) {
        args.push(tag.clone().into());
        wh.push(format!("EXISTS (SELECT 1 FROM run_tags t WHERE t.run_id = r.id AND t.tag = ?{})", args.len()));
    }
    let where_sql = wh.join(" AND ");
    let limit = f.limit.unwrap_or(100).min(1000);
    let offset = f.offset.unwrap_or(0);
    db.with(|c| {
        let total: i64 = c.query_row(
            &format!("SELECT count(*) FROM runs r WHERE {where_sql}"),
            rusqlite::params_from_iter(args.iter()),
            |r| r.get(0),
        )?;
        let sql = format!(
            "SELECT {RUN_COLS} FROM runs r LEFT JOIN controls k ON k.id = r.control_id
             WHERE {where_sql} ORDER BY r.id DESC LIMIT {limit} OFFSET {offset}"
        );
        let mut st = c.prepare(&sql)?;
        let runs = st.query_map(rusqlite::params_from_iter(args.iter()), run_summary)?.collect::<rusqlite::Result<_>>()?;
        Ok(RunPage { total, runs })
    })
}

#[derive(Debug, Serialize)]
pub struct RunDetail {
    pub summary: RunSummary,
    pub spec: serde_json::Value,
    pub pert_text: String,
    pub params: GenParams,
    pub notes: String,
    pub engine: Option<String>,
    pub raw_output: Vec<String>,
    pub calls: Vec<GeneCall>,
    pub started_at: Option<String>,
}

pub fn get_run(db: &Db, id: i64) -> Result<RunDetail> {
    let (summary, spec, pert_text, params, notes, engine, raw, started_at) = db
        .with(|c| {
            c.query_row(
                &format!(
                    "SELECT {RUN_COLS}, r.spec, r.pert_text, r.params, r.notes, r.engine, r.raw_output, r.started_at
                     FROM runs r LEFT JOIN controls k ON k.id = r.control_id WHERE r.id = ?1"
                ),
                [id],
                |r| {
                    Ok((
                        run_summary(r)?,
                        r.get::<_, String>(18)?,
                        r.get::<_, String>(19)?,
                        r.get::<_, String>(20)?,
                        r.get::<_, String>(21)?,
                        r.get::<_, Option<String>>(22)?,
                        r.get::<_, Option<String>>(23)?,
                        r.get::<_, Option<String>>(24)?,
                    ))
                },
            )
            .optional()
        })?
        .ok_or_else(|| AppError::msg(format!("Run {id} not found")))?;
    let calls = run_calls(db, id)?;
    Ok(RunDetail {
        summary,
        spec: serde_json::from_str(&spec)?,
        pert_text,
        params: serde_json::from_str(&params)?,
        notes,
        engine,
        raw_output: raw.and_then(|r| serde_json::from_str(&r).ok()).unwrap_or_default(),
        calls,
        started_at,
    })
}

pub fn run_calls(db: &Db, id: i64) -> Result<Vec<GeneCall>> {
    db.with(|c| {
        let mut st = c.prepare(
            "SELECT gene, direction, rank, support, residual, pred_expr, lfc FROM run_genes
             WHERE run_id = ?1 ORDER BY direction DESC, rank",
        )?;
        let rows = st.query_map([id], |r| {
            Ok(GeneCall {
                gene: r.get(0)?,
                direction: r.get::<_, i64>(1)? as i8,
                rank: r.get::<_, f64>(2)? as f32,
                support: r.get::<_, f64>(3)? as f32,
                residual: r.get::<_, f64>(4)? as f32,
                pred_expr: r.get::<_, f64>(5)? as f32,
                lfc: r.get::<_, f64>(6)? as f32,
            })
        })?;
        rows.collect()
    })
}

pub fn run_lfc(db: &Db, id: i64) -> Result<(String, Vec<f32>)> {
    let (ds, blob): (String, Option<Vec<u8>>) =
        db.with(|c| c.query_row("SELECT dataset, lfc FROM runs WHERE id = ?1", [id], |r| Ok((r.get(0)?, r.get(1)?))))?;
    Ok((ds, blob.map(|b| blob_to_f32(&b)).unwrap_or_default()))
}

pub struct NewRun<'a> {
    pub screen_id: Option<i64>,
    pub dataset: &'a str,
    pub control_id: i64,
    pub spec: &'a PertSpec,
    pub pert_text: &'a str,
    pub params: &'a GenParams,
}

pub fn insert_run(c: &rusqlite::Connection, r: &NewRun) -> rusqlite::Result<i64> {
    c.execute(
        "INSERT INTO runs(screen_id, dataset, control_id, kind, label, spec, pert_text, params, status, created_at)
         VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, 'queued', ?9)",
        params![
            r.screen_id,
            r.dataset,
            r.control_id,
            r.spec.kind(),
            r.spec.label(),
            serde_json::to_string(r.spec).unwrap_or_default(),
            r.pert_text,
            serde_json::to_string(r.params).unwrap_or_default(),
            now()
        ],
    )?;
    Ok(c.last_insert_rowid())
}

pub fn update_run_meta(db: &Db, id: i64, starred: Option<bool>, notes: Option<String>, tags: Option<Vec<String>>) -> Result<()> {
    db.with_mut(|c| {
        let tx = c.transaction()?;
        if let Some(s) = starred {
            tx.execute("UPDATE runs SET starred = ?2 WHERE id = ?1", params![id, s as i64])?;
        }
        if let Some(n) = notes {
            tx.execute("UPDATE runs SET notes = ?2 WHERE id = ?1", params![id, n])?;
        }
        if let Some(tags) = tags {
            tx.execute("DELETE FROM run_tags WHERE run_id = ?1", [id])?;
            for t in tags.iter().map(|t| t.trim()).filter(|t| !t.is_empty()) {
                tx.execute("INSERT OR IGNORE INTO run_tags(run_id, tag) VALUES (?1, ?2)", params![id, t])?;
            }
        }
        tx.commit()?;
        Ok(())
    })
}

pub fn all_tags(db: &Db) -> Result<Vec<String>> {
    db.with(|c| {
        let mut st = c.prepare("SELECT DISTINCT tag FROM run_tags ORDER BY tag")?;
        let rows = st.query_map([], |r| r.get(0))?;
        rows.collect()
    })
}

// ───────────────────────────── screens ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct ScreenInfo {
    pub id: i64,
    pub name: String,
    pub dataset: String,
    pub control_id: i64,
    pub control_label: String,
    pub target_gene: Option<String>,
    pub params: GenParams,
    pub status: String,
    pub created_at: String,
    pub total: i64,
    pub queued: i64,
    pub running: i64,
    pub done: i64,
    pub failed: i64,
    pub cancelled: i64,
    pub avg_duration_ms: Option<f64>,
}

pub fn list_screens(db: &Db) -> Result<Vec<ScreenInfo>> {
    let ids: Vec<i64> = db.with(|c| {
        let mut st = c.prepare("SELECT id FROM screens ORDER BY id DESC")?;
        let rows = st.query_map([], |r| r.get(0))?;
        rows.collect()
    })?;
    ids.into_iter().map(|id| screen_info(db, id)).collect()
}

pub fn screen_info(db: &Db, id: i64) -> Result<ScreenInfo> {
    db.with(|c| {
        c.query_row(
            "SELECT s.id, s.name, s.dataset, s.control_id, COALESCE(k.label, '(deleted)'), s.target_gene, s.params,
                    s.status, s.created_at,
                    (SELECT count(*) FROM runs WHERE screen_id = s.id),
                    (SELECT count(*) FROM runs WHERE screen_id = s.id AND status = 'queued'),
                    (SELECT count(*) FROM runs WHERE screen_id = s.id AND status = 'running'),
                    (SELECT count(*) FROM runs WHERE screen_id = s.id AND status = 'done'),
                    (SELECT count(*) FROM runs WHERE screen_id = s.id AND status = 'failed'),
                    (SELECT count(*) FROM runs WHERE screen_id = s.id AND status = 'cancelled'),
                    (SELECT avg(duration_ms) FROM runs WHERE screen_id = s.id AND status = 'done')
             FROM screens s LEFT JOIN controls k ON k.id = s.control_id WHERE s.id = ?1",
            [id],
            |r| {
                Ok(ScreenInfo {
                    id: r.get(0)?,
                    name: r.get(1)?,
                    dataset: r.get(2)?,
                    control_id: r.get(3)?,
                    control_label: r.get(4)?,
                    target_gene: r.get(5)?,
                    params: serde_json::from_str(&r.get::<_, String>(6)?).unwrap_or_default(),
                    status: r.get(7)?,
                    created_at: r.get(8)?,
                    total: r.get(9)?,
                    queued: r.get(10)?,
                    running: r.get(11)?,
                    done: r.get(12)?,
                    failed: r.get(13)?,
                    cancelled: r.get(14)?,
                    avg_duration_ms: r.get(15)?,
                })
            },
        )
        .optional()
    })?
    .ok_or_else(|| AppError::msg(format!("Screen {id} not found")))
}

#[derive(Debug, Serialize)]
pub struct ScreenRow {
    pub run_id: i64,
    pub label: String,
    pub status: String,
    pub n_up: Option<i64>,
    pub n_down: Option<i64>,
    pub error: Option<String>,
    /// Target gene: predicted LFC (dense), and its call if CellGemma listed it.
    pub target_lfc: Option<f32>,
    pub target_direction: Option<i8>,
    pub target_rank: Option<f32>,
    pub target_support: Option<f32>,
}

#[derive(Debug, Serialize)]
pub struct Heatmap {
    pub genes: Vec<String>,
    pub run_ids: Vec<i64>,
    /// row-major [run][gene]
    pub values: Vec<f32>,
}

#[derive(Debug, Serialize)]
pub struct ScreenDetail {
    pub info: ScreenInfo,
    pub rows: Vec<ScreenRow>,
    pub heatmap: Heatmap,
}

pub fn screen_detail(db: &Db, id: i64, ctx_genes: Option<&HashMap<String, usize>>) -> Result<ScreenDetail> {
    let info = screen_info(db, id)?;
    let target = info.target_gene.clone().map(|g| g.to_uppercase());
    let target_idx = target.as_ref().and_then(|g| ctx_genes.and_then(|m| m.get(g).copied()));

    let mut rows: Vec<ScreenRow> = db.with(|c| {
        let mut st = c.prepare(
            "SELECT r.id, r.label, r.status, r.n_up, r.n_down, r.error, r.lfc,
                    g.direction, g.rank, g.support
             FROM runs r LEFT JOIN run_genes g ON g.run_id = r.id AND g.gene = ?2
             WHERE r.screen_id = ?1 ORDER BY r.id",
        )?;
        let rows = st.query_map(params![id, target.clone().unwrap_or_default()], |r| {
            let lfc: Option<Vec<u8>> = r.get(6)?;
            let target_lfc = match (target_idx, lfc) {
                (Some(i), Some(b)) if b.len() >= (i + 1) * 4 => {
                    Some(f32::from_le_bytes([b[i * 4], b[i * 4 + 1], b[i * 4 + 2], b[i * 4 + 3]]))
                }
                _ => None,
            };
            Ok(ScreenRow {
                run_id: r.get(0)?,
                label: r.get(1)?,
                status: r.get(2)?,
                n_up: r.get(3)?,
                n_down: r.get(4)?,
                error: r.get(5)?,
                target_lfc,
                target_direction: r.get::<_, Option<i64>>(7)?.map(|d| d as i8),
                target_rank: r.get::<_, Option<f64>>(8)?.map(|v| v as f32),
                target_support: r.get::<_, Option<f64>>(9)?.map(|v| v as f32),
            })
        })?;
        rows.collect::<rusqlite::Result<Vec<_>>>()
    })?;
    if target_idx.is_some() {
        rows.sort_by(|a, b| {
            b.target_lfc.unwrap_or(f32::NEG_INFINITY).total_cmp(&a.target_lfc.unwrap_or(f32::NEG_INFINITY))
        });
    }

    // Heatmap: the genes CellGemma calls most often (weighted by |LFC|) across finished runs.
    let heat_genes: Vec<String> = db.with(|c| {
        let mut st = c.prepare(
            "SELECT g.gene FROM run_genes g JOIN runs r ON r.id = g.run_id
             WHERE r.screen_id = ?1 AND r.status = 'done' AND g.rank < 50
             GROUP BY g.gene ORDER BY count(*) * avg(abs(g.lfc)) DESC LIMIT 24",
        )?;
        let rows = st.query_map([id], |r| r.get(0))?;
        rows.collect()
    })?;
    let done_ids: Vec<i64> = rows.iter().filter(|r| r.status == "done").take(60).map(|r| r.run_id).collect();
    let mut values = Vec::with_capacity(done_ids.len() * heat_genes.len());
    if let Some(index) = ctx_genes {
        for rid in &done_ids {
            let (_, lfc) = run_lfc(db, *rid)?;
            for g in &heat_genes {
                values.push(index.get(g).and_then(|&i| lfc.get(i).copied()).unwrap_or(0.0));
            }
        }
    }
    Ok(ScreenDetail { info, rows, heatmap: Heatmap { genes: heat_genes, run_ids: done_ids, values } })
}

// ───────────────────────────── compare ─────────────────────────────

#[derive(Debug, Serialize)]
pub struct ComparePoint {
    pub gene: String,
    pub lfc_a: f32,
    pub lfc_b: f32,
    pub dir_a: i8,
    pub dir_b: i8,
    pub rank_a: Option<f32>,
    pub rank_b: Option<f32>,
}

#[derive(Debug, Serialize)]
pub struct CompareResult {
    pub a: RunSummary,
    pub b: RunSummary,
    pub points: Vec<ComparePoint>,
    pub pearson: Option<f64>,
    pub spearman: Option<f64>,
    pub jaccard_up: f64,
    pub jaccard_down: f64,
    pub top100_overlap: usize,
    pub shared_genes: usize,
}

pub fn compare_runs(
    db: &Db,
    a: i64,
    b: i64,
    ctx_a: &DatasetCtx,
    ctx_b: &DatasetCtx,
) -> Result<CompareResult> {
    let ra = get_run(db, a)?;
    let rb = get_run(db, b)?;
    let (_, lfc_a) = run_lfc(db, a)?;
    let (_, lfc_b) = run_lfc(db, b)?;
    if lfc_a.is_empty() || lfc_b.is_empty() {
        crate::bail!("Both runs must be finished to compare them");
    }
    let calls_a: HashMap<&str, &GeneCall> = ra.calls.iter().map(|c| (c.gene.as_str(), c)).collect();
    let calls_b: HashMap<&str, &GeneCall> = rb.calls.iter().map(|c| (c.gene.as_str(), c)).collect();

    let mut genes: Vec<&str> = calls_a.keys().chain(calls_b.keys()).copied().collect();
    genes.sort_unstable();
    genes.dedup();
    let points: Vec<ComparePoint> = genes
        .into_iter()
        .filter_map(|g| {
            let ia = *ctx_a.index.get(g)?;
            let ib = *ctx_b.index.get(g)?;
            Some(ComparePoint {
                gene: g.to_string(),
                lfc_a: lfc_a[ia],
                lfc_b: lfc_b[ib],
                dir_a: calls_a.get(g).map(|c| c.direction).unwrap_or(0),
                dir_b: calls_b.get(g).map(|c| c.direction).unwrap_or(0),
                rank_a: calls_a.get(g).map(|c| c.rank),
                rank_b: calls_b.get(g).map(|c| c.rank),
            })
        })
        .collect();

    let xs: Vec<f64> = points.iter().map(|p| p.lfc_a as f64).collect();
    let ys: Vec<f64> = points.iter().map(|p| p.lfc_b as f64).collect();
    let set = |calls: &HashMap<&str, &GeneCall>, d: i8| -> std::collections::HashSet<String> {
        calls.values().filter(|c| c.direction == d).map(|c| c.gene.clone()).collect()
    };
    let jac = |x: &std::collections::HashSet<String>, y: &std::collections::HashSet<String>| {
        let u = x.union(y).count();
        if u == 0 { 0.0 } else { x.intersection(y).count() as f64 / u as f64 }
    };
    let top = |calls: &[GeneCall]| -> std::collections::HashSet<String> {
        let mut v: Vec<&GeneCall> = calls.iter().collect();
        v.sort_by(|a, b| a.rank.total_cmp(&b.rank));
        v.into_iter().take(100).map(|c| format!("{}{}", c.direction, c.gene)).collect()
    };
    Ok(CompareResult {
        pearson: pearson(&xs, &ys),
        spearman: pearson(&ranks(&xs), &ranks(&ys)),
        jaccard_up: jac(&set(&calls_a, 1), &set(&calls_b, 1)),
        jaccard_down: jac(&set(&calls_a, -1), &set(&calls_b, -1)),
        top100_overlap: top(&ra.calls).intersection(&top(&rb.calls)).count(),
        shared_genes: points.len(),
        a: ra.summary,
        b: rb.summary,
        points,
    })
}

pub fn pearson(x: &[f64], y: &[f64]) -> Option<f64> {
    let n = x.len();
    if n < 3 || n != y.len() {
        return None;
    }
    let mx = x.iter().sum::<f64>() / n as f64;
    let my = y.iter().sum::<f64>() / n as f64;
    let (mut sxy, mut sxx, mut syy) = (0.0, 0.0, 0.0);
    for i in 0..n {
        let (dx, dy) = (x[i] - mx, y[i] - my);
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    if sxx == 0.0 || syy == 0.0 { None } else { Some(sxy / (sxx * syy).sqrt()) }
}

/// Average ranks (ties share the mean rank).
pub fn ranks(v: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| v[a].total_cmp(&v[b]));
    let mut out = vec![0.0; v.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && v[idx[j + 1]] == v[idx[i]] {
            j += 1;
        }
        let r = (i + j) as f64 / 2.0;
        for k in i..=j {
            out[idx[k]] = r;
        }
        i = j + 1;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn correlation_helpers() {
        let x = [1.0, 2.0, 3.0, 4.0];
        assert!((pearson(&x, &[2.0, 4.0, 6.0, 8.0]).unwrap() - 1.0).abs() < 1e-12);
        assert!((pearson(&x, &[4.0, 3.0, 2.0, 1.0]).unwrap() + 1.0).abs() < 1e-12);
        assert_eq!(ranks(&[10.0, 30.0, 20.0, 20.0]), vec![0.0, 3.0, 1.5, 1.5]);
    }
}
