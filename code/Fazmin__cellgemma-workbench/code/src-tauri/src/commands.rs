//! Tauri IPC surface.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};
use tauri::{Emitter, State};

use crate::assets::{self, ImportReport};
use crate::cellgemma::preprocess;
use crate::cellgemma::prompt::{self, PertSpec};
use crate::engine::EngineStatus;
use crate::error::{AppError, Result};
use crate::settings::{GenParams, Settings};
use crate::install;
use crate::state::Shared;
use crate::store::{self, NewRun};
use crate::{bail, export};

type S<'a> = State<'a, Shared>;

fn random_seed() -> u32 {
    (uuid::Uuid::new_v4().as_u128() & 0x7fff_ffff) as u32
}

// ───────────────────────────── app / settings ─────────────────────────────

#[derive(Serialize)]
pub struct AppInfo {
    pub version: String,
    pub data_dir: String,
    pub llama_build: String,
}

#[tauri::command]
pub fn app_info(state: S) -> AppInfo {
    AppInfo {
        version: env!("CARGO_PKG_VERSION").into(),
        data_dir: state.data_dir.display().to_string(),
        llama_build: install::LLAMA_BUILD.into(),
    }
}

#[tauri::command]
pub fn get_settings(state: S) -> Settings {
    state.settings()
}

#[tauri::command]
pub fn save_settings(state: S, settings: Settings) -> Result<()> {
    settings.save(&state.db)?;
    *state.settings.write() = settings;
    state.scheduler.kick();
    Ok(())
}

#[derive(Serialize)]
pub struct SetupStatus {
    pub assets_ready: bool,
    pub server_ok: bool,
    pub model_ok: bool,
    pub model_bytes: Option<u64>,
    pub installing: bool,
    pub settings: Settings,
}

#[tauri::command]
pub fn setup_status(state: S) -> Result<SetupStatus> {
    let s = state.settings();
    let server_ok = s.server_path.as_deref().map(|p| std::path::Path::new(p).is_file()).unwrap_or(false);
    let model_bytes = s.model_path.as_deref().and_then(|p| check_gguf(std::path::Path::new(p)).ok());
    Ok(SetupStatus {
        assets_ready: assets::assets_ready(&state.db)?,
        server_ok,
        model_ok: model_bytes.is_some(),
        model_bytes,
        installing: state.installer.running.load(std::sync::atomic::Ordering::SeqCst),
        settings: s,
    })
}

/// GPU, engine build, storage location and disk space, before installing.
#[tauri::command]
pub fn system_check(state: S, storage_dir: Option<String>) -> Result<install::SystemCheck> {
    install::system_check(&state, storage_dir)
}

/// Starts the one-click installation in the background; progress arrives as
/// `install-step` events and completion as `install-finished`.
#[tauri::command]
pub fn start_install(state: S, options: install::InstallOptions) -> Result<()> {
    if state.installer.running.load(std::sync::atomic::Ordering::SeqCst) {
        bail!("Installation is already running");
    }
    let st = state.inner().clone();
    tauri::async_runtime::spawn(async move {
        if let Err(e) = install::run(st, options).await {
            tracing::warn!("install failed: {e}");
        }
    });
    Ok(())
}

#[tauri::command]
pub fn cancel_install(state: S) {
    state.installer.cancel.store(true, std::sync::atomic::Ordering::SeqCst);
}

#[tauri::command]
pub fn default_storage_dir(state: S) -> String {
    install::default_storage(&state).display().to_string()
}

#[tauri::command]
pub async fn import_assets(state: S<'_>, dir: String) -> Result<ImportReport> {
    let st = state.inner().clone();
    let report = tokio::task::spawn_blocking(move || {
        let app = st.app.clone();
        assets::import(&st.db, std::path::Path::new(&dir), |msg| {
            let _ = app.emit("import-progress", msg.to_string());
        })
    })
    .await
    .map_err(|e| AppError::msg(e.to_string()))??;
    state.clear_dataset_cache();
    Ok(report)
}

#[tauri::command]
pub fn check_model(path: String) -> Result<u64> {
    check_gguf(std::path::Path::new(&path))
}

/// Quick sanity check that a file is a GGUF; returns its size.
pub fn check_gguf(path: &std::path::Path) -> Result<u64> {
    use std::io::Read;
    let mut f = std::fs::File::open(path)?;
    let mut magic = [0u8; 4];
    f.read_exact(&mut magic)?;
    if &magic != b"GGUF" {
        bail!("{} is not a GGUF file", path.display());
    }
    Ok(f.metadata()?.len())
}

#[tauri::command]
pub async fn backup_database(state: S<'_>, path: String) -> Result<()> {
    if std::path::Path::new(&path).exists() {
        std::fs::remove_file(&path)?;
    }
    state.db.with(|c| c.execute("VACUUM INTO ?1", [path]))?;
    Ok(())
}

// ───────────────────────────── engine ─────────────────────────────

#[tauri::command]
pub fn engine_status(state: S) -> EngineStatus {
    state.engine.status()
}

#[tauri::command]
pub async fn engine_start(state: S<'_>) -> Result<()> {
    let s = state.settings();
    crate::jobs::requeue_running(&state)?;
    state.engine.start(&s).await?;
    state.scheduler.kick();
    Ok(())
}

#[tauri::command]
pub async fn engine_stop(state: S<'_>) -> Result<()> {
    crate::jobs::requeue_running(&state)?;
    state.engine.stop().await;
    Ok(())
}

#[tauri::command]
pub fn engine_logs(state: S) -> Vec<String> {
    state.engine.logs()
}

// ───────────────────────────── datasets / controls / genes ─────────────────────────────

#[tauri::command]
pub fn list_datasets(state: S) -> Result<Vec<store::DatasetInfo>> {
    store::list_datasets(&state.db)
}

#[tauri::command]
pub fn list_controls(state: S, dataset: String) -> Result<Vec<store::ControlInfo>> {
    store::list_controls(&state.db, &dataset)
}

#[derive(Serialize)]
pub struct ImportedControl {
    pub id: i64,
    pub matched_genes: usize,
    pub expressed_genes: usize,
}

/// Import a control profile from a 2-column CSV/TSV: gene, value.
/// `normalized = false` → raw (pseudobulk) counts; they are subset to the dataset genes,
/// library-size normalised to the dataset's scale and log1p-transformed.
#[tauri::command]
pub fn import_control(state: S, dataset: String, path: String, label: String, normalized: bool) -> Result<ImportedControl> {
    let ctx = state.dataset(&dataset)?;
    let text = std::fs::read_to_string(&path)?;
    let delim = if text.lines().next().map(|l| l.contains('\t')).unwrap_or(false) { b'\t' } else { b',' };
    let mut rdr = csv::ReaderBuilder::new().has_headers(false).delimiter(delim).flexible(true).from_reader(text.as_bytes());
    let mut values: HashMap<String, f64> = HashMap::new();
    for rec in rdr.records() {
        let rec = rec.map_err(|e| AppError::msg(format!("csv: {e}")))?;
        if rec.len() < 2 {
            continue;
        }
        let (g, v) = (rec[0].trim(), rec[1].trim());
        if let Ok(v) = v.parse::<f64>() {
            *values.entry(g.to_string()).or_default() += v;
        }
    }
    let (expr, matched) = if normalized {
        let mut e = vec![0f32; ctx.genes.len()];
        let mut m = 0;
        for (g, v) in &values {
            if let Some(&i) = ctx.index.get(&g.to_uppercase()) {
                e[i] = v.max(0.0) as f32;
                m += 1;
            }
        }
        (e, m)
    } else {
        preprocess::normalize_counts(&values, &ctx.index, ctx.genes.len(), ctx.norm_target.unwrap_or(1e4))
    };
    if matched < 100 {
        bail!("Only {matched} genes matched the {} gene list — expected HGNC symbols in the first column", ctx.name);
    }
    let expressed = expr.iter().filter(|&&v| v > 0.0).count();
    let label = if label.trim().is_empty() {
        std::path::Path::new(&path).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "Imported".into())
    } else {
        label.trim().to_string()
    };
    let id = store::insert_control(&state.db, &dataset, &label, "imported", None, None, None, &expr)?;
    Ok(ImportedControl { id, matched_genes: matched, expressed_genes: expressed })
}

#[tauri::command]
pub fn delete_control(state: S, id: i64) -> Result<()> {
    store::delete_control(&state.db, id)
}

#[tauri::command]
pub fn search_genes(state: S, query: String, limit: Option<u32>) -> Result<Vec<store::GeneHit>> {
    store::search_genes(&state.db, &query, limit.unwrap_or(12))
}

#[tauri::command]
pub fn gene_kg(state: S, symbol: String) -> Result<Option<String>> {
    store::gene_kg(&state.db, &symbol)
}

// ───────────────────────────── prompts / runs ─────────────────────────────

fn resolve_text(state: &Shared, spec: &PertSpec) -> Result<String> {
    let kg = store::kg_lookup(&state.db, &spec.kg_genes())?;
    spec.text(&|g| kg.get(g).cloned()).map_err(AppError::Msg)
}

#[derive(Serialize)]
pub struct PromptPreview {
    pub kind: String,
    pub label: String,
    pub pert_text: String,
    pub prompt: String,
    pub source_genes: usize,
    pub mean_genes: usize,
    pub approx_tokens: usize,
}

#[tauri::command]
pub fn preview_prompt(state: S, dataset: String, control_id: i64, spec: PertSpec) -> Result<PromptPreview> {
    let pert_text = resolve_text(&state, &spec)?;
    let ctx = state.dataset(&dataset)?;
    let control = store::load_control(&state.db, control_id)?;
    let baseline = preprocess::baseline(&control.expr, &ctx.mean_delta);
    let source = control.sentence.unwrap_or_else(|| preprocess::sentence(&control.expr, &ctx.genes, preprocess::TOP_K));
    let mean = preprocess::sentence(&baseline, &ctx.genes, preprocess::TOP_K);
    let (ns, nm) = (source.split(' ').count(), mean.split(' ').count());
    let text = prompt::build_prompt(&pert_text, &source, &mean);
    Ok(PromptPreview {
        kind: spec.kind().into(),
        label: spec.label(),
        approx_tokens: 2 * (ns + nm) + pert_text.split_whitespace().count() * 2 + 80,
        pert_text,
        prompt: text,
        source_genes: ns,
        mean_genes: nm,
    })
}

#[derive(Deserialize)]
pub struct CreateRun {
    pub dataset: String,
    pub control_id: i64,
    pub spec: PertSpec,
    pub params: GenParams,
}

#[tauri::command]
pub fn create_run(state: S, req: CreateRun) -> Result<i64> {
    let pert_text = resolve_text(&state, &req.spec)?;
    let control = store::load_control(&state.db, req.control_id)?;
    if control.dataset != req.dataset {
        bail!("The control profile belongs to {}, not {}", control.dataset, req.dataset);
    }
    let mut params = req.params;
    params.replicates = params.replicates.clamp(1, 8);
    params.max_tokens = params.max_tokens.clamp(64, 8192);
    params.seed = Some(params.seed.unwrap_or_else(random_seed));
    let id = state.db.with(|c| {
        store::insert_run(c, &NewRun {
            screen_id: None,
            dataset: &req.dataset,
            control_id: req.control_id,
            spec: &req.spec,
            pert_text: &pert_text,
            params: &params,
        })
    })?;
    state.scheduler.kick();
    Ok(id)
}

#[tauri::command]
pub fn cancel_run(state: S, id: i64) -> Result<()> {
    state.scheduler.abort(id);
    let screen_id: Option<i64> = state.db.with(|c| {
        c.execute(
            "UPDATE runs SET status = 'cancelled', finished_at = ?2 WHERE id = ?1 AND status IN ('queued','running')",
            rusqlite::params![id, crate::db::now()],
        )?;
        c.query_row("SELECT screen_id FROM runs WHERE id = ?1", [id], |r| r.get(0))
    })?;
    let _ = state.app.emit("run-finished", crate::jobs::RunFinished { id, screen_id, status: "cancelled".into() });
    state.scheduler.kick();
    Ok(())
}

#[tauri::command]
pub fn retry_run(state: S, id: i64) -> Result<()> {
    state.db.with(|c| {
        c.execute(
            "UPDATE runs SET status = 'queued', error = NULL, started_at = NULL, finished_at = NULL
             WHERE id = ?1 AND status IN ('failed','cancelled')",
            [id],
        )
    })?;
    state.scheduler.kick();
    Ok(())
}

#[tauri::command]
pub fn delete_runs(state: S, ids: Vec<i64>) -> Result<()> {
    for &id in &ids {
        state.scheduler.abort(id);
    }
    state.db.with_mut(|c| {
        let tx = c.transaction()?;
        for id in &ids {
            tx.execute("DELETE FROM runs WHERE id = ?1", [id])?;
        }
        tx.commit()?;
        Ok(())
    })?;
    state.scheduler.kick();
    Ok(())
}

#[tauri::command]
pub fn list_runs(state: S, filter: store::RunFilter) -> Result<store::RunPage> {
    store::list_runs(&state.db, &filter)
}

#[tauri::command]
pub fn get_run(state: S, id: i64) -> Result<store::RunDetail> {
    store::get_run(&state.db, id)
}

#[tauri::command]
pub fn update_run(state: S, id: i64, starred: Option<bool>, notes: Option<String>, tags: Option<Vec<String>>) -> Result<()> {
    store::update_run_meta(&state.db, id, starred, notes, tags)
}

#[tauri::command]
pub fn list_tags(state: S) -> Result<Vec<String>> {
    store::all_tags(&state.db)
}

#[derive(Serialize)]
pub struct QueueStatus {
    pub queued: i64,
    pub running: Vec<i64>,
}

#[tauri::command]
pub fn queue_status(state: S) -> Result<QueueStatus> {
    let queued = state.db.with(|c| {
        c.query_row(
            "SELECT count(*) FROM runs WHERE status = 'queued'
               AND (screen_id IS NULL OR screen_id IN (SELECT id FROM screens WHERE status = 'active'))",
            [],
            |r| r.get(0),
        )
    })?;
    Ok(QueueStatus { queued, running: state.scheduler.running_ids() })
}

// ───────────────────────────── screens ─────────────────────────────

#[derive(Serialize)]
pub struct ParsedItems {
    pub items: Vec<PertSpec>,
    pub errors: Vec<String>,
}

/// Parse a pasted list into perturbations.
/// drug: `name,smiles[,concentration[,unit]]` per line (comma or tab; header optional).
/// knockdown / cytokine: gene symbols separated by whitespace, commas or newlines.
/// clinical: one treatment per line.
#[tauri::command]
pub fn parse_screen_input(state: S, kind: String, text: String, concentration: String, unit: String) -> Result<ParsedItems> {
    let mut items = vec![];
    let mut errors = vec![];
    match kind.as_str() {
        "drug" => {
            for (n, line) in text.lines().enumerate() {
                let line = line.trim();
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                let cols: Vec<&str> = if line.contains('\t') { line.split('\t') } else { line.split(',') }.map(|s| s.trim()).collect();
                if n == 0 && cols.first().map(|c| c.eq_ignore_ascii_case("name")).unwrap_or(false) {
                    continue;
                }
                if cols.len() < 2 || cols[0].is_empty() || cols[1].is_empty() {
                    errors.push(format!("Line {}: expected name, SMILES[, concentration[, unit]]", n + 1));
                    continue;
                }
                items.push(PertSpec::Drug {
                    name: cols[0].to_string(),
                    smiles: cols[1].to_string(),
                    concentration: cols.get(2).filter(|c| !c.is_empty()).map(|c| c.to_string()).unwrap_or_else(|| concentration.clone()),
                    unit: cols.get(3).filter(|c| !c.is_empty()).map(|c| c.to_string()).unwrap_or_else(|| unit.clone()),
                });
            }
        }
        "knockdown" | "cytokine" => {
            let mut seen = std::collections::HashSet::new();
            for g in text.split(|c: char| c.is_whitespace() || c == ',' || c == ';').map(|g| g.trim().to_uppercase()) {
                if g.is_empty() || !seen.insert(g.clone()) {
                    continue;
                }
                if store::gene_kg(&state.db, &g)?.is_none() {
                    errors.push(format!("{g}: no knowledge-graph sentence (not in the CellGemma gene vocabulary)"));
                    continue;
                }
                items.push(if kind == "knockdown" { PertSpec::Knockdown { gene: g } } else { PertSpec::Cytokine { gene: g } });
            }
        }
        "clinical" => {
            for line in text.lines().map(|l| l.trim()).filter(|l| !l.is_empty()) {
                items.push(PertSpec::Clinical { name: line.to_string() });
            }
        }
        _ => bail!("Unknown perturbation kind {kind}"),
    }
    Ok(ParsedItems { items, errors })
}

#[derive(Deserialize)]
pub struct CreateScreen {
    pub name: String,
    pub dataset: String,
    pub control_id: i64,
    pub target_gene: Option<String>,
    pub params: GenParams,
    pub items: Vec<PertSpec>,
}

#[tauri::command]
pub fn create_screen(state: S, req: CreateScreen) -> Result<i64> {
    if req.items.is_empty() {
        bail!("Add at least one perturbation");
    }
    let control = store::load_control(&state.db, req.control_id)?;
    if control.dataset != req.dataset {
        bail!("The control profile belongs to {}, not {}", control.dataset, req.dataset);
    }
    let texts: Vec<String> = req.items.iter().map(|s| resolve_text(&state, s)).collect::<Result<_>>()?;
    let mut params = req.params;
    params.replicates = params.replicates.clamp(1, 8);
    params.max_tokens = params.max_tokens.clamp(64, 8192);
    let target = req.target_gene.map(|g| g.trim().to_uppercase()).filter(|g| !g.is_empty());
    let name = if req.name.trim().is_empty() { format!("Screen of {} perturbations", req.items.len()) } else { req.name.trim().to_string() };

    let id = state.db.with_mut(|c| {
        let tx = c.transaction()?;
        tx.execute(
            "INSERT INTO screens(name, dataset, control_id, target_gene, params, status, created_at)
             VALUES (?1, ?2, ?3, ?4, ?5, 'active', ?6)",
            rusqlite::params![name, req.dataset, req.control_id, target, serde_json::to_string(&params)?, crate::db::now()],
        )?;
        let sid = tx.last_insert_rowid();
        for (spec, text) in req.items.iter().zip(&texts) {
            let mut p = params.clone();
            p.seed = Some(params.seed.unwrap_or_else(random_seed));
            store::insert_run(&tx, &NewRun {
                screen_id: Some(sid),
                dataset: &req.dataset,
                control_id: req.control_id,
                spec,
                pert_text: text,
                params: &p,
            })?;
        }
        tx.commit()?;
        Ok(sid)
    })?;
    state.scheduler.kick();
    Ok(id)
}

#[tauri::command]
pub fn list_screens(state: S) -> Result<Vec<store::ScreenInfo>> {
    store::list_screens(&state.db)
}

#[tauri::command]
pub fn get_screen(state: S, id: i64) -> Result<store::ScreenDetail> {
    let info = store::screen_info(&state.db, id)?;
    let ctx = state.dataset(&info.dataset)?;
    store::screen_detail(&state.db, id, Some(&ctx.index))
}

#[tauri::command]
pub fn set_screen_status(state: S, id: i64, status: String) -> Result<()> {
    if !["active", "paused", "cancelled"].contains(&status.as_str()) {
        bail!("Invalid status {status}");
    }
    state.db.with(|c| c.execute("UPDATE screens SET status = ?2 WHERE id = ?1", rusqlite::params![id, status]))?;
    if status == "cancelled" {
        let running: Vec<i64> = state.db.with(|c| {
            let mut st = c.prepare("SELECT id FROM runs WHERE screen_id = ?1 AND status = 'running'")?;
            let rows = st.query_map([id], |r| r.get(0))?;
            rows.collect()
        })?;
        for r in running {
            state.scheduler.abort(r);
        }
        state.db.with(|c| {
            c.execute(
                "UPDATE runs SET status = 'cancelled', finished_at = ?2 WHERE screen_id = ?1 AND status IN ('queued','running')",
                rusqlite::params![id, crate::db::now()],
            )
        })?;
    }
    let _ = state.app.emit("screen-updated", id);
    state.scheduler.kick();
    Ok(())
}

#[tauri::command]
pub fn delete_screen(state: S, id: i64) -> Result<()> {
    let running: Vec<i64> = state.db.with(|c| {
        let mut st = c.prepare("SELECT id FROM runs WHERE screen_id = ?1 AND status = 'running'")?;
        let rows = st.query_map([id], |r| r.get(0))?;
        rows.collect()
    })?;
    for r in running {
        state.scheduler.abort(r);
    }
    state.db.with(|c| c.execute("DELETE FROM screens WHERE id = ?1", [id]))?;
    state.scheduler.kick();
    Ok(())
}

// ───────────────────────────── compare / export ─────────────────────────────

#[tauri::command]
pub fn compare_runs(state: S, a: i64, b: i64) -> Result<store::CompareResult> {
    let (da, _) = store::run_lfc(&state.db, a)?;
    let (db_, _) = store::run_lfc(&state.db, b)?;
    let (ca, cb) = (state.dataset(&da)?, state.dataset(&db_)?);
    store::compare_runs(&state.db, a, b, &ca, &cb)
}

#[tauri::command]
pub fn export_run(state: S, id: i64, path: String, format: String) -> Result<()> {
    export::export_run(&state, id, std::path::Path::new(&path), &format)
}

#[tauri::command]
pub fn export_screen(state: S, id: i64, path: String, kind: String) -> Result<()> {
    export::export_screen(&state, id, std::path::Path::new(&path), &kind)
}

#[tauri::command]
pub fn export_compare(state: S, a: i64, b: i64, path: String) -> Result<()> {
    export::export_compare(&state, a, b, std::path::Path::new(&path))
}

/// Reads a user-selected text file (CSV/TSV lists for screens). Capped at 20 MB.
#[tauri::command]
pub fn read_text_file(path: String) -> Result<String> {
    let meta = std::fs::metadata(&path)?;
    if meta.len() > 20 * 1024 * 1024 {
        bail!("File is larger than 20 MB");
    }
    let bytes = std::fs::read(&path)?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

/// Text generated so far by a running single prediction (first replicate).
#[tauri::command]
pub fn run_partial(state: S, id: i64) -> String {
    state.scheduler.partial(id)
}
