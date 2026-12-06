//! Persistent run queue. Runs live in SQLite (status = queued); the scheduler
//! claims them while the engine has free slots, so screens survive restarts.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

use parking_lot::Mutex;
use rusqlite::params;
use serde::Serialize;
use tauri::Emitter;
use tokio::sync::Notify;
use tokio::task::AbortHandle;

use crate::cellgemma::{preprocess, prompt, reconstruct};
use crate::db::{f32_to_blob, now};
use crate::error::Result;
use crate::settings::GenParams;
use crate::state::Shared;
use crate::store;

#[derive(Default)]
pub struct Scheduler {
    notify: Notify,
    /// run id -> (abort handle, slot load)
    running: Mutex<HashMap<i64, (AbortHandle, u32)>>,
    /// Text generated so far by single predictions (first replicate), so a view
    /// opened mid-run can catch up.
    partials: Mutex<HashMap<i64, String>>,
}

#[derive(Clone, Serialize)]
pub struct RunProgress {
    pub id: i64,
    pub screen_id: Option<i64>,
    pub tokens: u32,
    pub max_tokens: u32,
    pub elapsed_ms: u64,
    /// New text since the previous event (single predictions only, first replicate).
    pub delta: String,
    /// UTF-16 offset of `delta` within the run's partial text (JS string indexing).
    pub offset: usize,
}

#[derive(Clone, Serialize)]
pub struct RunFinished {
    pub id: i64,
    pub screen_id: Option<i64>,
    pub status: String,
}

impl Scheduler {
    pub fn kick(&self) {
        self.notify.notify_one();
    }

    pub fn running_ids(&self) -> Vec<i64> {
        self.running.lock().keys().copied().collect()
    }

    fn load(&self) -> u32 {
        self.running.lock().values().map(|v| v.1).sum()
    }

    pub fn partial(&self, id: i64) -> String {
        self.partials.lock().get(&id).cloned().unwrap_or_default()
    }

    /// Abort a running task. Returns true if it was running.
    pub fn abort(&self, id: i64) -> bool {
        self.partials.lock().remove(&id);
        match self.running.lock().remove(&id) {
            Some((h, _)) => {
                h.abort();
                true
            }
            None => false,
        }
    }
}

/// Abort everything generating right now and put it back in the queue, so an engine
/// restart pauses runs instead of failing them.
pub fn requeue_running(state: &Shared) -> Result<()> {
    for id in state.scheduler.running_ids() {
        state.scheduler.abort(id);
    }
    state.db.with(|c| c.execute("UPDATE runs SET status = 'queued', started_at = NULL WHERE status = 'running'", []))?;
    Ok(())
}

/// Re-queue runs that were interrupted by a previous shutdown.
pub fn recover(state: &Shared) -> Result<()> {
    state.db.with(|c| c.execute("UPDATE runs SET status = 'queued', started_at = NULL WHERE status = 'running'", []))?;
    Ok(())
}

pub fn spawn_loop(state: Shared) {
    tauri::async_runtime::spawn(async move {
        loop {
            tokio::select! {
                _ = state.scheduler.notify.notified() => {},
                _ = tokio::time::sleep(Duration::from_millis(1500)) => {},
            }
            if !state.engine.is_ready() {
                continue;
            }
            if let Err(e) = dispatch(&state) {
                tracing::warn!("scheduler: {e}");
            }
        }
    });
}

fn dispatch(state: &Shared) -> Result<()> {
    let slots = state.settings.read().parallel_slots.max(1);
    let mut load = state.scheduler.load();
    if load >= slots {
        return Ok(());
    }
    let candidates: Vec<(i64, String)> = state.db.with(|c| {
        let mut st = c.prepare(
            "SELECT id, params FROM runs
             WHERE status = 'queued'
               AND (screen_id IS NULL OR screen_id IN (SELECT id FROM screens WHERE status = 'active'))
             ORDER BY (screen_id IS NOT NULL), id LIMIT 32",
        )?;
        let rows = st.query_map([], |r| Ok((r.get(0)?, r.get(1)?)))?;
        rows.collect()
    })?;
    for (id, params) in candidates {
        let reps = serde_json::from_str::<GenParams>(&params).map(|p| p.replicates.max(1)).unwrap_or(1);
        if load > 0 && load + reps > slots {
            break;
        }
        let claimed = state.db.with(|c| {
            c.execute("UPDATE runs SET status = 'running', started_at = ?2 WHERE id = ?1 AND status = 'queued'", params![id, now()])
        })?;
        if claimed == 0 {
            continue;
        }
        load += reps;
        let st = state.clone();
        // Gate: the task must not finish (and deregister) before it is registered.
        let (gate_tx, gate_rx) = tokio::sync::oneshot::channel::<()>();
        let handle = tokio::spawn(async move {
            let _ = gate_rx.await;
            let t0 = Instant::now();
            let screen_id = screen_of(&st, id);
            let status = match execute(&st, id, screen_id, t0).await {
                Ok(()) => "done",
                Err(e) => {
                    tracing::warn!("run {id} failed: {e}");
                    let _ = st.db.with(|c| {
                        c.execute(
                            "UPDATE runs SET status = 'failed', error = ?2, finished_at = ?3, duration_ms = ?4 WHERE id = ?1",
                            params![id, e.to_string(), now(), t0.elapsed().as_millis() as i64],
                        )
                    });
                    "failed"
                }
            };
            st.scheduler.running.lock().remove(&id);
            st.scheduler.partials.lock().remove(&id);
            let _ = st.app.emit("run-finished", RunFinished { id, screen_id, status: status.into() });
            st.scheduler.kick();
        });
        state.scheduler.running.lock().insert(id, (handle.abort_handle(), reps));
        let _ = gate_tx.send(());
        let _ = state.app.emit("run-started", RunFinished { id, screen_id: screen_of(state, id), status: "running".into() });
    }
    Ok(())
}

fn screen_of(state: &Shared, id: i64) -> Option<i64> {
    state.db.with(|c| c.query_row("SELECT screen_id FROM runs WHERE id = ?1", [id], |r| r.get(0))).ok().flatten()
}

async fn execute(state: &Shared, id: i64, screen_id: Option<i64>, t0: Instant) -> Result<()> {
    let (dataset, control_id, pert_text, params): (String, i64, String, String) = state.db.with(|c| {
        c.query_row("SELECT dataset, control_id, pert_text, params FROM runs WHERE id = ?1", [id], |r| {
            Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?))
        })
    })?;
    let params: GenParams = serde_json::from_str(&params)?;
    let ctx = state.dataset(&dataset)?;
    let control = store::load_control(&state.db, control_id)?;
    if control.expr.len() != ctx.genes.len() {
        crate::bail!("Control profile does not match the {} gene list", ctx.name);
    }

    let baseline = preprocess::baseline(&control.expr, &ctx.mean_delta);
    let source = control.sentence.clone().unwrap_or_else(|| preprocess::sentence(&control.expr, &ctx.genes, preprocess::TOP_K));
    let mean = preprocess::sentence(&baseline, &ctx.genes, preprocess::TOP_K);
    let full_prompt = prompt::wrap_turns(&prompt::build_prompt(&pert_text, &source, &mean));

    let reps = params.replicates.max(1);
    let seed = params.seed.unwrap_or(0);
    let max_tokens = params.max_tokens * reps;
    let total = Arc::new(AtomicU32::new(0));
    // (pending delta, its utf-16 offset, total utf-16 length so far, last emit)
    let pending = Arc::new(Mutex::new((String::new(), 0usize, 0usize, Instant::now())));
    let live_text = screen_id.is_none();

    let futures = (0..reps).map(|r| {
        let total = total.clone();
        let pending = pending.clone();
        let app = state.app.clone();
        let prompt = full_prompt.clone();
        let params = params.clone();
        let engine = &state.engine;
        let state_partials = &state.scheduler.partials;
        async move {
            let mut last = 0u32;
            engine
                .complete(&prompt, &params, seed.wrapping_add(r), move |n, delta| {
                    let all = total.fetch_add(n - last, Ordering::Relaxed) + (n - last);
                    last = n;
                    let mut p = pending.lock();
                    if r == 0 && live_text {
                        if p.0.is_empty() {
                            p.1 = p.2;
                        }
                        p.0.push_str(delta);
                        p.2 += delta.encode_utf16().count();
                        state_partials.lock().entry(id).or_default().push_str(delta);
                    }
                    if p.3.elapsed() >= Duration::from_millis(200) {
                        p.3 = Instant::now();
                        let offset = p.1;
                        let _ = app.emit(
                            "run-progress",
                            RunProgress {
                                id,
                                screen_id,
                                tokens: all,
                                max_tokens,
                                elapsed_ms: t0.elapsed().as_millis() as u64,
                                delta: std::mem::take(&mut p.0),
                                offset,
                            },
                        );
                    }
                })
                .await
        }
    });
    let completions = futures_util::future::try_join_all(futures).await?;
    let texts: Vec<String> = completions.iter().map(|c| c.text.trim().to_string()).collect();
    let n_tokens: u32 = completions.iter().map(|c| c.n_tokens).sum();

    let rec = {
        let ctx = ctx.clone();
        let expr = control.expr.clone();
        let texts = texts.clone();
        tokio::task::spawn_blocking(move || reconstruct(&ctx, &expr, &baseline, &texts))
            .await
            .map_err(|e| crate::error::AppError::msg(e.to_string()))?
    };
    if rec.n_up + rec.n_down == 0 {
        tracing::warn!("run {id}: model output contained no known genes");
    }

    let engine_label = state.engine.engine_label();
    state.db.with_mut(|c| {
        let tx = c.transaction()?;
        tx.execute(
            "UPDATE runs SET status = 'done', raw_output = ?2, n_tokens = ?3, n_up = ?4, n_down = ?5,
                             duration_ms = ?6, engine = ?7, lfc = ?8, finished_at = ?9, error = NULL
             WHERE id = ?1",
            params![
                id,
                serde_json::to_string(&texts)?,
                n_tokens,
                rec.n_up as i64,
                rec.n_down as i64,
                t0.elapsed().as_millis() as i64,
                engine_label,
                f32_to_blob(&rec.lfc),
                now()
            ],
        )?;
        tx.execute("DELETE FROM run_genes WHERE run_id = ?1", [id])?;
        {
            let mut st = tx.prepare(
                "INSERT INTO run_genes(run_id, gene, direction, rank, support, residual, pred_expr, lfc)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8)",
            )?;
            for g in &rec.calls {
                st.execute(params![id, g.gene, g.direction as i64, g.rank, g.support, g.residual, g.pred_expr, g.lfc])?;
            }
        }
        tx.commit()?;
        Ok(())
    })
}
