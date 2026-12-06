//! CSV / JSON exports.

use std::path::Path;

use serde_json::json;

use crate::error::{AppError, Result};
use crate::state::AppState;
use crate::store;

fn csv_err(e: csv::Error) -> AppError {
    AppError::msg(format!("csv: {e}"))
}

/// One run. CSV: every gene CellGemma listed. JSON: full record incl. prompt text,
/// parameters, raw output and the dense LFC vector.
pub fn export_run(state: &AppState, id: i64, path: &Path, format: &str) -> Result<()> {
    let run = store::get_run(&state.db, id)?;
    match format {
        "json" => {
            let ctx = state.dataset(&run.summary.dataset)?;
            let (_, lfc) = store::run_lfc(&state.db, id)?;
            let dense: serde_json::Map<String, serde_json::Value> =
                ctx.genes.iter().zip(&lfc).map(|(g, v)| (g.clone(), json!(v))).collect();
            let doc = json!({
                "run": run.summary,
                "perturbation": run.spec,
                "perturbation_text": run.pert_text,
                "params": run.params,
                "engine": run.engine,
                "model_outputs": run.raw_output,
                "calls": run.calls,
                "lfc_all_genes": dense,
                "notes": run.notes,
                "disclaimer": "CellGemma predictions are for research use only and require experimental validation.",
            });
            std::fs::write(path, serde_json::to_vec_pretty(&doc)?)?;
        }
        _ => {
            let mut w = csv::Writer::from_path(path).map_err(csv_err)?;
            w.write_record(["gene", "direction", "rank", "support", "residual", "predicted_expr", "lfc"]).map_err(csv_err)?;
            for c in &run.calls {
                w.write_record([
                    c.gene.clone(),
                    if c.direction > 0 { "up".into() } else { "down".into() },
                    format!("{:.2}", c.rank),
                    format!("{:.3}", c.support),
                    format!("{:.6}", c.residual),
                    format!("{:.6}", c.pred_expr),
                    format!("{:.6}", c.lfc),
                ])
                .map_err(csv_err)?;
            }
            w.flush()?;
        }
    }
    Ok(())
}

/// A screen. "long": one row per (perturbation, listed gene). "summary": one row per
/// perturbation with target-gene values.
pub fn export_screen(state: &AppState, id: i64, path: &Path, kind: &str) -> Result<()> {
    let info = store::screen_info(&state.db, id)?;
    let ctx = state.dataset(&info.dataset)?;
    let mut w = csv::Writer::from_path(path).map_err(csv_err)?;
    if kind == "summary" {
        let detail = store::screen_detail(&state.db, id, Some(&ctx.index))?;
        let tg = info.target_gene.clone().unwrap_or_default();
        w.write_record([
            "run_id", "perturbation", "status", "n_up", "n_down",
            &format!("{tg}_lfc"), &format!("{tg}_direction"), &format!("{tg}_rank"), &format!("{tg}_support"),
        ])
        .map_err(csv_err)?;
        for r in detail.rows {
            w.write_record([
                r.run_id.to_string(),
                r.label,
                r.status,
                r.n_up.map(|v| v.to_string()).unwrap_or_default(),
                r.n_down.map(|v| v.to_string()).unwrap_or_default(),
                r.target_lfc.map(|v| format!("{v:.6}")).unwrap_or_default(),
                r.target_direction.map(|d| if d > 0 { "up" } else { "down" }.to_string()).unwrap_or_default(),
                r.target_rank.map(|v| format!("{v:.2}")).unwrap_or_default(),
                r.target_support.map(|v| format!("{v:.3}")).unwrap_or_default(),
            ])
            .map_err(csv_err)?;
        }
    } else {
        w.write_record(["run_id", "perturbation", "gene", "direction", "rank", "support", "residual", "predicted_expr", "lfc"])
            .map_err(csv_err)?;
        let runs: Vec<(i64, String)> = state.db.with(|c| {
            let mut st = c.prepare("SELECT id, label FROM runs WHERE screen_id = ?1 AND status = 'done' ORDER BY id")?;
            let rows = st.query_map([id], |r| Ok((r.get(0)?, r.get(1)?)))?;
            rows.collect()
        })?;
        for (rid, label) in runs {
            for c in store::run_calls(&state.db, rid)? {
                w.write_record([
                    rid.to_string(),
                    label.clone(),
                    c.gene,
                    if c.direction > 0 { "up".into() } else { "down".into() },
                    format!("{:.2}", c.rank),
                    format!("{:.3}", c.support),
                    format!("{:.6}", c.residual),
                    format!("{:.6}", c.pred_expr),
                    format!("{:.6}", c.lfc),
                ])
                .map_err(csv_err)?;
            }
        }
    }
    w.flush()?;
    Ok(())
}

pub fn export_compare(state: &AppState, a: i64, b: i64, path: &Path) -> Result<()> {
    let (da, _) = store::run_lfc(&state.db, a)?;
    let (db_, _) = store::run_lfc(&state.db, b)?;
    let (ca, cb) = (state.dataset(&da)?, state.dataset(&db_)?);
    let cmp = store::compare_runs(&state.db, a, b, &ca, &cb)?;
    let mut w = csv::Writer::from_path(path).map_err(csv_err)?;
    w.write_record(["gene", &format!("lfc_run{a}"), &format!("lfc_run{b}"), &format!("call_run{a}"), &format!("call_run{b}")])
        .map_err(csv_err)?;
    let call = |d: i8| match d {
        1 => "up",
        -1 => "down",
        _ => "",
    };
    for p in cmp.points {
        w.write_record([p.gene, format!("{:.6}", p.lfc_a), format!("{:.6}", p.lfc_b), call(p.dir_a).into(), call(p.dir_b).into()])
            .map_err(csv_err)?;
    }
    w.flush()?;
    Ok(())
}
