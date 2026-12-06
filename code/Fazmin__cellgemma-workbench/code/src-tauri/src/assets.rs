//! Imports the CellGemma support files (decoders, control samples, knowledge-graph
//! sentences) from the Hugging Face repo layout into SQLite.

use std::collections::HashMap;
use std::path::Path;

use rusqlite::params;
use serde::Deserialize;

use crate::db::{f32_to_blob, now, Db};
use crate::error::{AppError, Result};

/// Dataset catalogue, from the model card ("Model Data" and decoder list).
pub const DATASETS: &[(&str, &str, &str, &str)] = &[
    ("tahoe", "small_molecule", "Tahoe-100M", "Single-cell drug screen across diverse cancer cell lines and doses"),
    ("sciplex", "small_molecule", "SciPlex 3", "Single-cell chemical screen of A549, K562 and MCF7 across concentrations"),
    ("emeraldbay", "small_molecule", "EmeraldBay", "Targeted small molecules and combinations in cancer cell lines"),
    ("l1000", "small_molecule", "LINCS L1000", "Bulk chemical screen across cancer lines (bulk normalisation)"),
    ("k562", "genetic", "Replogle K562", "Genome-scale CRISPRi Perturb-seq in K562"),
    ("hepg2", "genetic", "Nadig HepG2", "CRISPRi Perturb-seq in HepG2"),
    ("jurkat", "genetic", "Nadig Jurkat", "CRISPRi Perturb-seq in Jurkat"),
    ("rpe1", "genetic", "Replogle RPE1", "CRISPRi Perturb-seq in RPE1"),
    ("norman", "genetic", "Norman", "Single and pairwise CRISPRa activations in K562"),
    ("vcc", "genetic", "Virtual Cell Challenge", "CRISPR knockdowns in human embryonic stem cells"),
    ("parse", "cytokine", "Parse 10M PBMC", "PBMCs from multiple donors stimulated with a broad cytokine panel"),
    ("dong", "cytokine", "Dong PBMC", "PBMC subpopulations under single and combinatorial cytokines"),
    ("tisch", "clinical", "TISCH2", "Patient tumour microenvironments under clinical therapies"),
];

pub const REQUIRED_FILES: &[&str] = &["controls_sample.json", "kg_sentences.json", "decoders"];

#[derive(Deserialize)]
struct ControlsDataset {
    cell_line: Option<String>,
    #[serde(default)]
    genes: Vec<String>,
    #[serde(default)]
    cells: Vec<ControlCell>,
}

#[derive(Deserialize)]
struct ControlCell {
    cell_id: Option<String>,
    prompt_sentence: Option<String>,
    expression: Vec<f32>,
}

pub fn validate_dir(dir: &Path) -> Result<()> {
    for f in REQUIRED_FILES {
        if !dir.join(f).exists() {
            crate::bail!("{} is missing {f}", dir.display());
        }
    }
    Ok(())
}

#[derive(Debug, serde::Serialize, Default)]
pub struct ImportReport {
    pub datasets: usize,
    pub controls: usize,
    pub genes: usize,
}

pub fn import(db: &Db, dir: &Path, progress: impl Fn(&str)) -> Result<ImportReport> {
    validate_dir(dir)?;
    let mut report = ImportReport::default();

    progress("Reading control samples…");
    let controls: HashMap<String, ControlsDataset> =
        serde_json::from_slice(&std::fs::read(dir.join("controls_sample.json"))?)?;

    progress("Reading knowledge graph…");
    let kg: HashMap<String, String> = serde_json::from_slice(&std::fs::read(dir.join("kg_sentences.json"))?)?;

    let mut rows = Vec::new();
    for (name, category, title, desc) in DATASETS {
        let ddir = dir.join("decoders").join(name);
        if !ddir.is_dir() {
            continue;
        }
        progress(&format!("Loading decoder {name}…"));
        let cfg = std::fs::read_to_string(ddir.join("config.json"))?;
        let weights = std::fs::read(ddir.join("model.safetensors"))?;
        crate::cellgemma::ExpressionDecoder::from_bytes(&cfg, &weights)
            .map_err(|e| AppError::msg(format!("decoder {name}: {e}")))?;
        let md: serde_json::Map<String, serde_json::Value> =
            serde_json::from_slice(&std::fs::read(ddir.join("mean_delta_global.json"))?)?;
        let md: Vec<(String, f32)> =
            md.into_iter().map(|(k, v)| (k.to_uppercase(), v.as_f64().unwrap_or(0.0) as f32)).collect();

        // Gene order: the control file's order when available, else the decoder's.
        let ctrl = controls.get(*name);
        let genes: Vec<String> = match ctrl {
            Some(c) if !c.genes.is_empty() => c.genes.iter().map(|g| g.to_uppercase()).collect(),
            _ => md.iter().map(|(g, _)| g.clone()).collect(),
        };
        let md_map: HashMap<&str, f32> = md.iter().map(|(g, v)| (g.as_str(), *v)).collect();
        let mean_delta: Vec<f32> = genes.iter().map(|g| md_map.get(g.as_str()).copied().unwrap_or(0.0)).collect();

        let norm_target = ctrl.and_then(|c| {
            let mut sums: Vec<f64> =
                c.cells.iter().map(|cell| cell.expression.iter().map(|&v| (v as f64).exp_m1()).sum()).collect();
            if sums.is_empty() {
                return None;
            }
            sums.sort_by(|a, b| a.total_cmp(b));
            Some(sums[sums.len() / 2])
        });
        rows.push((name, category, title, desc, genes, cfg, weights, mean_delta, norm_target));
    }
    if rows.is_empty() {
        crate::bail!("No decoders found under {}", dir.join("decoders").display());
    }

    progress("Writing to database…");
    db.with_mut(|c| {
        let tx = c.transaction()?;
        for (name, category, title, desc, genes, cfg, weights, md, norm) in &rows {
            tx.execute(
                "INSERT INTO datasets(name, category, title, description, genes, gene_count, norm_target,
                                      decoder_cfg, decoder_w, mean_delta)
                 VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9, ?10)
                 ON CONFLICT(name) DO UPDATE SET category=excluded.category, title=excluded.title,
                    description=excluded.description, genes=excluded.genes, gene_count=excluded.gene_count,
                    norm_target=excluded.norm_target, decoder_cfg=excluded.decoder_cfg,
                    decoder_w=excluded.decoder_w, mean_delta=excluded.mean_delta",
                params![
                    name,
                    category,
                    title,
                    desc,
                    serde_json::to_string(genes)?,
                    genes.len() as i64,
                    norm,
                    cfg,
                    weights,
                    f32_to_blob(md)
                ],
            )?;
            report.datasets += 1;
        }

        // Built-in control cells. Keep ids stable if they already exist and are referenced.
        let ts = now();
        for (name, ds) in &controls {
            if !rows.iter().any(|r| r.0 == name) {
                continue;
            }
            let line = ds.cell_line.clone().unwrap_or_else(|| name.to_uppercase());
            for (i, cell) in ds.cells.iter().enumerate() {
                let label = format!("{line} sample {:02}", i + 1);
                let exists: Option<i64> = tx
                    .query_row(
                        "SELECT id FROM controls WHERE dataset = ?1 AND source = 'builtin' AND cell_id IS ?2",
                        params![name, cell.cell_id],
                        |r| r.get(0),
                    )
                    .ok();
                let blob = f32_to_blob(&cell.expression);
                match exists {
                    Some(id) => {
                        tx.execute(
                            "UPDATE controls SET label=?2, cell_line=?3, sentence=?4, expr=?5 WHERE id=?1",
                            params![id, label, line, cell.prompt_sentence, blob],
                        )?;
                    }
                    None => {
                        tx.execute(
                            "INSERT INTO controls(dataset, label, source, cell_line, cell_id, sentence, expr, created_at)
                             VALUES (?1, ?2, 'builtin', ?3, ?4, ?5, ?6, ?7)",
                            params![name, label, line, cell.cell_id, cell.prompt_sentence, blob, ts],
                        )?;
                    }
                }
                report.controls += 1;
            }
        }

        tx.execute("DELETE FROM genes", [])?;
        {
            let mut st = tx.prepare("INSERT INTO genes(symbol, kg) VALUES (?1, ?2)")?;
            for (g, s) in &kg {
                st.execute(params![g.to_uppercase(), s])?;
                report.genes += 1;
            }
        }
        tx.execute(
            "INSERT INTO settings(key, value) VALUES('assets_imported', ?1)
             ON CONFLICT(key) DO UPDATE SET value = excluded.value",
            [serde_json::json!({ "dir": dir.display().to_string(), "at": ts }).to_string()],
        )?;
        tx.commit()?;
        Ok(())
    })?;
    progress("Done");
    Ok(report)
}

pub fn assets_ready(db: &Db) -> Result<bool> {
    let (d, g): (i64, i64) = db.with(|c| {
        c.query_row("SELECT (SELECT count(*) FROM datasets), (SELECT count(*) FROM genes)", [], |r| Ok((r.get(0)?, r.get(1)?)))
    })?;
    Ok(d > 0 && g > 0)
}
