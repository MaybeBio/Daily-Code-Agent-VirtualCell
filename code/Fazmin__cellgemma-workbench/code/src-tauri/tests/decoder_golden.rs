//! Golden test: the Rust ExpressionDecoder + reconstruct must match the model card's
//! PyTorch reference (fixtures from scripts/make_fixtures.py).
//!
//! Needs the CellGemma support files (see `assets_dir`). Skips, with a message, if absent.

use std::collections::HashMap;
use std::path::PathBuf;

use cellgemma_workbench_lib::cellgemma::{preprocess, reconstruct, DatasetCtx, ExpressionDecoder};
use serde::Deserialize;

#[derive(Deserialize)]
struct Case {
    dataset: String,
    cell_idx: usize,
    text: String,
    changed_idx: Vec<usize>,
    pred: Vec<f64>,
    lfc: Vec<f64>,
    lfc_sum: f64,
}

#[derive(Deserialize)]
struct Controls {
    genes: Vec<String>,
    cells: Vec<Cell>,
}

#[derive(Deserialize)]
struct Cell {
    expression: Vec<f32>,
}

/// CELLGEMMA_ASSETS, else `<repo>/models/hf/cellgemma-e4b` (where scripts/convert-cellgemma.ps1 puts it),
/// else the same folder one level above the repo.
fn assets_dir() -> Option<PathBuf> {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    std::env::var("CELLGEMMA_ASSETS")
        .map(PathBuf::from)
        .into_iter()
        .chain([root.join("../models/hf/cellgemma-e4b"), root.join("../../models/hf/cellgemma-e4b")])
        .find(|p| p.join("controls_sample.json").exists())
}

#[test]
fn decoder_matches_pytorch_reference() {
    let Some(dir) = assets_dir() else {
        eprintln!("skipping: CellGemma assets not found");
        return;
    };
    let cases: Vec<Case> =
        serde_json::from_str(include_str!("fixtures/decoder_golden.json")).expect("fixture json");
    let controls: HashMap<String, Controls> =
        serde_json::from_slice(&std::fs::read(dir.join("controls_sample.json")).unwrap()).unwrap();

    for case in &cases {
        let ddir = dir.join("decoders").join(&case.dataset);
        let decoder = ExpressionDecoder::from_bytes(
            &std::fs::read_to_string(ddir.join("config.json")).unwrap(),
            &std::fs::read(ddir.join("model.safetensors")).unwrap(),
        )
        .unwrap();
        let md: HashMap<String, f64> =
            serde_json::from_slice(&std::fs::read(ddir.join("mean_delta_global.json")).unwrap()).unwrap();
        let md: HashMap<String, f64> = md.into_iter().map(|(k, v)| (k.to_uppercase(), v)).collect();
        let c = &controls[&case.dataset];
        let genes: Vec<String> = c.genes.iter().map(|g| g.to_uppercase()).collect();
        let mean_delta: Vec<f32> = genes.iter().map(|g| md[g] as f32).collect();
        let ctx = DatasetCtx::new(case.dataset.clone(), genes, mean_delta, decoder, None);

        let ctrl = &c.cells[case.cell_idx].expression;
        let baseline = preprocess::baseline(ctrl, &ctx.mean_delta);
        let rec = reconstruct(&ctx, ctrl, &baseline, &[case.text.clone()]);

        let pred: Vec<f32> = baseline.iter().zip(ctrl).zip(&rec.lfc).map(|((_, c), l)| c + l).collect();
        let mut changed: Vec<usize> = (0..pred.len()).filter(|&i| (pred[i] - baseline[i]).abs() > 0.0).collect();
        changed.sort_unstable();
        let mut expected = case.changed_idx.clone();
        expected.sort_unstable();
        assert_eq!(changed, expected, "{}: changed gene set differs", case.dataset);

        let mut max_err = 0f64;
        for (k, &i) in case.changed_idx.iter().enumerate() {
            let e1 = (pred[i] as f64 - case.pred[k]).abs();
            let e2 = (rec.lfc[i] as f64 - case.lfc[k]).abs();
            max_err = max_err.max(e1).max(e2);
        }
        let lfc_sum: f64 = rec.lfc.iter().map(|&v| v as f64).sum();
        eprintln!(
            "{} cell {}: {} genes, max |err| = {max_err:.2e}, lfc_sum {lfc_sum:.4} vs {:.4}",
            case.dataset,
            case.cell_idx,
            changed.len(),
            case.lfc_sum
        );
        assert!(max_err < 1e-4, "{}: max error {max_err}", case.dataset);
        assert!((lfc_sum - case.lfc_sum).abs() < 1e-2 * case.lfc_sum.abs().max(1.0));
        // Calls: every listed gene appears once with the right direction count.
        assert_eq!(rec.n_up + rec.n_down, rec.calls.len());
    }
}
