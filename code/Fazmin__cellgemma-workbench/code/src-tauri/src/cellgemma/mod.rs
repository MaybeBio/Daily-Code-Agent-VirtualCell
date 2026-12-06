//! CellGemma two-stage pipeline: prompt → (llama.cpp) ranked +/-GENE list →
//! ExpressionDecoder → predicted expression and LFC.

pub mod decoder;
pub mod preprocess;
pub mod prompt;

use std::collections::HashMap;

use serde::Serialize;

pub use decoder::ExpressionDecoder;

/// Everything needed to run one dataset/decoder.
pub struct DatasetCtx {
    pub name: String,
    pub genes: Vec<String>,
    pub index: HashMap<String, usize>,
    pub mean_delta: Vec<f32>,
    pub decoder: ExpressionDecoder,
    pub norm_target: Option<f64>,
}

impl DatasetCtx {
    pub fn new(
        name: String,
        genes: Vec<String>,
        mean_delta: Vec<f32>,
        decoder: ExpressionDecoder,
        norm_target: Option<f64>,
    ) -> Self {
        let index = genes.iter().enumerate().map(|(i, g)| (g.clone(), i)).collect();
        Self { name, genes, index, mean_delta, decoder, norm_target }
    }
}

/// Parsed output of one generation: dataset gene indices, in output order.
/// Mirrors `parse_genes` in the model card (duplicates kept, unknown genes dropped).
#[derive(Debug, Default, Clone)]
pub struct ParsedOutput {
    pub up: Vec<usize>,
    pub down: Vec<usize>,
}

pub fn parse_output(text: &str, index: &HashMap<String, usize>) -> ParsedOutput {
    let mut p = ParsedOutput::default();
    for tok in text.split_whitespace() {
        let (list, gene) = if let Some(g) = tok.strip_prefix('+') {
            (&mut p.up, g)
        } else if let Some(g) = tok.strip_prefix('-') {
            (&mut p.down, g)
        } else {
            continue;
        };
        if let Some(&i) = index.get(&gene.to_uppercase()) {
            list.push(i);
        }
    }
    p
}

/// Dense residual vector for one replicate (`residual_vec[idxs] = deltas`, last write wins).
pub fn residual_vector(ctx: &DatasetCtx, parsed: &ParsedOutput, baseline: &[f32]) -> Vec<f32> {
    let mut v = vec![0f32; baseline.len()];
    for (idx, r) in ctx.decoder.residuals(&parsed.up, &parsed.down, baseline) {
        v[idx] = r;
    }
    v
}

#[derive(Debug, Clone, Serialize)]
pub struct GeneCall {
    pub gene: String,
    pub direction: i8,
    pub rank: f32,
    pub support: f32,
    pub residual: f32,
    pub pred_expr: f32,
    pub lfc: f32,
}

pub struct Reconstruction {
    pub lfc: Vec<f32>,
    pub calls: Vec<GeneCall>,
    pub n_up: usize,
    pub n_down: usize,
}

/// Combine one or more replicate generations into a single prediction.
/// With one replicate this is exactly the model-card `reconstruct`.
pub fn reconstruct(ctx: &DatasetCtx, ctrl: &[f32], baseline: &[f32], outputs: &[String]) -> Reconstruction {
    let n = baseline.len();
    let reps = outputs.len().max(1) as f32;
    let mut mean_res = vec![0f32; n];
    // gene -> (up_count, up_rank_sum, down_count, down_rank_sum)
    let mut tally: HashMap<usize, (u32, f32, u32, f32)> = HashMap::new();

    for text in outputs {
        let parsed = parse_output(text, &ctx.index);
        let res = residual_vector(ctx, &parsed, baseline);
        for (m, r) in mean_res.iter_mut().zip(&res) {
            *m += r / reps;
        }
        for (is_up, list) in [(true, &parsed.up), (false, &parsed.down)] {
            let mut seen = std::collections::HashSet::new();
            for (rank, &idx) in list.iter().enumerate() {
                if !seen.insert(idx) {
                    continue; // first occurrence defines the rank
                }
                let e = tally.entry(idx).or_default();
                if is_up {
                    e.0 += 1;
                    e.1 += rank as f32;
                } else {
                    e.2 += 1;
                    e.3 += rank as f32;
                }
            }
        }
    }

    let pred: Vec<f32> = baseline.iter().zip(&mean_res).map(|(b, r)| b + r).collect();
    let lfc: Vec<f32> = pred.iter().zip(ctrl).map(|(p, c)| p - c).collect();

    let mut calls: Vec<GeneCall> = tally
        .into_iter()
        .map(|(idx, (uc, us, dc, ds))| {
            let up = if uc != dc { uc > dc } else { mean_res[idx] >= 0.0 };
            let (count, rank_sum) = if up { (uc, us) } else { (dc, ds) };
            GeneCall {
                gene: ctx.genes[idx].clone(),
                direction: if up { 1 } else { -1 },
                rank: if count > 0 { rank_sum / count as f32 } else { f32::MAX },
                support: count as f32 / reps,
                residual: mean_res[idx],
                pred_expr: pred[idx],
                lfc: lfc[idx],
            }
        })
        .collect();
    calls.sort_by(|a, b| b.direction.cmp(&a.direction).then(a.rank.total_cmp(&b.rank)));
    let n_up = calls.iter().filter(|c| c.direction > 0).count();
    let n_down = calls.len() - n_up;
    Reconstruction { lfc, calls, n_up, n_down }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_keeps_order_duplicates_and_drops_unknown() {
        let index: HashMap<String, usize> =
            ["H1-0", "MYC", "TP53"].iter().enumerate().map(|(i, g)| (g.to_string(), i)).collect();
        let p = parse_output("+H1-0 -tp53 +NOPE +MYC -TP53 junk", &index);
        assert_eq!(p.up, vec![0, 1]);
        assert_eq!(p.down, vec![2, 2]);
    }
}
