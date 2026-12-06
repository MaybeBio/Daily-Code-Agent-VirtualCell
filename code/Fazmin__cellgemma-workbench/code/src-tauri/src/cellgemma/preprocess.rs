//! Expression preprocessing, following the CellGemma model card:
//! protein-coding subset → library-size normalise → log1p; rank the top 1,000
//! genes with expression > 0 (highest first).

use std::collections::HashMap;

pub const TOP_K: usize = 1000;

/// Ranks genes by value (descending). Ties are broken by gene index (ascending)
/// so the result is deterministic. Only values > 0 are included.
pub fn top_genes<'a>(values: &[f32], genes: &'a [String], k: usize) -> Vec<&'a str> {
    let mut idx: Vec<usize> = (0..values.len()).filter(|&i| values[i] > 0.0).collect();
    idx.sort_by(|&a, &b| values[b].partial_cmp(&values[a]).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(&b)));
    idx.truncate(k);
    idx.into_iter().map(|i| genes[i].as_str()).collect()
}

pub fn sentence(values: &[f32], genes: &[String], k: usize) -> String {
    top_genes(values, genes, k).join(" ")
}

/// `max(0, control + mean_delta_global)` — the mean-shift baseline.
pub fn baseline(ctrl: &[f32], mean_delta: &[f32]) -> Vec<f32> {
    ctrl.iter().zip(mean_delta).map(|(c, d)| (c + d).max(0.0)).collect()
}

/// Library-size normalise raw counts to `target_sum` and apply log1p.
/// Genes outside the dataset gene list are dropped *before* normalisation,
/// matching "subset to protein-coding genes, library-size normalise".
pub fn normalize_counts(
    counts: &HashMap<String, f64>,
    gene_index: &HashMap<String, usize>,
    n_genes: usize,
    target_sum: f64,
) -> (Vec<f32>, usize) {
    let mut raw = vec![0f64; n_genes];
    let mut matched = 0usize;
    for (g, &c) in counts {
        if let Some(&i) = gene_index.get(&g.to_uppercase()) {
            raw[i] += c.max(0.0);
            matched += 1;
        }
    }
    let total: f64 = raw.iter().sum();
    let scale = if total > 0.0 { target_sum / total } else { 0.0 };
    (raw.iter().map(|&c| (c * scale).ln_1p() as f32).collect(), matched)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn g(names: &[&str]) -> Vec<String> {
        names.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn ranks_desc_excludes_zero_and_breaks_ties_by_index() {
        let genes = g(&["A", "B", "C", "D", "E"]);
        let v = [0.5, 2.0, 0.0, 0.5, 1.0];
        assert_eq!(top_genes(&v, &genes, 10), vec!["B", "E", "A", "D"]);
        assert_eq!(top_genes(&v, &genes, 2), vec!["B", "E"]);
    }

    #[test]
    fn baseline_clamps_at_zero() {
        assert_eq!(baseline(&[1.0, 0.1, 0.0], &[0.5, -0.3, 0.2]), vec![1.5, 0.0, 0.2]);
    }

    #[test]
    fn normalize_hits_target_sum() {
        let genes = g(&["A", "B", "C"]);
        let index: HashMap<String, usize> = genes.iter().enumerate().map(|(i, s)| (s.clone(), i)).collect();
        let counts: HashMap<String, f64> =
            [("a".to_string(), 30.0), ("B".to_string(), 10.0), ("ZZZ".to_string(), 1000.0)].into_iter().collect();
        let (v, matched) = normalize_counts(&counts, &index, 3, 100.0);
        assert_eq!(matched, 2);
        let total: f64 = v.iter().map(|&x| (x as f64).exp_m1()).sum();
        assert!((total - 100.0).abs() < 1e-3, "{total}");
        assert_eq!(v[2], 0.0);
    }
}
