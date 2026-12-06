//! Prompt construction — the template is fixed by the model card and must not change.

use serde::{Deserialize, Serialize};

pub const PREAMBLE: &str = "Examine how the single-cell sample, captured in 'Source:', responds \
transcriptionally to the perturbation under the stated experimental conditions. You are given the \
dataset-wide average prediction in 'Mean Global prediction:' and you need to predict the residual \
from that mean to the true final expression.";

/// A perturbation as the user describes it.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum PertSpec {
    /// Small molecule. Documented format.
    Drug { name: String, smiles: String, concentration: String, unit: String },
    /// CRISPR knockdown, described by the gene's knowledge-graph sentence. Documented format.
    Knockdown { gene: String },
    /// Cytokine: gene name + its knowledge-graph sentence. The card gives no label;
    /// the KG sentence already begins with the gene name line.
    Cytokine { gene: String },
    /// Clinical treatment as a plain-text name.
    Clinical { name: String },
    /// Several perturbations written one after another.
    Combo { items: Vec<PertSpec> },
    /// Free text for advanced use (e.g. CRISPRa descriptions).
    Custom { label: String, text: String },
}

impl PertSpec {
    pub fn kind(&self) -> &'static str {
        match self {
            PertSpec::Drug { .. } => "drug",
            PertSpec::Knockdown { .. } => "knockdown",
            PertSpec::Cytokine { .. } => "cytokine",
            PertSpec::Clinical { .. } => "clinical",
            PertSpec::Combo { .. } => "combo",
            PertSpec::Custom { .. } => "custom",
        }
    }

    pub fn label(&self) -> String {
        match self {
            PertSpec::Drug { name, concentration, unit, .. } => {
                if concentration.trim().is_empty() {
                    name.trim().to_string()
                } else {
                    format!("{} {} {}", name.trim(), concentration.trim(), unit.trim())
                }
            }
            PertSpec::Knockdown { gene } => format!("{} knockdown", gene.trim().to_uppercase()),
            PertSpec::Cytokine { gene } => gene.trim().to_uppercase(),
            PertSpec::Clinical { name } => name.trim().to_string(),
            PertSpec::Combo { items } => items.iter().map(|i| i.label()).collect::<Vec<_>>().join(" + "),
            PertSpec::Custom { label, .. } => label.trim().to_string(),
        }
    }

    /// Genes whose knowledge-graph sentence this perturbation needs.
    pub fn kg_genes(&self) -> Vec<String> {
        match self {
            PertSpec::Knockdown { gene } | PertSpec::Cytokine { gene } => vec![gene.trim().to_uppercase()],
            PertSpec::Combo { items } => items.iter().flat_map(|i| i.kg_genes()).collect(),
            _ => vec![],
        }
    }

    /// The exact perturbation text placed in the prompt.
    pub fn text(&self, kg: &dyn Fn(&str) -> Option<String>) -> Result<String, String> {
        Ok(match self {
            PertSpec::Drug { name, smiles, concentration, unit } => {
                if name.trim().is_empty() {
                    return Err("Drug name is required".into());
                }
                if smiles.trim().is_empty() {
                    return Err(format!("SMILES is required for {}", name.trim()));
                }
                let mut t = format!("Drug name: {}\nDrug SMILES: {}", name.trim(), smiles.trim());
                if !concentration.trim().is_empty() {
                    t.push_str(&format!("\nConcentration: {} {}", concentration.trim(), unit.trim()));
                }
                t
            }
            PertSpec::Knockdown { gene } => {
                let g = gene.trim().to_uppercase();
                let s = kg(&g).ok_or_else(|| format!("No knowledge-graph sentence for {g}"))?;
                format!("Gene knockdown: {}", s.trim())
            }
            PertSpec::Cytokine { gene } => {
                let g = gene.trim().to_uppercase();
                let s = kg(&g).ok_or_else(|| format!("No knowledge-graph sentence for {g}"))?;
                s.trim().to_string()
            }
            PertSpec::Clinical { name } => {
                if name.trim().is_empty() {
                    return Err("Treatment name is required".into());
                }
                name.trim().to_string()
            }
            PertSpec::Combo { items } => {
                if items.is_empty() {
                    return Err("A combination needs at least one perturbation".into());
                }
                items.iter().map(|i| i.text(kg)).collect::<Result<Vec<_>, _>>()?.join("\n")
            }
            PertSpec::Custom { text, .. } => {
                if text.trim().is_empty() {
                    return Err("Perturbation text is empty".into());
                }
                text.trim().to_string()
            }
        })
    }
}

/// The user turn, verbatim from the model card's `build_prompt`.
pub fn build_prompt(pert_text: &str, source: &str, mean_global: &str) -> String {
    format!("{PREAMBLE}\n\n{pert_text}\n\nSource: {source}\n\nMean Global prediction: {mean_global}\nTarget: ")
}

/// Gemma 4 turn wrapper. `<bos>` is omitted because llama-server adds it
/// (verified token-for-token against the HF tokenizer in scripts/phase0_checks.py).
pub fn wrap_turns(prompt: &str) -> String {
    format!("<|turn>user\n{prompt}<turn|>\n<|turn>model\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kg(g: &str) -> Option<String> {
        match g {
            "MYC" => Some("MYC\nMYC functional MAX\n".into()),
            "MAX" => Some("MAX\nMAX functional MYC".into()),
            _ => None,
        }
    }

    #[test]
    fn drug_matches_model_card_example() {
        let d = PertSpec::Drug {
            name: "Panobinostat".into(),
            smiles: "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1".into(),
            concentration: "0.5".into(),
            unit: "uM".into(),
        };
        assert_eq!(
            d.text(&kg).unwrap(),
            "Drug name: Panobinostat\nDrug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\nConcentration: 0.5 uM"
        );
        assert_eq!(d.label(), "Panobinostat 0.5 uM");
    }

    #[test]
    fn knockdown_uses_stripped_kg_sentence() {
        let k = PertSpec::Knockdown { gene: "myc".into() };
        assert_eq!(k.text(&kg).unwrap(), "Gene knockdown: MYC\nMYC functional MAX");
        assert!(PertSpec::Knockdown { gene: "NOPE".into() }.text(&kg).is_err());
    }

    #[test]
    fn combo_concatenates_entries() {
        let c = PertSpec::Combo {
            items: vec![PertSpec::Knockdown { gene: "MYC".into() }, PertSpec::Knockdown { gene: "MAX".into() }],
        };
        assert_eq!(
            c.text(&kg).unwrap(),
            "Gene knockdown: MYC\nMYC functional MAX\nGene knockdown: MAX\nMAX functional MYC"
        );
        assert_eq!(c.label(), "MYC knockdown + MAX knockdown");
    }

    #[test]
    fn prompt_layout_matches_reference() {
        let p = build_prompt("PERT", "A B", "B A");
        assert!(p.starts_with(PREAMBLE));
        assert!(p.ends_with("\n\nPERT\n\nSource: A B\n\nMean Global prediction: B A\nTarget: "));
        assert_eq!(wrap_turns("x"), "<|turn>user\nx<turn|>\n<|turn>model\n");
    }

    #[test]
    fn spec_json_roundtrip() {
        let s = PertSpec::Cytokine { gene: "IFNG".into() };
        let j = serde_json::to_string(&s).unwrap();
        assert_eq!(j, r#"{"kind":"cytokine","gene":"IFNG"}"#);
        assert_eq!(serde_json::from_str::<PertSpec>(&j).unwrap(), s);
    }
}
