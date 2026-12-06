use serde::{Deserialize, Serialize};

use crate::db::Db;
use crate::error::Result;

/// Sampling configuration that matches the CellGemma evaluation setup
/// (model card: temperature 0.7, max_new_tokens 8192; top_k/top_p from generation_config.json).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct GenParams {
    pub temperature: f64,
    pub top_k: i32,
    pub top_p: f64,
    pub max_tokens: u32,
    pub replicates: u32,
    /// Base seed. `None` = random per run (the chosen seed is still recorded).
    pub seed: Option<u32>,
}

impl Default for GenParams {
    fn default() -> Self {
        Self { temperature: 0.7, top_k: 64, top_p: 0.95, max_tokens: 8192, replicates: 1, seed: None }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    /// Full path to llama-server.exe
    pub server_path: Option<String>,
    /// Full path to the CellGemma GGUF
    pub model_path: Option<String>,
    /// Folder where support files / engine downloads are stored
    pub storage_dir: Option<String>,
    pub parallel_slots: u32,
    pub ctx_per_slot: u32,
    pub gpu_layers: i32,
    pub autostart_engine: bool,
    pub defaults: GenParams,
    /// "system" | "light" | "dark"
    pub theme: String,
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            server_path: None,
            model_path: None,
            storage_dir: None,
            parallel_slots: 4,
            ctx_per_slot: 16384,
            gpu_layers: 999,
            autostart_engine: true,
            defaults: GenParams::default(),
            theme: "system".into(),
        }
    }
}

impl Settings {
    pub fn load(db: &Db) -> Result<Self> {
        let raw: Option<String> = db.with(|c| {
            c.query_row("SELECT value FROM settings WHERE key = 'app'", [], |r| r.get(0))
                .map(Some)
                .or_else(|e| if matches!(e, rusqlite::Error::QueryReturnedNoRows) { Ok(None) } else { Err(e) })
        })?;
        Ok(raw.and_then(|s| serde_json::from_str(&s).ok()).unwrap_or_default())
    }

    pub fn save(&self, db: &Db) -> Result<()> {
        let json = serde_json::to_string(self)?;
        db.with(|c| {
            c.execute(
                "INSERT INTO settings(key, value) VALUES('app', ?1)
                 ON CONFLICT(key) DO UPDATE SET value = excluded.value",
                [json],
            )
        })?;
        Ok(())
    }
}
