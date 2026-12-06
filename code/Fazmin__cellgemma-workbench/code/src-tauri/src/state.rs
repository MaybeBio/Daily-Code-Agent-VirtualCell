use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;

use parking_lot::RwLock;
use tauri::AppHandle;

use crate::cellgemma::DatasetCtx;
use crate::db::Db;
use crate::engine::Engine;
use crate::error::Result;
use crate::jobs::Scheduler;
use crate::settings::Settings;

pub struct AppState {
    pub app: AppHandle,
    pub data_dir: PathBuf,
    pub db: Db,
    pub settings: RwLock<Settings>,
    pub engine: Engine,
    pub scheduler: Scheduler,
    pub installer: crate::install::Installer,
    datasets: RwLock<HashMap<String, Arc<DatasetCtx>>>,
}

impl AppState {
    pub fn new(app: AppHandle, data_dir: PathBuf, db: Db) -> Result<Self> {
        let settings = Settings::load(&db)?;
        Ok(Self {
            engine: Engine::new(app.clone()),
            app,
            data_dir,
            db,
            settings: RwLock::new(settings),
            scheduler: Scheduler::default(),
            installer: Default::default(),
            datasets: RwLock::new(HashMap::new()),
        })
    }

    pub fn settings(&self) -> Settings {
        self.settings.read().clone()
    }

    /// Dataset context (gene list, mean shift, decoder), cached after first use.
    pub fn dataset(&self, name: &str) -> Result<Arc<DatasetCtx>> {
        if let Some(d) = self.datasets.read().get(name) {
            return Ok(d.clone());
        }
        let ctx = Arc::new(crate::store::load_dataset_ctx(&self.db, name)?);
        self.datasets.write().insert(name.to_string(), ctx.clone());
        Ok(ctx)
    }

    pub fn clear_dataset_cache(&self) {
        self.datasets.write().clear();
    }
}

pub type Shared = Arc<AppState>;
