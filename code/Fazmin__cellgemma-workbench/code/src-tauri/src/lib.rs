pub mod assets;
pub mod cellgemma;
pub mod commands;
pub mod convert;
pub mod db;
pub mod engine;
pub mod error;
pub mod export;
pub mod install;
pub mod jobs;
pub mod settings;
pub mod state;
pub mod store;

use std::sync::Arc;

use tauri::{Manager, RunEvent};

use crate::state::{AppState, Shared};

#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
    let _ = tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env().unwrap_or_else(|_| "cellgemma_workbench_lib=info".into()),
        )
        .try_init();

    let app = tauri::Builder::default()
        .plugin(tauri_plugin_single_instance::init(|app, _args, _cwd| {
            if let Some(w) = app.get_webview_window("main") {
                let _ = w.unminimize();
                let _ = w.set_focus();
            }
        }))
        .plugin(tauri_plugin_window_state::Builder::default().build())
        .plugin(tauri_plugin_opener::init())
        .plugin(tauri_plugin_dialog::init())
        .setup(|app| {
            let data_dir = app.path().app_data_dir()?;
            std::fs::create_dir_all(&data_dir)?;
            let db = db::Db::open(&data_dir.join("workbench.db"))?;
            let state: Shared = Arc::new(AppState::new(app.handle().clone(), data_dir, db)?);
            jobs::recover(&state)?;
            app.manage(state.clone());
            jobs::spawn_loop(state.clone());

            let s = state.settings();
            let ready = assets::assets_ready(&state.db).unwrap_or(false);
            if s.autostart_engine && ready && s.server_path.is_some() && s.model_path.is_some() {
                let st = state.clone();
                tauri::async_runtime::spawn(async move {
                    if let Err(e) = st.engine.start(&s).await {
                        tracing::warn!("engine autostart failed: {e}");
                    }
                    st.scheduler.kick();
                });
            }
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            commands::app_info,
            commands::get_settings,
            commands::save_settings,
            commands::setup_status,
            commands::system_check,
            commands::start_install,
            commands::cancel_install,
            commands::default_storage_dir,
            commands::import_assets,
            commands::check_model,
            commands::backup_database,
            commands::engine_status,
            commands::engine_start,
            commands::engine_stop,
            commands::engine_logs,
            commands::list_datasets,
            commands::list_controls,
            commands::import_control,
            commands::delete_control,
            commands::search_genes,
            commands::gene_kg,
            commands::preview_prompt,
            commands::create_run,
            commands::cancel_run,
            commands::retry_run,
            commands::delete_runs,
            commands::list_runs,
            commands::get_run,
            commands::update_run,
            commands::list_tags,
            commands::queue_status,
            commands::parse_screen_input,
            commands::create_screen,
            commands::list_screens,
            commands::get_screen,
            commands::set_screen_status,
            commands::delete_screen,
            commands::compare_runs,
            commands::export_run,
            commands::export_screen,
            commands::export_compare,
            commands::read_text_file,
            commands::run_partial,
        ])
        .build(tauri::generate_context!())
        .expect("error while building CellGemma Workbench");

    app.run(|handle, event| {
        if let RunEvent::Exit = event {
            if let Some(state) = handle.try_state::<Shared>() {
                tauri::async_runtime::block_on(state.engine.stop());
            }
        }
    });
}
