//! llama-server sidecar: process lifecycle + streaming completion client.

use std::collections::VecDeque;
use std::path::Path;
use std::process::Stdio;
use std::sync::Arc;
use std::time::{Duration, Instant};

use futures_util::StreamExt;
use parking_lot::{Mutex, RwLock};
use serde::{Deserialize, Serialize};
use serde_json::json;
use tauri::{AppHandle, Emitter};
use tokio::io::{AsyncBufReadExt, BufReader};
use tokio::process::{Child, Command};

use crate::error::{AppError, Result};
use crate::settings::{GenParams, Settings};

const LOG_LINES: usize = 600;

#[derive(Debug, Clone, Serialize, Default)]
pub struct EngineStatus {
    /// stopped | starting | ready | error
    pub state: String,
    pub message: String,
    pub model: Option<String>,
    pub slots: u32,
    pub ctx_per_slot: u32,
    pub build: Option<String>,
    pub gpu: Option<String>,
    pub vram_used_mb: Option<u64>,
    pub vram_total_mb: Option<u64>,
}

struct Running {
    child: Child,
    #[cfg(windows)]
    _job: Option<win32job::Job>,
}

pub struct Engine {
    app: AppHandle,
    http: reqwest::Client,
    status: RwLock<EngineStatus>,
    logs: Arc<Mutex<VecDeque<String>>>,
    proc: tokio::sync::Mutex<Option<Running>>,
    endpoint: RwLock<Option<(String, String)>>, // (base url, api key)
}

#[derive(Debug, Clone)]
pub struct Completion {
    pub text: String,
    pub n_tokens: u32,
    pub stop_type: String,
}

impl Engine {
    pub fn new(app: AppHandle) -> Self {
        Self {
            app,
            http: reqwest::Client::builder().connect_timeout(Duration::from_secs(5)).build().expect("http client"),
            status: RwLock::new(EngineStatus { state: "stopped".into(), ..Default::default() }),
            logs: Arc::new(Mutex::new(VecDeque::with_capacity(LOG_LINES))),
            proc: tokio::sync::Mutex::new(None),
            endpoint: RwLock::new(None),
        }
    }

    pub fn status(&self) -> EngineStatus {
        let mut s = self.status.read().clone();
        if let Some((used, total, name)) = gpu_memory() {
            s.vram_used_mb = Some(used);
            s.vram_total_mb = Some(total);
            s.gpu = Some(name);
        }
        s
    }

    pub fn is_ready(&self) -> bool {
        self.status.read().state == "ready"
    }

    pub fn logs(&self) -> Vec<String> {
        self.logs.lock().iter().cloned().collect()
    }

    fn set_status(&self, f: impl FnOnce(&mut EngineStatus)) {
        let snapshot = {
            let mut s = self.status.write();
            f(&mut s);
            s.clone()
        };
        let _ = self.app.emit("engine-status", snapshot);
    }

    fn push_log(logs: &Mutex<VecDeque<String>>, line: String) {
        let mut l = logs.lock();
        if l.len() >= LOG_LINES {
            l.pop_front();
        }
        l.push_back(line);
    }

    pub async fn stop(&self) {
        let mut guard = self.proc.lock().await;
        if let Some(mut r) = guard.take() {
            let _ = r.child.kill().await;
        }
        *self.endpoint.write() = None;
        self.set_status(|s| {
            s.state = "stopped".into();
            s.message = "Engine stopped".into();
        });
    }

    pub async fn start(&self, settings: &Settings) -> Result<()> {
        self.stop().await;
        let server = settings.server_path.clone().filter(|p| Path::new(p).is_file());
        let model = settings.model_path.clone().filter(|p| Path::new(p).is_file());
        let (Some(server), Some(model)) = (server, model) else {
            self.set_status(|s| {
                s.state = "error".into();
                s.message = "Engine or model file not configured".into();
            });
            return Err(AppError::msg("Configure llama-server and the CellGemma GGUF in Settings first"));
        };

        let port = free_port()?;
        let api_key = uuid::Uuid::new_v4().simple().to_string();
        let slots = settings.parallel_slots.clamp(1, 16);
        let ctx = settings.ctx_per_slot.clamp(4096, 16384);
        self.set_status(|s| {
            *s = EngineStatus {
                state: "starting".into(),
                message: "Loading model…".into(),
                model: Some(model.clone()),
                slots,
                ctx_per_slot: ctx,
                ..Default::default()
            }
        });
        self.logs.lock().clear();

        let mut cmd = Command::new(&server);
        cmd.args(["-m", &model, "--host", "127.0.0.1", "--port", &port.to_string()])
            .args(["-c", &(ctx * slots).to_string(), "-np", &slots.to_string()])
            .args(["-ngl", &settings.gpu_layers.to_string(), "-fa", "auto"])
            .args(["--no-webui", "--log-colors", "off", "--api-key", &api_key])
            .current_dir(Path::new(&server).parent().unwrap_or(Path::new(".")))
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .kill_on_drop(true);
        #[cfg(windows)]
        cmd.creation_flags(0x0800_0000); // CREATE_NO_WINDOW

        let mut child = cmd.spawn().map_err(|e| AppError::msg(format!("Failed to start llama-server: {e}")))?;

        #[cfg(windows)]
        let job = assign_kill_on_close_job(&child);

        for pipe in [child.stdout.take().map(|p| Box::new(p) as Box<dyn tokio::io::AsyncRead + Unpin + Send>),
                     child.stderr.take().map(|p| Box::new(p) as Box<dyn tokio::io::AsyncRead + Unpin + Send>)]
            .into_iter()
            .flatten()
        {
            let logs = self.logs.clone();
            tokio::spawn(async move {
                let mut lines = BufReader::new(pipe).lines();
                while let Ok(Some(line)) = lines.next_line().await {
                    Engine::push_log(&logs, line);
                }
            });
        }

        *self.proc.lock().await = Some(Running {
            child,
            #[cfg(windows)]
            _job: job,
        });
        let base = format!("http://127.0.0.1:{port}");
        *self.endpoint.write() = Some((base.clone(), api_key.clone()));

        // Wait for /health (503 while loading, 200 when ready).
        let t0 = Instant::now();
        loop {
            if let Some(r) = self.proc.lock().await.as_mut() {
                if let Ok(Some(code)) = r.child.try_wait() {
                    let tail = self.logs().into_iter().rev().take(6).collect::<Vec<_>>().into_iter().rev().collect::<Vec<_>>().join("\n");
                    self.set_status(|s| {
                        s.state = "error".into();
                        s.message = format!("llama-server exited ({code})\n{tail}");
                    });
                    return Err(AppError::msg(format!("llama-server exited during startup ({code})")));
                }
            }
            if let Ok(resp) = self.http.get(format!("{base}/health")).send().await {
                if resp.status().is_success() {
                    break;
                }
            }
            if t0.elapsed() > Duration::from_secs(300) {
                self.stop().await;
                return Err(AppError::msg("llama-server did not become ready within 5 minutes"));
            }
            tokio::time::sleep(Duration::from_millis(400)).await;
        }

        let build = self.props_build(&base, &api_key).await;
        self.set_status(|s| {
            s.state = "ready".into();
            s.message = format!("Ready in {:.1}s", t0.elapsed().as_secs_f32());
            s.build = build;
        });
        Ok(())
    }

    async fn props_build(&self, base: &str, key: &str) -> Option<String> {
        let v: serde_json::Value =
            self.http.get(format!("{base}/props")).bearer_auth(key).send().await.ok()?.json().await.ok()?;
        v.get("build_info").and_then(|b| b.as_str()).map(String::from)
    }

    pub fn engine_label(&self) -> String {
        let s = self.status.read();
        let model = s
            .model
            .as_deref()
            .and_then(|m| Path::new(m).file_name())
            .map(|f| f.to_string_lossy().into_owned())
            .unwrap_or_default();
        format!("llama.cpp {}, {}", s.build.clone().unwrap_or_default(), model)
    }

    /// Token ids for `text` (no BOS), as the engine tokenises it.
    pub async fn tokenize(&self, text: &str) -> Result<Vec<u32>> {
        let (base, key) = self.endpoint.read().clone().ok_or_else(|| AppError::msg("Engine is not running"))?;
        let v: serde_json::Value = self
            .http
            .post(format!("{base}/tokenize"))
            .bearer_auth(&key)
            .json(&json!({ "content": text, "add_special": false, "parse_special": true }))
            .send()
            .await?
            .error_for_status()?
            .json()
            .await?;
        Ok(v["tokens"].as_array().map(|a| a.iter().filter_map(|t| t.as_u64().map(|x| x as u32)).collect()).unwrap_or_default())
    }

    /// Streams one completion. `on_token` receives (tokens so far, text delta).
    pub async fn complete(
        &self,
        prompt: &str,
        params: &GenParams,
        seed: u32,
        mut on_token: impl FnMut(u32, &str),
    ) -> Result<Completion> {
        let (base, key) = self.endpoint.read().clone().ok_or_else(|| AppError::msg("Engine is not running"))?;
        let body = json!({
            "prompt": prompt,
            "n_predict": params.max_tokens,
            "temperature": params.temperature,
            "top_k": params.top_k,
            "top_p": params.top_p,
            "min_p": 0.0,
            "repeat_penalty": 1.0,
            // HF applies temperature before top-k/top-p; match that order.
            "samplers": ["temperature", "top_k", "top_p"],
            "seed": seed,
            "stop": ["<turn|>"],
            "stream": true,
            "cache_prompt": true,
        });
        let resp = self.http.post(format!("{base}/completion")).bearer_auth(&key).json(&body).send().await?;
        if !resp.status().is_success() {
            let code = resp.status();
            let text = resp.text().await.unwrap_or_default();
            return Err(AppError::msg(format!("llama-server {code}: {text}")));
        }

        let mut stream = resp.bytes_stream();
        let mut buf = Vec::<u8>::new();
        let mut text = String::new();
        let mut n = 0u32;
        let mut done: Option<Completion> = None;
        while let Some(chunk) = stream.next().await {
            buf.extend_from_slice(&chunk?);
            while let Some(pos) = buf.iter().position(|&b| b == b'\n') {
                let line: Vec<u8> = buf.drain(..=pos).collect();
                let line = String::from_utf8_lossy(&line);
                let Some(data) = line.trim().strip_prefix("data:") else { continue };
                let ev: StreamEvent = match serde_json::from_str(data.trim()) {
                    Ok(v) => v,
                    Err(_) => continue,
                };
                if let Some(err) = ev.error {
                    return Err(AppError::msg(format!("llama-server: {err}")));
                }
                if !ev.content.is_empty() {
                    text.push_str(&ev.content);
                    n += 1;
                    on_token(n, &ev.content);
                }
                if ev.stop {
                    done = Some(Completion {
                        text: std::mem::take(&mut text),
                        n_tokens: ev.tokens_predicted.unwrap_or(n),
                        stop_type: ev.stop_type.unwrap_or_default(),
                    });
                }
            }
        }
        done.ok_or_else(|| AppError::msg("Generation stream ended unexpectedly"))
    }
}

#[derive(Deserialize)]
struct StreamEvent {
    #[serde(default)]
    content: String,
    #[serde(default)]
    stop: bool,
    stop_type: Option<String>,
    tokens_predicted: Option<u32>,
    error: Option<serde_json::Value>,
}

fn free_port() -> Result<u16> {
    let l = std::net::TcpListener::bind("127.0.0.1:0")?;
    Ok(l.local_addr()?.port())
}

#[cfg(windows)]
fn assign_kill_on_close_job(child: &Child) -> Option<win32job::Job> {
    let handle = child.raw_handle()? as isize;
    let job = win32job::Job::create().ok()?;
    let mut info = job.query_extended_limit_info().ok()?;
    info.limit_kill_on_job_close();
    job.set_extended_limit_info(&info).ok()?;
    job.assign_process(handle).ok()?;
    Some(job)
}

/// (used MiB, total MiB, name) of the first NVIDIA GPU, via nvidia-smi.
pub fn gpu_memory() -> Option<(u64, u64, String)> {
    let mut cmd = std::process::Command::new("nvidia-smi");
    cmd.args(["--query-gpu=memory.used,memory.total,name", "--format=csv,noheader,nounits"]);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(0x0800_0000);
    }
    let out = cmd.output().ok()?;
    let line = String::from_utf8_lossy(&out.stdout).lines().next()?.to_string();
    let mut parts = line.split(',').map(|s| s.trim());
    let used = parts.next()?.parse().ok()?;
    let total = parts.next()?.parse().ok()?;
    let name = parts.next()?.to_string();
    Some((used, total, name))
}
