//! One-click installation: GPU check → llama.cpp engine + CellGemma weights (parallel,
//! resumable, SHA-256 verified) → library import → native GGUF conversion (verified
//! byte-identical to the reference build) → engine self-test → optional cleanup.

use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};

use futures_util::{StreamExt, TryStreamExt};
use parking_lot::Mutex;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use tauri::Emitter;
use tokio::io::{AsyncReadExt, AsyncWriteExt};

use crate::cellgemma::{parse_output, preprocess, prompt};
use crate::error::{AppError, Result};
use crate::settings::GenParams;
use crate::state::Shared;
use crate::{assets, convert, store};

pub const LLAMA_BUILD: &str = "b12900";
const HF_REPO: &str = "google/cellgemma-e4b";

/// A pinned llama.cpp release asset (digests from the GitHub release).
struct Asset {
    name: &'static str,
    bytes: u64,
    sha256: &'static str,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "kebab-case")]
pub enum Flavor {
    Cuda13,
    Cuda12,
    Vulkan,
    Cpu,
}

impl Flavor {
    pub fn label(self) -> &'static str {
        match self {
            Flavor::Cuda13 => "NVIDIA CUDA 13.5",
            Flavor::Cuda12 => "NVIDIA CUDA 12.4",
            Flavor::Vulkan => "Vulkan (AMD, Intel, NVIDIA)",
            Flavor::Cpu => "CPU only",
        }
    }
    fn slug(self) -> &'static str {
        match self {
            Flavor::Cuda13 => "cuda-13.5",
            Flavor::Cuda12 => "cuda-12.4",
            Flavor::Vulkan => "vulkan",
            Flavor::Cpu => "cpu",
        }
    }
    fn assets(self) -> &'static [Asset] {
        match self {
            Flavor::Cuda13 => &[
                Asset { name: "llama-b12900-bin-win-cuda-13.5-x64.zip", bytes: 234_064_479, sha256: "e7544eb787d372e560bb21199898003cf5803ca3ec9545df6a99b7681cf3e668" },
                Asset { name: "cudart-llama-bin-win-cuda-13.5-x64.zip", bytes: 426_314_199, sha256: "c2bf4cc202bfbaaa7a0b75f5082457c3811326947bb216059b72839d844e9cba" },
            ],
            Flavor::Cuda12 => &[
                Asset { name: "llama-b12900-bin-win-cuda-12.4-x64.zip", bytes: 375_058_337, sha256: "2425c09f4dfe5883c48130494448c01d76693b0d469f2ef8fa5be209a6d89039" },
                Asset { name: "cudart-llama-bin-win-cuda-12.4-x64.zip", bytes: 391_443_627, sha256: "8c79a9b226de4b3cacfd1f83d24f962d0773be79f1e7b75c6af4ded7e32ae1d6" },
            ],
            Flavor::Vulkan => &[Asset {
                name: "llama-b12900-bin-win-vulkan-x64.zip",
                bytes: 40_135_059,
                sha256: "7434b12aca65439475cf5c91d7cc48d08c3e4ee13ca804aaab0dc21aae9e4585",
            }],
            Flavor::Cpu => &[Asset {
                name: "llama-b12900-bin-win-cpu-x64.zip",
                bytes: 25_441_198,
                sha256: "a42bf47b04636cc41a7bde6f3c8da2ce42435d8d8f5403123dc172aaf64316cc",
            }],
        }
    }
    fn bytes(self) -> u64 {
        self.assets().iter().map(|a| a.bytes).sum()
    }
}

// ───────────────────────────── system check ─────────────────────────────

#[derive(Debug, Clone, Serialize)]
pub struct GpuInfo {
    pub name: String,
    pub driver: String,
    pub vram_mb: u64,
}

#[derive(Debug, Clone, Serialize)]
pub struct SystemCheck {
    pub gpu: Option<GpuInfo>,
    pub flavor: Flavor,
    pub flavors: Vec<(Flavor, String)>,
    pub storage_dir: String,
    pub free_bytes: Option<u64>,
    pub download_bytes: u64,
    pub required_bytes: u64,
    pub warnings: Vec<String>,
    pub have_engine: bool,
    pub have_weights: bool,
    pub have_model: bool,
    pub have_library: bool,
    pub model_revision: String,
}

pub fn detect_gpu() -> Option<GpuInfo> {
    let mut cmd = std::process::Command::new("nvidia-smi");
    cmd.args(["--query-gpu=name,driver_version,memory.total", "--format=csv,noheader,nounits"]);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        cmd.creation_flags(0x0800_0000);
    }
    let out = cmd.output().ok()?;
    let line = String::from_utf8_lossy(&out.stdout).lines().next()?.to_string();
    let mut p = line.split(',').map(|s| s.trim().to_string());
    Some(GpuInfo { name: p.next()?, driver: p.next()?, vram_mb: p.next()?.parse().ok()? })
}

fn recommend(gpu: &Option<GpuInfo>) -> Flavor {
    match gpu {
        Some(g) => {
            let major: u32 = g.driver.split('.').next().and_then(|m| m.parse().ok()).unwrap_or(0);
            if major >= 580 {
                Flavor::Cuda13
            } else if major >= 551 {
                Flavor::Cuda12
            } else {
                Flavor::Vulkan
            }
        }
        None => Flavor::Vulkan,
    }
}

fn free_space(dir: &Path) -> Option<u64> {
    let mut p = Some(dir);
    while let Some(d) = p {
        if d.exists() {
            return fs4::available_space(d).ok();
        }
        p = d.parent();
    }
    None
}

pub struct Layout {
    pub root: PathBuf,
}

impl Layout {
    pub fn engine_dir(&self, f: Flavor) -> PathBuf {
        self.root.join("engine").join(format!("llama-{LLAMA_BUILD}-{}", f.slug()))
    }
    pub fn server(&self, f: Flavor) -> PathBuf {
        self.engine_dir(f).join("llama-server.exe")
    }
    pub fn hf_dir(&self) -> PathBuf {
        self.root.join("hf").join("cellgemma-e4b")
    }
    pub fn model(&self) -> PathBuf {
        self.root.join("models").join(convert::recipe().output.file)
    }
    fn downloads(&self) -> PathBuf {
        self.root.join("downloads")
    }
}

const WEIGHTS_BYTES: u64 = 15_461_140_028 + 160_000_000; // shards + support files (approx.)

pub fn system_check(state: &Shared, storage: Option<String>) -> Result<SystemCheck> {
    let s = state.settings();
    let root = storage
        .or(s.storage_dir.clone())
        .map(PathBuf::from)
        .unwrap_or_else(|| default_storage(state));
    let layout = Layout { root: root.clone() };
    let gpu = detect_gpu();
    let flavor = recommend(&gpu);
    let recipe = convert::recipe();
    let have_model = layout.model().exists()
        && std::fs::metadata(layout.model()).map(|m| m.len() == recipe.output.bytes).unwrap_or(false);
    let have_engine = layout.server(flavor).exists();
    let have_weights = layout.hf_dir().join("model-00003-of-00003.safetensors").exists();
    let have_library = assets::assets_ready(&state.db)?;

    let mut download = 0;
    if !have_engine {
        download += flavor.bytes();
    }
    if !have_model && !have_weights {
        download += WEIGHTS_BYTES;
    }
    // Peak: weights + converted model + engine zip and extracted files.
    let required = download + if have_model { 0 } else { recipe.output.bytes } + if have_engine { 0 } else { flavor.bytes() * 2 };

    let mut warnings = vec![];
    match &gpu {
        Some(g) if g.vram_mb < 11_000 => warnings.push(format!(
            "{} has {:.0} GB of memory. CellGemma needs about 9 GB plus working memory; expect slower runs or reduce parallel predictions to 1.",
            g.name,
            g.vram_mb as f64 / 1024.0
        )),
        None => warnings.push("No NVIDIA GPU was found. The Vulkan build works on AMD and Intel GPUs; CPU-only predictions take a long time.".into()),
        _ => {}
    }
    let free = free_space(&root);
    if let Some(f) = free {
        if f < required {
            warnings.push(format!(
                "This drive has {:.1} GB free but installation needs about {:.1} GB. Choose another folder.",
                f as f64 / 1e9,
                required as f64 / 1e9
            ));
        }
    }
    Ok(SystemCheck {
        gpu,
        flavor,
        flavors: [Flavor::Cuda13, Flavor::Cuda12, Flavor::Vulkan, Flavor::Cpu].iter().map(|f| (*f, f.label().to_string())).collect(),
        storage_dir: root.display().to_string(),
        free_bytes: free,
        download_bytes: download,
        required_bytes: required,
        warnings,
        have_engine,
        have_weights,
        have_model,
        have_library,
        model_revision: recipe.revision,
    })
}

pub fn default_storage(state: &Shared) -> PathBuf {
    use tauri::Manager;
    state.app.path().app_local_data_dir().unwrap_or_else(|_| state.data_dir.clone()).join("storage")
}

// ───────────────────────────── progress ─────────────────────────────

#[derive(Debug, Clone, Serialize)]
pub struct StepEvent {
    /// check | engine | weights | library | convert | verify | cleanup
    pub step: String,
    /// active | done | skipped | error
    pub state: String,
    pub message: String,
    pub done: u64,
    pub total: u64,
    pub rate: f64,
}

struct Reporter {
    app: tauri::AppHandle,
}

impl Reporter {
    fn emit(&self, step: &str, state: &str, message: impl Into<String>, done: u64, total: u64, rate: f64) {
        let _ = self.app.emit(
            "install-step",
            StepEvent { step: step.into(), state: state.into(), message: message.into(), done, total, rate },
        );
    }
}

/// Periodically reports a byte counter with a smoothed transfer rate.
fn spawn_meter(rep: Arc<Reporter>, step: &'static str, label: String, counter: Arc<AtomicU64>, total: u64) -> tokio::task::JoinHandle<()> {
    tokio::spawn(async move {
        let mut last = (Instant::now(), counter.load(Ordering::Relaxed));
        let mut rate = 0f64;
        loop {
            tokio::time::sleep(Duration::from_millis(400)).await;
            let now = (Instant::now(), counter.load(Ordering::Relaxed));
            let inst = (now.1.saturating_sub(last.1)) as f64 / now.0.duration_since(last.0).as_secs_f64().max(1e-3);
            rate = if rate == 0.0 { inst } else { rate * 0.7 + inst * 0.3 };
            last = now;
            rep.emit(step, "active", label.clone(), now.1, total, rate);
        }
    })
}

// ───────────────────────────── downloads ─────────────────────────────

/// Resumable download with optional SHA-256 verification (hashed while streaming).
async fn fetch(
    http: &reqwest::Client,
    url: &str,
    dest: &Path,
    sha256: Option<&str>,
    counter: &AtomicU64,
    cancel: &AtomicBool,
) -> Result<()> {
    if dest.exists() {
        counter.fetch_add(std::fs::metadata(dest)?.len(), Ordering::Relaxed);
        return Ok(());
    }
    if let Some(parent) = dest.parent() {
        tokio::fs::create_dir_all(parent).await?;
    }
    let part = PathBuf::from(format!("{}.part", dest.display()));
    let mut hasher = Sha256::new();
    let mut have = 0u64;
    if part.exists() {
        // Re-hash what we already have so verification still covers the whole file.
        let mut f = tokio::fs::File::open(&part).await?;
        let mut buf = vec![0u8; 1 << 20];
        loop {
            let n = f.read(&mut buf).await?;
            if n == 0 {
                break;
            }
            hasher.update(&buf[..n]);
            have += n as u64;
        }
        counter.fetch_add(have, Ordering::Relaxed);
    }
    let mut req = http.get(url);
    if have > 0 {
        req = req.header(reqwest::header::RANGE, format!("bytes={have}-"));
    }
    let resp = req.send().await?;
    let status = resp.status();
    if status == reqwest::StatusCode::RANGE_NOT_SATISFIABLE {
        // Already complete.
    } else if !status.is_success() {
        crate::bail!("Download failed ({status}) for {url}");
    } else {
        if have > 0 && status != reqwest::StatusCode::PARTIAL_CONTENT {
            counter.fetch_sub(have, Ordering::Relaxed);
            have = 0;
            hasher = Sha256::new();
        }
        let mut file = tokio::fs::OpenOptions::new()
            .create(true)
            .write(true)
            .append(have > 0)
            .truncate(have == 0)
            .open(&part)
            .await?;
        let mut stream = resp.bytes_stream();
        while let Some(chunk) = stream.next().await {
            if cancel.load(Ordering::Relaxed) {
                file.flush().await?;
                crate::bail!("Installation cancelled");
            }
            let chunk = chunk?;
            file.write_all(&chunk).await?;
            hasher.update(&chunk);
            counter.fetch_add(chunk.len() as u64, Ordering::Relaxed);
        }
        file.flush().await?;
    }
    if let Some(expected) = sha256 {
        let actual: String = hasher.finalize().iter().map(|b| format!("{b:02x}")).collect();
        if !actual.eq_ignore_ascii_case(expected) {
            let _ = tokio::fs::remove_file(&part).await;
            crate::bail!("Checksum mismatch for {} — the download was corrupted; run the installer again", dest.display());
        }
    }
    tokio::fs::rename(&part, dest).await?;
    Ok(())
}

const SEGMENTS: usize = 8;
const SEGMENT_THRESHOLD: u64 = 64 << 20;

/// Large files: several parallel byte-range requests into a pre-sized file. Segment
/// progress is saved next to the file every two seconds so an interrupted download
/// resumes; the SHA-256 is verified once the file is complete.
async fn fetch_segmented(
    http: &reqwest::Client,
    url: &str,
    dest: &Path,
    size: u64,
    sha256: Option<&str>,
    counter: &AtomicU64,
    cancel: &AtomicBool,
) -> Result<()> {
    use tokio::io::AsyncSeekExt;
    if dest.exists() {
        counter.fetch_add(std::fs::metadata(dest)?.len(), Ordering::Relaxed);
        return Ok(());
    }
    if let Some(parent) = dest.parent() {
        tokio::fs::create_dir_all(parent).await?;
    }
    let part = PathBuf::from(format!("{}.part", dest.display()));
    let state = PathBuf::from(format!("{}.parts.json", dest.display()));
    let seg_len = size.div_ceil(SEGMENTS as u64);
    let mut saved: Vec<u64> = vec![0; SEGMENTS];
    let resumable = part.exists()
        && std::fs::metadata(&part).map(|m| m.len() == size).unwrap_or(false)
        && state.exists();
    if resumable {
        if let Ok(v) = serde_json::from_slice::<Vec<u64>>(&std::fs::read(&state)?) {
            if v.len() == SEGMENTS {
                saved = v;
            }
        }
    } else {
        let f = std::fs::File::create(&part)?;
        f.set_len(size)?;
    }
    let done: Vec<AtomicU64> = saved.iter().map(|&v| AtomicU64::new(v)).collect();
    counter.fetch_add(saved.iter().sum::<u64>(), Ordering::Relaxed);

    let segment = |i: usize| {
        let (done, part) = (&done[i], &part);
        async move {
            let start = i as u64 * seg_len;
            let end = ((i as u64 + 1) * seg_len).min(size); // exclusive
            let from = start + done.load(Ordering::Relaxed);
            if from >= end {
                return Ok::<_, AppError>(());
            }
            let resp = http.get(url).header(reqwest::header::RANGE, format!("bytes={from}-{}", end - 1)).send().await?;
            if resp.status() != reqwest::StatusCode::PARTIAL_CONTENT {
                crate::bail!("range requests not supported ({})", resp.status());
            }
            let mut f = tokio::fs::OpenOptions::new().write(true).open(part).await?;
            f.seek(std::io::SeekFrom::Start(from)).await?;
            let mut stream = resp.bytes_stream();
            while let Some(chunk) = stream.next().await {
                if cancel.load(Ordering::Relaxed) {
                    crate::bail!("Installation cancelled");
                }
                let chunk = chunk?;
                f.write_all(&chunk).await?;
                done.fetch_add(chunk.len() as u64, Ordering::Relaxed);
                counter.fetch_add(chunk.len() as u64, Ordering::Relaxed);
            }
            f.flush().await?;
            Ok(())
        }
    };
    let save_state = || {
        let v: Vec<u64> = done.iter().map(|d| d.load(Ordering::Relaxed)).collect();
        let _ = std::fs::write(&state, serde_json::to_vec(&v).unwrap_or_default());
    };
    let all = futures_util::future::try_join_all((0..SEGMENTS).map(segment));
    tokio::pin!(all);
    let result = loop {
        tokio::select! {
            r = &mut all => break r,
            _ = tokio::time::sleep(Duration::from_secs(2)) => save_state(),
        }
    };
    if let Err(e) = result {
        save_state();
        if e.to_string().starts_with("range requests not supported") {
            let _ = std::fs::remove_file(&part);
            let _ = std::fs::remove_file(&state);
            counter.fetch_sub(done.iter().map(|d| d.load(Ordering::Relaxed)).sum::<u64>(), Ordering::Relaxed);
            return fetch(http, url, dest, sha256, counter, cancel).await;
        }
        return Err(e);
    }

    if let Some(expected) = sha256 {
        let p2 = part.clone();
        let actual = tokio::task::spawn_blocking(move || -> Result<String> {
            use std::io::Read;
            let mut f = std::fs::File::open(&p2)?;
            let mut h = Sha256::new();
            let mut buf = vec![0u8; 4 << 20];
            loop {
                let n = f.read(&mut buf)?;
                if n == 0 {
                    break;
                }
                h.update(&buf[..n]);
            }
            Ok(h.finalize().iter().map(|b| format!("{b:02x}")).collect())
        })
        .await
        .map_err(|e| AppError::msg(e.to_string()))??;
        if !actual.eq_ignore_ascii_case(expected) {
            let _ = std::fs::remove_file(&part);
            let _ = std::fs::remove_file(&state);
            crate::bail!("Checksum mismatch for {} — the download was corrupted; run the installer again", dest.display());
        }
    }
    tokio::fs::rename(&part, dest).await?;
    let _ = std::fs::remove_file(&state);
    Ok(())
}

/// 19881 -> "19,881"
fn group(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

#[derive(Deserialize)]
struct TreeEntry {
    #[serde(rename = "type")]
    kind: String,
    path: String,
    size: u64,
    lfs: Option<Lfs>,
}

#[derive(Deserialize)]
struct Lfs {
    oid: String,
}

async fn install_engine(http: &reqwest::Client, layout: &Layout, flavor: Flavor, rep: Arc<Reporter>, cancel: &AtomicBool) -> Result<PathBuf> {
    let server = layout.server(flavor);
    if server.exists() {
        rep.emit("engine", "skipped", format!("llama.cpp {LLAMA_BUILD} ({}) already installed", flavor.label()), 1, 1, 0.0);
        return Ok(server);
    }
    let counter = Arc::new(AtomicU64::new(0));
    let meter = spawn_meter(rep.clone(), "engine", format!("Downloading llama.cpp {LLAMA_BUILD} for {}", flavor.label()), counter.clone(), flavor.bytes());
    let result = async {
        for a in flavor.assets() {
            let url = format!("https://github.com/ggml-org/llama.cpp/releases/download/{LLAMA_BUILD}/{}", a.name);
            let dest = layout.downloads().join(a.name);
            if a.bytes > SEGMENT_THRESHOLD {
                fetch_segmented(http, &url, &dest, a.bytes, Some(a.sha256), &counter, cancel).await?;
            } else {
                fetch(http, &url, &dest, Some(a.sha256), &counter, cancel).await?;
            }
        }
        Ok::<_, AppError>(())
    }
    .await;
    meter.abort();
    result?;
    rep.emit("engine", "active", "Extracting", flavor.bytes(), flavor.bytes(), 0.0);
    let dir = layout.engine_dir(flavor);
    let zips: Vec<PathBuf> = flavor.assets().iter().map(|a| layout.downloads().join(a.name)).collect();
    let d2 = dir.clone();
    tokio::task::spawn_blocking(move || -> Result<()> {
        for z in &zips {
            let f = std::fs::File::open(z)?;
            let mut archive = zip::ZipArchive::new(f).map_err(|e| AppError::msg(format!("zip: {e}")))?;
            archive.extract(&d2).map_err(|e| AppError::msg(format!("unzip: {e}")))?;
        }
        for z in &zips {
            let _ = std::fs::remove_file(z);
        }
        Ok(())
    })
    .await
    .map_err(|e| AppError::msg(e.to_string()))??;
    if !server.exists() {
        crate::bail!("llama-server.exe was not found after extracting the engine");
    }
    rep.emit("engine", "done", format!("llama.cpp {LLAMA_BUILD} ({})", flavor.label()), 1, 1, 0.0);
    Ok(server)
}

async fn install_weights(http: &reqwest::Client, layout: &Layout, rep: Arc<Reporter>, state: &Shared) -> Result<()> {
    let recipe = convert::recipe();
    let rev = recipe.revision.clone();
    let tree: Vec<TreeEntry> = http
        .get(format!("https://huggingface.co/api/models/{HF_REPO}/tree/{rev}?recursive=true"))
        .send()
        .await?
        .error_for_status()?
        .json()
        .await?;
    let files: Vec<TreeEntry> = tree.into_iter().filter(|e| e.kind == "file" && e.path != ".gitattributes").collect();
    let total: u64 = files.iter().map(|f| f.size).sum();
    let counter = Arc::new(AtomicU64::new(0));
    let meter = spawn_meter(rep.clone(), "weights", format!("Downloading {HF_REPO}"), counter.clone(), total);
    let dir = layout.hf_dir();
    // Owned futures (no borrowed captures) so they can run on the multi-threaded runtime.
    let jobs: Vec<_> = files
        .iter()
        .map(|f| {
            let url = format!("https://huggingface.co/{HF_REPO}/resolve/{rev}/{}", f.path);
            let dest = dir.join(&f.path);
            let sha = f.lfs.as_ref().map(|l| l.oid.clone());
            let size = f.size;
            let counter = counter.clone();
            let http = http.clone();
            let st = state.clone();
            async move {
                if size > SEGMENT_THRESHOLD {
                    fetch_segmented(&http, &url, &dest, size, sha.as_deref(), &counter, &st.installer.cancel).await
                } else {
                    fetch(&http, &url, &dest, sha.as_deref(), &counter, &st.installer.cancel).await
                }
            }
        })
        .collect();
    let result = futures_util::stream::iter(jobs).buffer_unordered(4).try_collect::<Vec<()>>().await;
    meter.abort();
    result?;
    rep.emit("weights", "done", format!("{:.1} GB verified against Hugging Face checksums", total as f64 / 1e9), total, total, 0.0);
    Ok(())
}

// ───────────────────────────── pipeline ─────────────────────────────

#[derive(Debug, Clone, Deserialize)]
pub struct InstallOptions {
    pub storage_dir: String,
    pub flavor: Flavor,
    pub keep_weights: bool,
}

#[derive(Default)]
pub struct Installer {
    pub running: AtomicBool,
    pub cancel: AtomicBool,
    pub last_error: Mutex<Option<String>>,
}

pub async fn run(state: Shared, opts: InstallOptions) -> Result<()> {
    let inst = &state.installer;
    if inst.running.swap(true, Ordering::SeqCst) {
        crate::bail!("Installation is already running");
    }
    inst.cancel.store(false, Ordering::SeqCst);
    *inst.last_error.lock() = None;
    let rep = Arc::new(Reporter { app: state.app.clone() });
    let res = pipeline(&state, &opts, rep.clone()).await;
    inst.running.store(false, Ordering::SeqCst);
    if let Err(e) = &res {
        *inst.last_error.lock() = Some(e.to_string());
        let _ = state.app.emit("install-finished", serde_json::json!({ "ok": false, "error": e.to_string() }));
    } else {
        let _ = state.app.emit("install-finished", serde_json::json!({ "ok": true }));
    }
    res
}

async fn pipeline(state: &Shared, opts: &InstallOptions, rep: Arc<Reporter>) -> Result<()> {
    let layout = Layout { root: PathBuf::from(&opts.storage_dir) };
    std::fs::create_dir_all(&layout.root)?;
    let cancel = &state.installer.cancel;
    let http = reqwest::Client::builder().user_agent("cellgemma-workbench").connect_timeout(Duration::from_secs(20)).build()?;

    // Persist the location now so a restart resumes in the same place.
    {
        let mut s = state.settings();
        s.storage_dir = Some(opts.storage_dir.clone());
        s.save(&state.db)?;
        *state.settings.write() = s;
    }

    let recipe = convert::recipe();
    let have_model = layout.model().exists()
        && std::fs::metadata(layout.model()).map(|m| m.len() == recipe.output.bytes).unwrap_or(false);
    let need_weights = !have_model || !assets::assets_ready(&state.db)?;

    // 1 + 2 in parallel: engine and weights.
    rep.emit("engine", "active", "Preparing", 0, 1, 0.0);
    if need_weights {
        rep.emit("weights", "active", "Listing files", 0, 1, 0.0);
    } else {
        rep.emit("weights", "skipped", "Not needed: the converted model is already installed", 1, 1, 0.0);
    }
    let engine_fut = install_engine(&http, &layout, opts.flavor, rep.clone(), cancel);
    let weights_fut = async {
        if need_weights {
            install_weights(&http, &layout, rep.clone(), state).await
        } else {
            Ok(())
        }
    };
    let (engine, weights) = tokio::join!(engine_fut, weights_fut);
    let server = engine.inspect_err(|e| rep.emit("engine", "error", e.to_string(), 0, 1, 0.0))?;
    weights.inspect_err(|e| rep.emit("weights", "error", e.to_string(), 0, 1, 0.0))?;

    // 3. Library: decoders, control cells, knowledge graph.
    if assets::assets_ready(&state.db)? && !need_weights {
        rep.emit("library", "skipped", "Already imported", 1, 1, 0.0);
    } else {
        rep.emit("library", "active", "Importing decoders, control cells and the gene knowledge graph", 0, 1, 0.0);
        let st = state.clone();
        let dir = layout.hf_dir();
        let r = rep.clone();
        let report = tokio::task::spawn_blocking(move || {
            assets::import(&st.db, &dir, |m| r.emit("library", "active", m, 0, 1, 0.0))
        })
        .await
        .map_err(|e| AppError::msg(e.to_string()))?
        .inspect_err(|e| rep.emit("library", "error", e.to_string(), 0, 1, 0.0))?;
        state.clear_dataset_cache();
        rep.emit(
            "library",
            "done",
            format!("{} decoders, {} control cells, {} genes", report.datasets, group(report.controls), group(report.genes)),
            1,
            1,
            0.0,
        );
    }

    // 4. Convert to GGUF natively.
    if have_model {
        rep.emit("convert", "skipped", "Model already converted", 1, 1, 0.0);
    } else {
        rep.emit("convert", "active", "Converting to GGUF (Q8_0, feed-forward output in BF16)", 0, recipe.output.bytes, 0.0);
        std::fs::create_dir_all(layout.model().parent().unwrap())?;
        let hf = layout.hf_dir();
        let out = layout.model();
        let r = rep.clone();
        let st = state.clone();
        let t0 = Instant::now();
        let res = tokio::task::spawn_blocking(move || {
            convert::convert(&hf, &out, &st.installer.cancel, |d, t| {
                let rate = d as f64 / t0.elapsed().as_secs_f64().max(1e-3);
                r.emit("convert", "active", "Converting to GGUF (Q8_0, feed-forward output in BF16)", d, t, rate)
            })
        })
        .await
        .map_err(|e| AppError::msg(e.to_string()))?
        .inspect_err(|e| rep.emit("convert", "error", e.to_string(), 0, 1, 0.0))?;
        rep.emit(
            "convert",
            "done",
            format!("{:.2} GB in {:.0}s, identical to the verified reference (SHA-256 {}…)", res.bytes as f64 / 1e9, t0.elapsed().as_secs_f32(), &res.sha256[..12]),
            res.bytes,
            res.bytes,
            0.0,
        );
    }

    // 5. Point the app at the new files and self-test the engine.
    {
        let mut s = state.settings();
        s.server_path = Some(server.display().to_string());
        s.model_path = Some(layout.model().display().to_string());
        s.save(&state.db)?;
        *state.settings.write() = s;
    }
    rep.emit("verify", "active", "Loading the model onto the GPU", 0, 3, 0.0);
    let settings = state.settings();
    crate::jobs::requeue_running(state)?;
    state.engine.start(&settings).await.inspect_err(|e| rep.emit("verify", "error", e.to_string(), 0, 3, 0.0))?;
    self_test(state, &layout, rep.clone()).await.inspect_err(|e| rep.emit("verify", "error", e.to_string(), 0, 3, 0.0))?;
    state.scheduler.kick();

    // 6. Cleanup.
    if opts.keep_weights {
        rep.emit("cleanup", "skipped", "Original weights kept", 1, 1, 0.0);
    } else {
        let mut freed = 0u64;
        if let Ok(rd) = std::fs::read_dir(layout.hf_dir()) {
            for e in rd.flatten() {
                let name = e.file_name().to_string_lossy().into_owned();
                if name.starts_with("model-") && name.ends_with(".safetensors") {
                    freed += e.metadata().map(|m| m.len()).unwrap_or(0);
                    let _ = std::fs::remove_file(e.path());
                }
            }
        }
        rep.emit("cleanup", "done", format!("Freed {:.1} GB of source weights", freed as f64 / 1e9), 1, 1, 0.0);
    }
    Ok(())
}

/// Gene symbols must be single tokens, and a short greedy generation must produce
/// well-formed +GENE/-GENE output (catches tokenizer and numerical problems).
async fn self_test(state: &Shared, layout: &Layout, rep: Arc<Reporter>) -> Result<()> {
    rep.emit("verify", "active", "Checking the gene vocabulary", 1, 3, 0.0);
    let tj: serde_json::Value = serde_json::from_slice(&std::fs::read(layout.hf_dir().join("tokenizer.json"))?)?;
    let id = |g: &str| tj["model"]["vocab"][g].as_u64().map(|v| v as u32);
    let ids = state.engine.tokenize("Source: MYC TP53 GPNMB").await?;
    for g in ["MYC", "TP53", "GPNMB"] {
        let want = id(g).ok_or_else(|| AppError::msg(format!("{g} missing from tokenizer.json")))?;
        if !ids.contains(&want) {
            crate::bail!("Self-test failed: {g} is not tokenised as a single gene token");
        }
    }

    rep.emit("verify", "active", "Running a short test prediction", 2, 3, 0.0);
    let ctx = state.dataset("tahoe")?;
    let controls = store::list_controls(&state.db, "tahoe")?;
    let control = store::load_control(&state.db, controls.first().ok_or_else(|| AppError::msg("no tahoe control cells"))?.id)?;
    let baseline = preprocess::baseline(&control.expr, &ctx.mean_delta);
    let source = control.sentence.clone().unwrap_or_else(|| preprocess::sentence(&control.expr, &ctx.genes, preprocess::TOP_K));
    let mean = preprocess::sentence(&baseline, &ctx.genes, preprocess::TOP_K);
    let pert = "Drug name: Panobinostat\nDrug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\nConcentration: 0.5 uM";
    let p = prompt::wrap_turns(&prompt::build_prompt(pert, &source, &mean));
    let params = GenParams { temperature: 0.0, max_tokens: 64, ..GenParams::default() };
    let c = state.engine.complete(&p, &params, 1, |_, _| {}).await?;
    let parsed = parse_output(&c.text, &ctx.index);
    let n = parsed.up.len() + parsed.down.len();
    if n < 16 || c.text.contains("<ctrl") {
        crate::bail!("Self-test failed: the model produced {n} known genes in 64 tokens");
    }
    rep.emit("verify", "done", format!("Engine ready. Test prediction listed {n} genes in 64 tokens."), 3, 3, 0.0);
    Ok(())
}
