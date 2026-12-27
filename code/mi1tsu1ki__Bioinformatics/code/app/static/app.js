const PALETTE = [
  "#0f62b5", "#e05a2b", "#138a59", "#7c3aed", "#d97706",
  "#0284c7", "#db2777", "#65a30d", "#9333ea", "#dc2626",
  "#0d9488", "#4f46e5", "#ea580c", "#be123c", "#475569", "#ca8a04"
];

let lastAtlasData = null;
window._datasetMeta = {};

function escapeHtml(val) {
  return String(val ?? "")
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}

const TIER_LABELS = {
  base: "Base（1024 基因 · 6L · 6.83M 主力）",
  light: "Light（512 基因 · 4L · 1.22M 轻量）",
  large: "Large（2048 基因 · 8L · 20.07M 旗舰）",
};

const DATASET_SUPPORTED_TIERS = {
  hpancreas: ["base", "light", "large"],
  myeloid: ["base"],
  ms: ["base"],
};

function syncAtlasTierOptions() {
  const ds = document.getElementById("atlasDataset").value;
  const sel = document.getElementById("atlasTier");
  const prev = sel.value;
  const meta = window._datasetMeta[ds];
  const avail = meta && Array.isArray(meta.available_tiers) ? meta.available_tiers : null;
  const supportedList = DATASET_SUPPORTED_TIERS[ds] || ["base"];
  let html = `<option value="">自动匹配推荐档位</option>`;
  for (const t of ["base", "light", "large"]) {
    const supported = supportedList.includes(t);
    const ok = supported && (!avail || avail.includes(t));
    const suffix = ok ? "" : (!supported ? "（当前图谱未提供）" : "（本地未下载权重）");
    html += `<option value="${t}"${ok ? "" : " disabled"}>${TIER_LABELS[t]}${suffix}</option>`;
  }
  sel.innerHTML = html;
  if (prev && supportedList.includes(prev) && (!avail || avail.includes(prev))) {
    sel.value = prev;
  } else {
    sel.value = "";
  }
}

function clearUploadedFile() {
  const input = document.getElementById("h5adFile");
  const hint = document.getElementById("selectedFileHint");
  const clearBtn = document.getElementById("btnClearH5ad");
  if (input) input.value = "";
  if (hint) hint.textContent = "默认使用内置真实跨平台测试切片";
  if (clearBtn) clearBtn.style.display = "none";
}

document.getElementById("atlasDataset").addEventListener("change", () => {
  syncAtlasTierOptions();
  clearUploadedFile();
});

// --- Tab navigation ---
document.querySelectorAll(".tab-btn").forEach((btn) => {
  btn.addEventListener("click", () => {
    document.querySelectorAll(".tab-btn").forEach((b) => b.classList.remove("active"));
    document.querySelectorAll(".tab-panel").forEach((p) => p.classList.remove("active"));
    btn.classList.add("active");
    document.getElementById(`tab-${btn.dataset.tab}`).classList.add("active");
  });
});

// --- Hardware & System Status ---
async function loadStatus() {
  const gpuPill = document.getElementById("gpu-pill");
  const ollamaPill = document.getElementById("ollama-pill");
  const banner = document.getElementById("hwBanner");
  try {
    const ctrl = new AbortController();
    const timer = setTimeout(() => ctrl.abort(), 8000);
    const resp = await fetch("/api/status", { signal: ctrl.signal, cache: "no-store" });
    clearTimeout(timer);
    if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
    const st = await resp.json();
    const hw = st.hardware;

    const vramText = hw.vram_gb ? ` (${hw.vram_gb.toFixed(1)} GB)` : "";
    gpuPill.textContent = `${hw.device.toUpperCase()}: ${hw.device_name}${vramText}`;
    gpuPill.className = hw.device === "cpu" ? "pill pill-muted" : "pill pill-ok";

    const koLlmText = document.getElementById("koUseLlmText");
    if (st.ollama_available && st.ollama_models.length > 0) {
      ollamaPill.textContent = `本地 Ollama: ${st.ollama_models.slice(0, 2).join(" / ")}`;
      ollamaPill.className = "pill pill-ok";
      if (koLlmText) koLlmText.textContent = "协同本地 Ollama 32B 通路机理解读";
    } else {
      ollamaPill.textContent = "离线权威 Marker 知识库就绪";
      ollamaPill.className = "pill pill-muted";
      if (koLlmText) koLlmText.textContent = "协同通路机理解读（未检测到 Ollama，将自动启用离线知识库）";
    }

    window._datasetMeta = {};
    if (Array.isArray(st.datasets)) {
      st.datasets.forEach((d) => { window._datasetMeta[d.key] = d; });
    }

    if (!st.checkpoints || st.checkpoints.length === 0) {
      banner.className = "hardware-banner warn-banner";
      banner.innerHTML = `未检测到可用模型权重（<code>checkpoints/scbridge_*.pt</code>）。请先运行 <code>python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0</code> 下载 Release 权重；Tab 4 离线知识库与 Tab 5 实验看板仍可正常浏览。`;
    } else {
      banner.className = "hardware-banner";
      banner.textContent = `硬件自适应：${hw.device_name}（${hw.device.toUpperCase()}，RAM ${hw.system_ram_gb} GB${hw.vram_gb ? `，VRAM ${hw.vram_gb} GB` : ""}），默认推荐 ${hw.recommended_tier.toUpperCase()} 档位。`;
    }
    document.getElementById("metaBackend").textContent = hw.device.toUpperCase();
    document.getElementById("metaTier").textContent = hw.recommended_tier.toUpperCase();
    document.getElementById("metaCkpts").textContent = `${st.checkpoints.length} 份`;
    document.getElementById("metaRam").textContent = `${hw.system_ram_gb} GB`;

    syncAtlasTierOptions();
    syncAttrPresets(document.getElementById("attrDataset").value);
    syncKoPresets(document.getElementById("koDataset").value);

    const sel = document.getElementById("gptModel");
    let opts = `<option value="offline_kb">离线权威 Marker 知识库（&lt;0.01s · 零幻觉 · 推荐）</option>`;
    if (st.ollama_models && st.ollama_models.length > 0) {
      opts += st.ollama_models.map((m) => {
        const hint = m.toLowerCase().includes("r1") ? "长思维链 · 约 2–4 分钟" : "本地 32B · 约 30–60s";
        const safeM = escapeHtml(m);
        return `<option value="${safeM}">Ollama: ${safeM}（${hint}）</option>`;
      }).join("");
    }
    sel.innerHTML = opts;
  } catch (err) {
    const msg = err.name === "AbortError" ? "请求超时（请检查后端窗口）" : err.message;
    gpuPill.textContent = "硬件状态获取失败";
    banner.textContent = "状态检测失败: " + msg;
  }
}

// --- Canvas Scatter Renderer (Zero External CDN Dependency) ---
function renderScatter(canvasId, xs, ys, labels, isContinuous = false) {
  const canvas = document.getElementById(canvasId);
  const ctx = canvas.getContext("2d");
  const w = canvas.width;
  const h = canvas.height;
  ctx.clearRect(0, 0, w, h);

  if (!xs || xs.length === 0) return {};

  const pad = 28;
  let minX = Math.min(...xs), maxX = Math.max(...xs);
  let minY = Math.min(...ys), maxY = Math.max(...ys);
  if (maxX - minX < 1e-6) maxX = minX + 1;
  if (maxY - minY < 1e-6) maxY = minY + 1;

  // Subtle grid lines
  ctx.strokeStyle = "#eaf0f6";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const gx = pad + ((w - 2 * pad) * i) / 4;
    const gy = pad + ((h - 2 * pad) * i) / 4;
    ctx.beginPath(); ctx.moveTo(gx, pad); ctx.lineTo(gx, h - pad); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(pad, gy); ctx.lineTo(w - pad, gy); ctx.stroke();
  }

  const colorMap = {};
  let minV = 0, maxV = 1;
  if (isContinuous) {
    minV = Math.min(...labels);
    maxV = Math.max(...labels);
    if (maxV - minV < 1e-6) maxV = minV + 1;
  } else {
    const uniq = [...new Set(labels)].sort();
    uniq.forEach((u, idx) => { colorMap[u] = PALETTE[idx % PALETTE.length]; });
  }

  for (let i = 0; i < xs.length; i++) {
    const px = pad + ((xs[i] - minX) / (maxX - minX)) * (w - 2 * pad);
    const py = h - pad - ((ys[i] - minY) / (maxY - minY)) * (h - 2 * pad);
    if (isContinuous) {
      const t = (labels[i] - minV) / (maxV - minV);
      const r = Math.round(15 + 215 * t);
      const g = Math.round(115 - 75 * t);
      const b = Math.round(185 - 145 * t);
      ctx.fillStyle = `rgba(${r},${g},${b},0.84)`;
    } else {
      ctx.fillStyle = colorMap[labels[i]] || "#0f62b5";
    }
    ctx.beginPath();
    ctx.arc(px, py, 2.8, 0, Math.PI * 2);
    ctx.fill();
  }
  return colorMap;
}

function redrawAtlas() {
  if (!lastAtlasData) return;
  const pts = lastAtlasData.points;
  const mode = document.querySelector('input[name="colorBy"]:checked').value;
  const isCont = mode === "novelty";
  const labels = pts[mode];

  renderScatter("canvasRaw", pts.raw_x, pts.raw_y, labels, isCont);
  const colorMap = renderScatter("canvasUmap", pts.umap_x, pts.umap_y, labels, isCont);

  const leg = document.getElementById("atlasLegend");
  if (isCont) {
    leg.innerHTML = `<span class="legend-item">颜色越偏红表示与已知类别原型余弦距离越远（1 - max cos 越高，潜在未知新亚群）</span>`;
  } else {
    const counts = {};
    labels.forEach((l) => { counts[l] = (counts[l] || 0) + 1; });
    const entries = Object.entries(counts).sort((a, b) => b[1] - a[1]);
    leg.innerHTML = entries.map(([name, cnt]) => `
      <span class="legend-item">
        <span class="legend-swatch" style="background:${colorMap[name]}"></span>
        <b>${escapeHtml(name)}</b> (${cnt}, ${((100 * cnt) / labels.length).toFixed(1)}%)
      </span>
    `).join("");
  }
}

document.querySelectorAll('input[name="colorBy"]').forEach((r) => r.addEventListener("change", redrawAtlas));

document.getElementById("h5adFile").addEventListener("change", (e) => {
  const f = e.target.files[0];
  document.getElementById("selectedFileHint").textContent = f ? `已选自定义文件：${f.name}` : "默认使用内置真实跨平台测试切片";
  const clearBtn = document.getElementById("btnClearH5ad");
  if (clearBtn) clearBtn.style.display = f ? "block" : "none";
});

document.getElementById("btnClearH5ad").addEventListener("click", clearUploadedFile);

document.getElementById("btnRunAtlas").addEventListener("click", async () => {
  const btn = document.getElementById("btnRunAtlas");
  const leg = document.getElementById("atlasLegend");
  btn.disabled = true;
  btn.textContent = "推理中 (首次约 10–20s)...";
  leg.textContent = "正在加载 scBridge-FM 权重并计算跨平台 UMAP 投影，首次运行需编译加速核，请稍候...";
  try {
    const fd = new FormData();
    fd.append("dataset", document.getElementById("atlasDataset").value);
    fd.append("tier", document.getElementById("atlasTier").value);
    const f = document.getElementById("h5adFile").files[0];
    if (f) fd.append("file", f);

    const resp = await fetch("/api/annotate", { method: "POST", body: fd });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.detail || "推理失败");
    lastAtlasData = data;
    document.getElementById("kpiCells").textContent = data.n_cells;
    document.getElementById("kpiOverlap").textContent = `${(data.gene_overlap_ratio * 100).toFixed(1)}%`;
    const ovSub = document.getElementById("kpiOverlapSub");
    if (ovSub) {
      const tierTag = data.loaded_tier ? ` · ${data.loaded_tier.toUpperCase()} 档` : "";
      const fbNote = data.tier_fallback ? "（已自动回退）" : "";
      ovSub.textContent = `对齐 ${data.matched_genes}/${data.n_vocab_genes} 基因${tierTag}${fbNote}`;
    }
    document.getElementById("kpiConf").textContent = `${(data.mean_confidence * 100).toFixed(1)}%`;
    document.getElementById("kpiNov").textContent = data.mean_novelty.toFixed(4);
    redrawAtlas();
  } catch (err) {
    if (lastAtlasData) {
      redrawAtlas();
    } else {
      leg.textContent = "请点击左侧「运行跨平台自动注释与 UMAP 对齐」加载图谱数据。";
    }
    alert("注释运行失败: " + err.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "运行跨平台自动注释与 UMAP 对齐";
  }
});

// --- Dataset-specific Cell Types & Knockout Presets ---
const DATASET_PRESETS = {
  hpancreas: {
    label: "人胰岛亚群",
    defaultCt: "beta",
    allClasses: [
      "beta", "alpha", "delta", "acinar", "ductal", "PP", "PSC",
      "endothelial", "macrophage", "mast", "schwann", "epsilon", "t_cell"
    ],
    attrPills: [
      ["beta", "beta (胰岛β)"],
      ["alpha", "alpha (胰岛α)"],
      ["delta", "delta (胰岛δ)"],
      ["acinar", "acinar (腺泡)"],
      ["ductal", "ductal (导管)"],
      ["PP", "PP (胰多肽)"],
      ["PSC", "PSC (星状细胞)"],
      ["endothelial", "endothelial (内皮)"],
    ],
    koDefault: { ct: "beta", genes: "IAPP, HADH" },
    koPresets: [
      ["beta", "IAPP, HADH", "β细胞双敲 IAPP+HADH"],
      ["alpha", "GCG, TM4SF4", "α细胞双敲 GCG+TM4SF4"],
      ["acinar", "REG1A, PRSS1", "腺泡双敲 REG1A+PRSS1"],
      ["ductal", "KRT19, SPP1", "导管双敲 KRT19+SPP1"],
      ["PSC", "COL1A1, COL1A2", "星状双敲 COL1A1+COL1A2"],
    ],
  },
  myeloid: {
    label: "泛癌髓系亚群",
    defaultCt: "Macro_C1QC",
    allClasses: [
      "Macro_C1QC", "Mono_CD14", "Mono_CD16", "Macro_NLRP3", "Macro_SPP1",
      "Macro_LYVE1", "cDC2_CD1C", "Macro_FN1", "Macro_GPNMB", "Macro_IL1B",
      "Macro_INHBA", "Macro_ISG15", "cDC1_CLEC9A", "cDC2_CD1A", "cDC2_CXCL9",
      "cDC2_CXCR4hi", "cDC2_FCN1", "cDC2_IL1B", "cDC2_ISG15", "cDC3_LAMP3", "pDC_LILRA4"
    ],
    attrPills: [
      ["Macro_C1QC", "Macro_C1QC (补体巨噬)"],
      ["Mono_CD14", "Mono_CD14 (经典单核)"],
      ["Mono_CD16", "Mono_CD16 (非经典单核)"],
      ["Macro_NLRP3", "Macro_NLRP3 (炎症巨噬)"],
      ["Macro_LYVE1", "Macro_LYVE1 (驻留巨噬)"],
      ["cDC2_CD1C", "cDC2_CD1C (树突状细胞)"],
    ],
    koDefault: { ct: "Macro_C1QC", genes: "C1QA, C1QB" },
    koPresets: [
      ["Macro_C1QC", "C1QA, C1QB", "Macro_C1QC 双敲 C1QA+C1QB"],
      ["Mono_CD14", "S100A8, S100A9", "Mono_CD14 双敲 S100A8+S100A9"],
      ["Mono_CD16", "FCGR3A, LST1", "Mono_CD16 双敲 FCGR3A+LST1"],
      ["Macro_NLRP3", "IL1B, NLRP3", "Macro_NLRP3 双敲 IL1B+NLRP3"],
      ["cDC2_CD1C", "CD1C, FCER1A", "cDC2_CD1C 双敲 CD1C+FCER1A"],
    ],
  },
  ms: {
    label: "中枢神经亚群",
    defaultCt: "oligodendrocyte A",
    allClasses: [
      "oligodendrocyte A", "oligodendrocyte C", "astrocyte",
      "oligodendrocyte precursor cell", "microglial cell",
      "VIP-expressing interneuron", "PVALB-expressing interneuron",
      "SST-expressing interneuron", "SV2C-expressing interneuron",
      "cortical layer 2-3 excitatory neuron A", "cortical layer 2-3 excitatory neuron B",
      "cortical layer 4 excitatory neuron", "cortical layer 5-6 excitatory neuron",
      "endothelial cell", "mixed excitatory neuron", "mixed glial cell?",
      "phagocyte", "pyramidal neuron?"
    ],
    attrPills: [
      ["oligodendrocyte A", "oligodendrocyte A (少突胶质)"],
      ["astrocyte", "astrocyte (星形胶质)"],
      ["oligodendrocyte precursor cell", "OPC (少突前体)"],
      ["microglial cell", "microglial cell (小胶质)"],
      ["VIP-expressing interneuron", "VIP 中间神经元"],
      ["endothelial cell", "endothelial cell (脑血管内皮)"],
    ],
    koDefault: { ct: "oligodendrocyte A", genes: "MBP, PLP1" },
    koPresets: [
      ["oligodendrocyte A", "MBP, PLP1", "少突胶质双敲 MBP+PLP1"],
      ["astrocyte", "AQP4, GFAP", "星形胶质双敲 AQP4+GFAP"],
      ["oligodendrocyte precursor cell", "PDGFRA, VCAN", "OPC 双敲 PDGFRA+VCAN"],
      ["VIP-expressing interneuron", "VIP, GAD1", "VIP 神经元双敲 VIP+GAD1"],
    ],
  },
};

function getPresentClasses(dataset, fallbackClasses) {
  const meta = window._datasetMeta[dataset];
  const counts = meta && meta.demo_cell_type_counts ? meta.demo_cell_type_counts : null;
  if (!counts || Object.keys(counts).length === 0) {
    return { classes: fallbackClasses, counts: null };
  }
  const present = fallbackClasses.filter((ct) => (counts[ct] || 0) > 0);
  return { classes: present.length > 0 ? present : fallbackClasses, counts };
}

function populateCellTypeSelect(selectId, classes, selectedValue, countsMap = null) {
  const sel = document.getElementById(selectId);
  sel.innerHTML = classes.map((ct) => {
    const safeCt = escapeHtml(ct);
    const label = countsMap && countsMap[ct] ? `${safeCt} (${countsMap[ct]} 细胞)` : safeCt;
    return `<option value="${safeCt}">${label}</option>`;
  }).join("");
  sel.value = classes.includes(selectedValue) ? selectedValue : (classes[0] || "");
}

function syncAttrPresets(dataset) {
  const cfg = DATASET_PRESETS[dataset] || DATASET_PRESETS.hpancreas;
  const { classes, counts } = getPresentClasses(dataset, cfg.allClasses);
  populateCellTypeSelect("attrCellType", classes, cfg.defaultCt, counts);
  const availPills = cfg.attrPills.filter(([ct]) => classes.includes(ct));
  const wrap = document.getElementById("attrQuickPills");
  wrap.innerHTML = `<span>快速选择${escapeHtml(cfg.label)}：</span>` + availPills
    .map(([ct, label]) => `<button class="pill-btn" data-ct="${escapeHtml(ct)}">${escapeHtml(label)}</button>`)
    .join("");
  wrap.querySelectorAll(".pill-btn").forEach((p) => {
    p.addEventListener("click", () => {
      document.getElementById("attrCellType").value = p.dataset.ct;
      document.getElementById("btnRunAttr").click();
    });
  });
}

function syncKoPresets(dataset) {
  const cfg = DATASET_PRESETS[dataset] || DATASET_PRESETS.hpancreas;
  const { classes, counts } = getPresentClasses(dataset, cfg.allClasses);
  populateCellTypeSelect("koCellType", classes, cfg.koDefault.ct, counts);
  document.getElementById("koGenes").value = cfg.koDefault.genes;
  const availPills = cfg.koPresets.filter(([ct]) => classes.includes(ct));
  const wrap = document.getElementById("koQuickPills");
  wrap.innerHTML = `<span>${escapeHtml(cfg.label)}经典敲除预设：</span>` + availPills
    .map(([ct, genes, label]) => `<button class="pill-btn ko-preset" data-ct="${escapeHtml(ct)}" data-genes="${escapeHtml(genes)}">${escapeHtml(label)}</button>`)
    .join("");
  wrap.querySelectorAll(".ko-preset").forEach((p) => {
    p.addEventListener("click", () => {
      document.getElementById("koCellType").value = p.dataset.ct;
      document.getElementById("koGenes").value = p.dataset.genes;
      document.getElementById("btnRunKo").click();
    });
  });
}

// --- Tab 2: Marker Attribution ---
document.getElementById("attrDataset").addEventListener("change", (e) => {
  syncAttrPresets(e.target.value);
});
syncAttrPresets(document.getElementById("attrDataset").value);

document.getElementById("btnRunAttr").addEventListener("click", async () => {
  const btn = document.getElementById("btnRunAttr");
  btn.disabled = true;
  btn.textContent = "归因计算中...";
  try {
    const resp = await fetch("/api/attribute", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        dataset: document.getElementById("attrDataset").value,
        cell_type: document.getElementById("attrCellType").value.trim(),
        top_k: 15,
      }),
    });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.detail || "归因失败");

    const mv = data.marker_validation;
    const badge = document.getElementById("attrHitBadge");
    badge.className = mv.hit_count > 0 ? "badge-ok" : "badge-muted";
    const tierNote = data.loaded_tier ? ` · ${data.loaded_tier.toUpperCase()} 档` : "";
    badge.textContent = `Top-10 命中经典 Marker: ${mv.hit_count} 个 (${(mv.hit_rate * 100).toFixed(0)}%) · ${mv.hits.join(", ") || "无"}${tierNote}`;

    const maxScore = Math.max(...data.top_genes.map((g) => g.score), 1e-6);
    document.getElementById("attrBars").innerHTML = data.top_genes.map((g) => `
      <div class="bar-row">
        <div class="gene-tag">${escapeHtml(g.gene)}${g.is_canonical ? '<span class="marker-star">Marker</span>' : ""}</div>
        <div class="bar-track"><div class="bar-fill ${g.is_canonical ? "canonical" : ""}" style="width:${(100 * g.score / maxScore).toFixed(1)}%"></div></div>
        <div style="font-size:12px;color:#5a6d82;" class="mono-val">归因 ${g.score.toFixed(3)} · 表达 ${(g.pct_expressed * 100).toFixed(0)}%</div>
      </div>
    `).join("");
  } catch (err) {
    alert("归因失败: " + err.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "计算基因归因";
  }
});

// --- Tab 3: In-Silico Knockout Perturbation ---
document.getElementById("koDataset").addEventListener("change", (e) => {
  syncKoPresets(e.target.value);
});
syncKoPresets(document.getElementById("koDataset").value);

function renderPerturbVectors(vec) {
  const canvas = document.getElementById("canvasPerturb");
  const ctx = canvas.getContext("2d");
  const w = canvas.width, h = canvas.height, pad = 30;
  ctx.clearRect(0, 0, w, h);
  if (!vec || !vec.x || vec.x.length === 0) return;

  const xs = vec.x, ys = vec.y, dxs = vec.dx, dys = vec.dy;
  const endX = xs.map((v, i) => v + dxs[i] * 2.5);
  const endY = ys.map((v, i) => v + dys[i] * 2.5);
  let minX = Math.min(...xs, ...endX), maxX = Math.max(...xs, ...endX);
  let minY = Math.min(...ys, ...endY), maxY = Math.max(...ys, ...endY);
  if (maxX - minX < 1e-5) maxX = minX + 1;
  if (maxY - minY < 1e-5) maxY = minY + 1;

  ctx.strokeStyle = "#eaf0f6";
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const gx = pad + ((w - 2 * pad) * i) / 4;
    const gy = pad + ((h - 2 * pad) * i) / 4;
    ctx.beginPath(); ctx.moveTo(gx, pad); ctx.lineTo(gx, h - pad); ctx.stroke();
    ctx.beginPath(); ctx.moveTo(pad, gy); ctx.lineTo(w - pad, gy); ctx.stroke();
  }

  const mapX = (v) => pad + ((v - minX) / (maxX - minX)) * (w - 2 * pad);
  const mapY = (v) => h - pad - ((v - minY) / (maxY - minY)) * (h - 2 * pad);

  for (let i = 0; i < xs.length; i++) {
    const x1 = mapX(xs[i]), y1 = mapY(ys[i]);
    const x2 = mapX(endX[i]), y2 = mapY(endY[i]);

    ctx.strokeStyle = "rgba(15, 98, 181, 0.65)";
    ctx.lineWidth = 1.5;
    ctx.beginPath(); ctx.moveTo(x1, y1); ctx.lineTo(x2, y2); ctx.stroke();

    ctx.fillStyle = "#0f62b5";
    ctx.beginPath(); ctx.arc(x1, y1, 2.5, 0, Math.PI * 2); ctx.fill();

    ctx.fillStyle = "#d93025";
    ctx.beginPath(); ctx.arc(x2, y2, 3.0, 0, Math.PI * 2); ctx.fill();
  }
}

document.getElementById("btnRunKo").addEventListener("click", async () => {
  const btn = document.getElementById("btnRunKo");
  const useLlm = document.getElementById("koUseLlm").checked;
  btn.disabled = true;
  btn.textContent = useLlm ? "敲除与 32B 解读中 (约 30–60s)..." : "虚拟敲除推演中...";
  try {
    const genes = document.getElementById("koGenes").value.split(/[,\s]+/).filter(Boolean);
    const resp = await fetch("/api/perturb", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        dataset: document.getElementById("koDataset").value,
        cell_type: document.getElementById("koCellType").value.trim(),
        genes,
        use_llm: useLlm,
      }),
    });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.detail || "敲除失败");

    document.getElementById("koShift").textContent = data.mean_latent_shift.toFixed(4);
    document.getElementById("koProbWt").textContent = `${(data.mean_prob_wt * 100).toFixed(1)}%`;
    document.getElementById("koProbKo").textContent = `${(data.mean_prob_ko * 100).toFixed(1)}%`;
    const dp = data.mean_prob_delta * 100;
    document.getElementById("koProbDelta").textContent = `${dp > 0 ? "+" : ""}${dp.toFixed(2)}%`;

    renderPerturbVectors(data.umap_vectors);
    const koBadge = document.getElementById("koCkptBadge");
    if (koBadge && data.checkpoint_name) {
      koBadge.className = "badge-ok";
      koBadge.textContent = `${data.checkpoint_name} (${(data.loaded_tier || "").toUpperCase()})`;
    }
    const missingLine = data.missing_genes && data.missing_genes.length > 0
      ? `<div style="margin-top:6px;color:#9c5700;"><b>词表提示：</b>以下请求基因不在当前权重词表中已跳过：<code>${escapeHtml(data.missing_genes.join(", "))}</code></div>`
      : "";
    document.getElementById("koReasoning").innerHTML = `
      <b>推理来源：</b><code>${escapeHtml(data.bio_reasoning.mode)}</code> ${data.bio_reasoning.model ? `(${escapeHtml(data.bio_reasoning.model)})` : ""}<br/>
      ${escapeHtml(data.bio_reasoning.summary_zh)}${missingLine}
    `;

    const maxD = Math.max(...data.top_affected_genes.map((g) => g.abs_delta), 1e-6);
    document.getElementById("koDownstream").innerHTML = data.top_affected_genes.slice(0, 8).map((g) => `
      <div class="bar-row">
        <div class="gene-tag">${escapeHtml(g.gene)}</div>
        <div class="bar-track"><div class="bar-fill ${g.delta_expr < 0 ? "neg" : ""}" style="width:${(100 * g.abs_delta / maxD).toFixed(1)}%"></div></div>
        <div style="font-size:12px;color:#5a6d82;" class="mono-val">Δ重建 ${g.delta_expr >= 0 ? "+" : ""}${g.delta_expr.toFixed(4)}</div>
      </div>
    `).join("");
  } catch (err) {
    alert("虚拟敲除失败: " + err.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "执行虚拟敲除";
  }
});

// --- Tab 4: GPTCelltype Zero-Shot Naming (Tissue -> Presets Cascade) ---
const TISSUE_GPT_PRESETS = {
  "Human Pancreas": {
    label: "人类胰腺测试集",
    presets: [
      ["稀有胰岛 ε 细胞 DEG", "GHRL, MBOAT4, PHGR1, ACSL1, FRZB"],
      ["施万神经胶质细胞 DEG", "SOX10, S100B, NGFR, PLP1, MPZ, CRYAB"],
      ["组织肥大细胞 DEG", "TPSAB1, TPSB2, CPA3, KIT, MS4A2, HPGDS"],
      ["胰岛 δ 细胞 DEG", "SST, HHEX, RBP4, LEPR, BCHE"],
    ],
  },
  "Human Immune": {
    label: "人类免疫 / 髓系测试集",
    presets: [
      ["浆细胞样树突状细胞 pDC", "LILRA4, IL3RA, CLEC4C, IRF7, IRF8, TCF4"],
      ["C1QC+ 补体巨噬细胞", "C1QA, C1QB, C1QC, APOE, TREM2, CD68"],
      ["CD14+ 经典单核细胞", "S100A8, S100A9, S100A12, FCN1, VCAN, CD14"],
      ["CLEC9A+ 经典树突状细胞 cDC1", "CLEC9A, XCR1, CADM1, IRF8, BATF3"],
    ],
  },
  "Human Brain / CNS": {
    label: "中枢神经 CNS 测试集",
    presets: [
      ["脑部少突胶质细胞", "MBP, PLP1, MOG, MOBP, MAG, CNP"],
      ["星形胶质细胞 Astrocyte", "AQP4, GFAP, SLC1A2, SLC1A3, ALDH1L1"],
      ["中枢小胶质细胞 Microglia", "P2RY12, CX3CR1, CSF1R, TYROBP, AIF1"],
      ["少突前体细胞 OPC", "PDGFRA, CSPG4, VCAN, OLIG1, OLIG2"],
    ],
  },
  "Human Lung": {
    label: "人类肺脏测试集",
    presets: [
      ["肺泡 I 型上皮细胞 AT1", "AGER, HOPX, PDPN, CLIC5, CAV1"],
      ["肺泡 II 型上皮细胞 AT2", "SFTPC, SFTPB, SFTPA1, NAPSA, ABCA3"],
      ["气道纤毛细胞 Ciliated", "FOXJ1, CAPS, TPPP3, PIFO, DNAH5"],
      ["气道分泌细胞 Secretory", "SCGB1A1, SCGB3A1, SLPI, WFDC2, MUC5B"],
    ],
  },
  "General Human Tissue": {
    label: "通用组织测试集",
    presets: [
      ["血管内皮细胞", "PECAM1, VWF, CDH5, CLDN5, KDR"],
      ["组织成纤维细胞", "DCN, LUM, COL1A1, COL1A2, PDGFRA"],
      ["T 淋巴细胞", "CD3D, CD3E, CD3G, TRAC, IL7R"],
      ["组织巨噬细胞", "CD68, CD163, C1QA, LYZ, CSF1R"],
    ],
  },
};

function syncGptPresets(tissue) {
  const cfg = TISSUE_GPT_PRESETS[tissue] || TISSUE_GPT_PRESETS["Human Pancreas"];
  document.getElementById("gptGenes").value = cfg.presets[0][1];
  const wrap = document.getElementById("gptQuickPills");
  wrap.innerHTML = `<span>${cfg.label}：</span>` + cfg.presets
    .map(([label, genes]) => `<button class="pill-btn gpt-preset" data-genes="${genes}">${label}</button>`)
    .join("");
  wrap.querySelectorAll(".gpt-preset").forEach((p) => {
    p.addEventListener("click", () => {
      document.getElementById("gptGenes").value = p.dataset.genes;
      if (document.getElementById("gptModel").value === "offline_kb") {
        document.getElementById("btnRunGpt").click();
      }
    });
  });
}

document.getElementById("gptTissue").addEventListener("change", (e) => {
  syncGptPresets(e.target.value);
});
syncGptPresets(document.getElementById("gptTissue").value);

document.getElementById("btnRunGpt").addEventListener("click", async () => {
  const btn = document.getElementById("btnRunGpt");
  const modelVal = document.getElementById("gptModel").value || "offline_kb";
  btn.disabled = true;
  btn.textContent = modelVal === "offline_kb" ? "知识库匹配中..." : `本地 ${modelVal} 推理中 (请稍候)...`;
  try {
    const genes = document.getElementById("gptGenes").value.split(/[,\s]+/).filter(Boolean);
    const resp = await fetch("/api/gptcelltype", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({
        genes,
        tissue: document.getElementById("gptTissue").value.trim(),
        model: modelVal,
      }),
    });
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.detail || "推理失败");
    document.getElementById("gptResultBody").innerHTML = `
      <div><b>模式与引擎：</b><code>${escapeHtml(data.mode)}</code> · <code>${escapeHtml(data.model)}</code> (${escapeHtml(data.latency_sec)}s)</div>
      <div style="font-size:17px;margin:8px 0;"><b>推断细胞类型：</b>${escapeHtml(data.predicted_cell_type)} ${data.predicted_cell_type_zh ? `（${escapeHtml(data.predicted_cell_type_zh)}）` : ""} <span class="badge-ok">${escapeHtml(data.confidence)}</span></div>
      <div><b>关键支撑基因：</b><code>${escapeHtml((data.key_supporting_genes || []).join(", "))}</code></div>
      <div style="margin-top:8px;"><b>生物学机理解读：</b>${escapeHtml(data.biological_rationale)}</div>
    `;
  } catch (err) {
    alert("命名推理失败: " + err.message);
  } finally {
    btn.disabled = false;
    btn.textContent = "执行零样本基因命名";
  }
});

const FIGURE_TITLES = {
  "fig1_cross_platform_benchmarks.png": "图 1 · 三器官跨平台与跨队列基准对比",
  "fig2_ablation_and_scaling.png": "图 2 · 14 组系统消融与三档模型缩放律",
  "fig3_few_shot_and_pretrain_curves.png": "图 3 · Stage-1 重建收敛与少样本迁移曲线",
  "fig4_umap_alignment_hpancreas.png": "图 4 · Human Pancreas 校正前后 UMAP 对齐",
  "fig5_marker_attribution_and_dotplot.png": "图 5 · 标志基因归因命中率与表达点图",
  "fig6_in_silico_knockout_and_synergy.png": "图 6 · 虚拟基因敲除富集与双基因超加性协同",
  "fig7_openset_and_gptcelltype_32b.png": "图 7 · 开放集留出检测与本地 32B GPTCelltype 评测",
};

// --- Tab 5: Experiment Summary & Figures ---
async function loadBenchmarks() {
  try {
    const resp = await fetch("/api/summary", { cache: "no-store" });
    const data = await resp.json();
    const gallery = document.getElementById("figureGallery");
    gallery.innerHTML = (data.figures || []).map((fig) => {
      const label = FIGURE_TITLES[fig.name] || fig.name;
      return `
      <div class="fig-card" data-url="${escapeHtml(fig.url)}" data-title="${escapeHtml(label)}">
        <div class="fig-thumb"><img src="${escapeHtml(fig.url)}" alt="${escapeHtml(label)}" loading="lazy" /></div>
        <p><span>${escapeHtml(label)}</span><span class="fig-sub">点击放大</span></p>
      </div>`;
    }).join("") || "<p>尚未生成实验图表，请先运行实验与绘图脚本。</p>";
    gallery.querySelectorAll(".fig-card").forEach((card) => {
      card.addEventListener("click", () => window.openLightbox(card.dataset.url, card.dataset.title));
    });

    const tables = document.getElementById("benchTables");
    const s = data.summary || {};
    const fmtPct = (v) => (v !== undefined && v !== null ? `${(v * 100).toFixed(2)}%` : "--");
    const fmtNum = (v, d = 4) => (v !== undefined && v !== null ? Number(v).toFixed(d) : "--");

    // Dynamically populate Tab 5 top KPI summary cards from /api/summary JSON
    const hpBase = s.cross_platform_benchmarks?.hpancreas?.["scBridge-FM (Pan-Organ Base)"];
    const hpScratch = s.cross_platform_benchmarks?.hpancreas?.["scBridge-FM (Scratch)"];
    const hpNoRank = s.ablations_hpancreas?.["w/o Dual-Channel Rank Encoding"];
    if (hpBase && hpBase.macro_f1 !== undefined) {
      document.getElementById("benchKpiF1").textContent = fmtPct(hpBase.macro_f1);
      const parts = [];
      if (hpScratch && hpScratch.macro_f1 !== undefined) {
        const diff = (hpBase.macro_f1 - hpScratch.macro_f1) * 100;
        parts.push(`较 Scratch ${diff >= 0 ? "+" : ""}${diff.toFixed(2)}%`);
      }
      if (hpNoRank && hpNoRank.macro_f1 !== undefined) {
        parts.push(`w/o Rank 达 ${fmtPct(hpNoRank.macro_f1)}`);
      }
      if (parts.length > 0) document.getElementById("benchKpiF1Sub").textContent = parts.join(" · ");
    }

    const attrFull = s.marker_attribution?.scbridge_full?.mean_marker_hit_rate;
    const attrMlp = s.marker_attribution?.deep_mlp?.mean_marker_hit_rate;
    const attrScr = s.marker_attribution?.scbridge_scratch?.mean_marker_hit_rate;
    if (attrFull !== undefined) {
      document.getElementById("benchKpiHit").textContent = fmtPct(attrFull);
      const parts = [];
      if (attrMlp !== undefined) parts.push(`Deep MLP ${fmtPct(attrMlp)}`);
      if (attrScr !== undefined) parts.push(`Scratch ${fmtPct(attrScr)}`);
      if (parts.length > 0) document.getElementById("benchKpiHitSub").textContent = parts.join(" · ");
    }

    const koAlpha = s.in_silico_knockout?.alpha;
    if (koAlpha && koAlpha.fold_enrichment !== undefined) {
      document.getElementById("benchKpiKo").textContent = `${Number(koAlpha.fold_enrichment).toFixed(2)}×`;
      const nCtrl = Array.isArray(koAlpha.control_knockouts) ? koAlpha.control_knockouts.length : 25;
      const pStr = koAlpha.p_value !== undefined ? Number(koAlpha.p_value).toExponential(2).replace("e-0", "e-") : "--";
      document.getElementById("benchKpiKoSub").textContent = `vs ${nCtrl} 随机对照 · p = ${pStr}`;
    }

    const lgVram = s.pretraining?.pan_organ_large?.peak_vram_gb ?? s.scaling_law_hpancreas?.large_2048?.peak_vram_gb;
    if (lgVram !== undefined) {
      if (Number(lgVram) > 0) {
        document.getElementById("benchKpiVram").textContent = `${Number(lgVram).toFixed(2)} GB`;
        const hwDev = s.hardware?.device;
        const hwName = s.hardware?.device_name || "";
        if (hwDev === "cuda" && hwName) {
          const vGb = s.hardware?.vram_gb ? `${Math.round(Number(s.hardware.vram_gb))} GB ` : "";
          const shortGpu = hwName.replace(/^NVIDIA\s+GeForce\s+/i, "").replace(/\s+Laptop\s+GPU$/i, "").trim();
          document.getElementById("benchKpiVramSub").textContent = `BioGraph-ISAB · ${vGb}${shortGpu} 实测`;
        } else {
          document.getElementById("benchKpiVramSub").textContent = `BioGraph-ISAB · ${(hwDev || "CPU").toUpperCase()} 实测`;
        }
      } else {
        const hwDev = (s.hardware?.device || "CPU").toUpperCase();
        document.getElementById("benchKpiVram").textContent = `${hwDev} 统一内存`;
        document.getElementById("benchKpiVramSub").textContent = `BioGraph-ISAB · ${hwDev} 实测`;
      }
    }

    let cardsHtml = "";

    if (s.cross_platform_benchmarks) {
      const bm = s.cross_platform_benchmarks;
      const spec = [
        ["hpancreas", "Human Pancreas", [
          "PCA+kNN (Scanpy-style)",
          "Logistic Regression",
          "Linear SVM",
          "Deep MLP",
          "scBridge-FM (Scratch)",
          "scBridge-FM (Pan-Organ Base)",
        ]],
        ["myeloid", "Pan-Cancer Myeloid", [
          "Logistic Regression",
          "scBridge-FM (Scratch)",
          "scBridge-FM (Pan-Organ Base)",
        ]],
        ["ms", "Multiple Sclerosis", [
          "Logistic Regression",
          "scBridge-FM (Scratch)",
          "scBridge-FM (Pan-Organ Base)",
        ]],
      ];
      const bmRows = [];
      for (const [dsKey, dsLabel, methods] of spec) {
        const dsData = bm[dsKey];
        if (!dsData) continue;
        for (const mName of methods) {
          const m = dsData[mName];
          if (!m) continue;
          const isOurs = mName.includes("Pan-Organ Base");
          const shortMethod = mName.replace(" (Scanpy-style)", "").replace("scBridge-FM ", "scBridge ");
          bmRows.push(`
          <tr class="${isOurs ? "row-highlight" : ""}">
            <td>${escapeHtml(dsLabel)}</td>
            <td><b>${escapeHtml(shortMethod)}</b></td>
            <td>${fmtPct(m.accuracy)}</td>
            <td><b>${fmtPct(m.macro_f1)}</b></td>
            <td>${fmtPct(m.rare_recall)}</td>
            <td>${fmtNum(m.scib_composite)}</td>
          </tr>`);
        }
      }
      if (bmRows.length > 0) {
        cardsHtml += `
        <div class="card">
          <div class="card-title">三大跨平台/跨队列基准核心对比（RTX 4060 8 GB）</div>
          <table class="data-table">
            <thead><tr><th>队列</th><th>方法</th><th>Acc</th><th>Macro-F1</th><th>Rare Rec</th><th>scIB</th></tr></thead>
            <tbody>${bmRows.join("")}</tbody>
          </table>
        </div>`;
      }
    }

    if (s.ablations_hpancreas || s.scaling_law_hpancreas) {
      const ab = s.ablations_hpancreas || {};
      const sc = s.scaling_law_hpancreas || {};
      const abSpec = [
        ["w/o Dual-Channel Rank Encoding", "w/o Dual-Channel Rank (仅傅里叶)"],
        ["Full (Pan-Organ + GraphBias + Rank + CORAL + Proto)", "Full (Base 1024g · 6L · 6.83M)"],
        ["Pan-Organ Pretrain (MGM Only, w/o Contrastive)", "Pan-Organ MGM Only (去对比)"],
        ["Single-Organ Pretrain", "Single-Organ Pretrain"],
        ["Scratch (No Pretraining)", "Scratch (无预训练)"],
        ["Finetune: LoRA (r=16)", "Finetune: LoRA (r=16)"],
        ["Finetune: LoRA (r=8)", "Finetune: LoRA (r=8)"],
        ["w/o Co-Expression Graph Bias", "w/o Co-Expression Graph Bias"],
      ];
      const abRows = [];
      for (const [k, label] of abSpec) {
        const m = ab[k];
        if (!m) continue;
        const isOurs = k.startsWith("Full (");
        abRows.push(`
        <tr class="${isOurs ? "row-highlight" : ""}">
          <td><b>${escapeHtml(label)}</b></td>
          <td>${fmtPct(m.accuracy)}</td>
          <td><b>${fmtPct(m.macro_f1)}</b></td>
          <td>${fmtPct(m.rare_recall)}</td>
          <td>${fmtNum(m.scib_composite)}</td>
        </tr>`);
      }
      for (const [k, label] of [
        ["light_512", "Scaling: Light (512g / 4L / 1.22M)"],
        ["large_2048", "Scaling: Large (2048g / 8L / 20.07M)"],
      ]) {
        const m = sc[k];
        if (!m) continue;
        abRows.push(`
        <tr>
          <td><b>${escapeHtml(label)}</b></td>
          <td>${fmtPct(m.accuracy)}</td>
          <td><b>${fmtPct(m.macro_f1)}</b></td>
          <td>${fmtPct(m.rare_recall)}</td>
          <td>${fmtNum(m.scib_composite)}</td>
        </tr>`);
      }
      if (abRows.length > 0) {
        cardsHtml += `
        <div class="card">
          <div class="card-title">核心架构消融与三档模型缩放律（Human Pancreas）</div>
          <table class="data-table">
            <thead><tr><th>消融 / 缩放配置</th><th>Acc</th><th>Macro-F1</th><th>Rare Rec</th><th>scIB</th></tr></thead>
            <tbody>${abRows.join("")}</tbody>
          </table>
        </div>`;
      }
    }

    tables.innerHTML = cardsHtml;
  } catch (err) {
    console.error(err);
  }
}

function closeLightbox() {
  document.getElementById("lightbox").classList.add("hidden");
}

window.openLightbox = (url, title) => {
  document.getElementById("lightboxImg").src = url;
  document.getElementById("lightboxCaption").textContent = title;
  document.getElementById("lightbox").classList.remove("hidden");
};
document.getElementById("lightboxClose").addEventListener("click", closeLightbox);
document.getElementById("lightboxImg").addEventListener("click", closeLightbox);
document.getElementById("lightbox").addEventListener("click", (e) => {
  if (e.target.id === "lightbox") closeLightbox();
});
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape") closeLightbox();
});
document.getElementById("btnRefreshBench").addEventListener("click", loadBenchmarks);

loadStatus();
loadBenchmarks();
