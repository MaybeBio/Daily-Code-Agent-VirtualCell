// Tab 1 — upload a dataset (or pick a built-in tissue) and configure preparation.
import { api } from "../api.js";
import { loadDatasets, navigate, refreshMeta, selectDataset, state } from "../state.js";
import { card, clear, el, fmt, notice, select, toast } from "../ui.js";

const STATUS = {
  uploaded: ["Yapılandırma bekliyor", "warn"],
  queued: ["Sırada", "info"],
  preparing: ["Hazırlanıyor", "info"],
  ready: ["Hazır", "good"],
  error: ["Hata", "bad"],
};
export function statusBadge(s) {
  const [t, c] = STATUS[s] || [s, ""];
  return el("span", { class: `badge ${c}` }, t);
}

export function renderData(view) {
  view.append(el("div", { class: "page-head" }, el("div", {},
    el("h2", {}, "1. Veri Yükleme"),
    el("p", {}, "Tek hücre RNA verinizi AnnData (.h5ad) biçiminde yükleyin. Yükledikten sonra hücre tipi / batch sütunlarını seçip ön hazırlığı başlatın; tüm yöntemler için gerekli adımlar otomatik yapılır."))));

  // ---------- upload
  const fileInput = el("input", { type: "file", accept: ".h5ad", hidden: true });
  const nameInput = el("input", { type: "text", placeholder: "Veri seti adı (isteğe bağlı)" });
  const bar = el("div");
  const barWrap = el("div", { class: "upload-bar", hidden: true }, bar);
  const statusLine = el("div", { class: "muted small mt" });
  const drop = el("div", { class: "dropzone", onclick: () => fileInput.click() },
    el("div", { html: '<svg width="38" height="38" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"><path d="M12 16V4"/><path d="m6 10 6-6 6 6"/><path d="M4 16v3a1 1 0 0 0 1 1h14a1 1 0 0 0 1-1v-3"/></svg>' }),
    el("div", { class: "big" }, "Dosyayı buraya sürükleyin veya tıklayıp seçin"),
    el("div", { class: "muted small" }, ".h5ad (AnnData) — ham sayım matrisi X, layers['counts'] veya raw.X içinde olabilir"));

  async function doUpload(file) {
    if (!file) return;
    if (!file.name.toLowerCase().endsWith(".h5ad")) { toast("Lütfen .h5ad dosyası seçin", true); return; }
    const fd = new FormData();
    fd.append("file", file);
    fd.append("name", nameInput.value.trim() || file.name.replace(/\.h5ad$/i, ""));
    barWrap.hidden = false;
    statusLine.textContent = `${file.name} yükleniyor (${(file.size / 1048576).toFixed(1)} MB)…`;
    try {
      const meta = await api.upload("/api/datasets/upload", fd, (p) => {
        bar.style.width = `${Math.round(p * 100)}%`;
        if (p >= 1) statusLine.textContent = "Dosya inceleniyor (hücre/gen sayısı, meta veri sütunları, sayım matrisi)…";
      });
      toast("Dosya yüklendi");
      statusLine.textContent = "";
      barWrap.hidden = true;
      await loadDatasets();
      await selectDataset(meta.id);
      navigate("data");
    } catch (e) {
      statusLine.textContent = "";
      barWrap.hidden = true;
      toast(e.message, true);
    }
  }
  fileInput.addEventListener("change", () => doUpload(fileInput.files[0]));
  drop.addEventListener("dragover", (e) => { e.preventDefault(); drop.classList.add("over"); });
  drop.addEventListener("dragleave", () => drop.classList.remove("over"));
  drop.addEventListener("drop", (e) => { e.preventDefault(); drop.classList.remove("over"); doUpload(e.dataTransfer.files[0]); });

  const uploadCard = card("Yeni veri yükle", null, el("label", { class: "field mb" }, "Ad", nameInput), drop, fileInput, barWrap, statusLine);

  // ---------- built-in datasets
  const builtinGrid = el("div", { class: "grid cols-3" });
  for (const [key, b] of Object.entries(state.system?.builtin || {})) {
    builtinGrid.append(el("div", { class: "ds-card" },
      el("div", { class: "title" }, b.name),
      el("div", { class: "desc" }, b.description),
      el("button", {
        class: "btn small" + (b.registered ? "" : " primary"), disabled: !b.available,
        onclick: async () => {
          try {
            const meta = await api.addBuiltin(key);
            await loadDatasets();
            await selectDataset(meta.id);
            navigate(meta.status === "ready" ? "prep" : "data");
          } catch (e) { toast(e.message, true); }
        },
      }, !b.available ? "Dosya bulunamadı" : b.registered ? "Aç" : "Ekle")));
  }
  const builtinCard = card("Projedeki hazır veri setleri", "Raporda kullanılan üç doku. Projede hesaplanmış foundation model embedding'leri otomatik bağlanır.", builtinGrid);

  view.append(el("div", { class: "grid cols-2" }, uploadCard, builtinCard));
  view.append(el("div", { style: { height: "18px" } }));

  // ---------- configure selected dataset
  const m = state.meta;
  if (m && m.inspect) view.append(configCard(m));

  // ---------- dataset list
  view.append(datasetList());
}

function datasetList() {
  const body = el("div");
  const rows = state.datasets;
  if (!rows.length) {
    body.append(el("div", { class: "empty" }, "Henüz veri seti yok."));
  } else {
    const tbody = el("tbody");
    for (const d of rows) {
      const s = d.prep?.summary || {};
      const active = d.id === state.dsId;
      tbody.append(el("tr", {},
        el("td", {}, active ? el("b", {}, d.name) : d.name, d.source === "builtin" ? el("span", { class: "badge", style: { marginLeft: "6px" } }, "örnek") : null),
        el("td", {}, statusBadge(d.status)),
        el("td", { class: "num" }, fmt.int(s.n_cells ?? d.inspect?.n_obs)),
        el("td", { class: "num" }, fmt.int(s.n_genes ?? d.inspect?.n_vars)),
        el("td", { class: "num" }, s.n_classes ?? "–"),
        el("td", { class: "num" }, d.n_representations),
        el("td", { class: "num" }, d.n_results),
        el("td", {}, fmt.date(d.created)),
        el("td", {}, el("div", { class: "btn-row" },
          el("button", { class: "btn small", disabled: active, onclick: async () => { await selectDataset(d.id); navigate(d.status === "ready" ? "prep" : "data"); } }, active ? "Seçili" : "Seç"),
          el("button", {
            class: "btn small danger", onclick: async () => {
              if (!confirm(`"${d.name}" ve tüm sonuçları silinsin mi?`)) return;
              try {
                await api.deleteDataset(d.id);
                if (state.dsId === d.id) await selectDataset(null);
                await loadDatasets();
                navigate("data");
              } catch (e) { toast(e.message, true); }
            },
          }, "Sil")))));
    }
    body.append(el("div", { class: "table-wrap" }, el("table", { class: "data" },
      el("thead", {}, el("tr", {}, ["Ad", "Durum", "Hücre", "Gen", "Sınıf", "Temsil", "Sonuç", "Oluşturma", ""].map((h, i) => el("th", { class: i >= 2 && i <= 6 ? "num" : "" }, h)))),
      tbody)));
  }
  return card("Veri setlerim", null, body);
}

function configCard(m) {
  const ins = m.inspect;
  const sug = ins.suggested || {};
  const prev = m.config || {};
  const cols = ins.obs_columns || [];
  const colOpts = (maxU) => [{ value: "", label: "— seçilmedi —" }].concat(
    cols.filter((c) => c.n_unique > 1 && c.n_unique <= maxU).map((c) => ({ value: c.name, label: `${c.name}  (${c.n_unique} değer)` })));

  const cfg = {
    label_key: prev.label_key ?? sug.label_key ?? "",
    batch_key: prev.batch_key ?? sug.batch_key ?? "",
    condition_key: prev.condition_key ?? sug.condition_key ?? "",
    count_source: prev.count_source ?? "auto",
    max_cells: prev.max_cells ?? 2000,
    min_cells_per_class: prev.min_cells_per_class ?? (m.source === "builtin" ? 0 : 10),
    n_hvgs: prev.n_hvgs ?? 2000,
    ae_dim: prev.ae_dim ?? 64,
    ae_epochs: prev.ae_epochs ?? 60,
    seed: prev.seed ?? 42,
    run_harmony: prev.run_harmony ?? true,
    run_models: prev.run_models ?? Object.keys(state.system?.models || {}),
  };

  const preview = el("div", { class: "small muted" });
  const showPreview = () => {
    const c = cols.find((x) => x.name === cfg.label_key);
    clear(preview);
    if (c) preview.append(el("div", {}, el("b", {}, "Hücre tipleri: "), c.top_values.map((t) => `${t.value} (${t.count})`).join(", "), c.n_unique > 12 ? " …" : ""));
    const b = cols.find((x) => x.name === cfg.batch_key);
    if (b) preview.append(el("div", {}, el("b", {}, "Batch/donör: "), b.top_values.map((t) => `${t.value} (${t.count})`).join(", "), b.n_unique > 12 ? " …" : ""));
    const k = cols.find((x) => x.name === cfg.condition_key);
    if (k) preview.append(el("div", {}, el("b", {}, "Koşul: "), k.top_values.map((t) => `${t.value} (${t.count})`).join(", ")));
  };

  const num = (key, attrs = {}) => {
    const i = el("input", { type: "number", value: cfg[key], ...attrs });
    i.addEventListener("input", () => { cfg[key] = Number(i.value); });
    return i;
  };

  const countOpts = [{ value: "auto", label: "Otomatik (ham tam sayı sayımı bul)" }].concat(
    (ins.count_sources || []).map((s) => ({ value: s.key, label: `${s.label} — ${s.integer && s.nonneg ? "ham sayım ✓" : "normalize edilmiş olabilir"}` })));

  const models = state.system?.models || {};
  const modelChecks = el("div", { class: "row" });
  for (const [key, mm] of Object.entries(models)) {
    const input = el("input", { type: "checkbox" });
    input.checked = cfg.run_models.includes(key);
    input.addEventListener("change", () => {
      cfg.run_models = input.checked ? [...new Set([...cfg.run_models, key])] : cfg.run_models.filter((k) => k !== key);
    });
    modelChecks.append(el("label", { class: "check", title: mm.runnable ? "Bu bilgisayarda çalıştırılabilir" : mm.reasons.join("\n") }, input, mm.display,
      el("span", { class: `badge ${mm.runnable ? "good" : "warn"}` }, mm.runnable ? "çalıştırılabilir" : "dosya/GPU yok")));
  }
  const harmonyInput = el("input", { type: "checkbox" });
  harmonyInput.checked = cfg.run_harmony;
  harmonyInput.addEventListener("change", () => { cfg.run_harmony = harmonyInput.checked; });

  const startBtn = el("button", { class: "btn primary" }, m.status === "ready" ? "↻ Ön hazırlığı yeniden çalıştır" : "▶ Ön hazırlığı başlat");
  startBtn.addEventListener("click", async () => {
    if (!cfg.label_key) { toast("Hücre tipi sütununu seçin", true); return; }
    if (m.status === "ready" && !confirm("Yeniden hazırlık mevcut temsilleri yeniden hesaplar (kayıtlı sonuçlar korunur). Devam edilsin mi?")) return;
    try {
      const payload = { ...cfg, batch_key: cfg.batch_key || null, condition_key: cfg.condition_key || null };
      await api.prepare(m.id, payload);
      await refreshMeta();
      navigate("prep");
    } catch (e) { toast(e.message, true); }
  });

  const v = ins.var || {};
  const body = el("div", {},
    el("div", { class: "tiles" },
      el("div", { class: "tile" }, el("div", { class: "label" }, "Hücre"), el("div", { class: "value" }, fmt.int(ins.n_obs))),
      el("div", { class: "tile" }, el("div", { class: "label" }, "Gen"), el("div", { class: "value" }, fmt.int(ins.n_vars)), el("div", { class: "hint" }, v.var_names_are_ensembl ? "Gen adları Ensembl kimliği" : "Gen adları sembol")),
      el("div", { class: "tile" }, el("div", { class: "label" }, "Meta veri sütunu"), el("div", { class: "value" }, cols.length)),
      el("div", { class: "tile" }, el("div", { class: "label" }, "Ham sayım"), el("div", { class: "value", style: { fontSize: "15px", marginTop: "6px" } },
        (ins.count_sources || []).some((s) => s.integer && s.nonneg) ? el("span", { class: "badge good" }, "✓ bulundu") : el("span", { class: "badge warn" }, "! bulunamadı")))),
    (ins.count_sources || []).some((s) => s.integer && s.nonneg) ? null :
      notice("warn", "Dosyada ham tam sayı sayım matrisi bulunamadı. Foundation modeller ham sayım bekler; analiz yine çalışır ama sonuçlar resmi ön işlemeyle birebir olmayabilir."),
    el("h4", { class: "mb" }, "Sütunlar"),
    el("div", { class: "field-row" },
      el("label", { class: "field" }, "Hücre tipi (etiket) *", select(colOpts(500), cfg.label_key, (x) => { cfg.label_key = x; showPreview(); }), el("span", { class: "help" }, "Sınıflandırmada tahmin edilecek etiket")),
      el("label", { class: "field" }, "Batch / donör", select(colOpts(1000), cfg.batch_key, (x) => { cfg.batch_key = x; showPreview(); }), el("span", { class: "help" }, "Her katta bir batch test edilir (LOGO). Boşsa 5 katlı CV")),
      el("label", { class: "field" }, "Koşul (isteğe bağlı)", select(colOpts(30), cfg.condition_key, (x) => { cfg.condition_key = x; showPreview(); }), el("span", { class: "help" }, "Koşul geçişi analizi için (ör. ctrl / stim)")),
      el("label", { class: "field" }, "Sayım matrisi", select(countOpts, cfg.count_source, (x) => { cfg.count_source = x; }))),
    preview,
    el("h4", { class: "mb mt" }, "Ön işleme parametreleri"),
    el("div", { class: "field-row" },
      el("label", { class: "field" }, "En fazla hücre", num("max_cells", { min: 0, step: 100 }), el("span", { class: "help" }, "Tabakalı alt örnekleme; 0 = tümü (raporda 2.000)")),
      el("label", { class: "field" }, "Sınıf başına en az hücre", num("min_cells_per_class", { min: 0 }), el("span", { class: "help" }, "Daha az hücreli sınıflar çıkarılır")),
      el("label", { class: "field" }, "HVG sayısı", num("n_hvgs", { min: 100, step: 100 })),
      el("label", { class: "field" }, "Autoencoder boyutu", num("ae_dim", { min: 2 })),
      el("label", { class: "field" }, "Autoencoder epoch", num("ae_epochs", { min: 1 })),
      el("label", { class: "field" }, "Rastgele tohum", num("seed"))),
    el("h4", { class: "mb mt" }, "Çalıştırılacak yöntemler"),
    el("div", { class: "row mb" }, el("label", { class: "check" }, el("input", { type: "checkbox", checked: true, disabled: true }), "Log1p + SVD, HVG + PCA, Autoencoder (her zaman)"),
      el("label", { class: "check" }, harmonyInput, "Harmony (batch düzeltme)")),
    modelChecks,
    el("div", { class: "help mt" }, m.source === "builtin"
      ? "Bu örnek veri için projede hesaplanmış foundation model embedding'leri otomatik bağlanır."
      : "Model dosyaları (work/ altındaki ağırlıklar) veya GPU yoksa model atlanır; sonra embedding dosyasını Ön Hazırlık sekmesinden yükleyebilirsiniz."),
    el("div", { class: "btn-row mt" }, startBtn));
  showPreview();
  return card(`Yapılandırma — ${m.name}`, "Sütunlar dosyadan otomatik önerildi; kontrol edip ön hazırlığı başlatın.", body);
}
