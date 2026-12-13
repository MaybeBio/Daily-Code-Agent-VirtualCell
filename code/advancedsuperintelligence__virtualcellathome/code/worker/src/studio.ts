import { CANONICAL_PATHWAYS } from "./pathways";

/**
 * VirtualCellAtHome — Native Interactive Cell Studio (/studio)
 * Receipt-backed interactive cell schematic, pathway/marker drilldown,
 * side-by-side line comparison, 3-tier evidence separation, and gap contribution flow.
 *
 * Credits:
 * - CellGemma model by Google DeepMind (https://huggingface.co/google/cellgemma-e4b)
 * - Standalone upstream reference: https://gemma.ai/models/cellgemma/demo/
 * - License: 0BSD (@advancedsuperintelligence)
 */

// Plain-language descriptions keyed by the Tahoe names. Diagnoses follow Cellosaurus
// records linked by cellosaur_id in the Studio catalog; sample site is indicated where relevant.
const lineDescriptions: Record<string,string> = {
  "A-172": "Fast-growing brain cancer",
  "A-427": "Gland-forming lung cancer",
  "A498": "Kidney cancer",
  "A549": "Gland-forming lung cancer",
  "AGS": "Cancer of the stomach lining",
  "AN3 CA": "Cancer of the lining of the womb",
  "AsPC-1": "Pancreatic cancer sampled from abdominal fluid",
  "BT-20": "Invasive breast cancer",
  "BT-474": "Invasive breast cancer",
  "BT-483": "Invasive breast cancer",
  "BxPC-3": "Pancreatic duct cancer",
  "C-33 A": "Cervical cancer unrelated to HPV",
  "C32": "Melanoma that makes little or no pigment",
  "Caco-2": "Cancer of the colon lining",
  "Calu-1": "Lung cancer with flat lining cells",
  "CCF-STTG1": "Brain tumor involving support cells",
  "CFPAC-1": "Pancreatic duct cancer",
  "CHP-212": "Childhood cancer of developing nerve cells",
  "COLO 201": "Cancer of the colon lining",
  "COLO 205": "Cancer of the colon lining",
  "DLD-1": "Cancer of the colon lining",
  "DU4475": "Breast cancer",
  "EKVX": "Gland-forming lung cancer",
  "H4": "Brain tumor involving support cells",
  "HCC-2998": "Cancer of the colon lining",
  "HCC1143": "Breast cancer involving milk ducts",
  "HCT-8": "Cancer of the colon lining",
  "HCT116": "Colon cancer",
  "HCT15": "Cancer of the colon lining",
  "HEC-1-A": "Cancer of the lining of the womb",
  "HepG2/C3A": "Childhood liver cancer",
  "HMVII": "Cancer of pigment-making cells in the vagina",
  "HOP-92": "Non-small-cell lung cancer",
  "HOP62": "Gland-forming lung cancer",
  "Hs 695T": "Melanoma that makes little or no pigment",
  "Hs 766T": "Gland-forming pancreatic cancer",
  "Hs 852.T": "Cancer of pigment-making cells",
  "Hs 936.T(C1)": "Cancer of pigment-making cells",
  "HS-578T": "Invasive breast cancer",
  "HT-29": "Cancer of the colon lining",
  "hTERT-HPNE": "Pancreas cells adapted to grow in the lab",
  "J82": "Bladder cancer",
  "KATO III": "Stomach cancer with ring-shaped cells",
  "KLE": "Cancer of the lining of the womb",
  "KYSE-410": "Cancer of the lining of the food pipe",
  "LoVo": "Cancer of the colon lining",
  "LOX-IMVI": "Melanoma that makes little or no pigment",
  "LS 174T": "Cancer of the colon lining",
  "LS 180": "Cancer of the colon lining",
  "LS123": "Cancer of the colon lining",
  "LS411N": "Cancer of the first part of the large intestine",
  "LU65": "Lung cancer with giant cells",
  "LU99": "Lung cancer with giant cells",
  "MCF-7": "Invasive breast cancer",
  "MIA PaCa-2": "Pancreatic cancer with cells that lost their usual features",
  "MM415": "Cancer of pigment-making cells",
  "MM485": "Melanoma that makes little or no pigment",
  "NCI-H1155": "Large-cell lung cancer",
  "NCI-H1299": "Large-cell lung cancer",
  "NCI-H1373": "Gland-forming lung cancer",
  "NCI-H1385": "Lung cancer with flat lining cells",
  "NCI-H1573": "Gland-forming lung cancer",
  "NCI-H1792": "Gland-forming lung cancer",
  "NCI-H2030": "Gland-forming lung cancer",
  "NCI-H2087": "Gland-forming lung cancer",
  "NCI-H2122": "Gland-forming lung cancer",
  "NCI-H23": "Gland-forming lung cancer",
  "NCI-H2347": "Gland-forming lung cancer",
  "NCI-H358": "Lung cancer with limited local invasion",
  "NCI-H460": "Large-cell lung cancer",
  "NCI-H596": "Lung cancer with two cell types",
  "NCI-H661": "Large-cell lung cancer",
  "NCI-N87": "Cancer of the stomach lining",
  "Panc 02.13": "Gland-forming pancreatic cancer",
  "Panc 03.27": "Gland-forming pancreatic cancer",
  "Panc 08.13": "Pancreatic duct cancer",
  "Panc 10.05": "Pancreatic duct cancer",
  "PANC-1": "Pancreatic duct cancer",
  "RKO": "Colon cancer",
  "RPMI-7951": "Cancer of pigment-making cells",
  "SHP-77": "Small-cell lung cancer",
  "SK-CO-1": "Cancer of the colon lining",
  "SK-HEP-1": "Liver-region tumor",
  "SK-MEL-2": "Cancer of pigment-making cells",
  "SK-MEL-30": "Melanoma of the skin",
  "SNU-1": "Cancer of the stomach lining",
  "SNU-423": "Adult liver cancer",
  "SNU-5": "Cancer of the stomach lining",
  "SW 1088": "Brain tumor involving support cells",
  "SW 1271": "Small-cell lung cancer",
  "SW 1573": "Lung cancer with limited local invasion",
  "SW 900": "Lung cancer with flat lining cells",
  "SW1116": "Cancer of the colon lining",
  "SW1417": "Cancer of the colon lining",
  "SW1463": "Cancer of the rectal lining",
  "SW48": "Cancer of the colon lining",
  "SW480": "Cancer of the colon lining",
  "SW620": "Cancer of the colon lining",
  "SW837": "Cancer of the rectal lining",
  "SW948": "Cancer of the colon lining",
  "T84": "Cancer of the colon lining",
  "TOV-21G": "Ovarian cancer with clear-looking cells"
};

export function renderStudioContent(home = false, homeHeroExtrasHtml = ""): string {
  return `
    <style>
      .studio-shell{display:grid;grid-template-columns:minmax(300px,1.1fr) minmax(320px,1fr);gap:16px;align-items:start;}
      @media(max-width:920px){.studio-shell{grid-template-columns:1fr;}}
      .studio-controls{display:flex;gap:8px;flex-wrap:wrap;align-items:flex-end;margin-bottom:14px;}
      .studio-controls > div{display:flex;flex-direction:column;gap:4px;}
      .studio-controls>div:has(#st-cell),.studio-controls>div:has(#st-compare-cell){width:min(100%,28rem);min-width:0}.studio-controls select{max-width:100%}.cell-help{margin:0;font-size:.86rem;line-height:1.4}.studio-controls label{font-size:0.74rem;color:var(--muted);font-family:var(--mono);}
      .studio-svg-wrap{background:#f8fafc;border:1px solid #cbd5e1;border-radius:14px;padding:12px;position:relative;color:#0f172a;}
      html[data-theme="dark"] .studio-svg-wrap{background:radial-gradient(circle at 50% 45%, rgba(14,165,233,0.12), rgba(2,6,23,0.92));border-color:rgba(56,189,248,0.28);color:#e2e8f0;}
      .studio-svg-wrap #pw-key{color:#334155;margin:0 0 8px;font-size:0.84rem;}
      html[data-theme="dark"] .studio-svg-wrap #pw-key{color:#cbd5e1;}
      .svg-membrane{fill:#e0f2fe;fill-opacity:0.45;stroke:#0284c7;stroke-opacity:0.5;}
      .svg-nucleus{fill:#e2e8f0;fill-opacity:0.7;stroke:#64748b;stroke-opacity:0.5;}
      .svg-lbl{fill:#475569;}
      html[data-theme="dark"] .svg-membrane{fill:rgba(15,23,42,0.75);fill-opacity:1;stroke:rgba(56,189,248,0.42);stroke-opacity:1;}
      html[data-theme="dark"] .svg-nucleus{fill:rgba(30,41,59,0.72);fill-opacity:1;stroke:rgba(148,163,184,0.35);stroke-opacity:1;}
      html[data-theme="dark"] .svg-lbl{fill:#94a3b8;}
      .pw-node{cursor:pointer;transition:transform 0.14s ease, filter 0.14s ease;outline:none;}
      .pw-node:hover,.pw-node:focus{filter:brightness(1.12) drop-shadow(0 0 6px rgba(2,132,199,0.5));}
      .pw-node.pw-selected circle,.pw-node.pw-selected rect,.pw-node.pw-selected ellipse{stroke:#0284c7;stroke-width:3.2;}
      html[data-theme="dark"] .pw-node.pw-selected circle,html[data-theme="dark"] .pw-node.pw-selected rect,html[data-theme="dark"] .pw-node.pw-selected ellipse{stroke:#38bdf8;}
      .marker-pill{display:inline-flex;align-items:center;gap:5px;padding:4px 8px;border-radius:8px;font-size:0.76rem;font-family:var(--mono);border:1px solid #cbd5e1;background:#f8fafc;cursor:pointer;text-decoration:none;color:#0f172a;}
      .marker-pill:hover{border-color:#0284c7;background:#e0f2fe;}
      .marker-up{border-color:#6ee7b7;background:#ecfdf5;color:#047857;}
      .marker-down{border-color:#fda4af;background:#fff1f2;color:#be123c;}
      .marker-missing{border-style:dashed;color:#64748b;background:#f1f5f9;opacity:0.85;}
      html[data-theme="dark"] .marker-pill{border-color:rgba(148,163,184,0.28);background:rgba(15,23,42,0.85);color:#e2e8f0;}
      html[data-theme="dark"] .marker-pill:hover{border-color:#38bdf8;background:rgba(56,189,248,0.14);}
      html[data-theme="dark"] .marker-up{border-color:rgba(52,211,153,0.55);background:rgba(16,185,129,0.12);color:#6ee7b7;}
      html[data-theme="dark"] .marker-down{border-color:rgba(244,63,94,0.55);background:rgba(244,63,94,0.12);color:#fda4af;}
      html[data-theme="dark"] .marker-missing{color:#94a3b8;background:rgba(15,23,42,0.65);}
      .studio-tab-active{background:#e0f2fe!important;border-color:#0284c7!important;color:#0c4a6e!important;font-weight:700!important;}
      html[data-theme="dark"] .studio-tab-active{background:rgba(56,189,248,0.22)!important;border-color:#38bdf8!important;color:#f8fafc!important;}
      .cg-stage-figure{margin:0 0 10px;background:#f8fafc;border:1px solid #cbd5e1;border-radius:14px;overflow:hidden;position:relative;}
      .cg-entity-bar{display:grid;grid-template-columns:1.1fr 1.25fr 1.1fr 1.2fr 1.35fr 1.35fr;gap:4px;padding:7px 10px;background:#f1f5f9;border-bottom:1px solid #cbd5e1;align-items:center;}
      .cg-entity-bar button{font:600 0.74rem var(--font-mono);color:#334155;background:#ffffff;border:1px solid #cbd5e1;border-radius:999px;padding:4px 9px;cursor:pointer;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;text-align:center;transition:border-color 0.14s,background 0.14s,color 0.14s;}
      .cg-entity-bar button:hover,.cg-entity-bar button:focus-visible{border-color:#0284c7;color:#0f172a;background:#e0f2fe;}
      .cg-entity-bar button[aria-pressed="true"]{border-color:#0284c7;background:#e0f2fe;color:#0c4a6e;box-shadow:0 0 0 1px rgba(2,132,199,0.22) inset;}
      .cg-entity-bar .cg-pill-val{color:#047857;font-weight:700;}
      #scene{width:100%;display:block;touch-action:pan-y;outline:none;}
      #scene:focus-visible{outline:3px solid #0284c7;}
      .cg-inspector-box{user-select:text;cursor:text;padding:8px 14px;border-top:1px solid #cbd5e1;border-left:3px solid transparent;background:#ffffff;display:flex;flex-wrap:wrap;align-items:baseline;justify-content:space-between;gap:6px 14px;min-height:3.4rem;transition:border-left-color 0.35s ease,background-color 0.35s ease;}
      #st-pathway-panel{border-left:3px solid transparent;padding-left:10px;border-radius:8px;transition:border-left-color 0.35s ease,background-color 0.35s ease;}
      #cg-detail{padding:7px 12px;border-radius:8px;border:1px solid var(--border);border-left:3px solid transparent;background:var(--surface-2);color:var(--text);font-size:0.82rem;margin-top:6px;transition:border-left-color 0.35s ease,background-color 0.35s ease;}
      @keyframes cgInsFlashLight{0%{background:#ffffff;border-left-color:transparent;}22%{background:#dbeafe;border-left-color:#0284c7;}100%{background:#ffffff;border-left-color:#0284c7;}}
      @keyframes cgInsFlashDark{0%{background:rgba(11,24,39,0.94);border-left-color:transparent;}22%{background:rgba(56,189,248,0.18);border-left-color:#38bdf8;}100%{background:rgba(11,24,39,0.94);border-left-color:#38bdf8;}}
      @keyframes cgTextSoftIn{0%{opacity:0.42;}100%{opacity:1;}}
      .cg-inspector-box.cg-ins-flash,#st-pathway-panel.cg-ins-flash,#cg-detail.cg-ins-flash{animation:cgInsFlashLight 1.35s cubic-bezier(0.22,1,0.36,1) forwards;}
      html[data-theme="dark"] .cg-inspector-box.cg-ins-flash,html[data-theme="dark"] #st-pathway-panel.cg-ins-flash,html[data-theme="dark"] #cg-detail.cg-ins-flash{animation:cgInsFlashDark 1.35s cubic-bezier(0.22,1,0.36,1) forwards;}
      .cg-inspector-box.cg-ins-flash .cg-ins-main,#st-pathway-panel.cg-ins-flash > *,#cg-detail.cg-ins-flash .cg-detail-txt{animation:cgTextSoftIn 0.55s ease-out;}
      @media(prefers-reduced-motion:reduce){.cg-inspector-box.cg-ins-flash,#st-pathway-panel.cg-ins-flash,#cg-detail.cg-ins-flash,.cg-inspector-box.cg-ins-flash .cg-ins-main,#st-pathway-panel.cg-ins-flash > *,#cg-detail.cg-ins-flash .cg-detail-txt{animation:none;border-left-color:#0284c7;}}
      .cg-inspector-box .cg-ins-main{flex:1 1 360px;min-width:0;font-size:0.84rem;line-height:1.45;color:#1e293b;}
      .cg-inspector-box #lesson-title{color:#0369a1;font-weight:700;margin-right:8px;}
      .cg-inspector-box #lesson-text{display:inline;margin:0;color:#334155;}
      .cg-inspector-box #lesson-link{font-size:0.80rem;white-space:nowrap;color:#047857;font-weight:600;overflow-wrap:anywhere;}
      .cg-stage-caption{padding:6px 14px;border-top:1px solid #e2e8f0;color:#475569;font-size:0.74rem;display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;background:#f1f5f9;}
      #cg-genes{display:flex;gap:6px;flex-wrap:wrap;margin:8px 0;}
      #cg-genes button{font:12.5px var(--mono);padding:5px 9px;border-radius:7px;background:#f1f5f9;border:1px solid #cbd5e1;color:#0f172a;cursor:pointer;}
      #cg-genes button[aria-pressed="true"]{background:#0284c7;border-color:#0284c7;color:#ffffff;font-weight:700;}
      html[data-theme="dark"] .cg-stage-figure{background:#081522;border-color:#32475c;}
      html[data-theme="dark"] .cg-entity-bar{background:rgba(6,15,26,0.92);border-bottom-color:#23384a;}
      html[data-theme="dark"] .cg-entity-bar button{color:#cbd5e1;background:rgba(15,28,44,0.85);border-color:rgba(148,163,184,0.28);}
      html[data-theme="dark"] .cg-entity-bar button:hover,html[data-theme="dark"] .cg-entity-bar button:focus-visible{border-color:#7cc6df;color:#fff;background:rgba(56,189,248,0.14);}
      html[data-theme="dark"] .cg-entity-bar button[aria-pressed="true"]{border-color:#54b9db;background:rgba(56,189,248,0.22);color:#fff;}
      html[data-theme="dark"] .cg-entity-bar .cg-pill-val{color:#6ee7b7;}
      html[data-theme="dark"] .cg-inspector-box{border-top-color:#23384a;background:rgba(11,24,39,0.94);}
      html[data-theme="dark"] .cg-inspector-box .cg-ins-main,html[data-theme="dark"] .cg-inspector-box #lesson-text{color:#dbe7f3;}
      html[data-theme="dark"] .cg-inspector-box #lesson-title{color:#7dd3fc;}
      html[data-theme="dark"] .cg-inspector-box #lesson-link{color:#6ee7b7;}
      html[data-theme="dark"] .cg-stage-caption{border-top-color:rgba(35,56,74,0.7);color:#94a3b8;background:rgba(6,15,26,0.75);}
      html[data-theme="dark"] #cg-genes button{background:#14283a;border-color:#42627a;color:#e5edf4;}
      html[data-theme="dark"] #cg-genes button[aria-pressed="true"]{background:#22566b;border-color:#7cc6df;color:#fff;}
      .lesson-intro{padding:0 0 6px}.lesson-title-row{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 18px}.lesson-intro h1{margin:0;font-size:clamp(1.3rem,1.9vw,1.85rem);letter-spacing:-.025em;line-height:1.15;max-width:none}.lesson-intro p{color:var(--muted);margin:.25em 0;font-size:0.88rem;line-height:1.42;max-width:none}
      .lesson-condition{display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:6px;margin:0 0 6px}.line-options{display:grid;max-height:170px;overflow:auto}.line-options button{text-align:left;padding:6px 10px;background:transparent;color:inherit;border:1px solid var(--border)}
      .lesson-links{display:flex;align-items:center;gap:1em;flex-wrap:wrap;margin:10px 0}.lesson-links button{font:inherit;color:inherit;background:transparent;border:1px solid var(--border);border-radius:7px;padding:.4em .7em;cursor:pointer}
      .case-intro{border-left:3px solid #80dad0;padding-left:.85rem;margin:.2rem 0 .6rem}.project-intro h1{max-width:none}.project-intro a{text-underline-offset:.18em}.case-intro h2{margin:0 0 .25rem;font-size:clamp(1.05rem,1.5vw,1.32rem);line-height:1.2}.case-intro p{max-width:none;font-size:0.86rem;line-height:1.42;margin:.18rem 0;color:inherit}.case-intro strong{color:#80dad0}#lesson-cell-description{max-width:none;font-size:.86rem;margin:.25em 0 .45em;line-height:1.45}.studio-controls{align-items:flex-start}#cell-chooser{scroll-margin-top:var(--studio-anchor-offset,88px)}
      @media(max-width:780px){.cg-entity-bar{display:flex;flex-wrap:wrap;gap:5px;}.cg-entity-bar button{flex:1 1 auto;font-size:0.70rem;padding:4px 7px;}.studio-controls>div{max-width:100%}}
    </style>

    ${home ? `<header class="lesson-intro project-intro">
      <div class="lesson-title-row">
        <h1>Mapping how drugs change human cells, together.</h1>
        <span class="disclaimer-inline">(Research preview &middot; in silico predictions only, not medical advice &middot; every result requires independent wet-lab validation)</span>
      </div>
      <p>VirtualCellAtHome is an open volunteer GPU workbench and public reality check for virtual cell AI models. We currently test <strong>CellGemma-E4B (v1)</strong> side by side against real wet-lab data and FDA clinical safety records on our <a href="/map">shared public map</a>, while keeping the same ground-truth testbed ready to grade <strong>CellGemma v2</strong>, <strong>STATE</strong>, and <strong>Tahoe-x1</strong> as stronger models arrive.</p>
      ${homeHeroExtrasHtml}
    </header>` : `<header class="lesson-intro"><div class="lesson-title-row"><h1>Cell Studio</h1><span class="disclaimer-inline">(Research preview &middot; in silico predictions only, not medical advice &middot; every result requires independent wet-lab validation)</span></div><p>Choose a cell, compound and dose to explore a saved prediction.</p></header>`}
    <!-- FIRST VIEW: INTERACTIVE CELLGEMMA CANVAS STAGE (ADAPTED GOOGLE STUDIO RENDERER, APACHE-2.0) -->
    <section class="card" id="studio-canvas-stage" style="margin-bottom:12px;padding:10px 14px;border-color:rgba(56,189,248,0.48);">
      <div class="lesson-condition">
        <span style="display:inline-flex;align-items:center;gap:8px;flex-wrap:wrap;">
          ${home ? '<span class="badge badge-consensus">LIVE EXAMPLE &middot; HOW CELLGEMMA WORKS</span>' : ''}
          <span id="lesson-condition" class="muted" style="font-size:0.80rem;">Loading saved example…</span>
        </span>
        <a href="#cell-chooser" style="font-size:0.82rem;font-weight:600;">Try another medicine or cell &darr;</a>
      </div>
      ${home ? `<div class="case-intro" id="guided-case">
        <h2>Example: What might a &ldquo;water pill&rdquo; (furosemide) change inside a pancreatic cancer cell?</h2>
        <p>Here is one real saved example showing how CellGemma simulates a medicine hitting a living cell. Think of genes like <strong>dimmer switches</strong> inside a cell: <span style="color:#047857;font-weight:600;">green spikes</span> predict a switch turning <strong>UP</strong> (making more RNA), and <span style="color:#be123c;font-weight:600;">red spikes</span> predict it turning <strong>DOWN</strong>. Hover or tap the 6 numbered steps below to walk left-to-right &mdash; or swap in any other medicine and cell type underneath.</p>
      </div>` : ""}
      <figure class="cg-stage-figure">
        <nav class="cg-entity-bar" aria-label="Inspect each part of the cell diagram">
          <button type="button" data-topic="drug">1. Medicine</button>
          <button type="button" data-topic="cell">2. Starting cell</button>
          <button type="button" data-topic="dose">3. Dose &middot; <span class="cg-pill-val" id="cg-dose-pill">0.5 &micro;M</span></button>
          <button type="button" data-topic="model">4. CellGemma AI</button>
          <button type="button" data-topic="evidence">5. Scan type &middot; <span class="cg-pill-val" id="cg-ev-pill">Full</span></button>
          <button type="button" data-topic="genes">6. Gene response</button>
        </nav>
        <canvas id="scene" tabindex="0" aria-label="Cell and molecule schematic. Use arrow keys to rotate 3D molecules. Select a gene bar to read its value in the explanation panel. Gene buttons follow the diagram."></canvas>
        <div class="cg-inspector-box" aria-live="polite">
          <div class="cg-ins-main"><strong id="lesson-title">Starting cell</strong><p id="lesson-text">Loading the selected starting profile…</p></div>
          <a id="lesson-link" href="#cell-chooser">Choose a cell line &rarr;</a>
        </div>
        <figcaption class="cg-stage-caption">
          <span id="cg-reading" hidden></span>
          <span>Drag or use arrow keys to rotate 3D conformers. Hover or tap any part of the diagram or labels above to inspect it in place.</span>
          <span class="mono" id="cg-mol-meta" style="font-size:0.72rem;color:#93c5fd;">Structure: lazy-loading by CID</span>
        </figcaption>
      </figure>
      ${home ? `<details id="case-comparison"><summary>Compare the fast prediction</summary><p>The published fast screen used bulk starting profiles and ranked furosemide first of three drugs on the 29-gene score. Averaged across three pancreatic cell lines, both full-model protocols ranked it third. The starting data and methods differ. Neither rank measures how well a drug treats cancer.</p><a href="/pdac">See all three drugs, both protocols and their receipts →</a></details>` : ""}
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">
        <div style="display:flex;align-items:center;gap:8px;flex-wrap:wrap;">
          <strong id="cg-heading" style="font-size:1.0rem;">Interactive CellGemma Canvas &middot; Baseline View</strong>
          <span class="badge badge-consensus" id="cg-mode-badge">SAVED REPLAY &middot; 0 GPU</span>
          <span class="muted" style="font-size:0.75rem;"><strong>Speedrun</strong> = fast 1-sec scan &middot; <strong>Full decoder</strong> = deep gene-by-gene check</span>
        </div>
        <div style="display:flex;gap:8px;flex-wrap:wrap;align-items:center;max-width:100%;min-width:0;">
          <button type="button" class="btn btn-sm btn-primary" id="cg-play">Replay prediction</button>
          <span role="group" aria-label="Evidence tier shown on canvas" style="display:inline-flex;gap:4px;">
            <button type="button" class="btn btn-sm" id="cg-tier-fast" aria-pressed="false">Speedrun</button>
            <button type="button" class="btn btn-sm" id="cg-tier-full" aria-pressed="false">Full decoder</button>
          </span>
          <select id="cg-full-version" aria-label="Full receipt version" style="display:none;width:min(100%,310px);max-width:100%;min-width:0;min-height:32px;padding:4px 30px 4px 10px;font-size:0.76rem;text-overflow:ellipsis;"></select>
          <button type="button" class="btn btn-sm" id="cg-export-csv" disabled>Export Recorded Genes (CSV)</button>
          <a class="btn btn-sm" id="cg-receipt-link" href="/map" target="_blank" rel="noopener" style="display:none;">Open source receipt &#8599;</a>
        </div>
      </div>
      <div id="cg-genes" role="group" aria-label="Top saved genes for keyboard and touch selection"></div>
      <div id="cg-detail" class="mono" aria-live="polite"><span class="cg-detail-txt">Hover any green/red gene strand above (or click a gene button) to read its exact predicted shift.</span></div>
      <details id="cg-gene-table-wrap" style="margin-top:12px;">
        <summary style="cursor:pointer;font-weight:600;font-size:0.86rem;">All recorded genes &middot; <span id="cg-gene-count" class="mono muted">—</span></summary>
        <div style="display:flex;gap:8px;align-items:center;margin:10px 0;flex-wrap:wrap;">
          <input id="cg-gene-search" type="search" placeholder="Search genes (e.g. PLEC)" style="max-width:260px;" />
          <span class="mono muted" style="font-size:0.74rem;">Click a header to sort · click a row to pin</span>
        </div>
        <div style="max-height:360px;overflow:auto;border:1px solid var(--border);border-radius:10px;">
          <table>
            <thead><tr>
              <th data-sort="gene" style="cursor:pointer;">Gene</th><th data-sort="rank" style="cursor:pointer;">Direction / rank</th>
              <th data-sort="value" style="cursor:pointer;">Signed value</th><th>Control</th><th>Predicted</th>
            </tr></thead>
            <tbody id="cg-gene-table-body"></tbody>
          </table>
        </div>
      </details>
    </section>

    <!-- CONDITION SELECTOR BAR -->
    <section id="cell-chooser" aria-label="Choose the cell and treatment" class="card" style="margin-bottom:14px;border-color:rgba(56,189,248,0.38);">
      ${home ? '<div style="display:flex;justify-content:space-between;align-items:baseline;flex-wrap:wrap;gap:6px;margin-bottom:8px;"><strong style="font-size:0.96rem;">Try a different saved example</strong><span class="muted" style="font-size:0.80rem;">Pick any cancer cell line, medicine, and dose &mdash; loads instantly from saved results (0 GPU needed).</span></div>' : ''}
      <div class="studio-controls">
        <div>
          <label for="st-cell">Cell line</label>
          <p class="muted cell-help">A cell line is a type of human cell grown in a lab dish (the code after the dash is its exact name).</p>
          <select id="st-cell" style="min-width:175px;padding:7px 10px;font-size:0.86rem;">
            <optgroup label="Lines with a prepared starting profile">
              <option value="PANC-1">${lineDescriptions["PANC-1"]} — PANC-1</option>
              <option value="MIA PaCa-2">${lineDescriptions["MIA PaCa-2"]} — MIA PaCa-2</option>
              <option value="AsPC-1">${lineDescriptions["AsPC-1"]} — AsPC-1</option>
              <option value="A549">${lineDescriptions["A549"]} — A549</option>
              <option value="A-427">${lineDescriptions["A-427"]} — A-427</option>
            </optgroup>
            <optgroup id="st-ref-lines-group" label="Other lines · starting profile needed"></optgroup>
          </select>
          <p id="lesson-cell-description"></p><a id="cell-reference" hidden>Cellosaurus record</a>
          <details id="line-browser"><summary>Explore cell lines before choosing</summary>
            <label for="line-search">Find a line by description, name or tissue</label><input id="line-search" type="search" placeholder="Try kidney cancer or A498">
            <div class="line-options" id="line-options"></div><p id="line-preview">Point to or focus a name to learn about it. Select it to use that line.</p>
          </details>
        </div>
        <div>
          <label for="st-drug">Medicine (Compound)</label>
          <input id="st-drug" type="text" value="${home ? "Furosemide" : "Caffeine"}" list="st-drug-list" placeholder="Search 448 compounds..." style="min-width:210px;padding:7px 10px;font-size:0.86rem;" />
          <datalist id="st-drug-list"></datalist>
        </div>
        <div>
          <label for="st-dose">Dose (&mu;M)</label>
          <select id="st-dose" style="min-width:105px;padding:7px 10px;font-size:0.86rem;">
            <option value="0.5">0.5 &mu;M</option>
            <option value="0.05">0.05 &mu;M</option>
            <option value="5">5 &mu;M</option>
          </select>
        </div>
        <div>
          <label>&nbsp;</label>
          <button type="button" class="btn btn-primary" id="btn-studio-load">${home ? "Load Example" : "Inspect Saved Receipts"}</button>
        </div>
      </div>
      ${home ? `<details id="st-advanced-chooser" style="margin:2px 0 8px;">
        <summary class="muted" style="cursor:pointer;font-size:0.80rem;font-weight:600;">Scientist options: starting baseline profile &amp; side-by-side cell line comparison</summary>
        <div class="studio-controls" style="margin:8px 0 0;">` : '<div class="studio-controls" style="margin:0 0 8px;">'}
          <div>
            <label for="st-control">Starting profile</label>
            <select id="st-control" style="min-width:210px;padding:7px 10px;font-size:0.84rem;">
              <option value="tahoe-plate5-dmso-ach-000164-v2">Pooled PANC-1 Vehicle v2 (100 cells)</option>
            </select>
          </div>
          <div>
            <label for="st-compare-cell">Side-by-Side Compare Line</label>
            <select id="st-compare-cell" style="min-width:165px;padding:7px 10px;font-size:0.86rem;">
              <option value="">None (Single View)</option>
              <option value="MIA PaCa-2">${lineDescriptions["MIA PaCa-2"]} — MIA PaCa-2</option>
              <option value="AsPC-1">${lineDescriptions["AsPC-1"]} — AsPC-1</option>
              <option value="PANC-1">${lineDescriptions["PANC-1"]} — PANC-1</option>
              <option value="A549">${lineDescriptions["A549"]} — A549</option>
            </select>
          </div>
      ${home ? '</div></details>' : '</div>'}
      <div id="st-status-bar" class="mono muted" style="font-size:0.78rem;">Loading the selected condition…</div>
    </section>

    <div class="lesson-links"><a href="/map">Explore coverage</a><a href="/contribute">Contribute a GPU</a><button id="btn-copy-studio-link" type="button">Copy this view</button></div>
    <!-- MAIN STUDIO WORKBENCH (PATHWAY DETAILS + GAP/CONTRIBUTION FLOW BELOW) -->
    <div class="studio-shell" style="margin-bottom:18px;">
      <!-- LEFT: INTERACTIVE ILLUSTRATIVE CELL SCHEMATIC -->
      <section id="fast-pathways" class="card" style="padding:14px;scroll-margin-top:88px;">
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:8px;">
          <strong style="font-size:0.96rem;">What cell jobs changed? (12 pathways in the quick scan)</strong>
          <span class="badge" style="border-color:rgba(148,163,184,0.45);color:var(--muted);font-size:0.68rem;">ILLUSTRATIVE SCHEMATIC &middot; CLICK ANY BOX</span>
        </div>
        <div class="studio-svg-wrap">
          <p id="pw-key">Each box groups genes involved in one cell process. The counts show how many saved gene scores point up or down in the fast model.</p>
          <p id="pw-limit" hidden></p>
          <svg id="studio-cell-svg" viewBox="0 0 540 420" width="100%" role="img" aria-label="Illustrative cell pathway schematic (not a spatial measurement)">
            <!-- Plasma Membrane -->
            <ellipse class="svg-membrane" cx="270" cy="210" rx="248" ry="188" stroke-width="2.5" stroke-dasharray="6 4" />
            <text class="svg-lbl" x="270" y="38" text-anchor="middle" font-size="10" font-family="monospace">PLASMA MEMBRANE (SCHEMATIC ONLY &mdash; TAP ANY PATHWAY)</text>
            <!-- Nucleus -->
            <ellipse class="svg-nucleus" cx="270" cy="210" rx="95" ry="74" stroke-width="1.8" />
            <text class="svg-lbl" x="270" y="214" text-anchor="middle" font-size="10" font-family="monospace">NUCLEUS</text>
            <!-- 12 Interactive Pathway Nodes rendered dynamically -->
            <g id="studio-pathway-nodes"></g>
          </svg>
        </div>
        <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-top:8px;font-size:0.74rem;" class="mono muted">
          <span><span style="color:#34d399;">&#9679;</span> More genes scored up &middot; <span style="color:#fb7185;">&#9679;</span> More genes scored down</span>
          <span>Keyboard: Tab + Enter/Space</span>
        </div>
      </section>

      <!-- RIGHT: SELECTED PATHWAY DRILLDOWN & CONTRIBUTING MARKERS -->
      <section class="card" id="studio-inspector-card" style="padding:14px;">
        <div id="st-gap-banner" style="display:none;margin-bottom:12px;"></div>
        <div id="st-pathway-panel">
          <div class="muted mono" style="font-size:0.82rem;">Select any pathway on the cell schematic to inspect its contributing marker genes, exact signed values, and units.</div>
        </div>
      </section>
    </div>

    <!-- SIDE-BY-SIDE LINE COMPARISON PANEL -->
    <section class="card" id="st-compare-panel" style="display:none;margin-bottom:18px;border-color:rgba(56,189,248,0.42);"></section>

    <!-- 3-TIER EVIDENCE & SIGNATURE HONESTY TABS -->
    ${home ? '<details class="card" id="home-evidence-details" style="margin-bottom:18px;padding:10px 14px;"><summary style="cursor:pointer;font-weight:600;font-size:0.88rem;">For scientists: raw receipts, 3-tier evidence tabs &amp; 29-gene PDAC coverage <span class="muted" style="font-weight:400;">(or open full <a href="/studio">Cell Studio &rarr;</a>)</span></summary><div style="margin-top:12px;">' : '<section class="card" style="margin-bottom:24px;">'}
      <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:12px;">
        <div id="st-evidence-tabs" style="display:flex;gap:6px;flex-wrap:wrap;">
          <button type="button" class="btn btn-sm studio-tab-active" data-etab="fast">Tier 1: Fast Speedrun Receipt</button>
          <button type="button" class="btn btn-sm" data-etab="full">Tier 2: Full 8,192-Tok Decoder</button>
          <button type="button" class="btn btn-sm" data-etab="wetlab">Tier 3: Wet-Lab Measured</button>
          <button type="button" class="btn btn-sm" data-etab="pdac29">ADULT_PDAC 29-Gene Coverage</button>
        </div>
        <span id="st-protocol-badge" class="mono muted" style="font-size:0.74rem;">Protocol: loading...</span>
      </div>
      <div id="st-evidence-body" style="font-size:0.84rem;">Loading saved evidence...</div>
    ${home ? '</div></details>' : '</section>'}

    <footer class="muted" style="font-size:0.78rem;margin-bottom:20px;line-height:1.5;">
      <strong>Attribution &amp; License:</strong> Interactive cell membrane, nucleus, optical engine, 3D molecule, and gene-orb canvas routines adapted from
      <a href="https://huggingface.co/spaces/google/cellgemma/tree/328fef021e6f56f780da3a6f27a67b7c7a2c3d1d" target="_blank" rel="noopener noreferrer" style="color:var(--cyan);">Google&rsquo;s CellGemma Perturbation Studio</a>
      (<a href="/assets/studio/LICENSE" target="_blank" rel="noopener" style="color:var(--cyan);">Apache-2.0 LICENSE</a>). Saved replay uses zero GPU time and conveys no physical timing or spatial measurement.
    </footer>

    <script src="/assets/studio/optics.js"></script>
    <script>
      window.appState = { stageMode: "before" };
      window.isTransmitting = function () { return false; };
    </script>
    <script>
      (function () {
        const el = (id) => document.getElementById(id);
        const esc = (s) => String(s ?? "").replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");

        const PATHWAYS = ${JSON.stringify(CANONICAL_PATHWAYS.map((pw,idx)=>({
          idx, name:pw.shortName, desc:pw.description, markers:pw.genes,
          x:135+(idx%3)*135, y:90+Math.floor(idx/3)*75,
        })))};

        const ADULT_PDAC_29 = [
          "MKI67","TOP2A","CCNB1","CDK1","UBE2C","BIRC5","TYMS","PCNA","MCM2","RRM2",
          "CDKN1A","GADD45A","BTG2","TP53INP1","BBC3","BAX","PMAIP1","DDIT3","ATF4","HSPA5",
          "HLA-A","HLA-B","B2M","STAT1","IRF1","IFIT1","ISG15","CXCL10","MYC"
        ];

        let primaryState = { cell: "PANC-1", drug: "Caffeine", dose: 0.5, fast: null, full: null, wetlab: null, relatedOtherDose: [], fetchError: null };
        let compareState = null;
        let selectedPwIdx = 0;
        let activeEvidenceTab = "fast";
        let wetlabCache = null;
        let studioCatalog = null;
        let organToxPromise = null;
        function normDrugKey(s) {
          return String(s || "").trim().toLowerCase()
            .replace(/\s*\([^)]*\)\s*/g, " ")
            .replace(/\s+(hydrochloride|mesylate|maleate|chloride|sodium|sulfate|citrate|hydrate|trihydrate|tartrate|fumarate|phosphate|acetate|besylate|tosylate|calcium|potassium|bromide|dihydrate|monohydrate|hemifumarate|succinate|hcl)\b.*$/, "")
            .trim();
        }
        function fetchOrganToxNote(drugName) {
          if (!organToxPromise) {
            organToxPromise = fetch("/assets/data/organ_tox_guardrails.json").then(function (r) { return r.ok ? r.json() : null; }).catch(function () { return null; });
          }
          return organToxPromise.then(function (d) {
            const rec = d && d.drugs && d.drugs[normDrugKey(drugName)];
            if (!rec) return "";
            const parts = [];
            if (rec.wd) parts.push("ChEMBL Withdrawn");
            if (rec.bw) parts.push("FDA Boxed Warning");
            if (rec.org && rec.org.length) parts.push("Organ flags: " + rec.org.join("/"));
            return parts.length ? (" · Clinical safety (OrganTox-NAM, MIT): " + parts.join(", ")) : "";
          });
        }
        const structureByCidCache = new Map();
        let activeMolRecord = null; // { cid, name, geometry, structure } | null (NO FALLBACK_MOL!)

        const RUNNABLE_CONTROLS = {
          "PANC-1": [{ id: "tahoe-plate5-dmso-ach-000164-v2", label: "Pooled PANC-1 Vehicle v2 (100 cells · plate-5 DMSO_TF)", short: "PANC-1 pooled v2 (100c)" }],
          "MIA PaCa-2": [{ id: "tahoe-plate5-dmso-ach-000601-v2", label: "Pooled MIA PaCa-2 Vehicle v2 (40 cells · plate-5 DMSO_TF)", short: "MIA PaCa-2 pooled v2 (40c)" }],
          "AsPC-1": [{ id: "tahoe-plate5-dmso-ach-000222-v2", label: "Pooled AsPC-1 Vehicle v2 (40 cells · plate-5 DMSO_TF)", short: "AsPC-1 pooled v2 (40c)" }],
          "A549": [{ id: "tahoe-default-a549-v1", label: "Untreated A549 Cell #0 (Tahoe idx 0 · 95_006_105-lib_1873)", short: "Untreated A549 Cell #0" }],
          "A-427": [{ id: "tahoe-plate5-dmso-ach-000757-v2", label: "Pooled A-427 Vehicle v2 (40 cells · plate-5 DMSO_TF)", short: "A-427 pooled v2 (40c)" }],
        };

        const descriptions = ${JSON.stringify(lineDescriptions)};
        function lineDescription(line) {
          return Object.hasOwn(descriptions,line.name) ? descriptions[line.name] : (line.organ ? line.organ + " cells" : "Lab-grown cells");
        }
        function lineLabel(line) { return lineDescription(line) + " — " + line.name; }

        function cellStory(name) {
          const meta = studioCatalog && studioCatalog.tahoe_lines.find(l => l.name === name);
          const line = lineLabel(meta || {name}) + ". ";
          const profiles = RUNNABLE_CONTROLS[name];
          if (!profiles) return line + "Its catalog record is available. To predict a response, the worker needs a verified gene-expression profile from this line before treatment.";
          return line + "The reference for new runs is " + profiles[0].short + ". CellGemma uses starting gene activity and the chosen compound and dose to predict which genes may change.";
        }
        let currentTopic = "cell";
        let cgCellTargets=[];
        let cgPulseTopic="", cgPulseAt=0;
        let cgTipGene="", cgTipAt=0;
        function showTopic(key, gene) {
          const prevTitle = el("lesson-title") ? el("lesson-title").textContent : "";
          const prevText = el("lesson-text") ? el("lesson-text").textContent : "";
          const changedEntity = currentTopic !== key;
          currentTopic=key;
          if (changedEntity) { cgPulseTopic = key; cgPulseAt = performance.now(); }
          if (gene && cgTipGene !== gene.gene) { cgTipGene = gene.gene; cgTipAt = performance.now(); }
          else if (!gene && key !== "genes") { cgTipGene = ""; }
          const name = el("st-cell").value, drug = el("st-drug").value.trim();
          const stories = {
            cell: [name === "PANC-1" ? "2. Starting cell — PANC-1" : "2. Starting cell — " + name, name === "PANC-1" && getActiveCanvasTier()==="full" && primaryState.cell===name && primaryState.full?.baseline_id==="tahoe-plate5-dmso-ach-000164-v2" ? "PANC-1 is a pancreatic cancer cell line grown in labs. This simulation starts from 100 untreated cells so CellGemma has a clean 'before' snapshot of every gene switch before the medicine arrives." : cellStory(name),"Choose a different cell line","#cell-chooser"],
            control: ["Starting profile","This is the cell's 'before' snapshot — the baseline gene activity before any medicine is added. A549 uses one reference cell; pancreatic lines pool untreated lab cells.","Inspect the starting profile","#st-control"],
            drug: drug.toLowerCase()==="furosemide" ? ["1. Medicine — Furosemide","Furosemide is an everyday 'water pill' used for fluid retention and high blood pressure. Here we feed its 3D chemical shape into CellGemma as an example to see what genes might respond (this simulation alone cannot tell if cells live or die).","Furosemide drug info · MedlinePlus","https://medlineplus.gov/druginfo/meds/a682858.html"] : ["1. Medicine — " + drug, drug + " is the selected medicine. The 3D molecule drawing shows its chemical structure; drag or use arrow keys to spin it.","Pick a different medicine","#st-drug"],
            dose: ["3. Dose — " + el("st-dose").value + " µM","A dose of " + el("st-dose").value + " micromolar (µM) is a tiny lab-dish concentration (millionths of a mole per liter). Higher and lower doses can flip completely different gene switches.","Change the dose","#st-dose"],
            model: ["4. CellGemma AI","Google’s open virtual-cell AI reads the starting cell, the medicine’s chemical shape, and the dose, then predicts which genes turn up or down. Pressing Replay loads saved results instantly (0 GPU used).","Read the plain-English guide","/guide"],
            genes: ["6. Gene response","Think of genes like dimmer switches inside the cell: green spikes predict a switch turning UP (more RNA), red spikes predict it turning DOWN, and longer spikes mean bigger predicted changes. Click any spike to inspect it.","Inspect all recorded genes","#cg-gene-table-wrap"],
            compare: ["Compare two cell lines","Keep the same medicine and dose, and compare how two different cancer cell lines respond side-by-side.","Open line comparison","#st-compare-cell"],
            evidence: ["5. Scan type — Speedrun vs Full","Speedrun is a fast 1-second scan across hundreds of drugs to spot leads. Full decoder is a deep gene-by-gene simulation on the most interesting hits. Real lab results (Tier 3) anchor both.","Open raw evidence tabs","#st-evidence-tabs"]
          };
          if(gene) stories.genes=[gene.gene,formatGeneDetail(gene),"Inspect all recorded genes","#cg-gene-table-wrap"];
          const row=stories[key];
          if(el("lesson-title").textContent!==row[0]) el("lesson-title").textContent=row[0];
          if(el("lesson-text").textContent!==row[1]) el("lesson-text").textContent=row[1];
          const link=el("lesson-link");link.textContent=row[2];link.href=row[3];
          const insBox = document.querySelector(".cg-inspector-box");
          if (insBox && (prevTitle !== row[0] || prevText !== row[1])) {
            insBox.classList.remove("cg-ins-flash");
            void insBox.offsetWidth;
            insBox.classList.add("cg-ins-flash");
          }
          if(el("cg-dose-pill")) el("cg-dose-pill").textContent = (el("st-dose").value || "0.5") + " \u00b5M";
          if(el("cg-ev-pill")) { const at = getActiveCanvasTier(); el("cg-ev-pill").textContent = at === "full" ? "Full" : at === "fast" ? "Speedrun" : "None"; }
          document.querySelectorAll("[data-topic]").forEach(b => b.setAttribute("aria-pressed",String(b.dataset.topic===currentTopic)));
        }
        function bindTopic(node,key) {
          if (!node) return;
          const inspect=()=>showTopic(key);
          node.addEventListener("pointerenter",inspect);
          node.addEventListener("focus",inspect);
          node.addEventListener("click",inspect);
        }
        document.querySelectorAll("[data-topic]").forEach(b=>bindTopic(b,b.dataset.topic));
        Object.entries({"st-cell":"cell","st-control":"control","st-drug":"drug","st-dose":"dose","st-compare-cell":"compare","cg-play":"model","cg-tier-fast":"evidence","cg-tier-full":"evidence","cg-export-csv":"genes","cg-full-version":"evidence","st-evidence-tabs":"evidence"}).forEach(([id,key])=>bindTopic(el(id),key));
        document.addEventListener("click",e=>{
          const link=e.target.closest("a");
          if(!link || link.getAttribute("href")!=="#cell-chooser" || e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
          e.preventDefault();
          const chooser=el("cell-chooser");
          const header=document.querySelector(".topbar");
          chooser.style.setProperty("--studio-anchor-offset",((header?.offsetHeight || 0)+12)+"px");
          el("st-cell").focus({preventScroll:true});
          chooser.scrollIntoView({block:"start"});
        });
        el("lesson-link").addEventListener("click",()=>{
          const h = el("lesson-link").hash;
          if (h === "#cg-gene-table-wrap" && el("cg-gene-table-wrap")) el("cg-gene-table-wrap").open = true;
          if ((h === "#st-control" || h === "#st-compare-cell") && el("st-advanced-chooser")) el("st-advanced-chooser").open = true;
          if (h === "#st-evidence-tabs" && el("home-evidence-details")) el("home-evidence-details").open = true;
        });
        function renderLineChoices() {
          const box=el("line-options");box.replaceChildren();
          const term=el("line-search").value.trim().toLowerCase();
          const lines=studioCatalog && studioCatalog.tahoe_lines || [];
          for (const line of lines.filter(l=>(lineLabel(l)+" "+l.organ+" "+l.depmap_id+" "+l.cellosaur_id).toLowerCase().includes(term))) {
            const b=document.createElement("button");b.type="button";b.textContent=lineLabel(line);
            const preview=()=>{el("line-preview").textContent=cellStory(line.name);};
            b.addEventListener("pointerenter",preview);b.addEventListener("focus",preview);
            b.addEventListener("click",()=>{el("st-cell").value=line.name;el("line-browser").open=false;el("st-cell").focus();loadStudio();});
            box.append(b);
          }
          if (!box.childElementCount) box.textContent=studioCatalog ? "No matching lines." : "Loading cell catalog…";
        }
        el("line-search").addEventListener("input",renderLineChoices);
        el("line-browser").addEventListener("toggle",()=>{if(el("line-browser").open)renderLineChoices();});
        function syncControlDropdown(cellName) {
          const sel = el("st-control");
          if (!sel) return;
          const opts = RUNNABLE_CONTROLS[cellName];
          const line = studioCatalog?.tahoe_lines.find(l=>l.name===cellName);
          const ref = el("cell-reference");
          ref.hidden=!line?.cellosaur_id;
          if(line?.cellosaur_id){
            ref.href="https://www.cellosaurus.org/"+encodeURIComponent(line.cellosaur_id);
            ref.textContent="Cellosaurus record · "+line.cellosaur_id;
          }
          el("lesson-cell-description").textContent=cellStory(cellName);showTopic(currentTopic);
          if (opts && opts.length) {
            sel.innerHTML = opts.map(function (o) { return '<option value="' + esc(o.id) + '">' + esc(o.label) + '</option>'; }).join("");
          } else {
            sel.innerHTML = '<option value="">Reference-only line (no runnable baseline asset yet)</option>';
          }
        }

        function findCatalogCompound(drugName) {
          if (!studioCatalog || !Array.isArray(studioCatalog.compounds)) return null;
          const q = String(drugName || "").trim().toLowerCase();
          return studioCatalog.compounds.find(function (c) { return String(c.name || "").trim().toLowerCase() === q; }) || null;
        }

        async function resolveActiveMolecule(drugName, fastRec) {
          const catEntry = findCatalogCompound(drugName);
          const cid = (fastRec && fastRec.pubchem_cid) ? Number(fastRec.pubchem_cid) : (catEntry ? Number(catEntry.cid) : null);
          if (!cid) {
            activeMolRecord = null;
            if (el("cg-mol-meta")) el("cg-mol-meta").textContent = "Structure: no cached CID geometry (no placeholder shown)";
            return;
          }
          if (structureByCidCache.has(cid)) {
            activeMolRecord = structureByCidCache.get(cid);
          } else {
            try {
              const r = await fetch("/assets/studio/structures/" + encodeURIComponent(cid) + ".json");
              if (r.ok) {
                const d = await r.json();
                structureByCidCache.set(cid, d);
                activeMolRecord = d;
              } else {
                activeMolRecord = null;
              }
            } catch (_) {
              activeMolRecord = null;
            }
          }
          if (el("cg-mol-meta")) {
            el("cg-mol-meta").textContent = activeMolRecord
              ? ("CID " + activeMolRecord.cid + " · " + activeMolRecord.geometry)
              : ("CID " + cid + " · no cached structure available");
          }
        }

        // Proportional gene-spokes geometry & hit testing (matches gene-spokes.mjs)
        function layoutSpokes(rows, opts) {
          if (!rows.length) return [];
          const max = opts.maximum != null ? opts.maximum : Math.max.apply(null, rows.map(function (r) { return Math.abs(r.value); }));
          return rows.map(function (row, i) {
            const angle = (i * 2 * Math.PI) / rows.length - Math.PI / 2;
            const dx = Math.cos(angle), dy = Math.sin(angle);
            const length = max > 0 ? (opts.span * Math.abs(row.value)) / max : 0;
            return {
              row: row,
              x1: opts.cx + opts.radius * dx,
              y1: opts.cy + opts.radius * dy,
              x2: opts.cx + (opts.radius + length) * dx,
              y2: opts.cy + (opts.radius + length) * dy,
              length: length,
            };
          });
        }
        function closestSpoke(bars, x, y, tolerance) {
          const tol = tolerance || 8;
          let best = null, bestDist = Infinity;
          for (let i = 0; i < bars.length; i++) {
            const bar = bars[i];
            const dx = bar.x2 - bar.x1, dy = bar.y2 - bar.y1;
            const t = Math.max(0, Math.min(1, ((x - bar.x1) * dx + (y - bar.y1) * dy) / (dx * dx + dy * dy || 1)));
            const d = Math.hypot(x - bar.x1 - t * dx, y - bar.y1 - t * dy);
            if (d <= tol && d < bestDist) { best = bar; bestDist = d; }
          }
          return best ? best.row : null;
        }

        const cgScene = el("scene");
        const cgCtx = cgScene ? cgScene.getContext("2d") : null;
        const cgReduced = window.matchMedia && window.matchMedia("(prefers-reduced-motion: reduce)");
        let cgYaw = 0.54, cgPitch = 0.28, cgPinnedGene = "", cgStarted = 0, cgBars = [], cgMolBox = null, cgDrag = null;

        let canvasTierPref = "${home ? "full" : "auto"}"; // "auto" | "fast" | "full" — driven by the tier toggle and evidence tabs
        function hasFullDecoded() { return Boolean(primaryState.full && Array.isArray(primaryState.full.decoded_genes) && primaryState.full.decoded_genes.length); }
        function getActiveCanvasTier() {
          if (canvasTierPref === "full" && hasFullDecoded()) return "full";
          if (canvasTierPref === "fast" && primaryState.fast) return "fast";
          if (primaryState.fast) return "fast";
          if (hasFullDecoded()) return "full";
          return null;
        }
        function fullRowObj(g) {
          return { gene: String(g.gene || "").toUpperCase(), value: Number(g.predicted_lfc ?? g.lfc ?? 0), unit: primaryState.full.expression_units || "log1p_normalized_delta", tier: "full",
            isOfficialDec: primaryState.full.lfc_method === "official_expression_decoder", ctrl_expr: g.ctrl_expr, predicted_expr: g.predicted_expr, rank: g.rank, direction: g.direction };
        }
        function allRecordedRows() {
          const tier = getActiveCanvasTier();
          if (tier === "fast") {
            const f = primaryState.fast, m = new Map();
            normGeneList(f.compact_genes && f.compact_genes.pathway_markers).forEach(function (x) { m.set(x.gene, { gene: x.gene, value: x.score, unit: "2-step logit delta", tier: "fast", src: "pathway_markers" }); });
            normGeneList(f.compact_genes && f.compact_genes.top_up).forEach(function (x, i) { m.set(x.gene, { gene: x.gene, value: x.score, unit: "2-step logit delta", tier: "fast", src: "top_up", rank: i + 1, direction: "up" }); });
            normGeneList(f.compact_genes && f.compact_genes.top_down).forEach(function (x, i) { m.set(x.gene, { gene: x.gene, value: x.score, unit: "2-step logit delta", tier: "fast", src: "top_down", rank: i + 1, direction: "down" }); });
            return Array.from(m.values());
          }
          if (tier === "full") return (primaryState.full.decoded_genes || []).map(fullRowObj);
          return [];
        }
        let geneTableSort = { key: "abs", dir: -1 };
        function renderGeneTable() {
          const box = el("cg-gene-table-body");
          if (!box) return;
          const q = (el("cg-gene-search").value || "").trim().toUpperCase();
          let rows = allRecordedRows();
          el("cg-gene-count").textContent = getActiveCanvasTier() === "full" ? new Set(rows.map(r=>r.gene)).size+" distinct genes · "+rows.length+" saved entries" : rows.length+" recorded genes · 2-step logit";
          if (q) rows = rows.filter(function (r) { return r.gene.indexOf(q) >= 0; });
          const k = geneTableSort.key, d = geneTableSort.dir;
          rows.sort(function (a, b) {
            if (k === "gene") return d * a.gene.localeCompare(b.gene);
            if (k === "rank") return d * (Number(a.rank ?? 1e9) - Number(b.rank ?? 1e9));
            if (k === "value") return d * (a.value - b.value);
            return d * (Math.abs(a.value) - Math.abs(b.value));
          });
          box.innerHTML = rows.slice(0, 400).map(function (r,i) {
            const col = r.value >= 0 ? "var(--up)" : "var(--down)";
            const extra = r.tier === "full"
              ? ('<td class="mono">' + (r.ctrl_expr != null ? Number(r.ctrl_expr).toFixed(4) : "—") + '</td><td class="mono">' + (r.predicted_expr != null ? Number(r.predicted_expr).toFixed(4) : "—") + '</td>')
              : ('<td class="mono muted" colspan="2">' + esc(r.src || "") + '</td>');
            return '<tr class="clickable-row" data-row="' + i + '" data-gene="' + esc(r.gene) + '" tabindex="0"><td><strong>' + esc(r.gene) + '</strong></td><td class="mono">' + esc(r.direction || (r.value >= 0 ? "up" : "down")) + (r.rank ? " #" + esc(r.rank) : "") + '</td><td class="mono" style="color:' + col + ';">' + cgSigned(r.value) + '</td>' + extra + '</tr>';
          }).join("") || '<tr><td colspan="5" class="muted">No matching genes.</td></tr>';
          box.querySelectorAll("tr[data-gene]").forEach(function (tr) {
            const pick = function () { const r = rows[Number(tr.dataset.row)]; if (r) cgPinGene(r); };
            tr.addEventListener("pointerenter", pick);
            tr.addEventListener("focus", pick);
            tr.addEventListener("click", pick);
            tr.addEventListener("keydown", function (e) { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); pick(); } });
          });
        }
        function syncTierControls() {
          const t = getActiveCanvasTier();
          const fb = el("cg-tier-fast"), ub = el("cg-tier-full");
          if (fb) { fb.disabled = !primaryState.fast; fb.classList.toggle("studio-tab-active", t === "fast"); fb.setAttribute("aria-pressed", String(t === "fast")); }
          if (ub) { ub.disabled = !hasFullDecoded(); ub.classList.toggle("studio-tab-active", t === "full"); ub.setAttribute("aria-pressed", String(t === "full")); }
          const vs = el("cg-full-version");
          const cands = primaryState.fullCandidates || [];
          if (vs) {
            vs.style.display = (t === "full" && cands.length > 1) ? "inline-block" : "none";
            vs.innerHTML = cands.map(function (c) { return '<option value="' + esc(c.id) + '"' + (primaryState.full && c.id === primaryState.full.id ? " selected" : "") + '>' + esc(c.id) + ' · ' + esc(c.baseline_id || "default baseline") + '</option>'; }).join("");
          }
          renderGeneTable();
        }
        function setCanvasTier(t) {
          canvasTierPref = t;
          cgSyncStage(window.appState.stageMode === "after" || true);
        }

        function cgGeneList() {
          const tier = getActiveCanvasTier();
          if (tier === "fast") {
            const up = normGeneList(primaryState.fast.compact_genes && primaryState.fast.compact_genes.top_up).slice(0, 6)
              .map(function (g) { return { gene: g.gene, value: g.score, unit: "2-step logit delta", tier: "fast" }; });
            const dn = normGeneList(primaryState.fast.compact_genes && primaryState.fast.compact_genes.top_down).slice(0, 6)
              .map(function (g) { return { gene: g.gene, value: g.score, unit: "2-step logit delta", tier: "fast" }; });
            return up.concat(dn);
          }
          if (tier === "full") {
            const dg = primaryState.full.decoded_genes || [];
            const isOfficialDec = primaryState.full.lfc_method === "official_expression_decoder";
            const unit = primaryState.full.expression_units || "log1p_normalized_delta";
            const up = dg.filter(function (g) { return String(g.direction || "").toLowerCase() === "up"; })
              .sort(function (a, b) { return Number(a.rank ?? 99999) - Number(b.rank ?? 99999); }).slice(0, 6)
              .map(fullRowObj);
            const dn = dg.filter(function (g) { return String(g.direction || "").toLowerCase() === "down"; })
              .sort(function (a, b) { return Number(a.rank ?? 99999) - Number(b.rank ?? 99999); }).slice(0, 6)
              .map(fullRowObj);
            return up.concat(dn);
          }
          return [];
        }

        function cgSigned(v) { return Number(v) > 0 ? ("+" + Number(v).toFixed(2)) : Number(v).toFixed(2); }
        function formatGeneDetail(g) {
          if (g.tier === "full") {
            const pctPart = g.isOfficialDec ? (" (" + (Math.expm1(g.value) >= 0 ? "+" : "") + (100 * Math.expm1(g.value)).toFixed(1) + "% on 1+norm scale)") : "";
            const exprPart = (g.ctrl_expr != null && g.predicted_expr != null) ? (" · ctrl=" + Number(g.ctrl_expr).toFixed(3) + " -> pred=" + Number(g.predicted_expr).toFixed(3)) : "";
            const rankPart = g.rank != null ? (" · rank " + g.rank + " " + (g.direction || "")) : "";
            return g.gene + rankPart + " · Δ " + (g.value >= 0 ? "+" : "") + Number(g.value).toFixed(4) + " " + g.unit + pctPart + exprPart + " · " + primaryState.cell + " · " + primaryState.drug + " · " + primaryState.dose + " µM · receipt " + (primaryState.full ? primaryState.full.id : "");
          }
          const f = primaryState.fast;
          return g.gene + " · " + cgSigned(g.value) + " signed 2-step logit score · " + (f ? (f.cell_name + " · " + f.drug_name + " · " + f.dose_um + " µM · baseline=" + (f.baseline_id || "default")) : "");
        }

        function cgPinGene(g, animateDetail=true) {
          const prevGene = cgPinnedGene;
          cgPinnedGene = g.gene;
          if (prevGene !== g.gene) {
            cgTipGene = g.gene;
            cgTipAt = performance.now();
          }
          const detailEl = el("cg-detail");
          if (detailEl) {
            const nextTxt = formatGeneDetail(g);
            const changed = detailEl.textContent !== nextTxt;
            detailEl.innerHTML = '<span class="cg-detail-txt">' + esc(nextTxt) + '</span>';
            if (animateDetail && changed) {
              detailEl.classList.remove("cg-ins-flash");
              void detailEl.offsetWidth;
              detailEl.classList.add("cg-ins-flash");
            }
          }
          const box = el("cg-genes");
          if (box) {
            Array.from(box.children).forEach(function (b) {
              b.setAttribute("aria-pressed", String(b.getAttribute("data-gene") === cgPinnedGene));
            });
          }
        }

        function exportRecordedGenesCsv() {
          const tier = getActiveCanvasTier();
          if (!tier) return;
          const lines = ["gene,value,unit,direction,source_tier,cell_line,compound,dose_um,receipt_id"];
          if (tier === "fast") {
            const f = primaryState.fast;
            const all = new Map();
            normGeneList(f.compact_genes && f.compact_genes.pathway_markers).forEach(function (x) { all.set(x.gene, x.score); });
            normGeneList(f.compact_genes && f.compact_genes.top_up).forEach(function (x) { all.set(x.gene, x.score); });
            normGeneList(f.compact_genes && f.compact_genes.top_down).forEach(function (x) { all.set(x.gene, x.score); });
            all.forEach(function (val, sym) {
              lines.push([sym, val, "2-step_logit_delta", val >= 0 ? "up" : "down", "tier1_fast_screen", f.cell_name, '"' + String(f.drug_name).replace(/"/g, '""') + '"', f.dose_um, f.exp_key].join(","));
            });
          } else {
            const full = primaryState.full;
            (full.decoded_genes || []).forEach(function (g) {
              const v = Number(g.predicted_lfc ?? g.lfc ?? 0);
              lines.push([g.gene, v, full.expression_units || "log1p_normalized_delta", g.direction || (v >= 0 ? "up" : "down"), "tier2_full_decoder", primaryState.cell, '"' + String(primaryState.drug).replace(/"/g, '""') + '"', primaryState.dose, full.id].join(","));
            });
          }
          const blob = new Blob([lines.join("\\n")], { type: "text/csv;charset=utf-8;" });
          const a = document.createElement("a");
          a.href = URL.createObjectURL(blob);
          a.download = "vcah_" + primaryState.cell + "_" + primaryState.drug.replace(/[^a-z0-9]+/gi, "_") + "_" + primaryState.dose + "uM.csv";
          a.click();
        }

        function cgSyncStage(after) {
          const tier = getActiveCanvasTier();
          const hasExact = Boolean(tier);
          const showAfter = Boolean(after && hasExact);
          window.appState.stageMode = showAfter ? "after" : "before";
          cgStarted = performance.now();
          cgPinnedGene = "";
          cgBars = [];

          const playBtn = el("cg-play");
          const csvBtn = el("cg-export-csv");
          const recLink = el("cg-receipt-link");
          const genesBox = el("cg-genes");
          genesBox.replaceChildren();
          const reading=el("cg-reading");
          reading.hidden=!showAfter;
          if(showAfter) reading.textContent=tier==="full"
            ? "Each bar shows a predicted change from the starting cells. The diagram shows up to six of the model’s highest-ranked genes in each direction. Bar length shows the size of the predicted change. Open All recorded genes to explore the rest of the saved results."
            : "Each bar shows a fast-screen ranking score. The diagram highlights up to six genes in each direction. A longer bar means a larger model score. Use the full decoder to see estimated changes in gene expression.";

          showTopic(currentTopic);
          if (!hasExact) {
            playBtn.disabled = true;
            playBtn.textContent = "No exact saved receipt";
            csvBtn.disabled = true;
            recLink.style.display = "none";
            el("cg-heading").textContent = "Baseline View · No exact receipt for " + primaryState.drug + " in " + primaryState.cell + " (" + primaryState.dose + " µM)";
            el("cg-detail").textContent = primaryState.fetchError
              ? primaryState.fetchError
              : "No exact saved Fast or Full receipt at " + primaryState.dose + " µM. Use the gap panel below to request it or switch to an available dose.";
            return;
          }

          syncTierControls();
          playBtn.disabled = false;
          csvBtn.disabled = false;
          playBtn.textContent = showAfter ? "Return to baseline" : "Replay prediction";
          recLink.href = tier === "fast"
            ? ("/screen/" + encodeURIComponent(primaryState.fast.exp_key))
            : ("/atlas?task=" + encodeURIComponent(primaryState.full.id));
          recLink.style.display = "inline-block";
          el("cg-heading").textContent = (showAfter ? "Predicted Response" : "Baseline View") + " · " + primaryState.drug + " in " + primaryState.cell + " (" + primaryState.dose + " µM · " + (tier === "fast" ? "Tier 1 Speedrun" : "Tier 2 Full Decoder") + ")";
          el("cg-detail").textContent = showAfter
            ? "Select a gene bar or gene name to read its saved score."
            : "Click Replay prediction to animate proportional up/down gene bars (0 GPU time).";

          if (showAfter) {
            cgGeneList().forEach(function (g) {
              const b = document.createElement("button");
              b.type = "button";
              b.setAttribute("data-gene", g.gene);
              b.textContent = g.gene + " " + cgSigned(g.value);
              b.setAttribute("aria-pressed", "false");
              const inspect=()=>cgPinGene(g);
              b.addEventListener("pointerenter",inspect);
              b.addEventListener("focus",inspect);
              b.addEventListener("click",inspect);
              genesBox.appendChild(b);
            });
            const firstGene = cgGeneList()[0];
            if (${home} && firstGene) cgPinGene(firstGene,false);
          }
        }
        function cgCaption(x, y, title, color) {
          cgCtx.fillStyle = color;
          cgCtx.font = "600 14px system-ui, sans-serif";
          cgCtx.textAlign = "center";
          cgCtx.fillText(title, x, y);
        }
        function cgRender(time) {
          if (!cgCtx || typeof drawLivingCell !== "function") {
            requestAnimationFrame(cgRender);
            return;
          }
          const width = Math.max(300, cgScene.clientWidth || 960), mobile = width < 700;
          const W = mobile ? 400 : 1120, H = mobile ? 540 : 318;
          const rawH = Math.round((width / W) * H);
          const h = mobile ? rawH : Math.min(rawH, 332);
          const scale = Math.min(width / W, h / H);
          const offsetX = Math.max(0, (width - W * scale) / 2);
          const dpr = Math.min(window.devicePixelRatio || 1, 2);
          if (cgScene.width !== Math.round(width * dpr) || cgScene.height !== Math.round(h * dpr)) {
            cgScene.width = Math.round(width * dpr);
            cgScene.height = Math.round(h * dpr);
            cgScene.style.height = h + "px";
          }
          cgCtx.setTransform(dpr, 0, 0, dpr, 0, 0);
          cgCtx.clearRect(0, 0, width, h);
          const isDark = document.documentElement.dataset.theme === "dark";
          const pal = isDark ? THEMES.dark : THEMES.light;
          drawAmbientGeodesicBackdrop(cgCtx, width, h, pal);
          cgCtx.setTransform(scale * dpr, 0, 0, scale * dpr, offsetX * dpr, 0);
          const x = mobile ? 230 : 235, y = mobile ? 102 : 146, r = mobile ? 60 : 80;
          const outX = mobile ? 205 : 877, outY = mobile ? 392 : y;
          cgCellTargets = [{x:x,y:y,r:r,key:"cell"},{x:outX,y:outY,r:r,key:"genes"}];
          const phase = (cgReduced && cgReduced.matches) ? 0 : time * 0.0008;
          const pulseElapsed = (cgReduced && cgReduced.matches) ? 9999 : (performance.now() - cgPulseAt);
          const pulseWave = pulseElapsed >= 0 && pulseElapsed < 440 ? Math.sin((pulseElapsed / 440) * Math.PI) : 0;
          const topicPulse = (t) => (cgPulseTopic === t ? pulseWave : 0);

          function drawHighlightRing(cx, cy, rad, color, active, p) {
            if (!active) return;
            cgCtx.save();
            cgCtx.beginPath();
            cgCtx.arc(cx, cy, rad + 6 + p * 8, 0, Math.PI * 2);
            cgCtx.strokeStyle = color;
            cgCtx.lineWidth = 2.4 + p * 2.4;
            cgCtx.globalAlpha = 0.55 + p * 0.45;
            cgCtx.stroke();
            cgCtx.restore();
          }

          const cellScale = 1 + 0.08 * topicPulse("cell");
          cgCtx.save();
          if (cellScale !== 1) { cgCtx.translate(x, y); cgCtx.scale(cellScale, cellScale); cgCtx.translate(-x, -y); }
          drawLivingCell(cgCtx, x, y, r, "untreated", phase, 1, pal);
          for (const p of BASELINE_PEARLS) {
            drawAtomSphere(cgCtx, x + Math.cos(p.a) * p.d * r, y + Math.sin(p.a) * p.d * r, 3.2, "#cbd5e1", "#64748b", "#1e293b");
          }
          drawHighlightRing(x, y, r, isDark ? "#fbbf24" : "#d97706", currentTopic === "cell", topicPulse("cell"));
          cgCtx.restore();

          const mx = mobile ? 75 : 93, my = mobile ? 80 : 114, mr = mobile ? 46 : 52;
          cgCellTargets.push({x:mx,y:my,r:mr,key:"drug"});
          cgMolBox = { x: mx, y: my, r: mr, scale: scale, offsetX: offsetX };
          const molScale = 1 + 0.14 * topicPulse("drug");
          cgCtx.save();
          if (molScale !== 1) { cgCtx.translate(mx, my); cgCtx.scale(molScale, molScale); cgCtx.translate(-mx, -my); }
          cgCtx.beginPath();
          cgCtx.arc(mx, my, mr, 0, Math.PI * 2);
          cgCtx.fillStyle = isDark ? "#0c1c33" : "#eef6ff";
          cgCtx.fill();
          cgCtx.strokeStyle = currentTopic === "drug" ? (isDark ? "#38bdf8" : "#0284c7") : (isDark ? "#498ee1" : "#3b82f6");
          cgCtx.lineWidth = currentTopic === "drug" ? 2.8 : 1.2;
          cgCtx.stroke();
          cgCtx.lineWidth = 1;
          if (activeMolRecord && activeMolRecord.structure) {
            const is3d = String(activeMolRecord.geometry || "").toLowerCase().indexOf("3d") >= 0;
            draw3DMoleculeInside(cgCtx, mx, my, mr, activeMolRecord.structure, is3d ? cgYaw : 0, is3d ? cgPitch : 0, is3d);
          } else {
            cgCtx.fillStyle = isDark ? "#94a3b8" : "#475569";
            cgCtx.font = "600 11px system-ui, sans-serif";
            cgCtx.textAlign = "center";
            cgCtx.fillText("No cached", mx, my - 4);
            cgCtx.fillText("structure", mx, my + 12);
          }
          drawHighlightRing(mx, my, mr, isDark ? "#38bdf8" : "#0284c7", currentTopic === "drug", topicPulse("drug"));
          cgCtx.restore();
          if (activeMolRecord && activeMolRecord.structure) {
            const is3d = String(activeMolRecord.geometry || "").toLowerCase().indexOf("3d") >= 0;
            cgCaption(mx, my + mr + 20, (primaryState.drug || "Compound").slice(0, 22), isDark ? "#93c5fd" : "#0369a1");
            cgCtx.fillStyle = isDark ? "#94a3b8" : "#475569";
            cgCtx.font = "10.5px monospace";
            cgCtx.textAlign = "center";
            cgCtx.fillText(is3d ? "3D conformer" : "2D diagram (flat)", mx, my + mr + 34);
          } else {
            cgCaption(mx, my + mr + 20, (primaryState.drug || "Compound").slice(0, 22), isDark ? "#94a3b8" : "#475569");
          }

          const midX = mobile ? 203 : 557, midY = mobile ? 242 : y;
          cgCellTargets.push({x:midX,y:midY,r:mobile?56:72,key:"model"});
          const eng = getEngineBoxMetrics(W, H, midX, midY);
          const modelScale = 1 + 0.06 * topicPulse("model");
          cgCtx.save();
          if (modelScale !== 1) { cgCtx.translate(midX, midY); cgCtx.scale(modelScale, modelScale); cgCtx.translate(-midX, -midY); }
          drawCellGemmaEngine(cgCtx, eng, midX, midY, mobile ? midX - 112 : x + r + 8, mobile ? midX + 115 : outX - r - 36, r, time, pal);
          if (currentTopic === "model") {
            const pad = 6 + topicPulse("model") * 5;
            cgCtx.strokeStyle = isDark ? "#38bdf8" : "#0284c7";
            cgCtx.lineWidth = 2.5 + topicPulse("model") * 2;
            cgCtx.strokeRect(eng.x - pad, eng.y - pad, eng.w + pad * 2, eng.h + pad * 2);
            cgCtx.lineWidth = 1;
          }
          cgCtx.restore();

          // Highlight Dose (input arrow) or Evidence (output arrows) directly on the canvas
          if (!mobile && currentTopic === "dose") {
            const p = topicPulse("dose");
            const dx = (x + r + 8 + eng.x) / 2;
            cgCtx.save();
            cgCtx.fillStyle = isDark ? "rgba(56,189,248,0.22)" : "rgba(2,132,199,0.14)";
            cgCtx.strokeStyle = isDark ? "#38bdf8" : "#0284c7";
            cgCtx.lineWidth = 2 + p * 1.5;
            cgCtx.beginPath();
            cgCtx.roundRect(dx - 44 - p * 4, y - 34 - p * 2, 88 + p * 8, 24 + p * 4, 12);
            cgCtx.fill(); cgCtx.stroke();
            cgCtx.fillStyle = isDark ? "#e0f2fe" : "#0c4a6e";
            cgCtx.font = "700 11.5px monospace";
            cgCtx.textAlign = "center";
            cgCtx.fillText((el("st-dose").value || "0.5") + " µM", dx, y - 18);
            cgCtx.restore();
          }
          if (!mobile && currentTopic === "evidence") {
            const p = topicPulse("evidence");
            const ex = (eng.x + eng.w + outX - r - 36) / 2;
            const at = getActiveCanvasTier();
            const lbl = at === "full" ? "Tier 2 · Full" : at === "fast" ? "Tier 1 · Fast" : "No receipt";
            cgCtx.save();
            cgCtx.fillStyle = isDark ? "rgba(52,211,153,0.22)" : "rgba(5,150,105,0.14)";
            cgCtx.strokeStyle = isDark ? "#34d399" : "#059669";
            cgCtx.lineWidth = 2 + p * 1.5;
            cgCtx.beginPath();
            cgCtx.roundRect(ex - 52 - p * 4, y - 46 - p * 2, 104 + p * 8, 24 + p * 4, 12);
            cgCtx.fill(); cgCtx.stroke();
            cgCtx.fillStyle = isDark ? "#d1fae5" : "#065f46";
            cgCtx.font = "700 11px monospace";
            cgCtx.textAlign = "center";
            cgCtx.fillText(lbl, ex, y - 30);
            cgCtx.restore();
          }

          const tier = getActiveCanvasTier();
          const after = window.appState.stageMode === "after" && Boolean(tier);
          cgBars = [];
          const geneScale = 1 + 0.06 * topicPulse("genes");
          cgCtx.save();
          if (geneScale !== 1) { cgCtx.translate(outX, outY); cgCtx.scale(geneScale, geneScale); cgCtx.translate(-outX, -outY); }
          if (after) {
            const reveal = (cgReduced && cgReduced.matches) ? 1 : Math.min(1, (time - cgStarted) / 450);
            drawLivingCell(cgCtx, outX, outY, r, "predicted", phase + 1.5, 1, pal);
            const gl = cgGeneList();
            const span = (mobile ? 42 : 46) * reveal;
            cgBars = layoutSpokes(gl, { cx: outX, cy: outY, radius: r + 2, span: Math.max(8, span) });
            const activeSym = cgPinnedGene;
            cgBars.forEach(function (bar) {
              const g = bar.row;
              const isAct = g.gene === activeSym;
              const isPos = g.value >= 0;
              cgCtx.beginPath();
              cgCtx.moveTo(bar.x1, bar.y1);
              cgCtx.lineTo(bar.x2, bar.y2);
              cgCtx.lineWidth = isAct ? 5.5 : 3.4;
              cgCtx.lineCap = "round";
              cgCtx.strokeStyle = isPos ? (isAct ? "#6ee7b7" : "#319e85") : (isAct ? "#fda4af" : "#b45d78");
              cgCtx.stroke();
              cgCtx.lineWidth = 1;
              if (isAct) {
                const tipEl = g.gene === cgTipGene ? (time - cgTipAt) : 9999;
                const tipPulse = (cgReduced && cgReduced.matches) || tipEl < 0 || tipEl > 520 ? 0 : Math.sin((tipEl / 520) * Math.PI);
                cgCtx.beginPath();
                cgCtx.arc(bar.x2, bar.y2, 11.5 + tipPulse * 4.5, 0, Math.PI * 2);
                cgCtx.strokeStyle = isDark ? "#ffffff" : (isPos ? "#047857" : "#be123c");
                cgCtx.lineWidth = 2 + tipPulse * 1.4;
                cgCtx.stroke();
                cgCtx.lineWidth = 1;
              }
              const tipBoost = isAct && g.gene === cgTipGene && !(cgReduced && cgReduced.matches) && (time - cgTipAt) >= 0 && (time - cgTipAt) <= 520
                ? Math.sin(((time - cgTipAt) / 520) * Math.PI) * 2.2 : 0;
              drawJewelOrb(cgCtx, bar.x2, bar.y2, (isAct ? 8.8 : 6.8) + tipBoost, isPos, isAct, pal, isPos ? "+" : "−");
            });
          } else {
            drawBlueprintPlaceholderCell(cgCtx, outX, outY, r, pal);
          }
          drawHighlightRing(outX, outY, r + 4, isDark ? "#34d399" : "#059669", currentTopic === "genes", topicPulse("genes"));
          cgCtx.restore();
          const ctrlInfo = RUNNABLE_CONTROLS[primaryState.cell] && RUNNABLE_CONTROLS[primaryState.cell][0];
          cgCaption(x, y + r + 26, ctrlInfo ? ctrlInfo.short : (primaryState.cell + " (reference)"), isDark ? "#f8c869" : "#b45309");
          cgCaption(outX, outY + r + 68, after ? ("Predicted (" + (tier === "fast" ? "Speedrun logits" : "Full log1p Δ") + ")") : (tier ? "Awaiting replay" : "No exact receipt"), isDark ? "#71dfcc" : "#047857");
          requestAnimationFrame(cgRender);
        }
        if (cgScene) {
          function cgCoords(e) {
            const b = cgScene.getBoundingClientRect();
            const sc = (cgMolBox && cgMolBox.scale) || 1;
            const ox = (cgMolBox && cgMolBox.offsetX) || 0;
            return { x: (e.clientX - b.left - ox) / sc, y: (e.clientY - b.top) / sc };
          }
          function handleLessonPoint(e) {
            if (!cgMolBox || cgDrag) return;
            const p=cgCoords(e);
            const region=cgCellTargets.find(q=>Math.hypot(q.x-p.x,q.y-p.y)<=q.r);
            const gene=closestSpoke(cgBars,p.x,p.y,12);
            if(gene) {
              if(cgPinnedGene!==gene.gene) cgPinGene(gene, true);
            } else if(region && currentTopic!==region.key) showTopic(region.key);
          }
          cgScene.addEventListener("pointermove",handleLessonPoint);
          cgScene.addEventListener("pointerdown",handleLessonPoint);
          cgScene.addEventListener("pointerdown", function (e) {
            if (!cgMolBox) return;
            const p = cgCoords(e);
            const is3d = activeMolRecord && String(activeMolRecord.geometry || "").toLowerCase().indexOf("3d") >= 0;
            if (is3d && Math.hypot(p.x - cgMolBox.x, p.y - cgMolBox.y) <= cgMolBox.r) {
              cgScene.setPointerCapture && cgScene.setPointerCapture(e.pointerId);
              cgDrag = { x: e.clientX, y: e.clientY };
              return;
            }
            const hit = closestSpoke(cgBars, p.x, p.y, 12);
            if (hit) cgPinGene(hit);
          });
          cgScene.addEventListener("pointermove", function (e) {
            if (cgDrag) {
              cgYaw += (e.clientX - cgDrag.x) * 0.015;
              cgPitch += (e.clientY - cgDrag.y) * 0.015;
              cgDrag = { x: e.clientX, y: e.clientY };
              return;
            }
            if (!cgMolBox) return;
            const p = cgCoords(e);
            const hit = closestSpoke(cgBars, p.x, p.y, 12);
            const is3d = activeMolRecord && String(activeMolRecord.geometry || "").toLowerCase().indexOf("3d") >= 0;
            const overMol = is3d && Math.hypot(p.x - cgMolBox.x, p.y - cgMolBox.y) <= cgMolBox.r;
            cgScene.style.cursor = hit ? "pointer" : (overMol ? "grab" : "default");
          });
          cgScene.addEventListener("pointerup", function () { cgDrag = null; });
          cgScene.addEventListener("pointercancel", function () { cgDrag = null; });
          cgScene.addEventListener("keydown", function (e) {
            if (["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown"].includes(e.key)) {
              e.preventDefault();
              if (e.key === "ArrowLeft") cgYaw -= 0.2;
              if (e.key === "ArrowRight") cgYaw += 0.2;
              if (e.key === "ArrowUp") cgPitch -= 0.2;
              if (e.key === "ArrowDown") cgPitch += 0.2;
            }
          });
        }
        el("cg-play").addEventListener("click", function () {
          cgSyncStage(window.appState.stageMode === "before");
        });
        el("cg-export-csv").addEventListener("click", exportRecordedGenesCsv);
        el("cg-tier-fast").addEventListener("click", function () { setCanvasTier("fast"); });
        el("cg-tier-full").addEventListener("click", function () { setCanvasTier("full"); });
        el("cg-gene-search").addEventListener("input", renderGeneTable);
        document.querySelectorAll("#cg-gene-table-wrap th[data-sort]").forEach(function (th) {
          th.addEventListener("click", function () {
            const k = th.getAttribute("data-sort");
            geneTableSort = { key: k, dir: geneTableSort.key === k ? -geneTableSort.dir : (k === "gene" || k === "rank" ? 1 : -1) };
            renderGeneTable();
          });
        });
        el("cg-full-version").addEventListener("change", function () {
          const id = el("cg-full-version").value;
          const c = (primaryState.fullCandidates || []).find(function (x) { return x.id === id; });
          if (c) { primaryState.full = c; canvasTierPref = "full"; cgSyncStage(true); renderEvidenceTabs(); }
        });
        fetch("/assets/studio/index.json").then(function (r) { return r.ok ? r.json() : null; }).then(function (cat) {
          studioCatalog = cat;
          if (cat && Array.isArray(cat.compounds) && el("st-drug-list")) {
            el("st-drug-list").innerHTML = cat.compounds.map(function (c) {
              return '<option value="' + esc(c.name) + '">CID ' + esc(c.cid) + ' · ' + esc(c.geometry) + '</option>';
            }).join("");
          }
          if (cat && Array.isArray(cat.tahoe_lines) && el("st-ref-lines-group")) {
            const runnableSet = new Set(Object.keys(RUNNABLE_CONTROLS).map(n => n.toUpperCase()));
            el("st-ref-lines-group").innerHTML = cat.tahoe_lines
              .filter(function (l) { return !runnableSet.has(String(l.name || "").toUpperCase()); })
              .map(function (l) {
                return '<option value="' + esc(l.name) + '">' + esc(lineLabel(l)) + '</option>' ;
              }).join("");
          }
          if(el("line-browser").open)renderLineChoices();
          if (delayedCell && Array.from(el("st-cell").options).some(o=>o.value===delayedCell)) { el("st-cell").value=delayedCell; delayedCell=null; loadStudio(); }
          else { syncControlDropdown(el("st-cell").value); resolveActiveMolecule(primaryState.drug, primaryState.fast); }
        }).catch(function () {
          if(delayedCell) el("st-status-bar").textContent="The catalog could not load. Refresh to look up this cell line.";
        });
        requestAnimationFrame(cgRender);

        function parseDoseUm(str) {
          if (str === null || str === undefined) return null;
          if (typeof str === "number" && Number.isFinite(str)) return str;
          const m = String(str).match(/([0-9]+(?:\\.[0-9]+)?)\\s*(?:u|µ|μ)?m\\b/i);
          return m ? Number(m[1]) : null;
        }

        function sameDose(a, b) {
          if (a === null || a === undefined || b === null || b === undefined) return false;
          const na = Number(a), nb = Number(b);
          return Number.isFinite(na) && Number.isFinite(nb) && Math.abs(na - nb) < 1e-4;
        }

        function extractExactSingleDrug(label) {
          const s = String(label || "").trim();
          if (!s || s.indexOf("+") >= 0) return "";
          return s
            .replace(/\\s*\\([^)]*\\)\\s*/g, " ")
            .replace(/\\b[0-9]+(?:\\.[0-9]+)?\\s*(?:u|µ|μ)?m\\b/gi, "")
            .replace(/\\b(?:speedrun|v1|v2|tahoe|plate5|dmso|control)\\b/gi, "")
            .replace(/\\s+/g, " ")
            .trim()
            .toLowerCase();
        }

        function normGeneList(arr) {
          return (arr || []).map(function (item) {
            if (Array.isArray(item)) return { gene: String(item[0] || "").toUpperCase(), score: Number(item[1]) };
            return { gene: String((item && item.gene) || "").toUpperCase(), score: Number(item && item.score) };
          }).filter(function (x) { return x.gene; });
        }

        function buildMarkerMap(fastRec) {
          const m = new Map();
          if (!fastRec || !fastRec.compact_genes) return m;
          const cg = fastRec.compact_genes;
          normGeneList(cg.pathway_markers).forEach(function (x) { m.set(x.gene, { score: x.score, source: "pathway_markers" }); });
          normGeneList(cg.top_up).forEach(function (x) { m.set(x.gene, { score: x.score, source: "top_up" }); });
          normGeneList(cg.top_down).forEach(function (x) { m.set(x.gene, { score: x.score, source: "top_down" }); });
          return m;
        }

        async function fetchConditionReceipts(cell, drug, dose) {
          const targetDose = Number(dose);
          const targetDrug = String(drug || "").trim().toLowerCase();
          const targetCell = String(cell || "").trim().toUpperCase();
          const relatedOtherDose = [];

          let scJson, atlJson;
          try {
            const [scResp, atlResp] = await Promise.all([
              fetch("/api/screens?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drug) + "&limit=100"),
              fetch("/api/atlas?limit=500"),
            ]);
            if (!scResp.ok || !atlResp.ok) {
              return { cell, drug, dose: targetDose, fast: null, full: null, wetlab: null, relatedOtherDose: [], fetchError: "Receipt API returned HTTP " + (!scResp.ok ? scResp.status : atlResp.status) + " — cannot verify gap; please retry." };
            }
            scJson = await scResp.json();
            atlJson = await atlResp.json();
          } catch (err) {
            return { cell, drug, dose: targetDose, fast: null, full: null, wetlab: null, relatedOtherDose: [], fetchError: "Network error loading receipts (" + String(err) + ") — cannot verify gap; please retry." };
          }

          if (!wetlabCache) {
            try {
              const wr = await fetch("/assets/data/wetlab_profiles.json");
              wetlabCache = wr.ok ? await wr.json() : { profiles: [] };
            } catch (_) {
              wetlabCache = { profiles: [] };
            }
          }

          // 1. Exact Fast Speedrun match (exact cell + exact canonical drug name + exact dose; NO fallback to entries[0]!)
          const sameLineDrugFast = (scJson.entries || []).filter(function (e) {
            return String(e.cell_name || "").trim().toUpperCase() === targetCell &&
                   String(e.drug_name || "").trim().toLowerCase() === targetDrug;
          });
          const fastMatch = sameLineDrugFast.find(function (e) { return sameDose(e.dose_um, targetDose); }) || null;
          sameLineDrugFast.forEach(function (e) {
            if (!sameDose(e.dose_um, targetDose)) {
              relatedOtherDose.push({ tier: "Tier 1 Fast", label: e.drug_name + " (" + e.dose_um + " uM)", dose_um: e.dose_um, url: "/screen/" + encodeURIComponent(e.exp_key), studioUrl: "/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(e.drug_name) + "&dose=" + encodeURIComponent(e.dose_um) });
            }
          });

          // 2. Exact Full Decoder match (exact cell + exact single-drug name, no combos/substrings + exact parsed dose)
          const tasks = atlJson.tasks || atlJson.results || [];
          const sameLineDrugFull = tasks.filter(function (t) {
            return String(t.cell_context || "").trim().toUpperCase() === targetCell &&
                   extractExactSingleDrug(t.label) === targetDrug;
          });
          const fullExactMetas = sameLineDrugFull.filter(function (t) { return sameDose(parseDoseUm(t.label), targetDose); });
          sameLineDrugFull.forEach(function (t) {
            const d = parseDoseUm(t.label);
            if (!sameDose(d, targetDose)) {
              relatedOtherDose.push({ tier: "Tier 2 Full", label: t.label, dose_um: d, url: "/atlas?task=" + encodeURIComponent(t.id), studioUrl: d != null ? ("/studio?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drug) + "&dose=" + encodeURIComponent(d)) : null });
            }
          });
          // Fetch every exact-protocol full receipt (usually 1-2: e.g. v1 vs v2 baselines) so the visitor can pick a version.
          const fullCandidates = [];
          for (const m of fullExactMetas.slice(0, 6)) {
            try {
              const fr = await fetch("/api/atlas/" + encodeURIComponent(m.id));
              if (fr.ok) fullCandidates.push(await fr.json());
            } catch (_) {}
          }
          const fastBase = fastMatch && fastMatch.baseline_id ? fastMatch.baseline_id : null;
          const guidedReceipt = ${home} && targetCell === "PANC-1" && targetDrug === "furosemide" && targetDose === 0.5
            ? fullCandidates.find(c=>c.id==="custom-tahoe-panc-1-furosemide-0-5-um-32b4764e") : null;
          let fullDetail = guidedReceipt || fullCandidates.find(function (c) { return fastBase && c.baseline_id === fastBase; })
            || fullCandidates[fullCandidates.length - 1] || null;

          // 3. Exact Wet-Lab match (exact cell + exact single-drug name + exact dose)
          const sameLineDrugWet = (wetlabCache.profiles || []).filter(function (p) {
            return String(p.cell_context || "").trim().toUpperCase() === targetCell &&
                   extractExactSingleDrug(p.label || p.perturbation_key) === targetDrug;
          });
          const wetMatch = sameLineDrugWet.find(function (p) { return sameDose(parseDoseUm(p.dose || p.label || p.perturbation_key), targetDose); }) || null;
          sameLineDrugWet.forEach(function (p) {
            const d = parseDoseUm(p.dose || p.label || p.perturbation_key);
            if (!sameDose(d, targetDose)) {
              relatedOtherDose.push({ tier: "Tier 3 Wet-Lab", label: p.label || p.perturbation_key, dose_um: d, url: "/atlas?task=" + encodeURIComponent(p.id), studioUrl: null });
            }
          });

          return { cell, drug, dose: targetDose, fast: fastMatch, full: fullDetail, fullCandidates, wetlab: wetMatch, relatedOtherDose, fetchError: null };
        }

        function renderSchematic() {
          const fast = primaryState.fast;
          const pwScores = (fast && Array.isArray(fast.pathway_12)) ? fast.pathway_12 : [];
          const markers=buildMarkerMap(fast);
          const limit=el("pw-limit");
          const atLimit=pwScores.filter(n=>Math.abs(n)===100).length;
          limit.hidden=!atLimit;
          limit.textContent=atLimit ? atLimit+" of 12 pathway scores reached the end of the scale after rounding. The gene counts below let you look inside those scores." : "";
          const g = el("studio-pathway-nodes");
          g.innerHTML = PATHWAYS.map(function (pw) {
            const values=pw.markers.filter(sym=>markers.has(sym)).map(sym=>markers.get(sym).score);
            const up=values.filter(v=>v>0).length;
            const down=values.filter(v=>v<0).length;
            const fill=up>down ? "rgba(16,185,129,0.34)" : down>up ? "rgba(244,63,94,0.34)" : "rgba(148,163,184,0.28)";
            const stroke=up>down ? "#34d399" : down>up ? "#fb7185" : "#94a3b8";
            const sel = selectedPwIdx === pw.idx ? " pw-selected" : "";
            const scoreStr=values.length ? up+" up · "+down+" down" : "No saved markers";
            return '<g class="pw-node' + sel + '" data-pw="' + pw.idx + '" tabindex="0" role="button" aria-label="' + esc(pw.name + ', ' + scoreStr) + '">' +
              '<rect x="' + (pw.x - 58) + '" y="' + (pw.y - 20) + '" width="116" height="40" rx="10" fill="' + fill + '" stroke="' + stroke + '" stroke-width="1.6" />' +
              '<text x="' + pw.x + '" y="' + (pw.y - 3) + '" text-anchor="middle" fill="#f8fafc" font-size="10.2" font-weight="700" font-family="system-ui,sans-serif">' + esc(pw.name) + '</text>' +
              '<text x="' + pw.x + '" y="' + (pw.y + 12) + '" text-anchor="middle" fill="' + stroke + '" font-size="10" font-family="monospace">' + esc(scoreStr) + '</text>' +
            '</g>';
          }).join("");

          g.querySelectorAll(".pw-node").forEach(function (node) {
            function activate() {
              selectedPwIdx = Number(node.getAttribute("data-pw"));
              renderSchematic();
              renderPathwayInspector(true);
            }
            node.addEventListener("click", activate);
            node.addEventListener("keydown", function (ev) {
              if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); activate(); }
            });
          });
        }

        function renderPathwayInspector(fromClick) {
          const pw = PATHWAYS[selectedPwIdx] || PATHWAYS[0];
          const fast = primaryState.fast;
          const gapBox = el("st-gap-banner");
          if (!RUNNABLE_CONTROLS[primaryState.cell] && !primaryState.fetchError) {
            gapBox.style.display="block";gapBox.replaceChildren();
            const msg=document.createElement("p");msg.textContent=cellStory(primaryState.cell);
            const link=document.createElement("a");link.textContent="Request support for this cell line";link.href="/feedback?category=dataset&context="+encodeURIComponent(primaryState.cell);
            gapBox.append(msg,link);
          } else if (primaryState.fetchError) {
            gapBox.style.display = "block";
            gapBox.innerHTML =
              '<div class="card" style="border-color:rgba(244,63,94,0.55);background:rgba(244,63,94,0.08);padding:12px;">' +
                '<span class="badge" style="border-color:rgba(244,63,94,0.55);color:var(--rose);margin-bottom:6px;">LOAD ERROR (NOT A VERIFIED GAP)</span>' +
                '<div style="font-size:0.84rem;margin-bottom:8px;">' + esc(primaryState.fetchError) + '</div>' +
                '<button type="button" class="btn btn-sm btn-primary" id="btn-st-retry-load">Retry Loading Receipts</button>' +
              '</div>';
            const rbtn = el("btn-st-retry-load");
            if (rbtn) rbtn.addEventListener("click", loadStudio);
          } else if (!fast && !primaryState.full && !primaryState.wetlab) {
            const contribUrl = "/contribute?cell=" + encodeURIComponent(primaryState.cell) + "&drug=" + encodeURIComponent(primaryState.drug) + "&dose=" + encodeURIComponent(primaryState.dose);
            const relHtml = (primaryState.relatedOtherDose && primaryState.relatedOtherDose.length)
              ? '<div style="margin-top:10px;padding-top:8px;border-top:1px solid rgba(148,163,184,0.2);font-size:0.78rem;">' +
                  '<strong style="color:#cbd5e1;">Related Other-Dose Receipts (Not Counted as Exact Match):</strong><ul style="margin:4px 0 0;padding-left:18px;">' +
                  primaryState.relatedOtherDose.map(function (r) {
                    return '<li><span class="mono">' + esc(r.tier) + '</span>: ' + esc(r.label) + ' — <a href="' + esc(r.url) + '" style="color:var(--cyan);">Open Receipt</a>' + (r.studioUrl ? (' &middot; <a href="' + esc(r.studioUrl) + '" style="color:var(--emerald);">Switch Studio to ' + esc(r.dose_um) + ' &mu;M &rarr;</a>') : '') + '</li>';
                  }).join("") +
                  '</ul></div>'
              : '';
            const isHostedEligible = String(primaryState.cell || "").toUpperCase() === "A549" && Number(primaryState.dose) >= 0.001 && Number(primaryState.dose) <= 100;
            const hostedBtns = isHostedEligible
              ? '<button type="button" class="btn btn-sm" id="btn-st-hosted-run" title="Runs on Google ZeroGPU Space (A549 Cell #0, <= 512 tokens) and updates this view immediately">Run via Google Space (No GPU &middot; &le;512 tok)</button>' +
                '<a class="btn btn-sm" href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener">Open Google Demo &#8599;</a>'
              : '';
            gapBox.style.display = "block";
            gapBox.innerHTML =
              '<div class="card" style="border-color:rgba(251,191,36,0.55);background:rgba(251,191,36,0.08);padding:12px;">' +
                '<span class="badge badge-baseline" style="margin-bottom:6px;">EXACT-CONDITION GAP</span>' +
                '<h3 style="margin:0 0 6px;font-size:1.0rem;">No result in our atlas yet</h3>' +
                '<p class="muted" style="font-size:0.82rem;margin:0 0 10px;">No exact saved Fast, Full, or Wet-Lab receipt exists yet for <strong>' + esc(primaryState.drug) + '</strong> in <strong>' + esc(primaryState.cell) + '</strong> at <strong>' + esc(primaryState.dose) + ' &mu;M</strong>. Selecting or sharing saved data uses 0 GPU time; click below only if you want to submit work:</p>' +
                '<div style="display:flex;gap:8px;flex-wrap:wrap;" id="st-gap-actions">' +
                  '<button type="button" class="btn btn-sm btn-primary" id="btn-st-request-speedrun">Request Speedrun on Website Queue</button>' +
                  hostedBtns +
                  '<a class="btn btn-sm" href="' + contribUrl + '">Run this on my GPU &rarr;</a>' +
                '</div>' +
                '<div id="st-req-live-status" class="mono muted" style="font-size:0.76rem;margin-top:8px;"></div>' +
                relHtml +
              '</div>';
            const reqBtn = el("btn-st-request-speedrun");
            if (reqBtn) {
              reqBtn.addEventListener("click", submitStudioSpeedrunRequest);
            }
            const hBtn = el("btn-st-hosted-run");
            if (hBtn) {
              hBtn.addEventListener("click", async function () {
                const st = el("st-req-live-status");
                hBtn.disabled = true;
                if (st) st.textContent = "Calling Google CellGemma Space (A549 Cell #0, <=512 tok, ~10–25s)…";
                try {
                  const r = await fetch("/api/hosted-run", {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ cell_context: "A549", drug: primaryState.drug, dose: primaryState.dose, max_new_tokens: 512, temperature: 0.0 }),
                  });
                  const d = await r.json().catch(function () { return {}; });
                  if (!r.ok || !d.ok) {
                    if (st) st.innerHTML = esc(d.error || ("HTTP " + r.status)) + ' <a href="https://gemma.ai/models/cellgemma/demo/" target="_blank" rel="noopener">Open Google Demo &#8599;</a>';
                  } else {
                    if (st) st.textContent = "Saved hosted receipt (" + (d.n_up || 0) + " up / " + (d.n_down || 0) + " down) — refreshing Studio…";
                    canvasTierPref = "full";
                    await loadStudio();
                  }
                } catch (err) {
                  if (st) st.textContent = "Hosted Space error: " + String(err);
                } finally {
                  hBtn.disabled = false;
                }
              });
            }
          } else {
            gapBox.style.display = "none";
          }

          const markerMap = buildMarkerMap(fast);
          const score = (fast && Array.isArray(fast.pathway_12) && fast.pathway_12[pw.idx] != null) ? Number(fast.pathway_12[pw.idx]) : null;
          const present = [];
          const omitted = [];
          pw.markers.forEach(function (sym) {
            if (markerMap.has(sym)) {
              const info = markerMap.get(sym);
              present.push({ gene: sym, score: info.score, source: info.source });
            } else {
              omitted.push(sym);
            }
          });
          present.sort(function (a, b) { return Math.abs(b.score) - Math.abs(a.score); });

          el("st-pathway-panel").innerHTML =
            '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px;margin-bottom:8px;">' +
              '<h2 style="margin:0;font-size:1.10rem;">' + esc(pw.name) + '</h2>' +
              '<span class="mono" style="font-size:0.95rem;font-weight:700;color:' + (score == null ? "#94a3b8" : (score > 0 ? "var(--emerald)" : "var(--rose)")) + ';">' +
                (score == null ? "No saved score" : ((score > 0 ? "+" : "") + score.toFixed(1) + " scale points")) +
              '</span>' +
            '</div>' +
            '<p class="muted" style="font-size:0.83rem;margin:0 0 10px;">' + esc(pw.desc) + '</p>' +
            '<p>The fast screen averages the available marker scores and compresses the result onto a scale from −100 to +100. Different averages can round to the same endpoint. These points describe a model prediction; a percentage change in pathway activity would require a different measurement.</p>' +
            '<p>Gene scores saved for ' + present.length + ' of ' + pw.markers.length + ' markers. ' + present.filter(m=>m.score===0).length + ' scored zero. Individual scores below use model log-odds units.</p>' +
            '<div style="font-weight:700;font-size:0.82rem;margin-bottom:6px;">Marker genes in the saved fast screen (' + present.length + '):</div>' +
            '<div style="display:flex;flex-wrap:wrap;gap:6px;margin-bottom:10px;">' +
              (present.length ? present.map(function (m) {
                const cls = m.score > 0 ? "marker-up" : (m.score < 0 ? "marker-down" : "");
                const dir = m.score > 0 ? "↑ +" : (m.score < 0 ? "↓ " : "• ");
                return '<a class="marker-pill ' + cls + '" href="/gene/' + encodeURIComponent(m.gene) + '" title="Source field: ' + esc(m.source) + '">' + esc(m.gene) + ' ' + dir + m.score.toFixed(2) + '</a>';
              }).join("") : '<span class="muted" style="font-size:0.80rem;">No markers present in compact receipt for this pathway.</span>') +
            '</div>' +
            (omitted.length ? ('<div style="font-weight:700;font-size:0.78rem;color:#94a3b8;margin-bottom:4px;">Omitted from Compact Receipt (Unavailable, NOT Zero — ' + omitted.length + '):</div><div style="display:flex;flex-wrap:wrap;gap:5px;">' + omitted.map(function (sym) { return '<span class="marker-pill marker-missing">' + esc(sym) + ' (unavailable)</span>'; }).join("") + '</div>') : '');
          if (fromClick) {
            const pwPanel = el("st-pathway-panel");
            if (pwPanel) {
              pwPanel.classList.remove("cg-ins-flash");
              void pwPanel.offsetWidth;
              pwPanel.classList.add("cg-ins-flash");
            }
          }
        }

        function renderComparePanel() {
          const box = el("st-compare-panel");
          if (!compareState) { box.style.display = "none"; return; }
          box.style.display = "block";
          const a = primaryState;
          const b = compareState;
          if (a.fetchError || b.fetchError) {
            box.innerHTML = '<div class="mono" style="color:var(--rose);">Comparison unavailable due to load error: ' + esc(a.fetchError || b.fetchError) + '</div>';
            return;
          }
          const pwA = (a.fast && Array.isArray(a.fast.pathway_12)) ? a.fast.pathway_12 : [];
          const pwB = (b.fast && Array.isArray(b.fast.pathway_12)) ? b.fast.pathway_12 : [];
          const bothExact = Boolean(a.fast && b.fast);
          const rows = PATHWAYS.map(function (pw) {
            const va = pwA[pw.idx];
            const vb = pwB[pw.idx];
            const diff = (bothExact && va != null && vb != null) ? (Number(va) - Number(vb)).toFixed(1) : "—";
            return '<tr>' +
              '<td><strong>' + esc(pw.name) + '</strong></td>' +
              '<td class="mono">' + (a.fast && va != null ? ((Number(va) > 0 ? "+" : "") + Number(va).toFixed(1)) : "No exact receipt") + '</td>' +
              '<td class="mono">' + (b.fast && vb != null ? ((Number(vb) > 0 ? "+" : "") + Number(vb).toFixed(1)) : "No exact receipt") + '</td>' +
              '<td class="mono" style="color:var(--cyan);">' + diff + '</td>' +
            '</tr>';
          }).join("");
          box.innerHTML =
            '<div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;margin-bottom:8px;">' +
              '<strong>Side-by-Side Line Comparison: ' + esc(a.drug) + ' (' + esc(a.dose) + ' &mu;M) — ' + esc(a.cell) + ' vs ' + esc(b.cell) + '</strong>' +
              '<span class="mono muted" style="font-size:0.74rem;">Saved receipts only &middot; 0 GPU time</span>' +
            '</div>' +
            '<p>Fast-screen scale points (−100 to +100). Equal rounded scores can hide differences between the underlying genes.</p>' +
            '<div style="overflow-x:auto;"><table><thead><tr><th>Pathway</th><th>' + esc(a.cell) + (a.fast ? (' (' + esc(a.fast.baseline_id || "") + ')') : ' (none)') + '</th><th>' + esc(b.cell) + (b.fast ? (' (' + esc(b.fast.baseline_id || "") + ')') : ' (none)') + '</th><th>&Delta; (' + esc(a.cell) + ' - ' + esc(b.cell) + ')</th></tr></thead><tbody>' + rows + '</tbody></table></div>';
        }

        function renderEvidenceTabs() {
          const fast = primaryState.fast;
          const full = primaryState.full;
          const wet = primaryState.wetlab;
          el("st-protocol-badge").textContent = fast
            ? ("Fast: " + (fast.baseline_id || "default") + " · model=" + (fast.model_sha || "6212145e0131") + " · temp=N/A (direct logit)")
            : "No saved Fast receipt for this exact condition";

          const body = el("st-evidence-body");
          if (activeEvidenceTab === "fast") {
            if (!fast) {
              body.innerHTML = '<div class="muted">No saved Tier 1 Fast Speedrun receipt for ' + esc(primaryState.drug) + ' in ' + esc(primaryState.cell) + ' at ' + esc(primaryState.dose) + ' &mu;M.</div>';
              return;
            }
            const up = normGeneList(fast.compact_genes && fast.compact_genes.top_up).slice(0, 20);
            const dn = normGeneList(fast.compact_genes && fast.compact_genes.top_down).slice(0, 20);
            const mkCnt = normGeneList(fast.compact_genes && fast.compact_genes.pathway_markers).length;
            body.innerHTML =
              '<div class="mono muted" style="font-size:0.76rem;margin-bottom:10px;">' +
                '<strong>Tier 1 In Silico Fast Logit Screen</strong> &middot; The worker gives the model the same drug and cell twice. It adds a plus sign to one prompt and a minus sign to the other. A positive score means the model more readily names this gene after the plus sign. The score ranks genes for follow-up. ln P(gene | prompt, +) - ln P(gene | prompt, -) &middot; Sampling temp: N/A (direct logit)<br/>' +
                'exp_key: ' + esc(fast.exp_key) + ' &middot; contributor: @' + esc(fast.worker_handle) + ' &middot; repeat_count: ' + esc(fast.repeat_count || 1) + '<br/>' +
                'baseline_id: ' + esc(fast.baseline_id || "unrecorded") + ' &middot; baseline_file_sha256: ' + esc((fast.baseline_file_sha256 || fast.baseline_sha256 || "unrecorded").slice(0, 16)) + '… &middot; markers: ' + mkCnt +
                ' &middot; <a href="/screen/' + encodeURIComponent(fast.exp_key) + '" style="color:var(--cyan);">Stable Public Receipt &rarr;</a>' +
                ' &middot; <a href="/api/screens/' + encodeURIComponent(fast.exp_key) + '" target="_blank" rel="noopener" style="color:var(--cyan);">JSON &#8599;</a>' +
              '</div>' +
              '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(260px,1fr));gap:12px;">' +
                '<div><strong style="color:var(--emerald);">Top 20 Upregulated (of ' + normGeneList(fast.compact_genes && fast.compact_genes.top_up).length + ')</strong><table><thead><tr><th>#</th><th>Gene</th><th>Logit &Delta;</th></tr></thead><tbody>' + up.map(function (g, i) { return '<tr><td class="mono">' + (i + 1) + '</td><td><a href="/gene/' + encodeURIComponent(g.gene) + '" style="color:#e2e8f0;font-weight:700;">' + esc(g.gene) + '</a></td><td class="mono" style="color:var(--emerald);">+' + g.score.toFixed(2) + '</td></tr>'; }).join("") + '</tbody></table></div>' +
                '<div><strong style="color:var(--rose);">Top 20 Downregulated (of ' + normGeneList(fast.compact_genes && fast.compact_genes.top_down).length + ')</strong><table><thead><tr><th>#</th><th>Gene</th><th>Logit &Delta;</th></tr></thead><tbody>' + dn.map(function (g, i) { return '<tr><td class="mono">' + (i + 1) + '</td><td><a href="/gene/' + encodeURIComponent(g.gene) + '" style="color:#e2e8f0;font-weight:700;">' + esc(g.gene) + '</a></td><td class="mono" style="color:var(--rose);">' + g.score.toFixed(2) + '</td></tr>'; }).join("") + '</tbody></table></div>' +
              '</div>';
          } else if (activeEvidenceTab === "full") {
            if (!full) {
              body.innerHTML = '<div class="muted">No saved Tier 2 Full 8,192-Token Decoder receipt for ' + esc(primaryState.drug) + ' in ' + esc(primaryState.cell) + '. <a href="/run?q=' + encodeURIComponent(primaryState.drug) + '&dataset=tahoe&cell=' + encodeURIComponent(primaryState.cell) + '" style="color:var(--cyan);">Queue Full Decoder on /run &rarr;</a></div>';
              return;
            }
            body.innerHTML =
              '<div class="mono muted" style="font-size:0.78rem;margin-bottom:8px;">' +
                '<strong>Tier 2 Full 8,192-Token ExpressionDecoder</strong> &middot; Units: ' + esc(full.expression_units || "log1p_normalized_delta") + ' &middot; Sampling: T=0.7, 8,192-token budget<br/>' +
                'task_id: ' + esc(full.id) + ' &middot; baseline_id: ' + esc(full.baseline_id || "default") + ' &middot; decoder: ' + esc(full.decoder_id || full.dataset) +
              '</div>' +
              '<a class="btn btn-sm btn-primary" href="/atlas?task=' + encodeURIComponent(full.id) + '">Open Full Atlas Receipt &rarr;</a> ' +
              '<a class="btn btn-sm" href="/api/atlas/' + encodeURIComponent(full.id) + '" target="_blank" rel="noopener">Full JSON &#8599;</a>';
          } else if (activeEvidenceTab === "wetlab") {
            if (!wet) {
              body.innerHTML = '<div class="muted">No matched Tier 3 Wet-Lab ground-truth profile indexed for ' + esc(primaryState.drug) + ' in ' + esc(primaryState.cell) + '.</div>';
              return;
            }
            body.innerHTML =
              '<div class="mono" style="font-size:0.80rem;"><strong>Tier 3 Wet-Lab Reference:</strong> ' + esc(wet.label || wet.perturbation_key) + ' (' + esc(wet.dataset) + ') &middot; <a href="/atlas?task=' + encodeURIComponent(wet.id) + '" style="color:var(--cyan);">Inspect Measured Profile &rarr;</a></div>';
          } else {
            const m = buildMarkerMap(fast);
            const present = ADULT_PDAC_29.filter(function (g) { return m.has(g); });
            const missing = ADULT_PDAC_29.filter(function (g) { return !m.has(g); });
            body.innerHTML =
              '<div class="callout-box callout-amber" style="margin:0 0 10px;">' +
                '<strong>ADULT_PDAC 29-Gene Signature Coverage: ' + present.length + ' / 29 genes present in compact receipt.</strong> ' +
                (present.length < 29 ? 'Because ' + missing.length + ' signature genes were omitted during compact packing, a full 29-gene signature ranking is <strong>withheld</strong> here. Omitted genes are unavailable, NOT measured zeros.' : 'All 29 signature genes present.') +
              '</div>' +
              '<div style="display:flex;flex-wrap:wrap;gap:6px;">' +
                present.map(function (g) { const info = m.get(g); return '<span class="marker-pill ' + (info.score > 0 ? "marker-up" : "marker-down") + '">' + esc(g) + ' ' + (info.score > 0 ? "+" : "") + info.score.toFixed(2) + '</span>'; }).join("") +
                missing.map(function (g) { return '<span class="marker-pill marker-missing">' + esc(g) + ' (omitted)</span>'; }).join("") +
              '</div>';
          }
        }

        async function submitStudioSpeedrunRequest() {
          const btn = el("btn-st-request-speedrun");
          const st = el("st-req-live-status");
          btn.disabled = true;
          st.textContent = "Submitting explicit Speedrun request to /api/custom-task...";
          try {
            const r = await fetch("/api/custom-task", {
              method: "POST",
              headers: { "Content-Type": "application/json" },
              body: JSON.stringify({
                dataset: "tahoe",
                cell_context: primaryState.cell,
                baseline_id: el("st-control").value,
                mode: "single_drug",
                execution_tier: "logit_screen_v1",
                drug: primaryState.drug,
                dose: primaryState.dose + " uM",
              }),
            });
            const d = await r.json();
            if (!r.ok) {
              st.style.color = "var(--rose)";
              st.textContent = d.error || "Request failed";
              btn.disabled = false;
              return;
            }
            if (d.already_published) {
              st.style.color = "var(--emerald)";
              st.textContent = "Matching receipt already published! Reloading saved view...";
              loadStudio();
              return;
            }
            st.style.color = "var(--cyan)";
            st.textContent = "Queued (" + d.block_id + ") — watching live status until RTX 4090 worker publishes...";
            const poll = setInterval(async function () {
              try {
                const pr = await fetch(d.status_url);
                if (!pr.ok) return;
                const pd = await pr.json();
                const b = pd.block || {};
                st.textContent = "Request " + d.block_id + ": STATUS = " + String(b.status || "queued").toUpperCase() + (b.leased_by ? (" (claimed by @" + b.leased_by + ")") : "");
                if (b.status === "done" || (pd.receipts && pd.receipts.length > 0)) {
                  clearInterval(poll);
                  st.style.color = "var(--emerald)";
                  st.textContent = "Published! Populating Studio with new receipt...";
                  loadStudio();
                }
              } catch (_) {}
            }, 3500);
          } catch (err) {
            st.style.color = "var(--rose)";
            st.textContent = String(err);
            btn.disabled = false;
          }
        }

        let loadSequence=0;
        async function loadStudio() {
          const seq=++loadSequence;
          const cell = el("st-cell").value;
          const drug = el("st-drug").value.trim() || "Caffeine";
          const dose = Number(el("st-dose").value || 0.5);
          const cmpCell = el("st-compare-cell").value;

          const nextUrl = location.pathname + "?cell=" + encodeURIComponent(cell) + "&drug=" + encodeURIComponent(drug) + "&dose=" + encodeURIComponent(dose) + (cmpCell ? ("&compare=" + encodeURIComponent(cmpCell)) : "");
          if (window.history && window.history.replaceState) {
            if (location.pathname !== "/" || window.location.search || cell !== "PANC-1" || drug !== "Furosemide" || dose !== 0.5 || cmpCell) window.history.replaceState({}, "", nextUrl + (canvasTierPref === "auto" ? "" : "&tier=" + canvasTierPref));
          }

          syncControlDropdown(cell);
          el("st-status-bar").textContent = "Loading saved receipts for " + drug + " in " + cell + " (" + dose + " uM)... (0 GPU calls)";
          el("lesson-condition").textContent=cell+" · "+drug+" · "+dose+" µM · Loading saved evidence…";
          const state=await fetchConditionReceipts(cell, drug, dose);
          if(seq!==loadSequence)return;
          primaryState=state;
          await resolveActiveMolecule(primaryState.drug, primaryState.fast);
          compareState = (cmpCell && cmpCell !== cell) ? await fetchConditionReceipts(cmpCell, drug, dose) : null;

          const baseStatus =
            "Viewing: " + primaryState.drug + " in " + primaryState.cell + " (" + primaryState.dose + " uM) · " +
            "Fast=" + (primaryState.fast ? "SAVED" : "NONE") + " · Full=" + (primaryState.full ? "SAVED" : "NONE") + " · Wet-Lab=" + (primaryState.wetlab ? "MATCHED" : "NONE") +
            " · 0 GPU calls";
          el("st-status-bar").textContent = baseStatus;
          fetchOrganToxNote(primaryState.drug).then(function (toxNote) {
            if (seq === loadSequence && toxNote) el("st-status-bar").textContent = baseStatus + toxNote;
          });

          if(seq!==loadSequence)return;
          const tier=getActiveCanvasTier();
          for(const id of ["guided-case","case-comparison"]) if(el(id)) el(id).hidden=!(cell==="PANC-1" && drug.toLowerCase()==="furosemide" && dose===0.5);
          el("lesson-condition").textContent=cell+" · "+drug+" · "+dose+" µM · "+(state.fetchError ? "Could not load receipts" : tier ? "Saved model prediction" : state.wetlab ? "Experimental reference" : "No saved prediction");
          cgSyncStage(Boolean(tier));
          renderSchematic();
          renderPathwayInspector();
          renderComparePanel();
          renderEvidenceTabs();
        }

        el("btn-studio-load").addEventListener("click", loadStudio);
        el("st-cell").addEventListener("change", loadStudio);
        el("st-dose").addEventListener("change", loadStudio);
        el("st-compare-cell").addEventListener("change", loadStudio);
        el("btn-copy-studio-link").addEventListener("click", function () {
          navigator.clipboard && navigator.clipboard.writeText(window.location.href);
          el("btn-copy-studio-link").textContent = "Copied URL!";
          setTimeout(function () { el("btn-copy-studio-link").textContent = "Copy Shareable URL"; }, 1500);
        });
        document.querySelectorAll("#st-evidence-tabs button").forEach(function (btn) {
          btn.addEventListener("click", function () {
            activeEvidenceTab = btn.getAttribute("data-etab") || "fast";
            if ((activeEvidenceTab === "fast" && primaryState.fast) || (activeEvidenceTab === "full" && hasFullDecoded())) {
              canvasTierPref = activeEvidenceTab;
              cgSyncStage(true);
            }
            document.querySelectorAll("#st-evidence-tabs button").forEach(function (b) { b.classList.toggle("studio-tab-active", b === btn); });
            renderEvidenceTabs();
          });
        });

        // Hydrate from URL params (default: Caffeine in PANC-1 at 0.5 uM)
        const sp = new URLSearchParams(window.location.search);
        let delayedCell = null;
        if (sp.get("cell")) {
          if (Array.from(el("st-cell").options).some(o=>o.value===sp.get("cell"))) el("st-cell").value=sp.get("cell");
          else delayedCell=sp.get("cell");
        }
        if (sp.get("drug")) el("st-drug").value = sp.get("drug");
        if (sp.get("dose")) el("st-dose").value = sp.get("dose");
        if (sp.get("compare")) el("st-compare-cell").value = sp.get("compare");
        if (sp.get("tier") === "full" || sp.get("tier") === "fast") canvasTierPref = sp.get("tier");
        if (!delayedCell) loadStudio();
      })();
    </script>
  `;
}
