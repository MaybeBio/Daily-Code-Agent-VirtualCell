// Vitiligo Initiative — Evidence Engine UI

const tabs = document.querySelectorAll('.tab');
const panels = {
  evidence: document.getElementById('panel-evidence'),
  search: document.getElementById('panel-search'),
  candidates: document.getElementById('panel-candidates'),
  curative: document.getElementById('panel-curative'),
  graph: document.getElementById('panel-graph'),
  trials: document.getElementById('panel-trials'),
  validations: document.getElementById('panel-validations'),
};

let candidatesLoaded = false;
let curativeLoaded = false;
let curativeData = null;
let evidenceRows = null;
let validationsLoaded = false;

tabs.forEach(tab => {
  tab.addEventListener('click', () => {
    tabs.forEach(t => t.classList.remove('active'));
    tab.classList.add('active');
    Object.values(panels).forEach(p => p.classList.add('hidden'));
    panels[tab.dataset.tab].classList.remove('hidden');
    if (tab.dataset.tab === 'trials' && !trialsStatsLoaded) {
      loadTrialsStats();
    }
    if (tab.dataset.tab === 'graph' && !graphStatsLoaded) {
      loadGraphStats();
    }
    if (tab.dataset.tab === 'candidates' && !candidatesLoaded) {
      loadCandidatesReport();
    }
    if (tab.dataset.tab === 'curative' && !curativeLoaded) {
      loadCurativeDiscovery();
    }
    if (tab.dataset.tab === 'evidence' && evidenceRows === null) {
      loadEvidence();
    }
    if (tab.dataset.tab === 'validations' && !validationsLoaded) {
      loadValidations();
    }
  });
});

// ---- helpers --------------------------------------------------------

function escapeHtml(s) {
  return String(s ?? '').replace(/[&<>"']/g, c => ({
    '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;',
  }[c]));
}

function showError(container, message) {
  container.innerHTML = `<div class="error">${escapeHtml(message)}</div>`;
}

function showLoading(container, label) {
  container.innerHTML = `<div class="empty"><span class="spinner"></span>${escapeHtml(label)}</div>`;
}

function metaBits(item) {
  const bits = [];
  if (item.journal) bits.push(item.journal);
  if (item.year) bits.push(item.year);
  if (item.doi) bits.push(`<a href="https://doi.org/${escapeHtml(item.doi)}" target="_blank">doi:${escapeHtml(item.doi)}</a>`);
  if (item.evidence_level_label) bits.push(`<span class="tag tag-evidence">${escapeHtml(item.evidence_level_label)}</span>`);
  if (item.source && item.source_id) {
    if (item.source === 'pubmed') {
      bits.push(`<a href="https://pubmed.ncbi.nlm.nih.gov/${escapeHtml(item.source_id)}/" target="_blank">PMID ${escapeHtml(item.source_id)}</a>`);
    } else if (item.source === 'pmc') {
      bits.push(`<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/${escapeHtml(item.source_id)}/" target="_blank">${escapeHtml(item.source_id)}</a>`);
    } else if (item.source === 'geo') {
      bits.push(`<a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${encodeURIComponent(item.source_id)}" target="_blank">${escapeHtml(item.source_id)}</a>`);
    }
  }
  return bits.join(' • ');
}

function formatApiError(detail) {
  if (detail == null) return '';
  if (typeof detail === 'string') return detail;
  if (Array.isArray(detail)) {
    return detail.map(item => {
      if (typeof item === 'string') return item;
      if (item && typeof item === 'object' && item.msg) return item.msg;
      return JSON.stringify(item);
    }).join('; ');
  }
  if (typeof detail === 'object') return JSON.stringify(detail);
  return String(detail);
}

async function postJson(url, payload) {
  const res = await fetch(url, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(payload),
  });
  if (!res.ok) {
    let detail = `HTTP ${res.status}`;
    try {
      const data = await res.json();
      if (data.detail) detail = formatApiError(data.detail);
    } catch { /* ignore */ }
    throw new Error(detail);
  }
  return res.json();
}

// ---- search ---------------------------------------------------------

document.getElementById('form-search').addEventListener('submit', async (e) => {
  e.preventDefault();
  const query = document.getElementById('search-query').value.trim();
  const topK = parseInt(document.getElementById('search-topk').value, 10);
  const modeEl = document.getElementById('search-mode');
  const mode = modeEl ? modeEl.value : 'hybrid';
  const out = document.getElementById('search-results');
  if (!query) return;

  const scoreHints = {
    hybrid: 'IDF-adaptive Reciprocal Rank Fusion (BM25 + BGE dense, evidence-weighted)',
    dense: 'Evidence-adjusted cosine similarity (mouse −0.08, in vitro −0.05)',
    bm25: 'Evidence-weighted biomedical Okapi BM25 score',
  };

  showLoading(out, `Searching (${mode}) for "${query}"…`);
  try {
    const data = await postJson('/api/search', { query, top_k: topK, mode });
    if (!data.results.length) {
      out.innerHTML = '<div class="empty">No results.</div>';
      return;
    }
    const hint = scoreHints[data.mode || mode] || scoreHints.dense;
    out.innerHTML = data.results.map(r => `
      <article class="hit">
        <div class="hit-header">
          <span class="hit-rank">#${r.rank}</span>
          <span class="hit-score" title="${escapeHtml(hint)}">score ${r.score.toFixed(4)}</span>
          <span class="hit-source">${escapeHtml(r.source)}:${escapeHtml(r.source_id)}</span>
        </div>
        <div class="hit-title">${escapeHtml(r.title || '(no title)')}</div>
        <div class="hit-meta">${metaBits(r)}</div>
        ${r.abstract ? `<div class="hit-abstract">${escapeHtml(truncate(r.abstract, 600))}</div>` : ''}
        ${r.mesh_terms && r.mesh_terms.length ? `<div class="hit-mesh">${r.mesh_terms.slice(0, 8).map(m => `<span class="tag">${escapeHtml(m)}</span>`).join('')}</div>` : ''}
      </article>
    `).join('');
  } catch (err) {
    showError(out, err.message);
  }
});

function truncate(s, n) {
  return s.length > n ? s.slice(0, n) + '…' : s;
}

function renderNotesBlock(notes, className) {
  if (!notes) return '';
  let items;
  if (Array.isArray(notes)) {
    items = notes;
  } else {
    items = String(notes).split(/\n+/);
  }
  const cleaned = items.map(item => String(item).trim()).filter(Boolean);
  if (!cleaned.length) return '';
  return `<ul class="${className}">${cleaned.map(item => `<li>${escapeHtml(item)}</li>`).join('')}</ul>`;
}

// ---- trial results (posted registry figures, no model) ---------------

const EV_REGION = document.getElementById('ev-region');
const EV_ENDPOINT = document.getElementById('ev-endpoint');
const EV_UNCONTROLLED = document.getElementById('ev-uncontrolled');

[EV_REGION, EV_ENDPOINT, EV_UNCONTROLLED].forEach(el => {
  el.addEventListener('change', renderEvidence);
});

async function loadEvidence() {
  const out = document.getElementById('ev-results');
  showLoading(out, 'Reading posted trial results…');
  try {
    const res = await fetch('/api/evidence');
    if (!res.ok) {
      let detail = `HTTP ${res.status}`;
      try {
        const data = await res.json();
        if (data.detail) detail = formatApiError(data.detail);
      } catch { /* ignore */ }
      throw new Error(detail);
    }
    const data = await res.json();
    evidenceRows = data.rows || [];
    renderEvidence();
  } catch (err) {
    evidenceRows = null;
    showError(out, err.message);
  }
}

function howGiven(row) {
  const bits = [];
  if (row.dose) bits.push(row.dose);
  if (row.loading_dose) bits.push(`after ${row.loading_dose}mg for 4 weeks`);
  const route = row.route
    ? row.route
    : '<span class="ev-unknown" title="The registry record does not state the route">route not recorded</span>';
  const photo = row.phototherapy
    ? ' <span class="ev-flag">with NB-UVB phototherapy</span>'
    : '';
  return `${escapeHtml(bits.join(', '))} · ${route}${photo}`;
}

function renderEvidence() {
  const out = document.getElementById('ev-results');
  const summary = document.getElementById('ev-summary');
  if (evidenceRows === null) return;

  const region = EV_REGION.value;
  const threshold = EV_ENDPOINT.value;
  const withUncontrolled = EV_UNCONTROLLED.checked;
  const instrument = region === 'Face' ? 'F-VASI' : 'T-VASI';
  const endpoint = `${instrument}${threshold}`;

  const rows = evidenceRows.filter(r =>
    r.endpoint === endpoint && (withUncontrolled || r.controlled));

  const hidden = evidenceRows.filter(r => r.endpoint === endpoint && !r.controlled).length;
  summary.innerHTML = `
    <span class="trial-stat trial-stat-total"><strong>${rows.length}</strong>
      arm${rows.length === 1 ? '' : 's'} reporting ${escapeHtml(endpoint)} at week 24</span>
    <span class="trial-stat">${region === 'Face' ? 'Facial' : 'Whole-body'} score</span>
    ${hidden && !withUncontrolled
      ? `<span class="trial-stat ev-stat-muted">${hidden} arm${hidden === 1 ? '' : 's'} hidden: no comparator</span>`
      : ''}
  `;

  if (!rows.length) {
    out.innerHTML = `<div class="empty">No trial posted ${escapeHtml(endpoint)} at week 24.
      Not every trial reports every threshold on both scales.</div>`;
    return;
  }

  out.innerHTML = `
    <div class="ev-table-wrap">
      <table class="ev-table">
        <thead>
          <tr>
            <th>Drug</th>
            <th>How it was given</th>
            <th>Reached ${escapeHtml(threshold)}%</th>
            <th>Comparator arm</th>
            <th>Difference</th>
            <th>At one year<span class="ev-th-note">range, see below</span></th>
            <th>Trial</th>
          </tr>
        </thead>
        <tbody>${rows.map(evidenceRow).join('')}</tbody>
      </table>
    </div>
  `;
}

function pct(value) {
  return value == null ? '—' : `${Number(value).toFixed(1)}%`;
}

function evidenceRow(r) {
  const control = r.controlled
    ? `${pct(r.control_percent)} <span class="ev-denom">of ${r.control_analysed}</span>`
    : '<span class="ev-unknown" title="This trial had no comparator arm at this endpoint">none</span>';
  const diffClass = r.difference > 0 ? 'ev-diff' : (r.difference < 0 ? 'ev-diff-neg' : 'ev-diff-flat');
  const diff = r.difference != null
    ? `<span class="${diffClass}">${r.difference > 0 ? '+' : ''}${Number(r.difference).toFixed(1)} pts</span>`
    : '<span class="ev-unknown">—</span>';
  const bounds = r.later && r.later.bounds;
  const later = r.later
    ? `${bounds
          ? `<span class="ev-later">${pct(bounds.floor)}&ndash;${pct(bounds.ceiling)}</span>
             <span class="ev-later-note">week ${r.later.week}, no comparator. Reported as
             ${pct(r.later.percent)} of the ${r.later.analysed} assessed; over the
             ${bounds.group} the arm started with, the ${bounds.missing} not assessed leave it
             anywhere in this range.</span>`
          : `<span class="ev-later">${pct(r.later.percent)} <span class="ev-denom">of ${r.later.analysed}</span></span>
             <span class="ev-later-note">week ${r.later.week}, no comparator;
             ${Math.round(r.later.retention * 100)}% of the ${r.later.started} still counted${
               r.later.population_note ? `; ${escapeHtml(r.later.population_note)}` : ''}</span>`
       }`
    : '<span class="ev-unknown">not reported</span>';
  const counted = r.population_note
    ? `<span class="ev-counted">${escapeHtml(r.population_note)}</span>`
    : '<span class="ev-counted ev-unknown">the trial did not state which patients it counted</span>';
  const also = (r.also_reported || []).length
    ? `<span class="ev-also">also ${r.also_reported.map(o =>
        `${escapeHtml(o.trial)}: ${pct(o.percent)} of ${o.analysed}` +
        (o.control_percent != null ? ` vs ${pct(o.control_percent)}` : '')
      ).join(' · ')}</span>`
    : '';
  const url = `https://clinicaltrials.gov/study/${encodeURIComponent(r.trial)}`;
  const primary = r.primary_endpoint
    ? ' <span class="ev-badge" title="This was the trial\'s primary endpoint">primary</span>'
    : '';
  const central = r.assessor === 'central'
    ? ' <span class="ev-badge ev-badge-quiet" title="Blinded central reading, not the site\'s own">central read</span>'
    : '';
  return `
    <tr>
      <td class="ev-agent">${escapeHtml(r.agent)}</td>
      <td class="ev-given">${howGiven(r)}</td>
      <td class="ev-active"><strong>${pct(r.percent)}</strong>
        <span class="ev-denom">of ${r.analysed}</span>${primary}${central}${counted}${also}</td>
      <td>${control}</td>
      <td>${diff}</td>
      <td>${later}</td>
      <td><a href="${url}" target="_blank" rel="noopener">${escapeHtml(r.trial)}</a></td>
    </tr>
  `;
}

// ---- candidates (deterministic report) ------------------------------

document.getElementById('btn-candidates-load').addEventListener('click', () => {
  candidatesLoaded = false;
  loadCandidatesReport();
});

async function loadCandidatesReport() {
  const topN = parseInt(document.getElementById('candidates-topn').value, 10);
  const meta = document.getElementById('candidates-meta');
  const out = document.getElementById('candidates-results');
  showLoading(out, `Building evidence-scored candidate report (top ${topN})… this may take 20–40s`);
  meta.innerHTML = '';
  try {
    const res = await fetch(`/api/report/candidates?top_n=${topN}`);
    if (!res.ok) {
      let detail = `HTTP ${res.status}`;
      try {
        const data = await res.json();
        if (data.detail) detail = data.detail;
      } catch { /* ignore */ }
      throw new Error(detail);
    }
    const data = await res.json();
    candidatesLoaded = true;
    const corpus = data.corpus || {};
    meta.innerHTML = `
      <span class="trial-stat trial-stat-total"><strong>${(corpus.documents || 0).toLocaleString()}</strong> documents</span>
      <span class="trial-stat"><strong>${corpus.trials || 0}</strong> trials</span>
      <span class="trial-stat"><strong>${corpus.graph_entities || 0}</strong> graph entities</span>
      <span class="trial-stat">Engine v${escapeHtml(data.engine_version || '?')}</span>
    `;
    if (!data.global_top || !data.global_top.length) {
      out.innerHTML = '<div class="empty">No candidates returned.</div>';
      return;
    }
    out.innerHTML = `
      ${renderNotesBlock(data.notes, 'report-notes')}
      ${data.global_top.map(renderReportCandidate).join('')}
    `;
  } catch (err) {
    showError(out, err.message);
  }
}

function renderReportCandidate(c) {
  const evidenceClass = ['strong', 'moderate', 'weak', 'speculative'].includes(c.evidence_strength)
    ? c.evidence_strength : 'speculative';
  const score = c.score || {};
  const scoreLine = `prior ${score.prior_stage || 0} + graph ${score.graph || 0} + trials ${score.trials || 0} + literature ${score.literature || 0}`;
  const mechs = (c.mechanisms || []).slice(0, 3).join(' · ');
  const trials = (c.trial_refs || []).slice(0, 4).map(t => {
    const url = trialExternalUrl(t);
    const id = url
      ? `<a href="${url}" target="_blank">${escapeHtml(t.source_id)}</a>`
      : escapeHtml(t.source_id);
    const phase = (t.phases && t.phases.length) ? t.phases.join(', ') : '—';
    return `<li>${escapeHtml(t.source)}:${id} — ${escapeHtml(t.status || '?')}, ${escapeHtml(phase)}${t.has_results ? ', results' : ''}</li>`;
  }).join('');
  const graph = (c.graph_refs || []).slice(0, 3).map(g =>
    `<li>${escapeHtml(g.subject_name)} —[${escapeHtml(g.predicate)}]→ ${escapeHtml(g.object_name)} (conf=${Number(g.confidence).toFixed(2)})</li>`
  ).join('');
  const papers = (c.literature_refs || []).slice(0, 3).map(p => {
    let link = `${escapeHtml(p.source)}:${escapeHtml(p.source_id)}`;
    if (p.source === 'pubmed') {
      link = `<a href="https://pubmed.ncbi.nlm.nih.gov/${escapeHtml(p.source_id)}/" target="_blank">PMID ${escapeHtml(p.source_id)}</a>`;
    } else if (p.source === 'pmc') {
      link = `<a href="https://www.ncbi.nlm.nih.gov/pmc/articles/${escapeHtml(p.source_id)}/" target="_blank">${escapeHtml(p.source_id)}</a>`;
    }
    return `<li>${link} — ${escapeHtml(truncate(p.title || '(no title)', 120))} (${escapeHtml(String(p.year || '?'))})</li>`;
  }).join('');
  const caveats = (c.caveats || []).map(x => `<li>${escapeHtml(x)}</li>`).join('');
  return `
    <article class="candidate report-candidate">
      <div class="candidate-header">
        <span class="candidate-rank">#${c.rank}</span>
        <span class="candidate-name">${escapeHtml(c.name || '(unnamed)')}</span>
        <span class="evidence ${evidenceClass}">${escapeHtml(c.evidence_strength || 'speculative')}</span>
        <span class="report-score">score ${score.total || 0}</span>
      </div>
      <div class="score-breakdown">${escapeHtml(scoreLine)} · stage ${escapeHtml(c.clinical_stage || '—')}</div>
      ${mechs ? `<div class="candidate-section"><div class="candidate-label">Mechanisms</div><div class="candidate-text">${escapeHtml(mechs)}</div></div>` : ''}
      ${trials ? `<div class="candidate-section"><div class="candidate-label">Trials</div><ul class="report-list">${trials}</ul></div>` : ''}
      ${graph ? `<div class="candidate-section"><div class="candidate-label">Graph</div><ul class="report-list">${graph}</ul></div>` : ''}
      ${papers ? `<div class="candidate-section"><div class="candidate-label">Literature</div><ul class="report-list">${papers}</ul></div>` : ''}
      ${caveats ? `<div class="candidate-section"><div class="candidate-label">Caveats</div><ul class="report-list report-caveats">${caveats}</ul></div>` : ''}
    </article>
  `;
}

// ---- graph ----------------------------------------------------------

let graphStatsLoaded = false;

async function loadGraphStats() {
  const out = document.getElementById('graph-stats');
  out.innerHTML = '<span class="empty">Loading graph stats…</span>';
  try {
    const res = await fetch('/api/graph/stats');
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    const totals = Object.fromEntries((data.total || []).map(r => [r.label, r.count]));
    const kindBadges = (data.by_kind || []).slice(0, 5).map(r =>
      `<span class="trial-stat"><strong>${r.count}</strong> ${escapeHtml(r.label)}</span>`
    ).join('');
    const predBadges = (data.by_predicate || []).slice(0, 4).map(r =>
      `<span class="trial-stat"><strong>${r.count}</strong> ${escapeHtml(r.label.replace(/_/g, ' '))}</span>`
    ).join('');
    out.innerHTML = `
      <span class="trial-stat trial-stat-total"><strong>${totals.entities || 0}</strong> entities</span>
      <span class="trial-stat trial-stat-total"><strong>${totals.edges || 0}</strong> edges</span>
      ${kindBadges}
      ${predBadges}
    `;
    graphStatsLoaded = true;
  } catch (err) {
    out.innerHTML = `<span class="error">${escapeHtml(err.message)}</span>`;
  }
}

async function loadGraphNeighbors(name) {
  const out = document.getElementById('graph-neighbors');
  showLoading(out, `Loading neighbors of "${name}"…`);
  try {
    const res = await fetch(`/api/graph/neighbors?name=${encodeURIComponent(name)}&limit=40`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    if (!data.results.length) {
      out.innerHTML = '<div class="empty">No neighbors found.</div>';
      return;
    }
    out.innerHTML = `
      <h3>Neighbors of ${escapeHtml(data.name)}</h3>
      ${data.results.map(renderGraphEdgeRow).join('')}
    `;
  } catch (err) {
    showError(out, err.message);
  }
}

function renderGraphEdgeRow(e) {
  const predicate = String(e.predicate || '').replace(/_/g, ' ');
  const conf = e.confidence != null ? Number(e.confidence).toFixed(2) : '—';
  return `
    <div class="graph-citation">
      <span class="graph-edge">
        <span class="graph-entity">${escapeHtml(e.subject_name)}</span>
        <span class="graph-entity-kind">${escapeHtml(e.subject_kind || '')}</span>
        <span class="graph-predicate">→ ${escapeHtml(predicate)} →</span>
        <span class="graph-entity">${escapeHtml(e.object_name)}</span>
        <span class="graph-entity-kind">${escapeHtml(e.object_kind || '')}</span>
      </span>
      <div class="citation-meta">confidence ${escapeHtml(conf)} · ${escapeHtml(e.extraction_method || '')}</div>
    </div>
  `;
}

document.getElementById('form-graph').addEventListener('submit', async (e) => {
  e.preventDefault();
  const query = document.getElementById('graph-query').value.trim();
  const out = document.getElementById('graph-results');
  const neighbors = document.getElementById('graph-neighbors');
  neighbors.innerHTML = '';
  if (!query) return;

  showLoading(out, `Searching entities for "${query}"…`);
  try {
    const res = await fetch(`/api/graph/search?q=${encodeURIComponent(query)}&limit=25`);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    if (!data.results.length) {
      out.innerHTML = '<div class="empty">No entities match. Run <code>vitiligo graph seed</code> first.</div>';
      return;
    }
    const entities = data.results;
    out.innerHTML = `
      <h3>Entities (${entities.length})</h3>
      ${entities.map((entity, idx) => `
        <article class="hit graph-entity-hit">
          <div class="hit-header">
            <span class="hit-source">${escapeHtml(entity.kind)}:${escapeHtml(entity.key)}</span>
          </div>
          <div class="hit-title">
            <button type="button" class="link-button graph-entity-link" data-idx="${idx}">
              ${escapeHtml(entity.name)}
            </button>
          </div>
          ${entity.aliases && entity.aliases.length ? `<div class="hit-meta">${entity.aliases.slice(0, 4).map(a => escapeHtml(a)).join(' · ')}</div>` : ''}
        </article>
      `).join('')}
    `;
    out.querySelectorAll('.graph-entity-link').forEach(btn => {
      const idx = Number(btn.dataset.idx);
      const name = entities[idx]?.name;
      if (name) btn.addEventListener('click', () => loadGraphNeighbors(name));
    });
  } catch (err) {
    showError(out, err.message);
  }
});

// ---- trials ---------------------------------------------------------

let trialsStatsLoaded = false;

async function loadTrialsStats() {
  const out = document.getElementById('trials-stats');
  out.innerHTML = '<span class="empty">Loading trial stats…</span>';
  try {
    const res = await fetch('/api/trials/stats');
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    const sourceBadges = (data.by_source || []).map(r =>
      `<span class="trial-stat trial-stat-source"><strong>${r.count}</strong> ${escapeHtml(sourceLabel(r.label))}</span>`
    ).join('');
    const statusBadges = (data.by_status || []).slice(0, 5).map(r =>
      `<span class="trial-stat"><strong>${r.count}</strong> ${escapeHtml(r.label)}</span>`
    ).join('');
    const resultsBadges = (data.by_results || []).map(r =>
      `<span class="trial-stat"><strong>${r.count}</strong> ${escapeHtml(r.label)}</span>`
    ).join('');
    out.innerHTML = `
      <span class="trial-stat trial-stat-total"><strong>${data.total}</strong> total trials</span>
      ${sourceBadges}
      ${statusBadges}
      ${resultsBadges}
    `;
    trialsStatsLoaded = true;
  } catch (err) {
    out.innerHTML = `<span class="error">${escapeHtml(err.message)}</span>`;
  }
}

function sourceLabel(s) {
  if (s === 'ctgov') return 'ClinicalTrials.gov';
  if (s === 'euctr') return 'EU CTR (CTIS)';
  if (s === 'ictrp') return 'WHO ICTRP';
  return s;
}

function trialExternalUrl(t) {
  if (t.source === 'ctgov') return `https://clinicaltrials.gov/study/${encodeURIComponent(t.source_id)}`;
  if (t.source === 'euctr') return `https://euclinicaltrials.eu/ctis-public/view/${encodeURIComponent(t.source_id)}`;
  if (t.source === 'ictrp') {
    return `https://trialsearch.who.int/Trial2.aspx?TrialID=${encodeURIComponent(t.source_id)}`;
  }
  return null;
}

document.getElementById('form-trials').addEventListener('submit', async (e) => {
  e.preventDefault();
  const out = document.getElementById('trials-results');
  const payload = {
    query: document.getElementById('trials-query').value.trim() || null,
    source: document.getElementById('trials-source').value || null,
    status: document.getElementById('trials-status').value || null,
    phase: document.getElementById('trials-phase').value || null,
    country: document.getElementById('trials-country').value.trim() || null,
    has_results: (() => {
      const v = document.getElementById('trials-has-results').value || '';
      if (v === 'true') return true;
      if (v === 'false') return false;
      return null;
    })(),
    limit: parseInt(document.getElementById('trials-limit').value, 10),
    offset: 0,
  };
  showLoading(out, 'Filtering trials…');
  try {
    const data = await postJson('/api/trials/search', payload);
    if (!data.results.length) {
      out.innerHTML = '<div class="empty">No trials match the filters.</div>';
      return;
    }
    const header = `<div class="trials-summary">Showing ${data.results.length} of ${data.total} matching trials</div>`;
    out.innerHTML = header + data.results.map(renderTrial).join('');
  } catch (err) {
    showError(out, err.message);
  }
});

function renderTrial(t) {
  const externalUrl = trialExternalUrl(t);
  const sourceTag = `<span class="trial-source-tag source-${escapeHtml(t.source)}">${escapeHtml(sourceLabel(t.source))}</span>`;
  const phaseLabel = (t.phases && t.phases.length) ? t.phases.join(', ') : '—';
  const interventions = (t.interventions || []).slice(0, 4).map(iv =>
    `<span class="trial-iv"><span class="trial-iv-type">${escapeHtml(iv.type || '?')}</span> ${escapeHtml(iv.name || '?')}</span>`
  ).join('');
  const sponsorText = (t.sponsors || []).slice(0, 2).map(s =>
    `${s.name || '?'}${s.role === 'lead' ? ' (lead)' : ''}`
  ).join(' · ');
  const countries = (t.countries || []).slice(0, 8).map(c =>
    `<span class="tag">${escapeHtml(c)}</span>`
  ).join('');
  const conditions = (t.conditions || []).slice(0, 5).map(c =>
    `<span class="tag">${escapeHtml(c)}</span>`
  ).join('');
  const status = (t.status || 'UNKNOWN').toLowerCase();
  return `
    <article class="trial">
      <div class="trial-header">
        ${sourceTag}
        <span class="trial-id">${externalUrl ? `<a href="${externalUrl}" target="_blank">${escapeHtml(t.source_id)}</a>` : escapeHtml(t.source_id)}</span>
        <span class="trial-status status-${escapeHtml(status)}">${escapeHtml(t.status || 'UNKNOWN')}</span>
        <span class="trial-phase">${escapeHtml(phaseLabel)}</span>
        ${t.has_results ? '<span class="trial-results-badge">has results</span>' : ''}
      </div>
      <div class="trial-title">${escapeHtml(t.brief_title || t.official_title || '(no title)')}</div>
      ${conditions ? `<div class="trial-section"><span class="trial-label">Conditions:</span> ${conditions}</div>` : ''}
      ${interventions ? `<div class="trial-section"><span class="trial-label">Interventions:</span> ${interventions}</div>` : ''}
      ${sponsorText ? `<div class="trial-section"><span class="trial-label">Sponsors:</span> ${escapeHtml(sponsorText)}</div>` : ''}
      ${countries ? `<div class="trial-section"><span class="trial-label">Countries:</span> ${countries}</div>` : ''}
      ${t.summary ? `<div class="trial-summary">${escapeHtml(truncate(t.summary, 600))}</div>` : ''}
      <div class="trial-footer">
        ${t.start_date ? `Started ${escapeHtml(t.start_date)}` : ''}
        ${t.completion_date ? ` · Completion ${escapeHtml(t.completion_date)}` : ''}
        ${t.enrollment_count ? ` · n=${t.enrollment_count}` : ''}
      </div>
    </article>
  `;
}

// ---- Curative Triad & GNN Discovery --------------------------------

async function loadCurativeDiscovery() {
  const meta = document.getElementById('curative-stats');
  const out = document.getElementById('curative-results');
  showLoading(out, 'Loading RGAT-4H + ComplEx GNN link predictions & Cross-Encoder rankings…');
  meta.innerHTML = '';
  try {
    const res = await fetch('/api/gnn/discovery?top_k=50');
    if (!res.ok) {
      throw new Error(`HTTP ${res.status}`);
    }
    curativeData = await res.json();
    curativeLoaded = true;

    const metrics = curativeData.benchmark_metrics || {};
    const reranker = curativeData.stage2_reranker || {};
    const treats = (metrics.per_relation || {}).TREATS || {};
    const graph = curativeData.graph || {};
    // A figure the outputs do not hold shows as a dash, never as a typed-in number.
    const shown = (value, format) => (value == null ? '—' : format(Number(value)));

    meta.innerHTML = `
      <span class="trial-stat trial-stat-total"><strong>${shown(graph.relations, (n) => n.toLocaleString('en-US'))}</strong> relations</span>
      <span class="trial-stat"><strong>${shown(graph.entities, (n) => n.toLocaleString('en-US'))}</strong> entities</span>
      <span class="trial-stat">TREATS MRR <strong>${shown(treats.filtered_mrr, (x) => x.toFixed(3))}</strong> (Hits@1: ${shown(treats.filtered_hits_at_1, (x) => `${(x * 100).toFixed(1)}%`)})</span>
      <span class="trial-stat">Median Rank <strong>${shown(treats.filtered_median_rank, (x) => String(x))}</strong></span>
      <span class="trial-stat">Stage-2 AUROC <strong>${reranker.cv_oof_auroc != null ? Number(reranker.cv_oof_auroc).toFixed(3) : '—'}</strong></span>
    `;

    renderCurativeView();
  } catch (err) {
    showError(out, err.message);
  }
}

function renderCurativeView() {
  if (!curativeData) return;
  const out = document.getElementById('curative-results');
  const mode = document.getElementById('curative-mode').value;
  const pillar = document.getElementById('curative-pillar').value;
  const limit = parseInt(document.getElementById('curative-limit').value, 10);

  if (mode === 'candidates') {
    let list = (curativeData.stage2_reranker && curativeData.stage2_reranker.candidates) || [];
    if (pillar === 'trm') {
      list = list.filter(c => (c.curative_triad_alignment || '').includes('TRM') || (c.trm_disarmament_score || 0) > 1.5);
    } else if (pillar === 'stem') {
      list = list.filter(c => (c.curative_triad_alignment || '').toLowerCase().includes('stem') || (c.curative_triad_alignment || '').toLowerCase().includes('regen') || (c.stem_cell_regen_score || 0) > 1.5);
    } else if (pillar === 'barrier') {
      list = list.filter(c => (c.curative_triad_alignment || '').toLowerCase().includes('barrier') || (c.curative_triad_alignment || '').includes('PDE4') || (c.barrier_suppression_score || 0) > 1.8);
    }
    const displayed = list.slice(0, limit);
    if (!displayed.length) {
      out.innerHTML = '<div class="empty">No candidates match this pillar filter.</div>';
      return;
    }
    out.innerHTML = displayed.map(renderCurativeCandidate).join('');
  } else {
    const combos = ((curativeData.functional_screen || {}).synergistic_combinations_top_k || []).slice(0, limit);
    if (!combos.length) {
      out.innerHTML = '<div class="empty">No synergistic combinations returned.</div>';
      return;
    }
    out.innerHTML = combos.map(renderCurativeCombination).join('');
  }
}

function renderCurativeCandidate(c) {
  const prob = (Number(c.probability || 0) * 100).toFixed(1);
  const trm = Number(c.trm_disarmament_score || 0).toFixed(2);
  const stem = Number(c.stem_cell_regen_score || 0).toFixed(2);
  const barrier = Number(c.barrier_suppression_score || 0).toFixed(2);

  const targets = (c.matched_targets || []).map(t =>
    `<span class="target-tag">${escapeHtml(t)}</span>`
  ).join('');

  return `
    <article class="candidate report-candidate">
      <div class="candidate-header">
        <span class="candidate-rank">#${c.stage2_rank}</span>
        <span class="candidate-name">${escapeHtml(c.drug_name || '(unnamed)')}</span>
        <span class="evidence strong">${prob}% Probability</span>
        <span class="report-score">Stage-1 GNN rank #${c.stage1_rank}</span>
      </div>
      <div style="margin: 6px 0;">
        <span class="pillar-badge pillar-badge-trm">Pillar 1 (T_RM): ${trm}</span>
        <span class="pillar-badge pillar-badge-stem">Pillar 2 (McSC): ${stem}</span>
        <span class="pillar-badge pillar-badge-barrier">Pillar 3 (Barrier): ${barrier}</span>
      </div>
      <div class="candidate-section">
        <div class="candidate-label">Translational Pathway</div>
        <div class="candidate-text"><strong>${escapeHtml(c.curative_triad_alignment || 'General Candidate')}</strong></div>
      </div>
      ${targets ? `<div class="candidate-section"><div class="candidate-label">Key Molecular Targets</div><div class="candidate-text">${targets}</div></div>` : ''}
      <div class="candidate-section">
        <div class="candidate-label">Clinical Safety Tier</div>
        <div class="candidate-text">${escapeHtml(c.safety_tier || 'Investigational')}</div>
      </div>
    </article>
  `;
}

function renderCurativeCombination(combo) {
  const score = Number(combo.combined_score || 0).toFixed(3);
  const immTargets = (combo.immune_targets || []).map(t => `<span class="target-tag">${escapeHtml(t)}</span>`).join('');
  const regTargets = (combo.regenerative_targets || []).map(t => `<span class="target-tag">${escapeHtml(t)}</span>`).join('');

  return `
    <article class="candidate report-candidate">
      <div class="candidate-header">
        <span class="candidate-rank">#${combo.rank}</span>
        <span class="candidate-name">${escapeHtml(combo.immune_drug)} + ${escapeHtml(combo.regenerative_drug)}</span>
        <span class="evidence strong">Synergy Score ${score}</span>
      </div>
      <div style="margin: 6px 0;">
        <span class="pillar-badge pillar-badge-trm">Pillar 1: Immune Disarmament (${escapeHtml(combo.immune_drug)})</span>
        <span class="pillar-badge pillar-badge-barrier">Pillar 2/3: Regeneration & Barrier (${escapeHtml(combo.regenerative_drug)})</span>
      </div>
      <div class="candidate-section">
        <div class="candidate-label">Molecular Targets</div>
        <div class="candidate-text">
          <div><em>${escapeHtml(combo.immune_drug)}:</em> ${immTargets || '—'}</div>
          <div style="margin-top: 4px;"><em>${escapeHtml(combo.regenerative_drug)}:</em> ${regTargets || '—'}</div>
        </div>
      </div>
      <div class="candidate-section">
        <div class="candidate-label">Mechanism & Non-Overlapping Safety</div>
        <div class="candidate-text">${escapeHtml(combo.safety_notes || 'Dual orthogonal mechanism.')}</div>
      </div>
    </article>
  `;
}

document.getElementById('curative-mode').addEventListener('change', renderCurativeView);
document.getElementById('curative-pillar').addEventListener('change', renderCurativeView);
document.getElementById('curative-limit').addEventListener('change', renderCurativeView);
document.getElementById('btn-curative-refresh').addEventListener('click', loadCurativeDiscovery);

const formGnnPredict = document.getElementById('form-gnn-predict');
if (formGnnPredict) {
  formGnnPredict.addEventListener('submit', async e => {
    e.preventDefault();
    const head = (document.getElementById('gnn-predict-head')?.value || '').trim();
    const tail = (document.getElementById('gnn-predict-tail')?.value || '').trim();
    const relation = document.getElementById('gnn-predict-relation').value;
    const kind = document.getElementById('gnn-predict-kind').value;
    const out = document.getElementById('gnn-predict-results');
    if (!head && !tail) {
      out.innerHTML = '<div class="empty">Please enter either a Head entity, a Tail entity, or both.</div>';
      return;
    }

    const queryDesc = (head && tail)
      ? `(${head}, ${relation}, ${tail})`
      : (head ? `(${head}, ${relation}, ?)` : `(?, ${relation}, ${tail})`);

    showLoading(out, `Evaluating link prediction for ${queryDesc}…`);
    try {
      let url = `/api/gnn/predict?relation=${encodeURIComponent(relation)}&top_k=10`;
      if (head) url += `&head=${encodeURIComponent(head)}`;
      if (tail) url += `&tail=${encodeURIComponent(tail)}`;
      if (kind) url += `&kind=${encodeURIComponent(kind)}`;

      const res = await fetch(url);
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      const data = await res.json();
      if (data.error) throw new Error(data.error);
      const preds = data.predictions || [];
      if (!preds.length) {
        out.innerHTML = '<div class="empty">No link predictions found for this query.</div>';
        return;
      }

      if (data.query_mode === 'triple') {
        const p = preds[0];
        out.innerHTML = `
          <div style="margin-bottom: 8px; font-size: 13px; color: var(--text-dim);">
            Triple Link Evaluation Score:
          </div>
          <div class="result-row" style="display: flex; justify-content: space-between; align-items: center; padding: 12px 16px; background: var(--bg-elev); border: 1px solid var(--accent); border-radius: 8px;">
            <div>
              <strong style="color: var(--text); font-size: 15px;">${escapeHtml(p.head)}</strong>
              <span class="tag" style="margin: 0 8px; background: var(--accent); color: #fff;">${escapeHtml(p.relation)}</span>
              <strong style="color: var(--text); font-size: 15px;">${escapeHtml(p.tail)}</strong>
            </div>
            <div style="font-variant-numeric: tabular-nums;">
              <span class="evidence strong" style="font-size: 15px;">${(Number(p.probability || 0) * 100).toFixed(1)}% probability</span>
              <span style="color: var(--text-dim); margin-left: 10px; font-size: 13px;">score: ${Number(p.score || 0).toFixed(3)}</span>
            </div>
          </div>
        `;
        return;
      }

      const headerText = (data.query_mode === 'reverse')
        ? `Predicted heads for <strong>?</strong> —[<strong>${escapeHtml(relation)}</strong>]→ <strong>${escapeHtml(tail)}</strong>:`
        : `Predicted tails for <strong>${escapeHtml(head)}</strong> —[<strong>${escapeHtml(relation)}</strong>]→ <strong>?</strong>:`;

      out.innerHTML = `
        <div style="margin-bottom: 8px; font-size: 13px; color: var(--text-dim);">
          ${headerText}
        </div>
        ${preds.map(p => `
          <div class="result-row" style="display: flex; justify-content: space-between; align-items: center; padding: 8px 12px; background: var(--bg-elev); border: 1px solid var(--border); border-radius: 6px; margin-bottom: 6px;">
            <div>
              <span style="font-weight: 600; color: var(--accent); margin-right: 8px;">#${p.rank}</span>
              <strong>${escapeHtml(p.name)}</strong>
              <span class="tag" style="margin-left: 8px;">${escapeHtml(p.kind)}</span>
            </div>
            <div style="font-variant-numeric: tabular-nums;">
              <span class="evidence strong">${(Number(p.probability || 0) * 100).toFixed(1)}% prob</span>
              <span style="color: var(--text-dim); margin-left: 8px; font-size: 12px;">score: ${Number(p.score || 0).toFixed(2)}</span>
            </div>
          </div>
        `).join('')}
      `;
    } catch (err) {
      showError(out, err.message);
    }
  });
}

// ---- validations & safety -------------------------------------------

async function loadValidations() {
  const summaryEl = document.getElementById('validations-summary');
  const contentEl = document.getElementById('validations-content');
  if (!summaryEl || !contentEl) return;
  showLoading(contentEl, 'Verifying SHA-256 seals and loading cross-seal audit ledgers...');
  try {
    const [res, synRes, tmRes, kinRes] = await Promise.all([
      fetch('/api/validations'),
      fetch('/api/synthesis'),
      fetch('/api/targets/matrix'),
      fetch('/api/kinome'),
    ]);
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const data = await res.json();
    const syn = synRes.ok ? await synRes.json() : null;
    const tmat = tmRes.ok ? await tmRes.json() : null;
    const kin = kinRes.ok ? await kinRes.json() : null;
    validationsLoaded = true;

    const seals = data.seals || { verified: 0, total: 0, records: [] };
    const mechs = data.mechanisms || { total: 0, records: [] };
    const o1 = data.outcome1_activity_audit && data.outcome1_activity_audit.all_registries;
    const o4 = data.outcome4_safety_audit;
    const cc = syn && syn.corpus_completion;

    summaryEl.innerHTML = `
      <div class="stat-card"><strong>${seals.verified}/${seals.total}</strong><span>SHA-256 Seals Verified</span></div>
      <div class="stat-card"><strong>${cc ? `${cc.n_total_audited_viable_geos}/${cc.n_total_audited_viable_geos}` : '—'}</strong><span>Viable GEOs (${cc ? `${cc.n_total_corpus_geos_accounted} accounted` : '—'})</span></div>
      <div class="stat-card"><strong>${mechs.total}</strong><span>Causal Mechanisms</span></div>
      <div class="stat-card"><strong>${o1 ? `${o1.activity_trials_interventional}/${o1.total_interventional_vitiligo}` : '—'}</strong><span>Outcome 1 Activity Trials</span></div>
      <div class="stat-card"><strong>${o4 ? o4.n_trials_with_posted_ae : '—'}</strong><span>CT.gov Safety-Audited Trials</span></div>
    `;

    const audits = data.biomarker_and_perturbation_audits || [];
    const safetyRows = (o4 && o4.pooled_summary) ? o4.pooled_summary.filter(r => r.exposure_period === 'primary_controlled') : [];
    const s1pr1Rows = (syn && syn.s1pr1_16_context_ledger) || [];
    const strmRows = (syn && syn.endothelium_free_strm_proofs) || [];
    const targetRows = (syn && syn.causal_target_specificity_matrix) || [];
    const tmatRows = (tmat && tmat.targets) || [];
    const tmatSum = (tmat && tmat.summary) || null;
    const kinHead = (kin && kin.headline) || null;
    const kinLeads = (kin && kin.zero_onc_leads) || [];
    const fmtVal = (v, isFold) => (v == null ? '—' : (isFold ? `${Number(v).toFixed(1)}x` : `${Number(v) >= 0 ? '+' : ''}${Number(v).toFixed(2)}`));

    contentEl.innerHTML = `
      <div class="card">
        <h3>Pre-registered Biomarker &amp; Causal Perturbation Audits (${audits.length} Seals · 100% Viable Expression Corpus)</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Domain</th><th>Pre-Reg ID</th><th>Verdict</th><th>Key Quantitative Result</th></tr></thead>
            <tbody>
              ${audits.map(a => `
                <tr>
                  <td><strong>${escapeHtml(a.domain)}</strong></td>
                  <td><code>${escapeHtml(a.id)}</code></td>
                  <td>${String(a.verdict || '—').split(' / ').map(v => `<span class="tag" style="display:inline-block;margin:2px 4px 2px 0;white-space:normal;word-break:break-word;">${escapeHtml(v)}</span>`).join('')}</td>
                  <td>${escapeHtml(a.summary)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>

      ${tmatRows.length ? `
      <div class="card">
        <h3>6-Layer Translational Target Evidence Convergence Matrix (${tmatRows.length} Targets · ${tmatSum ? `${tmatSum.n_white_space_targets} White Space (${tmatSum.n_zero_kg_drug_white_space} Zero-KG-Drug) · ${tmatSum.n_three_species_conserved} 3-Species` : ''})</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Target</th><th>Axis</th><th>Class</th><th>L1: GWAS</th><th>L2: OT Prior</th><th>L3: Human Tissue</th><th>L4: Perturbation</th><th>L5: Species</th><th>L6: Clinical (KG)</th></tr></thead>
            <tbody>
              ${tmatRows.map(r => {
                const cd = r.clinical_drug || {};
                const stageMap = { APPROVAL: 'Approved', APPROVAL_DEPIGMENTING: 'Appr. (depig.)', PHASE_3: 'Phase 3', PHASE_2: 'Phase 2', PHASE_1: 'Phase 1', NONE: 'None' };
                const stLbl = stageMap[cd.highest_vitiligo_stage] || cd.highest_vitiligo_stage || 'None';
                const badge = (r.is_white_space && cd.kg_direct_drug_count === 0) ? 'WHITE SPACE (0 KG)' : (r.is_white_space ? 'White Space' : r.translational_class);
                return `
                  <tr>
                    <td><strong><code>${escapeHtml(r.symbol)}</code></strong></td>
                    <td>${escapeHtml(r.axis)}</td>
                    <td><span class="tag">${escapeHtml(badge)}</span></td>
                    <td>${escapeHtml(r.gwas && r.gwas.label || 'None')}</td>
                    <td><code>${escapeHtml(r.open_targets && r.open_targets.label || 'None')}</code></td>
                    <td>${escapeHtml(r.human_tissue && r.human_tissue.label || '—')}</td>
                    <td>${escapeHtml(r.causal_perturbation && r.causal_perturbation.label || '—')}</td>
                    <td>${escapeHtml(r.species_conservation && r.species_conservation.label || '—')}</td>
                    <td><code>${escapeHtml(stLbl)} (${cd.kg_direct_drug_count ?? 0} KG)</code></td>
                  </tr>
                `;
              }).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      ${kinHead && kinLeads.length ? `
      <div class="card">
        <h3>AlphaFold Kinome &times; ChEMBL 37 Pre-Registered Signaling Audit (Seals #24&ndash;#27 &middot; CC BY-NC 4.0 / CC BY-SA 3.0)</h3>
        <p class="muted" style="margin:6px 0 12px;">
          <strong>Non-commercial research only &middot; strictly &lt; perturbation_in_vitro &middot; excluded from Apache-2.0 / CC BY 4.0 KG.</strong>
          Gate 1: <code>${kinHead.gate1_top15}/${kinHead.gate1_total}</code> top-15 (median rank <code>${kinHead.gate1_median_rank}</code>, <code>${kinHead.gate1_tyr_top5}</code> Tyr) &middot;
          Residue homology &amp; UniProtKB topology: <code>${kinHead.primary_exact_0aa}/${kinHead.primary_conserved_pairs}</code> primary exact &amp; accessible, <code>${kinHead.sensitivity_accessible}/${kinHead.sensitivity_conserved_pairs}</code> sensitivity accessible (sole kill: <code>${escapeHtml(kinHead.sensitivity_flagged_edge)}</code>) &middot;
          ChEMBL 37: <code>${kinHead.kinases_with_phase2}/${kinHead.kinases_total}</code> kinases (<code>${kinHead.kg_expansion_fold}x</code> KG) &middot;
          Whole-proteome: <code>${kinHead.whole_proteome_on_target}/${kinHead.whole_proteome_audited}</code> on-target (<code>${kinHead.whole_proteome_demoted}</code> demoted) &middot;
          Seal #26 scRNA &times; 8 &mu;m spatial: <code>${kinHead.seal26_sc2_leads_validated}/${kinHead.seal26_sc2_leads_total}</code> VAL leads, <code>${kinHead.seal26_sc1_endo_pct}%</code> endo S1PR1, <code>${kinHead.seal26_sc4_regen_epi_over_vasc}x</code> epi &middot;
          CT.gov AE safety: <code>${kinHead.clinical_ae_leads_with_results}/${kinHead.clinical_ae_leads_total}</code> leads across <code>${kinHead.clinical_ae_unique_trials}</code> trials (<code>${Number(kinHead.clinical_ae_active_n || 0).toLocaleString()}</code> active N, <code>${kinHead.clinical_ae_active_pigment_events}</code> vs <code>${kinHead.clinical_ae_control_pigment_events}</code> pigment).
        </p>
        <div style="background:#ffffff;border:1px solid #d8dde6;border-radius:8px;padding:10px;margin:0 0 14px;overflow-x:auto;">
          <img src="/api/kinome/figure.svg" alt="AlphaFold Kinome x ChEMBL 37 3-panel summary" style="display:block;width:100%;height:auto;min-width:680px;" loading="lazy">
        </div>
        <div style="background:#ffffff;border:1px solid #d8dde6;border-radius:8px;padding:10px;margin:0 0 14px;overflow-x:auto;">
          <img src="/api/kinome/singlecell-spatial-figure.svg" alt="Seal #26 Single-Cell &amp; 8 um Visium HD Spatial Kinome Co-Residency" style="display:block;width:100%;height:auto;min-width:680px;" loading="lazy">
        </div>
        <div style="background:#ffffff;border:1px solid #d8dde6;border-radius:8px;padding:10px;margin:0 0 14px;overflow-x:auto;">
          <img src="/api/kinome/structure-genetics-figure.svg" alt="Seal #27 3D AFDB v6 Accessibility, gnomAD/MGI Genetics, &amp; Causal JAK1-Escape Audit" style="display:block;width:100%;height:auto;min-width:680px;" loading="lazy">
        </div>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Drug</th><th>Seal #25 Axis</th><th>Panel-50 Peak</th><th>Whole-Proteome Verdict</th><th>External &le;10&times; / MoA</th><th>VAL-KINOME-2026-V1 Tier &amp; Watchpoint</th></tr></thead>
            <tbody>
              ${kinLeads.map(r => `
                <tr>
                  <td><strong>${escapeHtml(r.pref_name)}</strong><br><small><code>${escapeHtml(r.molecule_chembl_id)}</code> &middot; Ph ${escapeHtml(String(r.max_phase))}</small></td>
                  <td><code>${escapeHtml(r.seal25_selectivity_class)}</code></td>
                  <td><code>${escapeHtml(r.seal25_peak_kinase)} (${r.seal25_peak_pchembl != null ? Number(r.seal25_peak_pchembl).toFixed(2) : 'MoA'})</code></td>
                  <td><span class="tag">${escapeHtml(r.full_proteome_selectivity_class)}</span></td>
                  <td>${escapeHtml(r.top_external_coengaged_summary)}${r.external_curated_moas && r.external_curated_moas.length ? ` &middot; MoA: ${escapeHtml(r.external_curated_moas.join(', '))}` : ''}</td>
                  <td><strong>${escapeHtml(r.assay_tier)}</strong>: ${escapeHtml(r.watchpoint)}${r.ctgov_posted_trials > 0 ? `<br><small class="muted"><code>CT.gov (${r.ctgov_posted_trials} tr, N=${Number(r.ctgov_active_n || 0).toLocaleString()}): ${r.ctgov_active_sae_pct != null ? Number(r.ctgov_active_sae_pct).toFixed(1) + '% SAE' : '-'} · LFT ${r.ctgov_lft_events || 0} · rash ${r.ctgov_non_ocular_rash_events || 0} · pigm ${r.ctgov_pigment_events || 0}${r.ctgov_oncology_trials ? ' · ONC COMBO' : ''}</code></small>` : ''}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      ${strmRows.length ? `
      <div class="card">
        <h3>Endothelium-Free CD8+ TRM Double Dissociation (Sealed S_TRM vs. S1PR1)</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Seal</th><th>GEO</th><th>Species &amp; Design</th><th>Skin S_TRM</th><th>Comparator</th><th>AUROC</th><th>S1PR1 Collapse</th><th>Diagnostic Note</th></tr></thead>
            <tbody>
              ${strmRows.map(r => `
                <tr>
                  <td>#${r.seal}</td>
                  <td><code>${escapeHtml(r.accession)}</code></td>
                  <td><strong>${escapeHtml(r.species)}</strong> · ${escapeHtml(r.design)}</td>
                  <td><code>${Number(r.skin_s_trm) >= 0 ? '+' : ''}${Number(r.skin_s_trm).toFixed(3)}</code></td>
                  <td><code>${Number(r.comparator_s_trm) >= 0 ? '+' : ''}${Number(r.comparator_s_trm).toFixed(3)}</code></td>
                  <td><code>${Number(r.s_trm_auroc).toFixed(3)}</code></td>
                  <td>${escapeHtml(r.s1pr1_collapse)}</td>
                  <td>${escapeHtml(r.note)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      ${targetRows.length ? `
      <div class="card">
        <h3>Cross-Context Causal Target Specificity Matrix (PDE4B, ITGA6, LAMC2, IL1B)</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Biological Context</th><th>PDE4B</th><th>ITGA6</th><th>LAMC2</th><th>IL1B / IL1</th><th>Mechanistic Takeaway</th></tr></thead>
            <tbody>
              ${targetRows.map(r => {
                const isFold = String(r.context || '').includes('GSE247694');
                return `
                  <tr>
                    <td><strong>${escapeHtml(r.context)}</strong></td>
                    <td><code>${fmtVal(r.PDE4B, false)}</code></td>
                    <td><code>${fmtVal(r.ITGA6, false)}</code></td>
                    <td><code>${fmtVal(r.LAMC2, false)}</code></td>
                    <td><code>${fmtVal(r.IL1B, isFold)}</code></td>
                    <td>${escapeHtml(r.takeaway)}</td>
                  </tr>
                `;
              }).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      ${s1pr1Rows.length ? `
      <div class="card">
        <h3>Sixteen-Context S1PR1 Constancy &amp; Vascular-Confounding Ledger</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>#</th><th>Seal</th><th>GEO</th><th>Species</th><th>Compartment</th><th>Observed Metric</th><th>Mechanistic Role</th></tr></thead>
            <tbody>
              ${s1pr1Rows.map(r => `
                <tr>
                  <td>${r.context}</td>
                  <td>#${r.seal}</td>
                  <td><code>${escapeHtml(r.accession)}</code></td>
                  <td><em>${escapeHtml(r.species)}</em></td>
                  <td>${escapeHtml(r.compartment)}</td>
                  <td><code>${escapeHtml(r.metric)}</code></td>
                  <td>${escapeHtml(r.role)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      ${safetyRows.length ? `
      <div class="card">
        <h3>Outcome 4: Primary Controlled CT.gov Safety Summary (${o4.n_trials_with_posted_ae} Audited Trials)</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Modality</th><th>Arm Role</th><th>Trials / Arms</th><th>SAEs (Affected / At Risk)</th><th>SAE Rate</th><th>Deaths</th></tr></thead>
            <tbody>
              ${safetyRows.map(r => `
                <tr>
                  <td><code>${escapeHtml(r.modality)}</code></td>
                  <td>${escapeHtml(r.arm_role)}</td>
                  <td>${r.n_trials} / ${r.n_arms}</td>
                  <td>${r.sae_affected} / ${r.sae_at_risk}</td>
                  <td>${Number(r.sae_rate_pct).toFixed(2)}%</td>
                  <td>${r.deaths_affected}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>` : ''}

      <div class="card">
        <h3>Curated Causal Mechanisms (${mechs.total})</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>ID</th><th>Outcome</th><th>Support Reaches</th><th>Status</th><th>Evidence (For / Bounds)</th><th>Claim</th></tr></thead>
            <tbody>
              ${(mechs.records || []).map(m => `
                <tr>
                  <td><code>${escapeHtml(m.id)}</code></td>
                  <td>Outcome ${escapeHtml(m.outcome)}</td>
                  <td>${escapeHtml(m.support_reaches_label || '—')}</td>
                  <td><span class="tag">${escapeHtml(m.status)}${m.seal_prefix ? ` (${escapeHtml(m.seal_prefix)})` : ''}</span></td>
                  <td>${m.supporting_count} / ${m.bounding_count}</td>
                  <td>${escapeHtml(m.title)}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>

      <div class="card">
        <h3>Cryptographic Pre-Registration Seal Ledger (${seals.verified}/${seals.total} Live SHA-256 Verified)</h3>
        <div class="table-wrap">
          <table>
            <thead><tr><th>Status</th><th>Scope</th><th>Document</th><th>SHA-256</th><th>Sealed</th></tr></thead>
            <tbody>
              ${(seals.records || []).map(s => `
                <tr>
                  <td><strong>${s.verified ? 'OK' : 'FAIL'}</strong></td>
                  <td>${escapeHtml(s.scope)}</td>
                  <td><code>${escapeHtml(s.document)}</code></td>
                  <td><code>${escapeHtml(s.sha256_prefix || '—')}</code></td>
                  <td>${escapeHtml(s.sealed_at || '—')}</td>
                </tr>
              `).join('')}
            </tbody>
          </table>
        </div>
      </div>
    `;
  } catch (err) {
    showError(contentEl, err.message);
  }
}

// ---- init -----------------------------------------------------------

// Trial results is the default panel, so it loads without a tab click.
loadEvidence();
