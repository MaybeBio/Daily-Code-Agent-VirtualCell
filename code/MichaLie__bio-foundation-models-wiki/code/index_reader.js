/* Search runs entirely in this page. Only an explicit record link uses a fragment. */
(() => {
  'use strict';
  const $ = id => document.getElementById(id);
  const {rows, held, tasks, routes, source_notes:sourceNotes, review_pairs:pairs,
    modalities, access, audits, groups} = JSON.parse($('catalogue-data').textContent);
  const esc = text => String(text ?? '').replace(/[&<>"']/g, c =>
    ({'&':'&amp;', '<':'&lt;', '>':'&gt;', '"':'&quot;', "'":'&#39;'}[c]));
  const fold = value => String(value ?? '').normalize('NFKC').toLowerCase().trim().replace(/\s+/g,' ');
  const compact = value => fold(value).replace(/[\s‐‑‒–—-]+/g,'');
  const q = $('q'), table = $('tb'), note = $('readerNote'), panel = $('filter-panel'), year = $('year');
  const current = new Map(rows.map(row => [row.id, row]));
  const pending = new Map(held.map(item => [item.id, item]));
  const alphabetical = new Intl.Collator('en', {sensitivity:'base', numeric:true});
  const visibleAccess = r => groups[r.id];
  const available = (r, url) => !(sourceNotes[r.id] || []).some(n => n.source === url && n.unavailable);
  const resources = r => r.code_links.filter(link => available(r, link.url));
  const names = new Map(), titles = new Map(), keywords = new Map(), labels = new Map();
  // Preserve evidence added after an editorial action without showing internal instructions.
  const auditText = r => r.audit_note.replace(/\s*Action:[\s\S]*?(?=\s\d{4}-\d\d-\d\d:|$)/g,'').trim();
  function add(map, label, id) {
    const key = compact(label);
    if (!key) return;
    if (!map.has(key)) map.set(key, new Set());
    map.get(key).add(id);
  }
  for (const row of [...rows, ...held]) {
    const identity = [row.name, ...(row.aliases || [])];
    for (const label of identity) {
      add(names, label, row.id);
      // A family member or a shared short title is a hint, never a new catalogue alias.
      const head = label.split(' (')[0].trim();
      if (head !== label) add(titles, head, row.id);
      if (head.includes(' / ')) {
        for (const part of head.split(' / ')) if (part.length >= 2) add(titles, part, row.id);
      }
    }
    labels.set(row.id, identity.map(compact));
    if (pending.has(row.id)) continue;
    const text = [...identity, row.id, row.description, modalities[row.modality], row.io, row.use_cases,
      row.year, row.status, auditText(row), access[visibleAccess(row)], audits[row.audit_state]];
    keywords.set(row.id, fold(text.join(' ')));
  }
  for (const pair of pairs) {
    for (const term of pair.current_terms) add(titles, term, pair.current);
    for (const term of pair.pending_terms) add(titles, term, pair.pending);
  }
  const fields = {
    modchips: {labels:{...modalities, dna:'DNA', complex:'Structure', singlecell:'Single cell',
      multimodal:'Multimodal', platform:'Platforms', benchmark:'Benchmarks'}, value:r => r.modality},
    accchips: {labels:access, value:visibleAccess},
    auditchips: {labels:audits, value:r => r.audit_state},
  };
  const limits = {
    models: {label:'Models only', test:r => !['benchmark','platform'].includes(r.modality)},
    hasResource: {label:'Resource link', test:r => resources(r).length > 0},
    canonical: {label:'★ Starred', test:r => r.canonical},
    nc: {label:'Non-commercial flag', test:r => r.noncommercial},
    edited: {label:'Edited since review', test:r => r.date_modified > r.verified},
  };
  const choices = {modchips:new Set(), accchips:new Set(), auditchips:new Set(), togchips:new Set()};
  const state = {task:null, order:'', dir:1, keywords:false, record:null};
  const chips = [];
  const exampleButtons = [];
  const openIds = new Set();
  const header = document.querySelectorAll('th[data-k]');

  function passes(row) {
    if (state.task && !state.task.ids.includes(row.id)) return false;
    if (year.value && (row.year || 'unknown') !== year.value) return false;
    for (const [id, field] of Object.entries(fields)) {
      if (choices[id].size && !choices[id].has(field.value(row))) return false;
    }
    return [...choices.togchips].every(key => limits[key].test(row));
  }

  // Match a full name in text without treating punctuation as a regular expression.
  function nameMention(text, name) {
    let start = text.indexOf(name);
    const word = /[\p{L}\p{N}]/u;
    while (start >= 0) {
      const end = start + name.length;
      if ((!start || !word.test(text[start - 1])) &&
          (end === text.length || !word.test(text[end]))) return true;
      start = text.indexOf(name, start + 1);
    }
    return false;
  }

  function search() {
    const query = fold(q.value);
    const key = compact(query);
    const byId = current.has(query) || pending.has(query);
    const missing = query.startsWith('bfm-') && !byId;
    const matches = [], mentions = [], hidden = [], excluded = [], alternatives = [];
    const exact = new Set(), notices = new Set();
    if (missing && state.record) return {matches, exact, missing, notices};
    const full = byId ? [query] : [...(names.get(key) || [])];
    const short = byId ? [] : [...(titles.get(key) || [])];
    for (const id of full) (pending.has(id) ? notices : exact).add(id);
    const named = full.length > 0;
    for (const id of short) {
      if (pending.has(id)) notices.add(id);
      else if (!named) exact.add(id);
      else if (!exact.has(id)) alternatives.push(id);
    }
    const precise = named || short.length > 0;
    // Register notices live outside the result table. Never treat a held record as a result.
    if (!byId && key.length >= 4) {
      for (const item of held) {
        if (labels.get(item.id).some(name => name.includes(key))) notices.add(item.id);
      }
    }
    const pair = pairs.find(p => exact.has(p.current) || notices.has(p.pending));
    if (pair) notices.add(pair.pending);
    const words = query.split(' ').filter(Boolean);
    for (const row of rows) {
      if (exact.has(row.id)) {
        (passes(row) ? matches : hidden).push(row);
      } else if (!byId && !alternatives.includes(row.id)) {
        const text = keywords.get(row.id);
        const variant = key.length >= 3 && labels.get(row.id).some(name => name.includes(key));
        const found = precise ? nameMention(text, query) || variant : words.every(t => text.includes(t)) || variant;
        if (!found) continue;
        if (passes(row)) (precise ? mentions : matches).push(row);
        else if (query && !precise) excluded.push(row);
      }
    }
    matches.sort(compare);
    if (state.keywords && mentions.length) matches.push(...mentions.sort(compare));
    return {matches, exact, named, precise, alternatives, notices, pair, hidden, mentions, excluded,
      missing:missing && !matches.length && !excluded.length && !notices.size};
  }

  const orderOf = (list, key) => Object.keys(list).indexOf(key);
  const comparators = {
    name: (a,b) => alphabetical.compare(a.name, b.name),
    modality: (a,b) => orderOf(modalities,a.modality) - orderOf(modalities,b.modality),
    access: (a,b) => orderOf(access,visibleAccess(a)) - orderOf(access,visibleAccess(b)),
    audit: (a,b) => orderOf(audits,a.audit_state) - orderOf(audits,b.audit_state),
    year: (a,b) => Number(a.year) - Number(b.year),
  };
  function compare(a, b) {
    // Missing publication years remain last in either direction.
    if (state.order === 'year' && (!a.year || !b.year) && a.year !== b.year) return a.year ? -1 : 1;
    const value = state.order ? comparators[state.order](a,b) :
      comparators.modality(a,b) || Number(b.canonical) - Number(a.canonical);
    return state.dir * value || comparators.name(a,b) || a.id.localeCompare(b.id);
  }

  function buildChip(id, key, label, total) {
    if (!total) return;
    const button = document.createElement('button');
    button.type = 'button';
    button.className = 'chip';
    button.dataset.k = key;
    if (id === 'modchips' && modalities[key] !== label) button.title = modalities[key];
    button.innerHTML = esc(label) + ' <span class="c">' + total + '</span>';
    button.addEventListener('click', () => {
      const set = choices[id];
      if (set.has(key)) set.delete(key);
      else set.add(key);
      changed();
    });
    $(id).append(button);
    chips.push({id,key,label,button});
  }
  for (const [id, field] of Object.entries(fields)) {
    for (const [key,label] of Object.entries(field.labels)) {
      buildChip(id, key, label, rows.filter(row => field.value(row) === key).length);
    }
  }
  for (const [key,limit] of Object.entries(limits)) {
    buildChip('togchips', key, limit.label, rows.filter(limit.test).length);
  }
  for (const y of [...new Set(rows.map(r => r.year))].sort().reverse()) {
    const total = rows.filter(r => r.year === y).length;
    year.add(new Option((y || 'Unspecified') + ' (' + total + ')', y || 'unknown'));
  }
  year.addEventListener('change', changed);
  for (const task of tasks) {
    const item = document.createElement('div');
    item.className = 'example';
    const button = document.createElement('button');
    button.className = 'qcbtn';
    button.type = 'button';
    button.textContent = task.label + ' (' + task.ids.length + ')';
    const names = document.createElement('span');
    names.textContent = task.ids.map(id => current.get(id).name).join(', ');
    button.addEventListener('click', () => {
      state.task = state.task === task ? null : task;
      button.closest('details').open = false;
      changed();
      goToResults();
    });
    item.append(button, names);
    $('examples').append(item);
    exampleButtons.push({button,task});
  }

  function syncControls() {
    const active = [];
    for (const {id,key,label,button} of chips) {
      const pressed = choices[id].has(key);
      button.setAttribute('aria-pressed', String(pressed));
      if (pressed) active.push(label);
    }
    for (const {button,task} of exampleButtons) {
      button.setAttribute('aria-pressed', String(state.task === task));
    }
    if (year.value) active.push(year.value === 'unknown' ? 'Unspecified year' : year.value);
    if (state.task) active.push(state.task.label);
    $('active').textContent = active.length > 3 ? active.length + ' filters selected' : active.join(' · ');
    $('active').hidden = !active.length;
    $('clear-search').hidden = !q.value;
    $('refine').disabled = !active.length;
    $('reset').disabled = !active.length && !q.value && !state.order && !openIds.size;
    for (const th of header) {
      const isSorted = th.dataset.k === state.order;
      if (isSorted) th.setAttribute('aria-sort', state.dir === 1 ? 'ascending' : 'descending');
      else th.removeAttribute('aria-sort');
    }
    syncSticky();
  }

  const action = (name,label) => '<button class="inline" type="button" data-action="' +
    name + '">' + esc(label) + '</button>';
  function choice(id) {
    const row = current.get(id);
    return '<button class="inline" type="button" data-action="title" data-id="' + esc(id) + '">' +
      esc(row.name) + ' · ' + esc(modalities[row.modality]) + '</button>';
  }
  function explain(result) {
    const {matches, exact, named, precise, alternatives, missing, mentions, hidden,
      excluded, notices, pair} = result;
    const lines = [];
    if (state.task) {
      lines.push('<b>' + esc(state.task.label) + '</b> · ' + matches.length + ' of ' +
        state.task.ids.length + ' examples ' + action('task','Remove task'));
    }
    if (missing) {
      lines.push('This ID is absent from both the catalogue and its review register. ' +
        action('all','Show all records'));
    } else {
      if (hidden.length) {
        const label = hidden.length === 1 ? esc(hidden[0].name) + ' does' : hidden.length + ' matching records do';
        lines.push('<strong>' + label + ' not match the selected filters.</strong> ' +
          action('unfilter','Show without filters'));
      }
      if (exact.size > 1) lines.push('Several records share this name. Check the modality and ID.');
      if (alternatives.length) {
        lines.push('<span class="alternatives"><b>Similar names</b> ' +
          alternatives.map(choice).join(' ') + '</span>');
      }
      if (exact.has('bfm-storm')) {
        const other = routes['bfm-storm']?.find(r => r.kind === 'different');
        if (other) lines.push('Here STORM is a spatial biology model. ' + anchor(other.url, other.label + ' ↗'));
      }
      if (pair) {
        lines.push('<strong data-pair="' + esc(pair.current) + '">' + esc(pair.text) + '</strong>' +
          (exact.has(pair.current) ? '' : ' ' + choice(pair.current)));
      }
      if (mentions.length) {
        const n = mentions.length;
        const row = matches.find(row => exact.has(row.id));
        const first = row && exact.size === 1 ?
          '<b>' + (named ? 'Name or alias' : 'Title match') + ' · ' + esc(row.name) + '</b> &nbsp; ' : '';
        lines.push(first + action('keywords', state.keywords ? 'Hide other mentions' :
          'Show ' + n + ' other ' + (n === 1 ? 'mention' : 'mentions')));
      }
      if (!matches.length && !precise) {
        if (excluded.length) {
          const label = excluded.length === 1 ? esc(excluded[0].name) + ' matches your search' :
            excluded.length + ' records match your search';
          lines.push(label + ' outside the selected filters. ' + action('unfilter','Show without filters'));
        } else if (fold(q.value)) {
          lines.push('No published records match. Try a different name or keyword.');
        } else {
          lines.push('No records match this combination. ' + action('unfilter','Clear filters'));
        }
      }
    }
    if (notices.size) {
      let text = '<div class="held"><strong>Under review · excluded from results</strong>';
      for (const id of [...notices].slice(0,3)) {
        const item = pending.get(id);
        text += '<p><b>' + esc(item.name) + '</b> · ' + esc(item.reason) +
          '<small><a href="#' + esc(id) + '">' + esc(id) + '</a> · Since <time>' + esc(item.since) + '</time></small></p>';
      }
      if (notices.size > 3) text += '<p>Showing three of ' + notices.size + ' register matches.</p>';
      note.innerHTML = lines.map(line => '<p>' + line + '</p>').join('') + text +
        '<a href="UNDER_REVIEW.md" target="_blank" rel="noopener noreferrer">Read the reasons and conditions for inclusion ↗</a></div>';
    } else {
      note.innerHTML = lines.map(line => '<p>' + line + '</p>').join('');
    }
    note.hidden = !lines.length && !notices.size;
    document.querySelector('.tablewrap').hidden = !matches.length;
  }

  const anchor = (url, label, title='') =>
    '<a href="' + esc(url) + '" target="_blank" rel="noopener noreferrer"' +
      (title ? ' aria-label="' + esc(title) + '"' : '') + '>' + esc(label) + '</a>';
  const badge = row => '<span class="badge b-' + visibleAccess(row) + '">' +
    esc(access[visibleAccess(row)]) + '</span>';
  const verdict = row => '<span class="badge a-' + row.audit_state + '">' +
    esc(audits[row.audit_state]) + '</span>';
  const field = (label,text) => text ? '<p><b>' + esc(label) + '</b> ' + esc(text) + '</p>' : '';
  const rowCache = new Map();

  function rowElement(row) {
    if (rowCache.has(row.id)) return rowCache.get(row.id);
    const tr = document.createElement('tr');
    tr.id = row.id;
    tr.className = 'row';
    const links = [];
    const paper = row.paper_links.find(link => available(row, link.url));
    const resource = resources(row)[0];
    if (paper) links.push(anchor(paper.url, 'Paper', 'Paper for ' + row.name));
    if (resource) links.push(anchor(resource.url, 'Resource', 'Resource for ' + row.name));
    const star = row.canonical ? '<span class="name-star" aria-hidden="true">★</span><span class="sr"> (starred)</span>' : '';
    const nc = row.noncommercial ? '<span class="nc">Non-commercial</span>' : '';
    const part = visibleAccess(row) === 'terms' ? '<span class="excerpt">' + esc(row.status) + '</span>' : '';
    tr.innerHTML =
      '<th scope="row"><button class="exp" type="button" aria-expanded="false">' +
      '<span class="nm">' + esc(row.name) + star + '</span></button></th>' +
      '<td class="area"><span class="category">' + esc(modalities[row.modality]) + '</span></td>' +
      '<td class="access" data-access="' + visibleAccess(row) + '">' + badge(row) + nc + part + '</td>' +
      '<td class="audit">' + verdict(row) + '</td>' +
      '<td class="yr">' + (row.year ? esc(row.year) : '<span aria-hidden="true">—</span><span class="sr">Year unspecified</span>') + '</td>' +
      '<td class="io"><span>' + esc(row.io || row.use_cases) + '</span>' +
        (row.io ? '<span class="uses">' + esc(row.use_cases) + '</span>' : '') + '</td>' +
      '<td class="lnk"><div>' + links.join(' ') + '</div></td>';
    rowCache.set(row.id, tr);
    return tr;
  }

  function detailLinks(row, items) {
    return items.filter(link => available(row, link.url)).map(link =>
      anchor(link.url, link.label === 'Link' ? new URL(link.url).hostname : link.label)).join(' ');
  }

  function evidence(row) {
    const sources = row.sources.map(url => available(row, url) ?
      '<li>' + anchor(url, url) + '</li>' :
      '<li class="source-inactive">Historical address · ' + esc(url) + '</li>');
    return '<details class="sources"><summary>Evidence sources (' + sources.length +
      ')</summary><ul>' + sources.join('') + '</ul></details>';
  }

  function detailsFor(row) {
    const papers = detailLinks(row, row.paper_links);
    const resources = detailLinks(row, row.code_links);
    const routesForRecord = (routes[row.id] || []).map(route =>
      '<p class="related">' + anchor(route.url, route.label + ' ↗') + '</p>').join('');
    const warnings = (sourceNotes[row.id] || []).map(n => '<p class="reader-warning"><b>Source check · ' +
      esc(n.checked) + '</b> ' + esc(n.text) + '</p>').join('');
    const pair = pairs.find(p => p.current === row.id);
    const split = pair && !note.querySelector('[data-pair="' + row.id + '"]') ? '<p class="reader-warning">' + esc(pair.text) +
      ' <a href="#' + esc(pair.pending) + '">See review notice</a></p>' : '';
    const modified = row.date_modified ? '<span>Edited ' + esc(row.date_modified) + '</span>' : '';
    const flag = row.noncommercial ? 'Non-commercial terms apply to at least one part of this entry.' :
      'Check the terms for each file or service before reuse.';
    const reviewText = auditText(row);
    const evidenceText = reviewText.length > 420 ?
      '<details class="review-note"><summary>Full review note</summary><p>' + esc(reviewText) + '</p></details>' :
      field('Review note', reviewText);
    return '<div class="detail"><div class="detail-head"><div class="dates"><span>Evidence checked ' +
      esc(row.verified) + '</span>' + modified + '</div><a class="permalink" href="#' + esc(row.id) +
      '" title="Direct link to this record">' + esc(row.id) + ' ↗</a></div>' + warnings + split +
      '<div class="columns"><div><h3>What it covers</h3>' +
      '<p>' + esc(row.description) + '</p>' + field('Also known as', (row.aliases || []).join(' · ')) +
      field('Inputs and outputs', row.io) + field('Uses', row.use_cases) + routesForRecord +
      '</div><div><h3>Access and evidence</h3><p class="full-status">' + esc(row.status) + '</p>' +
      '<p>' + (row.noncommercial ? '<strong>' + flag + '</strong>' : flag) + '</p>' +
      (papers ? '<div class="links papers"><b>Papers</b> ' + papers + '</div>' : '') +
      (resources ? '<div class="links resources"><b>Resources</b> ' + resources + '</div>' : '') +
      evidenceText + evidence(row) + '<p class="added">Added ' + esc(row.date_added) + '</p>' +
      '</div></div></div>';
  }

  // Keep the summary rows. Opening one entry never recreates its neighbours.
  function expand(id, opened, focus=false) {
    const tr = rowCache.get(id);
    const button = tr.querySelector('.exp');
    const detailId = 'detail-' + id;
    if (opened && !openIds.has(id)) {
      const detail = document.createElement('tr');
      detail.id = detailId;
      detail.className = 'detailrow';
      detail.innerHTML = '<td colspan="7">' + detailsFor(current.get(id)) + '</td>';
      tr.after(detail);
      button.setAttribute('aria-controls', detailId);
      openIds.add(id);
    } else if (!opened) {
      $(detailId)?.remove();
      button.removeAttribute('aria-controls');
      openIds.delete(id);
    }
    tr.classList.toggle('open', opened);
    button.setAttribute('aria-expanded', String(opened));
    if (focus) button.focus({preventScroll:true});
    $('reset').disabled = $('refine').disabled && !q.value && !state.order && !openIds.size;
  }

  function render(keepOpen=false) {
    const result = search();
    const opened = keepOpen ? new Set(openIds) : null;
    for (const id of openIds) expand(id, false);
    const elements = result.matches.map(row => {
      const tr = rowElement(row);
      tr.classList.toggle('exact-match', result.exact.has(row.id));
      return tr;
    });
    table.replaceChildren(...elements);
    if (opened) for (const tr of elements) if (opened.has(tr.id)) expand(tr.id, true);
    $('count').textContent = elements.length + ' of ' + rows.length + ' records';
    syncControls();
    explain(result);
  }

  function dropRecordLink() {
    if (!state.record) return;
    state.record = null;
    try { history.replaceState(null, '', location.href.split('#')[0]); }
    catch { location.hash = ''; }
  }
  function clearFilters() {
    for (const set of Object.values(choices)) set.clear();
    year.value = '';
    state.task = null;
  }
  function changed() {
    dropRecordLink();
    state.keywords = false;
    render();
  }
  function goToResults() {
    // When jumping over filters, keep their buttons out from under the sticky search bar.
    showPanel(false);
    $('results').focus({preventScroll:true});
    $('results').scrollIntoView({block:'start'});
  }
  function goToSearch() {
    q.focus({preventScroll:true});
    $('search-start').scrollIntoView({block:'start'});
  }
  function reset() {
    clearFilters();
    showPanel(!window.matchMedia('(max-width:900px)').matches);
    q.value = '';
    state.order = '';
    state.dir = 1;
    changed();
  }
  function syncSticky() {
    const controls = $('search-area');
    const height = getComputedStyle(controls).position === 'sticky' ?
      controls.getBoundingClientRect().height : 0;
    document.documentElement.style.setProperty('--sticky-controls-height', height + 'px');
  }
  function showPanel(open) {
    panel.hidden = !open;
    $('filters').setAttribute('aria-expanded', String(open));
  }
  $('filters').addEventListener('click', () => {
    // When filters have scrolled out of view, bring them back on the first click.
    const offscreen = panel.getBoundingClientRect().top + 2 <
      $('search-area').getBoundingClientRect().bottom;
    const show = panel.hidden || offscreen;
    showPanel(show);
    if (show) $('search-start').scrollIntoView({block:'start'});
  });

  note.addEventListener('click', event => {
    const button = event.target.closest('button');
    if (!button) return;
    const command = button.dataset.action;
    if (command === 'keywords') {
      state.keywords = !state.keywords;
      render();
      note.querySelector('[data-action="keywords"]').focus({preventScroll:true});
      return;
    }
    if (command === 'title') q.value = button.dataset.id;
    if (command === 'task') state.task = null;
    if (command === 'unfilter') clearFilters();
    if (command === 'all') reset();
    else changed();
    goToResults();
  });
  q.addEventListener('input', () => {
    const above = $('results').getBoundingClientRect().top < 0;
    changed();
    if (above) $('results').scrollIntoView({block:'start'});
  });
  q.addEventListener('keydown', event => {
    if (event.isComposing) return;
    if (event.key === 'Enter') { event.preventDefault(); goToResults(); }
    if (event.key === 'Escape') { event.preventDefault(); q.value = ''; changed(); }
  });
  $('clear-search').addEventListener('click', () => { q.value = ''; changed(); q.focus(); });
  $('refine').addEventListener('click', () => {
    clearFilters();
    showPanel(!window.matchMedia('(max-width:900px)').matches);
    changed();
    goToSearch();
  });
  $('reset').addEventListener('click', () => { reset(); goToSearch(); });
  $('jump').addEventListener('click', goToResults);
  $('back').addEventListener('click', goToSearch);

  for (const th of header) {
    th.querySelector('button').addEventListener('click', () => {
      if (state.order !== th.dataset.k) { state.order = th.dataset.k; state.dir = 1; }
      else if (state.dir === 1) state.dir = -1;
      else { state.order = ''; state.dir = 1; }
      render(true);
    });
  }

  table.addEventListener('click', event => {
    const link = event.target.closest('a.permalink');
    if (link && !event.ctrlKey && !event.metaKey && !event.shiftKey && !event.altKey) {
      event.preventDefault();
      state.record = link.hash.slice(1);
      try { history.replaceState(null, '', link.hash); }
      catch { location.hash = link.hash; }
      return;
    }
    const tr = event.target.closest('tr.row');
    if (!tr || event.target.closest('a') ||
        (!event.target.closest('button') && window.getSelection()?.toString())) return;
    if (state.record === tr.id && openIds.has(tr.id)) dropRecordLink();
    expand(tr.id, !openIds.has(tr.id), !!event.target.closest('button'));
  });
  table.addEventListener('keydown', event => {
    if (event.key !== 'Escape') return;
    const tr = event.target.closest('tr');
    const id = tr?.classList.contains('detailrow') ? tr.previousElementSibling.id : tr?.id;
    if (!openIds.has(id)) return;
    if (state.record === id) dropRecordLink();
    expand(id, false, true);
    rowCache.get(id).querySelector('button').scrollIntoView({block:'nearest'});
  });

  function openFragment() {
    let id;
    try { id = fold(decodeURIComponent(location.hash.slice(1))); }
    catch { return false; }
    if (!/^bfm-[a-z0-9-]+$/.test(id)) return false;
    clearFilters();
    state.record = id;
    state.keywords = false;
    state.order = '';
    state.dir = 1;
    q.value = id;
    showPanel(false);
    render();
    if (current.has(id)) expand(id, true);
    const target = current.has(id) ? $(id).querySelector('button') : note;
    target.focus({preventScroll:true});
    $('results').scrollIntoView({block:'start'});
    return true;
  }
  window.addEventListener('hashchange', () => {
    if (!openFragment() && !location.hash && state.record) reset();
  });
  window.addEventListener('resize', syncSticky);
  if (typeof ResizeObserver !== 'undefined') new ResizeObserver(syncSticky).observe($('search-area'));
  if (document.fonts) document.fonts.ready.then(syncSticky);
  $('local').hidden = !(location.protocol === 'file:' ||
    ['localhost','127.0.0.1','[::1]'].includes(location.hostname));
  showPanel(!window.matchMedia('(max-width:900px)').matches);
  if (!openFragment()) render();
})();
