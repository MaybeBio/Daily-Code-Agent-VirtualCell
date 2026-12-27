/* Optional local browser tests.
   node maintenance/check_reader.cjs [chromium|webkit|firefox]
   Defaults to docs/index.html. READER_URL can point to the same page on loopback.
   Only local files and loopback requests are permitted. */
const path = require('node:path');
const fs = require('node:fs');
const {pathToFileURL} = require('node:url');
const assert = require('node:assert/strict');
const pw = require(process.env.PLAYWRIGHT_ROOT || 'playwright');
const root = path.join(__dirname, '..');
const source = process.env.READER_URL || pathToFileURL(path.join(root, 'docs/index.html')).href;
const read = file => JSON.parse(fs.readFileSync(path.join(root, file), 'utf8'));
const records = read('models_final.json');
const held = read('records_under_review.json').entries.map(e=>e.record);
const {tasks, routes, source_notes} = read('reader_links.json');
const engine = process.argv[2] || 'chromium';
const checks = {engine, protocol:new URL(source).protocol};
const errors = [], requests = [];
const local = address => {
  const url = new URL(address);
  return ['file:', 'data:'].includes(url.protocol) ||
    (url.protocol === 'http:' && ['localhost','127.0.0.1','[::1]'].includes(url.hostname));
};
assert(local(source), 'Use a file or a loopback URL');
const sort = a => [...a].sort();
const expected = test => sort(records.filter(test).map(r=>r.id));
const all = expected(()=>true);
const shown = page => page.locator('tr.row').evaluateAll(nodes=>nodes.map(el=>el.id).sort());
const norm = v => v.normalize('NFKC').toLowerCase().trim().replace(/\s+/g,' ');
const byId = Object.fromEntries(records.map(row=>[row.id,row]));
const query = page => page.locator('#q');
async function landing(page) {
  await page.goto(source);
  await page.evaluate(()=>document.fonts.ready);
  assert.deepEqual(await shown(page),all);
  assert(await page.locator('#local').isVisible());
  assert.equal(await query(page).inputValue(),'');
  assert(await page.evaluate(()=>[...document.fonts].some(f=>f.status==='loaded')));
}
async function panel(page) {
  if (!await page.locator('#filter-panel').isVisible()) await page.locator('#filters').click();
}
const chip = (page,key) => page.locator('.chip[data-k="'+key+'"]');

const compact = v => norm(v).replace(/[\s‐‑‒–—-]+/g,'');
const active = new Set(all);
function simple(r) {
  return !['platform','benchmark'].includes(r.modality) &&
    /^(open|public) code \+ weights(; non-commercial terms apply to at least one artifact or access route)?$/.test(norm(r.status));
}
const unavailable = (r,url) => (source_notes[r.id]||[]).some(n=>n.source===url&&n.unavailable);

async function actions(page) {
  await landing(page);
  assert(await page.locator('#reset').isDisabled());
  await panel(page);
  const q=query(page), note=page.locator('#readerNote');
  await chip(page,'both').click();
  assert.deepEqual(await shown(page),expected(simple));
  await chip(page,'nc').click();
  assert.deepEqual(await shown(page),expected(r=>simple(r)&&r.noncommercial));
  await q.fill('STORM');
  assert.deepEqual(await shown(page),[]);
  assert.match(await note.innerText(),/selected filters/);
  await note.locator('[data-action=unfilter]').click();
  assert.deepEqual(await shown(page),['bfm-storm']);
  assert.equal(await q.inputValue(),'STORM');
  assert((await note.locator('a').first().getAttribute('href')).endsWith('#asa-storm-stanford-oval'));
  await q.fill('eVa');
  assert.deepEqual(await shown(page),['bfm-eva']);
  for (const id of ['bfm-eva-2','bfm-eva-scienta']) {
    await note.locator('[data-id="'+id+'"]').click();
    assert.deepEqual(await shown(page),[id]);
    await q.fill('eVa');
  }
  await q.fill('scGPT');
  assert.deepEqual(await shown(page),['bfm-scgpt']);
  await note.locator('[data-action=keywords]').click();
  assert((await shown(page)).length>1);
  assert.equal(await page.locator('tr.row').first().getAttribute('id'),'bfm-scgpt');
  await note.locator('[data-action=keywords]').click();
  assert.deepEqual(await shown(page),['bfm-scgpt']);
  for (const [v,id] of [['ESM2','bfm-esm-2'],['sC gPt','bfm-scgpt'],['ESM-1b','bfm-esm-1b-esm-1v'],
                          ['EVA (Scienta)','bfm-eva-scienta'],['scMamba','bfm-scmamba-multiomics']]) {
    await q.fill(v);
    assert.deepEqual(await shown(page),[id],v);
  }
  assert.match(await note.innerText(),/bfm-scmamba-snrna/);
  for (const [v,id] of [['FrameDiff','bfm-framediff'],['DRfold','bfm-drfold'],
       ['NeuralPLexer3','bfm-neuralplexer3'],['NP3','bfm-neuralplexer3'],['VCC 2026','bfm-virtual-cell-challenge-2']]) {
    await q.fill(v);
    assert.deepEqual(await shown(page),[],v);
    assert((await note.locator('.held').innerText()).includes(id),v);
  }
  await note.locator('[data-id=bfm-virtual-cell-challenge]').click();
  assert.deepEqual(await shown(page),['bfm-virtual-cell-challenge']);
  for(const name of ['Virtual Cell Challenge','VCC','VCC 2025','2025 Virtual Cell Challenge']){
    await q.fill(name);
    assert.deepEqual(await shown(page),['bfm-virtual-cell-challenge']);
    assert.match(await note.innerText(),/2026 data remain under review/);
    assert.match(await note.innerText(),/bfm-virtual-cell-challenge-2/);
  }
  await note.locator('.held a[href^="#"]').click();
  await page.waitForFunction(()=>document.querySelector('#q').value==='bfm-virtual-cell-challenge-2');
  assert.deepEqual(await shown(page),[]);
  await page.locator('#reset').click();
  assert.equal(new URL(page.url()).hash,'');
  await q.fill('no-such-catalogue-entry-xyzz');
  assert.deepEqual(await shown(page),[]);
  assert.match(await note.innerText(),/No published records/);
  await q.fill('"><img src=x onerror=alert(1)>');
  assert.equal(await page.locator('#readerNote img').count(),0);
  await q.press('Escape');
  assert.deepEqual(await shown(page),all);
  await q.fill('spatial transcriptomics');
  assert((await shown(page)).includes('bfm-storm'));
  await q.press('Enter');
  assert(await page.locator('#results').evaluate(el=>el===document.activeElement));
  await page.locator('#back').click();
  assert(await q.evaluate(el=>el===document.activeElement));
  await q.fill('scChat');
  assert.deepEqual(await shown(page),['bfm-scchat']);
  const button=page.locator('tr.row .exp');
  await button.focus();
  await button.press('Enter');
  assert.equal(await button.getAttribute('aria-expanded'),'true');
  await page.locator('.permalink').click();
  assert.equal(new URL(page.url()).hash,'#bfm-scchat');
  await page.locator('.permalink').press('Escape');
  assert.equal(await button.getAttribute('aria-expanded'),'false');
  assert(await button.evaluate(el=>el===document.activeElement));
  assert.equal(new URL(page.url()).hash,'');
  await page.locator('#reset').click();
  assert.deepEqual(await shown(page),all);
}

async function identities(page) {
  await landing(page);
  // Compare the entire two-file identity inventory, including spaces, case and family labels.
  const cases=[], named=new Map(), titles=new Map();
  const add=(m,text,id)=>{
    const key=compact(text);
    if(!m.has(key))m.set(key,new Set());
    m.get(key).add(id);
  };
  for (const r of [...records,...held]) {
    for(const text of [r.name,...(r.aliases||[])]) {
      add(named,text,r.id);
      const head=text.split(' (')[0].trim();
      if(head!==text)add(titles,head,r.id);
      const parts=head.split(' / ');
      if(parts.length>1)for(const part of parts)if(part.length>=2)add(titles,part,r.id);
    }
    for (const text of [r.id,r.name,...(r.aliases||[])]) {
      cases.push([text.replace(/[a-z]/g,c=>c.toUpperCase()).replace(/ /g,'   '),r.id]);
    }
  }
  const short=[...titles].filter(([key])=>key).map(([key,ids])=>{
    const full=named.get(key)||new Set(), primary=full.size?full:ids;
    return {key, active:sort([...primary].filter(id=>active.has(id))),
      choices:sort([...ids].filter(id=>active.has(id)&&!primary.has(id))),
      notices:sort([...ids,...full].filter(id=>!active.has(id)))};
  });
  const errors=await page.evaluate(({cases,short,active})=>{
    const issues=[], q=document.querySelector('#q'), note=document.querySelector('#readerNote');
    const run=text=>{
      q.value=text;
      q.dispatchEvent(new Event('input',{bubbles:true}));
      return Array.from(document.querySelectorAll('tr.row'),el=>el.id).sort();
    };
    for(const [text,id]of cases) {
      const shown=run(text), current=active.includes(id);
      if((current&&(shown.length!==1||shown[0]!==id))||
         (!current&&(shown.length||!note.querySelector('.held')?.textContent.includes(id)))) {
        issues.push([text,id,shown.slice(0,4)]);
      }
      if(issues.length>6)break;
    }
    for(const t of short) {
      const shown=run(t.key);
      const choices=Array.from(note.querySelectorAll('[data-action=title]'),el=>el.dataset.id);
      if(shown.join('|')!==t.active.join('|') || t.choices.some(id=>!choices.includes(id)) ||
         t.notices.some(id=>!note.textContent.includes(id)))issues.push([t.key,shown.slice(0,4),t]);
      if(issues.length>6)break;
    }
    return issues;
  },{cases,short,active:all});
  assert.deepEqual(errors,[]);
  checks.searches=cases.filter(([,id])=>active.has(id)).length;
  checks.registerSearches=cases.length-checks.searches;
  checks.shortTitles=short.length;
  checks.ambiguousTitles=short.filter(t=>new Set([...t.active,...t.choices,...t.notices]).size>1).length;
}

async function filters(page) {
  await landing(page);
  await panel(page);
  const options = await page.locator('.chip').evaluateAll(els=>els.map(e=>({
    group:e.parentNode.id,key:e.dataset.k,count:Number(e.querySelector('.c').textContent)
  })));
  const sets=[[]];
  const badge=await page.evaluate(()=>JSON.parse(document.querySelector('#catalogue-data').textContent).groups);
  assert.deepEqual(expected(r=>badge[r.id]==='both'),expected(simple));
  const choose=(row,{group,key})=>{
    if(group==='modchips')return row.modality===key;
    if(group==='accchips')return badge[row.id]===key;
    if(group==='auditchips')return row.audit_state===key;
    if(key==='models')return !['platform','benchmark'].includes(row.modality);
    if(key==='canonical')return row.canonical;
    if(key==='nc')return row.noncommercial;
    if(key==='edited')return row.date_modified>row.verified;
    if(key==='hasResource')return row.code_links.some(link=>!unavailable(row,link.url));
    throw Error('Unknown filter '+key);
  };
  for (const [i,opt] of options.entries()) {
    assert.equal(opt.count,expected(r=>choose(r,opt)).length,opt.key);
    sets.push([opt]);
    for (const other of options.slice(i+1)) sets.push([opt,other]);
  }
  const tests=sets.map(picks=>({
    picks, ids:expected(r=>picks.length===2 && picks[0].group===picks[1].group && picks[0].group!=='togchips' ?
      picks.some(opt=>choose(r,opt)) : picks.every(opt=>choose(r,opt)))
  }));
  const issues=await page.evaluate(tests=>{
    const wrong=[], get=id=>document.getElementById(id);
    for(const {picks,ids} of tests){
      for(const {group,key} of picks)get(group).querySelector('[data-k="'+key+'"]').click();
      const actual=Array.from(document.querySelectorAll('tr.row'),el=>el.id).sort();
      if(JSON.stringify(actual)!==JSON.stringify(ids))wrong.push([picks,ids.length,actual.length]);
      if(picks.length)get('refine').click();
      if(wrong.length>5)break;
    }
    return wrong;
  },tests);
  assert.deepEqual(issues,[]);
  checks.filterCombinations=tests.length;
  const years=await page.locator('#year option').evaluateAll(nodes=>nodes.map(el=>el.value));
  assert.deepEqual(years,['',...sort(new Set(records.map(r=>r.year))).reverse().map(v=>v||'unknown')]);
  for(const year of years.slice(1)) {
    await page.selectOption('#year',year);
    const matching=r=>(r.year||'unknown')===year;
    assert.deepEqual(await shown(page),expected(matching));
    await chip(page,'models').click();
    assert.deepEqual(await shown(page),expected(r=>matching(r)&&!['platform','benchmark'].includes(r.modality)));
    await page.click('#refine');
    assert.equal(await page.inputValue('#year'),'');
  }
  checks.years=years.length-1;
}

async function examples(page) {
  await landing(page);
  assert.equal(await page.locator('.qcbtn').count(),tasks.length);
  for (const [i,task] of tasks.entries()) {
    await page.locator('.qc summary').click();
    const item=page.locator('.example').nth(i);
    const text=await item.innerText();
    assert(text.includes(task.label));
    for (const id of task.ids) assert(text.includes(byId[id].name),id);
    await item.locator('button').click();
    assert.deepEqual(await shown(page),sort(task.ids));
    await query(page).fill(task.ids[0]);
    assert.deepEqual(await shown(page),[task.ids[0]]);
    await page.locator('#clear-search').click();
    assert.deepEqual(await shown(page),sort(task.ids));
    await page.locator('[data-action=task]').click();
    assert.deepEqual(await shown(page),all);
  }
  checks.tasks=tasks.length;
}

async function sorting(page) {
  await landing(page);
  const keys=['name','modality','access','audit','year'];
  const {groups,modalities,access,audits}=await page.evaluate(()=>{
    const {groups,modalities,access,audits}=JSON.parse(document.querySelector('#catalogue-data').textContent);
    return {groups,modalities,access,audits};
  });
  const ranks={modality:Object.keys(modalities),access:Object.keys(access),audit:Object.keys(audits)};
  const labels=records.map(r=>({name:r.name, modality:r.modality, access:groups[r.id],
    audit:r.audit_state, year:r.year, id:r.id}));
  await page.locator('.exp').first().click();
  const expanded=await page.locator('tr.row.open').getAttribute('id');
  const defaultOrder=await page.locator('tr.row').evaluateAll(nodes=>nodes.map(r=>r.id));
  for (const k of keys) {
    const th=page.locator('thead th[data-k="'+k+'"]');
    for (const direction of ['ascending','descending']) {
      await th.locator('button').click();
      assert.equal(await th.getAttribute('aria-sort'),direction);
      assert.equal(await page.locator('tr.row.open').getAttribute('id'),expanded);
      const issues=await page.evaluate(({labels,k,ranks,direction})=>{
        const labelsById=Object.fromEntries(labels.map(o=>[o.id,o]));
        const nodes=[...document.querySelectorAll('tr.row')];
        const alpha=new Intl.Collator('en',{sensitivity:'base',numeric:true});
        const errors=[];
        for(let i=1;i<nodes.length;i++){
          const a=labelsById[nodes[i-1].id][k], b=labelsById[nodes[i].id][k];
          if(k==='year'&&(!a||!b)){
            if(!a&&b)errors.push([a,b]);
            continue;
          }
          const delta=k==='name'?alpha.compare(a,b):k==='year'?Number(a)-Number(b):ranks[k].indexOf(a)-ranks[k].indexOf(b);
          if(direction==='ascending'?delta>0:delta<0)errors.push([a,b]);
        }
        return errors.slice(0,5);
      },{labels,k,ranks,direction});
      assert.deepEqual(issues,[]);
      assert.deepEqual(await shown(page),all);
    }
    await th.locator('button').click();
    assert.equal(await th.getAttribute('aria-sort'),null);
    assert.deepEqual(await page.locator('tr.row').evaluateAll(nodes=>nodes.map(r=>r.id)),defaultOrder);
  }
  checks.sortButtons=keys.length;
}

async function details(page) {
  await landing(page);
  const bad=await page.evaluate(({records,routes,source_notes})=>{
    const verdicts=[];
    const same=(a,b)=>a.length===b.length && a.every((t,i)=>t===b[i]);
    const links=(el,selector)=>[...el.querySelectorAll(selector)].map(e=>e.getAttribute('href'));
    const get=id=>document.getElementById(id);
    const data=JSON.parse(get('catalogue-data').textContent);
    for(const row of records) {
      const id=row.id,tr=get(id),button=tr.querySelector('.exp');
      const failures=[], expect=(ok,which)=>{if(!ok)failures.push(which)};
      const notes=source_notes[id]||[];
      const usable=url=>!notes.some(n=>n.unavailable&&n.source===url);
      const papers=row.paper_links.map(l=>l.url).filter(usable);
      const resources=row.code_links.map(l=>l.url).filter(usable);
      expect(button.textContent.includes(row.name),'name');
      expect(!!tr.querySelector('.name-star')===row.canonical,'star');
      expect(!!tr.querySelector('.nc')===row.noncommercial,'noncommercial');
      expect(tr.querySelector('.category').textContent===data.modalities[row.modality],'modality');
      expect(tr.querySelector('.access').dataset.access===data.groups[id],'access');
      expect(tr.querySelector('.audit').textContent===data.audits[row.audit_state],'evidence');
      expect(tr.querySelector('.yr').textContent===(row.year||'—Year unspecified'),'year');
      expect(same(links(tr,'a'),[papers[0],resources[0]].filter(Boolean)),'first links');
      button.click();
      const detail=get('detail-'+id), text=detail.textContent;
      expect(detail.previousElementSibling===tr,'paired row');
      expect(button.getAttribute('aria-expanded')==='true'&&button.getAttribute('aria-controls')===detail.id,'toggle');
      expect(detail.querySelector('.permalink').getAttribute('href')==='#'+id,'permalink');
      for(const field of ['description','status','io','use_cases','verified','date_modified','date_added']){
        if(row[field])expect(text.includes(row[field]),field);
      }
      expect(detail.querySelector('.full-status').textContent===row.status,'verbatim access');
      expect((row.aliases||[]).every(name=>text.includes(name)),'aliases');
      expect(!text.includes('Action:'),'internal instruction');
      expect(same(links(detail,'.papers a'),papers),'papers');
      expect(same(links(detail,'.resources a'),resources),'resources');
      expect(same(links(detail,'.sources a'),row.sources.filter(usable)),'sources');
      expect(row.sources.every(url=>text.includes(url)),'historical sources');
      expect(same(links(detail,'.related a'),(routes[id]||[]).map(r=>r.url)),'collection');
      for(const n of notes) {
        expect(text.includes(n.checked)&&text.includes(n.text),'source notice');
        if(n.unavailable)expect(!links(detail,'a').includes(n.source),'inactive address');
      }
      for(const a of detail.querySelectorAll('a[target="_blank"]')){
        expect(/^https?:$/.test(a.protocol)&&a.relList.contains('noopener')&&a.relList.contains('noreferrer'),'external link');
      }
      tr.querySelector('.area').click();
      expect(!get('detail-'+id)&&button.getAttribute('aria-expanded')==='false','collapse');
      if(failures.length)verdicts.push([id,failures]);
      if(verdicts.length>10)break;
    }
    return verdicts;
  },{records,routes,source_notes});
  assert.deepEqual(bad,[]);
  checks.records=records.length;
}

async function addresses(page) {
  await landing(page);
  // A fragment change must load the requested record even after a restrictive search.
  await query(page).fill('missing-record-example');
  // Real browser navigation, with a bounded wait per address. In-page automation
  // can be throttled if a script updates the hash hundreds of times in a burst.
  for (const id of all) {
    await page.goto(source+'#'+id,{timeout:8500});
    await page.waitForFunction(id=>{
      const row=document.querySelector('tr.row.open');
      return row?.id===id && document.querySelectorAll('tr.row').length===1 &&
        document.querySelector('.permalink')?.getAttribute('href')==='#'+id;
    },id,{timeout:4500});
  }
  await page.reload();
  assert.equal(await page.locator('tr.row.open').getAttribute('id'),all.at(-1));
  for (const entry of held) {
    await page.goto(source+'#'+entry.id);
    await page.waitForFunction(id=>document.querySelector('.held')?.textContent.includes(id)
      && document.querySelectorAll('tr.row').length===0,entry.id);
    const text=await page.locator('.held').textContent();
    assert(text.includes(entry.name) && text.includes('Under review'),entry.id);
    assert.equal(await page.locator('.detailrow').count(),0);
  }
  await page.reload();
  assert.deepEqual(await shown(page),[]);
  await page.goto(source+'#bfm-nonexistent-example');
  await page.locator('[data-action=all]').waitFor();
  assert.deepEqual(await shown(page),[]);
  await page.locator('[data-action=all]').click();
  assert.deepEqual(await shown(page),all);
  await page.goto(source+'#%E0%A4%A');
  assert.deepEqual(await shown(page),all);
  checks.directLinks=all.length;
  checks.registerLinks=held.length;
}

async function layouts(page) {
  await landing(page);
  const widths=[320,360,375,390,430,480,640,670,671,768,899,900,901,980,1024,1130,1131,1280,1440,1920];
  const longest=[...records].sort((a,b)=>b.audit_note.length-a.audit_note.length)[0];
  const frame=()=>page.evaluate(async()=>{
    await document.fonts.ready;
    await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
    const controls=document.querySelector('.controls'), heading=document.querySelector('thead th');
    return {width:document.documentElement.scrollWidth,
      controls:getComputedStyle(controls).position, heading:getComputedStyle(heading).position,
      bottom:controls.getBoundingClientRect().bottom,top:heading.getBoundingClientRect().top,
      clipped:document.querySelector('.tablewrap').scrollWidth>document.querySelector('.tablewrap').clientWidth+1};
  });
  await panel(page);
  for(const w of widths) {
    await page.setViewportSize({width:w,height:820});
    await page.evaluate(()=>window.scrollTo(0,1700));
    const pos=await frame();
    assert(pos.width<=w+1 && !pos.clipped,'Overflow at '+w);
    if(w>900){
      assert.equal(pos.controls,'sticky');
      assert.equal(pos.heading,'sticky');
      assert(Math.abs(pos.top-pos.bottom)<=0.5,'Misaligned sticky table at '+w);
    }else{
      assert.equal(pos.controls,'static');
      assert.equal(pos.heading,'static');
    }
  }
  await page.evaluate(()=>window.scrollTo(0,0));
  await chip(page,'models').click();
  await chip(page,'verified_with_limits').click();
  await chip(page,'nc').click();
  await page.evaluate(()=>window.scrollTo(0,1100));
  const top=await frame();
  assert(Math.abs(top.top-top.bottom)<=0.5,'Sticky table after filters');
  await page.locator('#reset').click();
  await query(page).fill(longest.id);
  await page.locator('button.exp').first().click();
  await page.evaluate(()=>document.querySelectorAll('details').forEach(e=>e.open=true));
  for (const w of widths) {
    await page.setViewportSize({width:w,height:850});
    const result=await frame();
    assert(result.width<=w+1 && !result.clipped,'Expanded overflow at '+w);
    assert(await page.locator('.detail').isVisible());
  }
  checks.layoutWidths=widths.length;
}

(async()=>{
  const browser=await pw[engine].launch({headless:true});
  try {
    checks.version=browser.version();
    const context=await browser.newContext({viewport:{width:1366,height:900},reducedMotion:'reduce',serviceWorkers:'block'});
    await context.route('**/*',route=>{
      if(local(route.request().url()))return route.continue();
      requests.push(route.request().url());
      return route.abort();
    });
    const page=await context.newPage();
    page.setDefaultTimeout(8500);
    page.on('pageerror',err=>errors.push(err.message));
    page.on('response',response=>{if(response.status()>=400)errors.push([response.status(),response.url()])});
    for (const test of [actions,identities,filters,examples,sorting,details,addresses,layouts]) {
      const start=Date.now();
      await test(page);
      console.log(test.name,'passed',Date.now()-start,'ms');
    }
    await page.setViewportSize({width:390,height:844});
    await actions(page);
    assert.deepEqual(requests,[],'Unexpected external request');
    assert.deepEqual(errors,[],'Browser errors');
    checks.externalRequests=requests.length;
    checks.errors=errors.length;
    console.log(JSON.stringify(checks));
  } finally {await browser.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
