(() => {
  "use strict";
  const catalog = JSON.parse(document.getElementById("workshop-data").textContent);
  const panels = new Map([...document.querySelectorAll("[data-workshop]")].map(el => [el.dataset.workshop, el]));
  const stageNames = ["Predict", "Build", "Run", "Evaluate"];
  const key = "bioml-guided-workshops-v1";
  const launch = "http://127.0.0.1:8769/";
  const possibleLive = location.protocol === "http:" && ["localhost", "127.0.0.1"].includes(location.hostname);
  const isRemoteWeb = location.protocol === "https:" || (location.protocol === "http:" && !possibleLive);
  const bioWebBase = "https://course.shnksi.com/";
  const repoUrl = "https://github.com/shnksi/learn-bio-ml";
  const repoBlobBase = repoUrl + "/blob/main/";
  const expressions = {"03":"bce_logits(z, y)", "06":"softmax(scores / sqrt(width)) @ v"};
  let live = false;
  let saved = {};
  try { saved = JSON.parse(localStorage.getItem(key)) || {}; } catch {}
  const historyByUnit = {}, jobs = {}, alerts = {}, pending = new Set(), timers = {}, syncing = new Set(), refreshAgain = new Set();
  const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  const persist = () => { try { localStorage.setItem(key, JSON.stringify(saved)); } catch {} };
  const active = () => document.querySelector("main > section[data-unit]:not([hidden])")?.dataset.unit;
  const button = (label, action, cls="", extra="") => '<button type="button" class="'+cls+'" data-action="'+action+'" '+extra+'>'+esc(label)+'</button>';
  const field = (label, widget) => '<label>'+esc(label)+widget+'</label>';
  const option = (v, current, label=v) => '<option value="'+esc(v)+'" '+(String(v)===String(current)?"selected":"")+'>'+esc(label)+'</option>';
  const feedback = (s, issue=false) => '<p role="status" class="feedback '+(issue?"issue":"")+'">'+esc(s)+'</p>';
  const number = x => typeof x !== "number" ? String(x ?? "—") : (x && Math.abs(x)<.0001 ? x.toExponential(3) : Number(x.toPrecision(6)).toString());
  const metric = (result,path) => path.split(".").reduce((value,k) => value?.[k],result);
  const title = (id) => panels.get(id).closest("section").id;

  function state(id) {
    if (!saved[id]) saved[id] = {};
    const s = saved[id], w = catalog[id];
    s.stage ??= 0; s.assembled ??= 0; s.seed ??= 17; s.device ??= "auto";
    s.settings ??= Object.fromEntries(w.controls.map(([k,,v])=>[k,v[0]]));
    s.expression ??= expressions[id] || ""; s.notes ??= {}; return s;
  }
  function liveHref(id) {
    if (!id) return launch+"#combined";
    const s=state(id);
    const draft={stage:s.stage,assembled:s.assembled,forecast:s.forecast,settings:s.settings,
                 expression:s.expression,seed:s.seed,epochs:s.epochs,device:s.device,guess:s.guess,note:s.notes.draft||""};
    return launch+"#"+title(id)+"!"+encodeURIComponent(JSON.stringify(draft));
  }
  function importDraft() {
    const fragment=location.hash.slice(1), cut=fragment.indexOf("!");
    const slug=fragment.slice(0,cut), encoded=cut<0?"":fragment.slice(cut+1);
    if (!encoded || !possibleLive) return;
    const unit = document.getElementById(slug)?.dataset.unit;
    if (unit && encoded.length < 22000) {
      try {
        const draft = JSON.parse(decodeURIComponent(encoded)), s = state(unit);
        for (const [name,,options] of catalog[unit].controls) {
          if (options.includes(draft.settings?.[name])) s.settings[name]=draft.settings[name];
        }
        if (Number.isInteger(draft.stage) && draft.stage>=0 && draft.stage<=3) s.stage=draft.stage;
        if (Number.isInteger(draft.assembled) && draft.assembled>=0 && draft.assembled<=3) s.assembled=draft.assembled;
        if ([0,1].includes(draft.forecast)) s.forecast=draft.forecast;
        if (typeof draft.expression==="string") s.expression=draft.expression.slice(0,220);
        if (Number.isInteger(draft.seed)) s.seed=draft.seed;
        if (Number.isFinite(draft.guess)) s.guess=draft.guess;
        if (Number.isInteger(draft.epochs) || draft.epochs===null) s.epochs=draft.epochs;
        if (["auto","cpu","mps"].includes(draft.device)) s.device=draft.device;
        if (draft.note) s.notes.draft=String(draft.note).slice(0,2500);
        persist();
      } catch {}
    }
    history.replaceState(null,"","#"+slug);
    window.dispatchEvent(new Event("hashchange"));
  }
  function disconnected(id) {
    if (isRemoteWeb) {
      return '<p>Steps <b>1 Predict</b> and <b>2 Build</b> run right here in your browser. Live NumPy &amp; PyTorch training runs execute locally on your machine (0.02–15 s per lab on CPU or Apple Silicon).</p>'+
        '<div class="w-actions"><a class="primary w-live" href="#setup">Local setup guide →</a>'+
        '<a class="secondary" href="'+repoUrl+'" target="_blank" rel="noopener">Clone on GitHub ↗</a></div>'+
        '<p class="muted">After cloning, run <code>python workshop.py --open</code> to unlock live Run &amp; Evaluate tabs.</p>';
    }
    return '<p>This page can prepare your experiment. Training runs in the live reader on this Mac.</p>'+
      '<a class="primary w-live" href="'+esc(liveHref(id))+'">Open this workshop locally →</a>'+
      '<p class="muted">If the reader is closed, double-click <b>Open ML Workshops.command</b> in the course folder. Your build choices travel with the link above.</p>';
  }
  function biology(unit) {
    const [file,chapters]=catalog[unit].biology;
    const base=live?"/biology/":(isRemoteWeb?bioWebBase:"../learn-genomics/reader-prototype/dist/");
    return '<a href="'+base+'ch-'+esc(file)+'.html" target="_blank" rel="noopener">Biology · '+esc(chapters)+'</a>';
  }
  function nextPair(id) {
    const order=[...panels.keys()], following=order[order.indexOf(id)+1];
    if(!following) return '<p><a href="#guide">Review your capstone against the graduation rubric →</a></p>';
    const next=panels.get(following).closest("section");
    return '<p>Up next: '+biology(following)+' → <a href="#'+next.id+'">ML '+following+' · '+esc(next.querySelector("h1").textContent)+'</a></p>';
  }
  function predict(id,w,s) {
    const choices=w.answers.map((a,i)=>button(a,"forecast","",`data-i="${i}" aria-pressed="${s.forecast===i}"`)).join("");
    return '<h2>'+esc(w.question)+'</h2><p>'+esc(w.bridge)+'</p><p class="source"><a target="_blank" rel="noopener" href="'+esc(w.source[1])+'">'+esc(w.source[0])+' ↗</a> &nbsp;·&nbsp; '+biology(id)+'</p>'+
      '<fieldset><legend>'+esc(w.prompt)+'</legend><div class="w-choices">'+choices+'</div></fieldset>'+
      (s.forecast==null?"":feedback((s.forecast===w.correct?"Yes. ":"Think it through again. ")+w.reason,s.forecast!==w.correct))+
      '<div class="w-controls">'+field("Predict "+w.metrics[4].toLowerCase()+" (optional)",'<input type="number" step="any" data-input="guess" value="'+esc(s.guess??"")+'" placeholder="Your estimate">')+'</div>'+
      '<div class="w-actions">'+button("Build the experiment →","next","go")+'<a href="#combined">Where this fits in both courses</a></div>';
  }
  function build(id,w,s) {
    const n=s.assembled;
    const pipeline='<ol>'+w.blocks.slice(0,n).map(b=>'<li>'+esc(b)+'</li>').join("")+'</ol>';
    const choices=[2,0,1].filter(i=>i>=n).map(i=>button(w.blocks[i],"block","",`data-i="${i}"`)).join("");
    const controls=w.controls.map(([k,label,values])=>field(label,'<select data-setting="'+esc(k)+'">'+values.map(v=>option(v,s.settings[k])).join("")+'</select>')).join("");
    const exprActive=expressions[id] && !(id==="06" && s.settings.mixing==="independent");
    let widgets="";
    if (exprActive) {
      const help=id==="03" ? "z holds raw logits, y holds binary targets. Use bce_logits, mean, square and sigmoid. The training curve always reports binary cross entropy so runs stay comparable." :
        "scores is Q × Kᵀ, v contains value vectors, and width is the embedding size. softmax normalizes the last axis. Return a value vector for each token.";
      widgets='<h3>Edit the computation</h3>'+field(id==="03"?"Training objective":"Context update",'<textarea rows="2" maxlength="220" class="expr" data-input="expression" spellcheck="false">'+esc(s.expression)+'</textarea>')+
        '<p class="muted">'+esc(help)+'</p><div class="w-actions">'+button(id==="03"?"Try squared probability error":"Try unscaled attention","alternate")+
        button("Restore default expression","restore")+'</div>';
    }
    const epochs=("budget" in w)?field(id==="14"?"Shared epoch override":"Training budget",'<input type="number" min="1" max="300" data-input="epochs" value="'+esc(s.epochs??"")+'" placeholder="'+esc(w.budget??"14 / 20")+'">'):"";
    return '<h2>Build the experiment</h2><p>'+esc(w.build)+'</p><h3>Assemble the computation</h3>'+pipeline+
      (n<3?'<p class="muted">'+(n?"What happens next?":"Choose the first operation.")+'</p><div class="w-choices">'+choices+'</div>':'<p class="muted">The pipeline is assembled. Change a design choice below and train it.</p>')+
      (s.blockMessage?feedback(s.blockMessage,true):"")+'<div class="w-actions">'+button(n<3?"Show worked order":"Rebuild the order",n<3?"worked":"rebuild")+'</div>'+
      '<div class="w-controls">'+controls+'</div>'+widgets+
      '<details><summary>Run settings</summary><div class="w-controls">'+field("Seed",'<input type="number" min="0" max="999999" data-input="seed" value="'+esc(s.seed)+'">')+
      field("Device",'<select data-input="device">'+["auto","mps","cpu"].map(v=>option(v,s.device)).join("")+'</select>')+epochs+'</div><p class="muted">An empty budget uses the lesson default. Keep the seed fixed when changing one model choice.</p></details>'+
      '<div class="w-actions">'+button("Continue to run →","next","go")+'</div>';
  }
  function settingsText(spec) {
    const params = Object.entries(spec.settings).map(([k,v])=>k+"="+v);
    if(spec.expression && !(spec.unit==="06" && spec.settings.mixing==="independent")) params.push(spec.expression);
    return [...params,"seed "+spec.seed,"budget "+(spec.epochs??"default"),"device "+spec.device].join(" · ");
  }
  function config(id,s) {
    return {unit:id,settings:{...s.settings},expression:s.expression,seed:s.seed,device:s.device,epochs:s.epochs??null,prediction:s.guess??null};
  }
  function historyMenu(id,s) {
    const list=historyByUnit[id]||[];
    if(!list.length) return "";
    return '<div class="w-controls">'+field("Saved local runs",'<select data-input="job">'+list.map(x=>option(x.id,s.job,new Date(x.created).toLocaleTimeString()+" · "+x.id.slice(0,6)+" · "+x.status)).join("")+'</select>')+'</div>';
  }
  function trainPanel(id,w,s,job) {
    if (!live) return '<h2>'+(isRemoteWeb?'Run locally with PyTorch':'Run on your Mac')+'</h2>'+disconnected(id);
    const busy=pending.has(id) || ["queued","running"].includes(job?.status);
    const message=job?.status==="ready"?"Finished. The results and recipe are saved on this Mac.":job?.status==="failed"?
      "This run needs a change. "+job.error:job?("Local job "+job.status+"…"):"Ready when you are.";
    return '<h2>'+(id==="16"?"Fit and freeze the study":"Run your experiment")+'</h2><p class="run-info">'+esc(settingsText(config(id,s)))+'</p>'+
      '<p>'+(id==="16"?"Fit on training mice, select on development mice, and save the calibrated checkpoint. You will choose when to open the final evaluation.":"Run the current build, then inspect its measurements. To test an idea, return to Build, change one setting and run again.")+'</p>'+
      '<div class="w-actions">'+button(id==="16"?"Fit and freeze locally":"Run locally","train","go",busy?"disabled":"")+button("Edit build","build")+'</div>'+
      feedback(message,job?.status==="failed")+historyMenu(id,s)+
      (job?.status==="ready"?'<div class="w-actions">'+button("Evaluate this run →","next","go")+'</div>':"");
  }
  function curve(values) {
    if(!Array.isArray(values)||values.length<2) return "";
    const low=Math.min(...values), high=Math.max(...values);
    const points=values.map((v,i)=>(4+392*i/(values.length-1))+","+(78-70*(v-low)/(high-low||1))).join(" ");
    return '<figure><svg role="img" aria-label="Training cross entropy by epoch" class="curve" viewBox="0 0 400 85"><polyline fill="none" stroke="#20664d" stroke-width="2.5" points="'+points+'"/></svg><figcaption>Training cross entropy · '+values.length+' epochs · '+number(values[0])+' → '+number(values.at(-1))+'</figcaption></figure>';
  }
  function scores(id,w,s,job) {
    if (!live) return '<h2>Evaluate local evidence</h2>'+disconnected(id);
    if (job?.status!=="ready") return '<h2>Evaluate local evidence</h2>'+historyMenu(id,s)+'<p>'+esc(job?.error||(job?.phase==="final"?"Scoring the frozen checkpoint on the ten reserved mice…":"A completed run supplies the metrics for this step."))+'</p><div class="w-actions">'+button("Go to run","run","go")+'</div>';
    const r=job.record, res=r.results, [,p1,l1,p2,l2,direction]=w.metrics;
    const a=metric(res,p1),b=metric(res,p2);
    const match=Math.abs(a-b)<1e-12?2:(direction==="lower"? (a<b?0:1):(a>b?0:1));
    const tiles=[[l1,a],[l2,b]];
    if(w.extra) tiles.push([w.extra[0],metric(res,w.extra[1])]);
    const response=s.answers?.[job.id];
    const quiz='<fieldset><legend>Which measured value is '+direction+' in this run?</legend><div class="w-choices">'+[l1,l2,"They are equal"].map((t,i)=>button(t,"answer","",`data-i="${i}" aria-pressed="${i===response}"`)).join("")+'</div></fieldset>'+
      (response==null?"":feedback(response===match?"Correct. Use the values above to explain what the comparison establishes.":"Compare the two measured values again, including their units and direction.",response!==match));
    const ready=(historyByUnit[id]||[]).filter(j=>j.status==="ready" && jobs[j.id]?.record).slice(0,5);
    const comparison=ready.length<2?"":'<details open><summary>Compare recent runs</summary><div class="table-wrap"><table><thead><tr><th>Recipe</th><th>'+esc(l1)+'</th><th>'+esc(l2)+'</th></tr></thead><tbody>'+ready.map(j=>{
      const rec=jobs[j.id];return '<tr><td>'+esc(settingsText(rec.recipe))+'</td><td>'+number(metric(rec.record.results,p1))+'</td><td>'+number(metric(rec.record.results,p2))+'</td></tr>';
    }).join("")+'</tbody></table></div></details>';
    let final="";
    if(id==="16") {
      if(job.final) {
        const f=job.final, range=f.brier_95_percentile_bootstrap;
        final='<h3>Frozen held-out result</h3><p>'+f.calibrated.n+' test mice · calibrated Brier '+number(f.calibrated.brier)+' · bootstrap interval '+number(range[0])+'–'+number(range[1])+'.</p>';
      } else {
        final='<h3>Final evaluation</h3><p>Record why you selected this candidate before opening the ten reserved mice. The score comes from this exact frozen checkpoint.</p><div class="w-actions">'+button("Score this frozen checkpoint","final","go",pending.has(id)?"disabled":"")+'</div>';
      }
    }
    const note=s.notes[job.id]??s.notes.draft??"";
    const interpretation=w.interpret.replace(/\{([\w.]+)\}/g,(_,path)=>number(metric(res,path)));
    const guess=job.recipe.prediction;
    const forecast=guess==null?"":'<p>Your prediction for '+esc(l2.toLowerCase())+' was <b>'+number(guess)+'</b>. This run measured <b>'+number(b)+'</b>.</p>';
    return '<h2>Evaluate the evidence</h2>'+historyMenu(id,s)+'<p class="run-info">'+esc(settingsText(job.recipe))+'<br>'+esc(r.name)+' · '+esc(r.device)+' selected · '+r.seconds+' s</p>'+
      '<div class="w-metrics">'+tiles.map(([l,v])=>'<div><span>'+esc(l)+'</span><strong>'+esc(number(v))+'</strong></div>').join("")+'</div>'+
      curve(res.epoch_bce)+(job.artifacts.includes("phantoms.png")?'<figure><img class="montage" alt="Four rows of microscopy phantoms: clean, noisy, restored and independently generated" src="/artifact/'+job.id+'/phantoms.png"><figcaption>Top to bottom: clean, noisy, restored, independently generated.</figcaption></figure>':"")+
      forecast+quiz+'<details '+(response===match?"open":"")+'><summary>Interpret these measurements</summary><p>'+esc(interpretation)+'</p></details>'+comparison+'<h3>Lab notebook</h3><p>'+esc(w.reflect)+'</p>'+field("Your interpretation",'<textarea data-input="note" rows="3" maxlength="2500">'+esc(note)+'</textarea>')+
      '<p class="muted">Notes save in this browser for the selected run.</p>'+final+
      (job.error?feedback(job.error,true):"")+
      '<details><summary>Run record and files</summary><pre>'+esc(JSON.stringify(res,null,2))+'</pre><div class="artifacts">'+job.artifacts.map(f=>'<a href="/artifact/'+job.id+'/'+f+'" download>'+esc(f)+'</a>').join("")+'</div></details>'+
      '<div class="w-actions">'+button("Change one setting","build")+button("Save notebook as Markdown","export")+button(panels.get(id).closest("section").querySelector("[data-toggle]").getAttribute("aria-pressed")==="true"?"Studied ✓":"Mark workshop studied","studied")+'</div>'+nextPair(id);
  }

  function render(id) {
    if(!panels.has(id)) return;
    const host=panels.get(id),s=state(id),w=catalog[id],job=jobs[s.job];
    const tabs=stageNames.map((name,i)=>button((i+1)+" "+name,"stage","",`data-i="${i}" ${i===s.stage?'aria-current="step"':''}`)).join("");
    const contents=[predict,build,trainPanel,scores][s.stage](id,w,s,job);
    host.innerHTML='<div class="w-head"><span class="w-eyebrow">Interactive Workshop · Unit '+esc(id)+'</span><span class="w-mode">'+(live?'Live local runner':(isRemoteWeb?'Web reader mode':'Offline draft mode'))+'</span></div><div class="w-steps" role="group" aria-label="Workshop steps">'+tabs+'</div><div class="w-panel">'+contents+
      (alerts[id]?feedback(alerts[id],true)+button("Reconnect","retry","w-small"):"")+'</div>';
  }
  async function api(path,body) {
    const response=await fetch(path,body?{method:"POST",headers:{"Content-Type":"application/json","X-Workshop":"local"},body:JSON.stringify(body)}:{cache:"no-store"});
    const data=await response.json();
    if(!response.ok) throw Error(data.error||"Local reader request failed.");
    return data;
  }
  async function sync(id) {
    if(!live||!id) return;
    if(syncing.has(id)) { refreshAgain.add(id); return; }
    syncing.add(id);
    try {
      const s=state(id), initialJob=s.job, list=await api("/api/history/"+id);
      if(initialJob!==s.job){refreshAgain.add(id);return;}
      historyByUnit[id]=list;
      if(list.length && !list.some(x=>x.id===s.job)) s.job=list[0].id;
      const want=new Set([s.job,...list.filter(j=>j.status==="ready").slice(0,5).map(j=>j.id)]);
      await Promise.all([...want].filter(Boolean).map(async token=>{
        const summary=list.find(j=>j.id===token);
        if(!summary) return;
        const old=jobs[token];
        if(!old || old.status!==summary.status || old.phase!==summary.phase || old.status!=="ready" || (summary.phase==="final"&&!old.final)) jobs[token]=await api("/api/job/"+token);
      }));
      delete alerts[id]; persist();
      if(list.some(j=>["queued","running"].includes(j.status))){
        clearTimeout(timers[id]); timers[id]=setTimeout(()=>sync(id),550);
      }
    } catch(e) { alerts[id]="Could not read local results. "+e.message; }
    finally {
      syncing.delete(id);
      if(refreshAgain.delete(id)) setTimeout(()=>sync(id),0);
      if(active()===id && state(id).stage>=2 && document.activeElement?.dataset.input!=="note") render(id);
    }
  }
  async function submit(id,final) {
    if(pending.has(id)) return;
    const s=state(id);
    if(!final && (!Number.isInteger(s.seed)||s.seed<0||s.seed>999999 || (s.epochs!=null&&(!Number.isInteger(s.epochs)||s.epochs<1||s.epochs>300)))){
      alerts[id]="Check the integer seed and training budget in Build."; render(id);return;
    }
    pending.add(id);delete alerts[id]; render(id);
    try {
      const body=final?{id:s.job}:{id:crypto.randomUUID().replaceAll("-",""),...config(id,s)};
      const job=await api(final?"/api/final":"/api/run",body);
      jobs[job.id]=job;s.job=job.id;persist();
    } catch(e) {alerts[id]=e.message;pending.delete(id);render(id);return;}
    pending.delete(id);await sync(id);render(id);
  }
  function report(id) {
    const s=state(id),j=jobs[s.job]; if(!j?.record)return;
    const w=catalog[id], lines=["# "+w.question,"",w.source.join(" · "),"","## Run","",settingsText(j.recipe),
      "", "Run ID: "+j.id,"","## Measurements","","```json",JSON.stringify(j.record,null,2),"```"];
    if(j.recipe.prediction!=null) lines.push("","Pre-run prediction for "+w.metrics[4]+": "+j.recipe.prediction);
    if(j.final) lines.push("","## Final evaluation","","```json",JSON.stringify(j.final,null,2),"```");
    lines.push("","## Interpretation","",s.notes[j.id]||"");
    const url=URL.createObjectURL(new Blob([lines.join("\n")],{type:"text/markdown"}));
    const a=document.createElement("a");a.href=url;a.download="workshop-"+id+"-"+j.id.slice(0,8)+".md";a.click();setTimeout(()=>URL.revokeObjectURL(url),2000);
  }
  document.addEventListener("click",event=>{
    const b=event.target.closest("[data-action]"), id=b?.closest("[data-workshop]")?.dataset.workshop;
    if(!id)return;
    const s=state(id),action=b.dataset.action,i=Number(b.dataset.i);
    switch(action){
      case "stage":s.stage=i;break;
      case "next":s.stage=Math.min(3,s.stage+1);break;
      case "build":s.stage=1;break;
      case "run":s.stage=2;break;
      case "forecast":s.forecast=i;break;
      case "block":if(i===s.assembled){s.assembled++;s.blockMessage="";}else{s.blockMessage="This operation needs an earlier input. Try the operation that produces it.";}break;
      case "worked":s.assembled=3;s.blockMessage="";break;
      case "rebuild":s.assembled=0;s.blockMessage="";break;
      case "alternate":s.expression=id==="03"?"mean(square(sigmoid(z) - y))":"softmax(scores) @ v";break;
      case "restore":s.expression=expressions[id];break;
      case "answer":s.answers??={};s.answers[s.job]=i;break;
      case "train":submit(id,false);return;
      case "final":submit(id,true);return;
      case "export":report(id);return;
      case "studied":panels.get(id).closest("section").querySelector("[data-toggle]").click();break;
      case "retry":connect();return;
      default:return;
    }
    persist();render(id);
    if(["stage","next","run"].includes(action) && s.stage>=2) sync(id);
  });
  document.addEventListener("input",event=>{
    const e=event.target,id=e.closest("[data-workshop]")?.dataset.workshop;
    if(!id)return;
    const s=state(id);
    if(e.dataset.setting) {
      const opts=catalog[id].controls.find(c=>c[0]===e.dataset.setting)[2];
      s.settings[e.dataset.setting]=opts.find(v=>String(v)===e.value);
      if(e.dataset.setting==="mixing") render(id);
    } else {
      switch(e.dataset.input) {
        case "expression":s.expression=e.value;break;
        case "guess":s.guess=e.value===""?null:Number(e.value);break;
        case "seed":s.seed=e.value===""?null:Number(e.value);break;
        case "epochs":s.epochs=e.value===""?null:Number(e.value);break;
        case "device":s.device=e.value;break;
        case "note":s.notes[s.job||"draft"]=e.value;break;
        case "job":s.job=e.value;sync(id);render(id);break;
        default:return;
      }
    }
    persist();
  });
  async function connect() {
    if(possibleLive) {
      try { live=(await api("/api/status")).app==="bio-ml-workshops"; } catch { live=false; }
    }
    const home=document.querySelector("[data-live-home]");
    if(live){
      if(home){home.textContent="Open the first workshop →";home.href="#01-experimental-unit";}
      document.querySelectorAll("[data-bio-home]").forEach(a=>{a.href="/biology/";});
      document.querySelectorAll('a[href^="../learn-genomics/reader-prototype/dist/"]').forEach(a=>{
        a.href="/biology/"+a.getAttribute("href").split("/").at(-1);
      });
    } else if(isRemoteWeb){
      if(home){home.textContent="Run live PyTorch workshops locally (setup) →";home.href="#setup";}
      document.querySelectorAll('a[href^="../learn-genomics/reader-prototype/dist/"]').forEach(a=>{
        a.href=bioWebBase+a.getAttribute("href").split("/").at(-1);
      });
      document.querySelectorAll('a[href^="bioml/"], a[href^="practice/"]').forEach(a=>{
        a.href=repoBlobBase+a.getAttribute("href");
        a.target="_blank";
        a.rel="noopener";
      });
    }
    const id=active();if(id){render(id);sync(id);}
  }
  function route(){const id=active();if(id){render(id);sync(id);}}
  importDraft();
  window.addEventListener("hashchange",route);
  route();connect();
})();
