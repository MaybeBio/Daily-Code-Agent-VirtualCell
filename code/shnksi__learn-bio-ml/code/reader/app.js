(() => {
  const pages = [...document.querySelectorAll("main > section")];
  const ids = pages.filter(p => p.dataset.unit).map(p => p.id);
  const key = "bioml-course-studied-v1";
  let stored = [];
  try { stored = JSON.parse(localStorage.getItem(key)) || []; } catch {}
  const done = new Set(Array.isArray(stored) ? stored.filter(id => ids.includes(id)) : []);
  const nav = document.querySelector("aside");
  const menu = document.querySelector("#menu");
  const progressBar = document.querySelector("#read-progress-bar");
  function closeMenu() {
    nav.classList.remove("open");
    menu.setAttribute("aria-expanded", "false");
  }
  function updateScrollProgress() {
    if (!progressBar) return;
    const h = document.documentElement;
    const max = h.scrollHeight - h.clientHeight;
    const pct = max > 40 ? Math.min(100, Math.max(0, (window.scrollY / max) * 100)) : 0;
    progressBar.style.width = pct.toFixed(1) + "%";
  }
  function refresh() {
    document.querySelector("#completion").textContent = done.size + " / " + ids.length + " studied";
    document.querySelectorAll("[data-toggle]").forEach(button => {
      const studied = done.has(button.dataset.toggle);
      button.textContent = studied ? "Marked as studied ✓" : "Mark as studied";
      button.setAttribute("aria-pressed", String(studied));
    });
    document.querySelectorAll("[data-nav-unit]").forEach(a => {
      a.classList.toggle("is-studied", done.has(a.dataset.navUnit));
    });
    const resume = ids.find(id => !done.has(id));
    const start = document.querySelector("#start");
    start.href = "#" + (resume || ids[0]);
    start.textContent = done.size && resume ? "Continue studying →" : "Start Unit 01 →";
  }
  function route(focus) {
    let raw = location.hash.slice(1) || "overview";
    const bang = raw.indexOf("!");
    let id = bang >= 0 ? raw.slice(0, bang) : raw;
    if (!pages.some(p => p.id === id)) id = "overview";
    pages.forEach(p => { p.hidden = p.id !== id; });
    document.querySelectorAll("nav a").forEach(a => {
      const active = a.hash === "#" + id;
      a.classList.toggle("active", active);
      if (active) a.setAttribute("aria-current", "page"); else a.removeAttribute("aria-current");
    });
    const heading = document.getElementById(id).querySelector("h1");
    document.title = heading.textContent + " · Biological Machine Learning";
    closeMenu();
    if (focus) { document.querySelector("main").focus({preventScroll:true}); window.scrollTo(0, 0); }
    requestAnimationFrame(updateScrollProgress);
  }
  window.addEventListener("hashchange", () => route(true));
  window.addEventListener("scroll", updateScrollProgress, {passive: true});
  window.addEventListener("resize", updateScrollProgress, {passive: true});
  document.addEventListener("click", event => {
    const jump = event.target.closest("[data-jump]");
    if (!jump) return;
    const target = document.getElementById(jump.dataset.jump);
    if (target) target.scrollIntoView({behavior: "smooth", block: "start"});
  });
  menu.addEventListener("click", () => {
    const open = nav.classList.toggle("open");
    menu.setAttribute("aria-expanded", String(open));
  });
  document.querySelectorAll("[data-toggle]").forEach(button => button.addEventListener("click", () => {
    const id = button.dataset.toggle;
    if (done.has(id)) done.delete(id); else done.add(id);
    try { localStorage.setItem(key, JSON.stringify([...done])); } catch {}
    refresh();
  }));
  const data = JSON.parse(document.querySelector("#measure-data").textContent);
  const ns = "http://www.w3.org/2000/svg";
  const draw = (type) => {
    const group = document.querySelector("#points");
    group.replaceChildren();
    const rows = data[type];
    rows.forEach(([x,y,label]) => {
      const dot = document.createElementNS(ns, "circle");
      dot.setAttribute("cx", 45 + 266 * (x-data.minX)/(data.maxX-data.minX));
      dot.setAttribute("cy", 160 - 133 * (y-data.minY)/(data.maxY-data.minY));
      dot.setAttribute("r", type === "mice" ? 3.4 : 1.8);
      dot.setAttribute("fill", label ? "#d4ed9e" : "#84cdd3");
      dot.setAttribute("opacity", type === "mice" ? ".9" : ".55");
      group.append(dot);
    });
    document.querySelector("#plot-caption").textContent = type === "mice"
      ? data.mice.length + " independent training mice (each dot averages 15 readings)."
      : data.rows.length + " repeated readings from those same " + data.mice.length + " mice — notice how each mouse forms a tight cluster.";
    document.querySelectorAll("[data-plot]").forEach(b => b.setAttribute("aria-pressed", String(b.dataset.plot === type)));
  };
  document.querySelectorAll("[data-plot]").forEach(b => b.addEventListener("click", () => draw(b.dataset.plot)));
  document.querySelector(".skip").addEventListener("click", event => {event.preventDefault(); document.querySelector("main").focus();});
  if (window.katex) {
    document.querySelectorAll(".math-inline, .math-display").forEach(el => {
      window.katex.render(el.dataset.tex || "", el, {
        displayMode: el.classList.contains("math-display"),
        throwOnError: false,
      });
    });
  }
  draw("mice"); refresh(); route(false);
})();
