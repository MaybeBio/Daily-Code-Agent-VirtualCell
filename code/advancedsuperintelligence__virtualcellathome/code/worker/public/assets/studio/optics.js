// Adapted from google/cellgemma static/app.js, Apache-2.0. Receipt replay modifications by VirtualCellAtHome.
  const THEMES = {
    dark: {
      isDark: true,
      bgGeoStroke: "rgba(56, 139, 253, 0.085)",
      bgGeoNode: "rgba(96, 165, 250, 0.16)",
      floorShadowRgb: "0, 0, 0",
      floorShadowScale: 1.85,

      untreated: {
        core0: "rgba(28, 44, 76, 0.84)",
        core1: "rgba(14, 25, 48, 0.88)",
        core2: "rgba(42, 33, 24, 0.90)",
        rimGlow: "rgba(251, 191, 36, 0.22)",
        outerMem: "#f59e0b",
        innerMem: "rgba(251, 191, 36, 0.52)",
        lipidTick: "rgba(251, 191, 36, 0.24)",
        cytoRing: "rgba(251, 191, 36, 0.20)",
        filament: "rgba(148, 179, 224, 0.16)",
        junction: "rgba(251, 191, 36, 0.42)",
        receptor: "rgba(245, 158, 11, 0.52)",
        nucFill0: "rgba(30, 48, 84, 0.92)",
        nucFill1: "rgba(13, 24, 46, 0.95)",
        nucStroke: "#94a3b8",
        nucHalo: "rgba(96, 165, 250, 0.22)",
        chromatinA: "rgba(147, 197, 253, 0.52)",
        chromatinB: "rgba(251, 191, 36, 0.34)",
      },
      predicted: {
        core0: "rgba(14, 52, 68, 0.82)",
        core1: "rgba(8, 30, 48, 0.88)",
        core2: "rgba(10, 62, 66, 0.90)",
        rimGlow: "rgba(45, 212, 191, 0.28)",
        outerMem: "#2dd4bf",
        innerMem: "rgba(94, 234, 212, 0.56)",
        lipidTick: "rgba(45, 212, 191, 0.26)",
        cytoRing: "rgba(45, 212, 191, 0.22)",
        filament: "rgba(94, 234, 212, 0.18)",
        junction: "rgba(45, 212, 191, 0.48)",
        receptor: "rgba(45, 212, 191, 0.65)",
        nucFill0: "rgba(20, 52, 76, 0.92)",
        nucFill1: "rgba(10, 26, 46, 0.96)",
        nucStroke: "#99f6e4",
        nucHalo: "rgba(45, 212, 191, 0.28)",
        chromatinA: "rgba(94, 234, 212, 0.64)",
        chromatinB: "rgba(125, 211, 252, 0.44)",
      },

      podBg0: "#0d1a33",
      podBg1: "#060d1c",
      podRim: "#3b82f6",
      podOuterHalo: "rgba(43, 116, 255, 0.24)",
      podGrid: "rgba(96, 165, 250, 0.12)",
      podVectorHalo: "rgba(4, 10, 22, 0.88)",
      podVectorStroke: "#93c5fd",
      podTagBg: "#132546",
      podTagBorder: "rgba(96, 165, 250, 0.38)",
      podTagInk: "#f1f5f9",

      conduitIdle: "rgba(148, 163, 184, 0.34)",
      conduitActiveIn: "#60a5fa",
      placeholderFill: "rgba(11, 22, 42, 0.55)",
      placeholderStroke: "rgba(148, 179, 224, 0.30)",
      placeholderInner: "rgba(148, 179, 224, 0.16)",
      placeholderPillBg: "#112240",
      placeholderPillBorder: "rgba(96, 165, 250, 0.36)",
      placeholderPillInk: "#e2e8f0",

      captionTitle: "#f1f5f9",
      captionUntreatedSub: "#fbbf24",
      captionModelSub: "#94a3b8",
      captionPredSub: "#34d399",
      captionIdleSub: "#64748b",
      zoneMicroInk: "rgba(148, 163, 184, 0.46)",

      calloutBg: "rgba(11, 22, 42, 0.92)",
      calloutFocusBg: "#f8fafc",
      calloutFocusInk: "#091122",
      calloutUpInk: "#6ee7b7",
      calloutUpBorder: "rgba(52, 211, 153, 0.42)",
      calloutDnInk: "#fda4af",
      calloutDnBorder: "rgba(251, 113, 133, 0.42)",
      focusRing: "#f8fafc",

      ringBaseline: "rgba(147, 197, 253, 0.56)",
      ringTwoX: "rgba(148, 179, 224, 0.25)",
      ringScaleBg: "rgba(11, 22, 42, 0.90)",
      ringScaleBorder: "rgba(147, 197, 253, 0.36)",
      ringScaleInk: "#cbd5e1",
      ringTick: "#f1f5f9",
      barStubDown: "rgba(148, 163, 184, 0.22)",
      tetherUp: "rgba(52, 211, 153, 0.34)",
      tetherDn: "rgba(251, 113, 133, 0.34)",

      hoverCardBg: "rgba(8, 16, 32, 0.95)",
      hoverCardBorder: "rgba(96, 165, 250, 0.36)",
      hoverCardSub: "#cbd5e1",
    },

    light: {
      isDark: false,
      bgGeoStroke: "rgba(26, 104, 232, 0.055)",
      bgGeoNode: "rgba(26, 104, 232, 0.11)",
      floorShadowRgb: "15, 23, 42",
      floorShadowScale: 1.0,

      untreated: {
        core0: "#ffffff",
        core1: "#f8fafd",
        core2: "#fef3d6",
        rimGlow: "rgba(245, 158, 11, 0.14)",
        outerMem: "#d97706",
        innerMem: "rgba(245, 158, 11, 0.56)",
        lipidTick: "rgba(217, 119, 6, 0.25)",
        cytoRing: "rgba(180, 83, 9, 0.16)",
        filament: "rgba(100, 116, 139, 0.16)",
        junction: "rgba(217, 119, 6, 0.36)",
        receptor: "rgba(217, 119, 6, 0.55)",
        nucFill0: "#ffffff",
        nucFill1: "#e6edf7",
        nucStroke: "#334155",
        nucHalo: "rgba(51, 65, 85, 0.12)",
        chromatinA: "rgba(51, 65, 85, 0.36)",
        chromatinB: "rgba(180, 83, 9, 0.24)",
      },
      predicted: {
        core0: "#ffffff",
        core1: "#effcf9",
        core2: "#d2f7ef",
        rimGlow: "rgba(13, 148, 136, 0.16)",
        outerMem: "#0d9488",
        innerMem: "rgba(20, 184, 166, 0.55)",
        lipidTick: "rgba(13, 148, 136, 0.26)",
        cytoRing: "rgba(13, 148, 136, 0.18)",
        filament: "rgba(13, 148, 136, 0.17)",
        junction: "rgba(13, 148, 136, 0.42)",
        receptor: "rgba(13, 148, 136, 0.62)",
        nucFill0: "#ffffff",
        nucFill1: "#e2f2f0",
        nucStroke: "#1e3a4c",
        nucHalo: "rgba(13, 148, 136, 0.15)",
        chromatinA: "rgba(15, 118, 110, 0.44)",
        chromatinB: "rgba(37, 99, 235, 0.28)",
      },

      podBg0: "#ffffff",
      podBg1: "#f1f6fd",
      podRim: "#1e293b",
      podOuterHalo: "rgba(15, 23, 42, 0.12)",
      podGrid: "rgba(37, 99, 235, 0.10)",
      podVectorHalo: "rgba(255, 255, 255, 0.94)",
      podVectorStroke: "#0f172a",
      podTagBg: "#0f172a",
      podTagBorder: "rgba(15, 23, 42, 0.2)",
      podTagInk: "#ffffff",

      conduitIdle: "#cbd5e1",
      conduitActiveIn: "#2563eb",
      placeholderFill: "rgba(248, 250, 252, 0.85)",
      placeholderStroke: "#94a3b8",
      placeholderInner: "#cbd5e1",
      placeholderPillBg: "#ffffff",
      placeholderPillBorder: "#cbd5e1",
      placeholderPillInk: "#0f172a",

      captionTitle: "#0f172a",
      captionUntreatedSub: "#b45309",
      captionModelSub: "#475569",
      captionPredSub: "#047857",
      captionIdleSub: "#64748b",
      zoneMicroInk: "rgba(71, 85, 105, 0.48)",

      calloutBg: "rgba(255, 255, 255, 0.96)",
      calloutFocusBg: "#0f172a",
      calloutFocusInk: "#ffffff",
      calloutUpInk: "#047857",
      calloutUpBorder: "#6ee7b7",
      calloutDnInk: "#be123c",
      calloutDnBorder: "#fda4af",
      focusRing: "#0f172a",

      ringBaseline: "rgba(30, 64, 175, 0.44)",
      ringTwoX: "rgba(71, 85, 105, 0.28)",
      ringScaleBg: "rgba(255, 255, 255, 0.96)",
      ringScaleBorder: "rgba(71, 85, 105, 0.44)",
      ringScaleInk: "#0f172a",
      ringTick: "#0f172a",
      barStubDown: "rgba(100, 116, 139, 0.18)",
      tetherUp: "rgba(5, 150, 105, 0.30)",
      tetherDn: "rgba(225, 29, 72, 0.30)",

      hoverCardBg: "#0f172a",
      hoverCardBorder: "rgba(59, 130, 246, 0.35)",
      hoverCardSub: "#cbd5e1",
    },
  };

  // CPK 3D Atom Palette (Zero Purple — Halogens use Deep Sapphire/Cyan/Teal)
  const CPK = {
    C: { light: "#94a3b8", mid: "#475569", dark: "#0f172a", r: 6.4 },
    N: { light: "#93c5fd", mid: "#2563eb", dark: "#1e3a8a", r: 7.0 },
    O: { light: "#fda4af", mid: "#e11d48", dark: "#881337", r: 6.8 },
    S: { light: "#fde68a", mid: "#d97706", dark: "#78350f", r: 7.6 },
    F: { light: "#6ee7b7", mid: "#059669", dark: "#064e3b", r: 6.1 },
    Cl: { light: "#5eead4", mid: "#0d9488", dark: "#134e4a", r: 7.4 },
    I: { light: "#7dd3fc", mid: "#0284c7", dark: "#0c4a6e", r: 8.0 },
  };

  // Subcellular anchors for Untreated Baseline Pearls (Surface, Cytoplasm, Nucleus)
  const BASELINE_PEARLS = [
    { a: 0.38, d: 0.985 }, { a: 2.28, d: 0.985 }, { a: 4.42, d: 0.985 },
    { a: 0.88, d: 0.67 }, { a: 1.72, d: 0.75 }, { a: 2.68, d: 0.58 },
    { a: 3.58, d: 0.72 }, { a: 4.88, d: 0.63 }, { a: 5.62, d: 0.76 },
    { a: 1.28, d: 0.51 }, { a: 3.98, d: 0.52 },
    { a: 0.58, d: 0.19 }, { a: 2.62, d: 0.21 }, { a: 4.72, d: 0.18 },
  ];

  // Precomputed 3D Subdivided Geodesic Gene-Network Sphere
  const GEODESIC = (function buildGeodesicMesh() {
    const phi = (1 + Math.sqrt(5)) * 0.5;
    const raw = [
      [-1, phi, 0], [1, phi, 0], [-1, -phi, 0], [1, -phi, 0],
      [0, -1, phi], [0, 1, phi], [0, -1, -phi], [0, 1, -phi],
      [phi, 0, -1], [phi, 0, 1], [-phi, 0, -1], [-phi, 0, 1],
    ];
    const norm = (v) => {
      const l = Math.hypot(v[0], v[1], v[2]) || 1;
      return [v[0] / l, v[1] / l, v[2] / l];
    };
    const verts = raw.map(norm);
    const faces = [
      [0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
      [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
      [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
      [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1],
    ];
    const midCache = new Map();
    const getMid = (i, j) => {
      const key = i < j ? i + ":" + j : j + ":" + i;
      if (midCache.has(key)) return midCache.get(key);
      const a = verts[i];
      const b = verts[j];
      const m = norm([(a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, (a[2] + b[2]) * 0.5]);
      const idx = verts.length;
      verts.push(m);
      midCache.set(key, idx);
      return idx;
    };
    const subFaces = [];
    for (const [a, b, c] of faces) {
      const ab = getMid(a, b);
      const bc = getMid(b, c);
      const ca = getMid(c, a);
      subFaces.push([a, ab, ca], [b, bc, ab], [c, ca, bc], [ab, bc, ca]);
    }
    const edgeSet = new Set();
    const edges = [];
    for (const [a, b, c] of subFaces) {
      for (const [u, v] of [[a, b], [b, c], [c, a]]) {
        const k = u < v ? u + ":" + v : v + ":" + u;
        if (!edgeSet.has(k)) {
          edgeSet.add(k);
          edges.push([u, v]);
        }
      }
    }
    return { verts, edges };
  })();

  function rotate3D(x, y, z, yaw, pitch) {
    const cy = Math.cos(yaw);
    const sy = Math.sin(yaw);
    const x1 = x * cy + z * sy;
    const z1 = -x * sy + z * cy;
    const cp = Math.cos(pitch);
    const sp = Math.sin(pitch);
    return { x: x1, y: y * cp - z1 * sp, z: y * sp + z1 * cp };
  }

  function drawAmbientGeodesicBackdrop(ctx, W, H, pal) {
    // Delicate 3D geodesic cellular-network clusters in far peripheral corners,
    // keeping the central optical arena 100% pure and uncluttered.
    const rCluster = Math.min(182, W * 0.13);
    const clusters = [
      { cx: W * 0.935, cy: H * 0.12, yaw: 0.62, pitch: 0.34 },
      { cx: W * 0.065, cy: H * 0.89, yaw: 1.48, pitch: -0.28 },
    ];

    ctx.save();
    for (const cl of clusters) {
      const proj = GEODESIC.verts.map((v) => {
        const p = rotate3D(v[0], v[1], v[2], cl.yaw, cl.pitch);
        const persp = 3.8 / (3.8 - p.z * 0.38);
        return {
          x: cl.cx + p.x * rCluster * persp,
          y: cl.cy + p.y * rCluster * persp,
          z: p.z,
        };
      });

      ctx.strokeStyle = pal.bgGeoStroke;
      ctx.lineWidth = 1.0;
      ctx.beginPath();
      for (const [u, v] of GEODESIC.edges) {
        const a = proj[u];
        const b = proj[v];
        if (a.z < -0.15 || b.z < -0.15) continue;
        ctx.moveTo(a.x, a.y);
        ctx.lineTo(b.x, b.y);
      }
      ctx.stroke();

      ctx.fillStyle = pal.bgGeoNode;
      for (const p of proj) {
        if (p.z < -0.1) continue;
        ctx.beginPath();
        ctx.arc(p.x, p.y, p.z > 0.35 ? 2.1 : 1.5, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    ctx.restore();
  }

  function drawFloorShadow(ctx, x, y, rx, ry, alpha, pal) {
    const effAlpha = Math.min(0.55, alpha * pal.floorShadowScale);
    ctx.save();
    const g = ctx.createRadialGradient(x, y, 2, x, y, rx);
    g.addColorStop(0, "rgba(" + pal.floorShadowRgb + ", " + effAlpha.toFixed(3) + ")");
    g.addColorStop(1, "rgba(" + pal.floorShadowRgb + ", 0)");
    ctx.translate(x, y);
    ctx.scale(1, ry / rx);
    ctx.fillStyle = g;
    ctx.beginPath();
    ctx.arc(0, 0, rx, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  function drawAtomSphere(ctx, x, y, r, colLight, colMid, colDark) {
    if (r <= 0.5) return;
    ctx.save();
    ctx.shadowColor = "rgba(0, 0, 0, 0.34)";
    ctx.shadowBlur = Math.max(3, r * 0.55);
    ctx.shadowOffsetY = Math.max(1, r * 0.16);

    const grad = ctx.createRadialGradient(
      x - r * 0.34,
      y - r * 0.34,
      r * 0.06,
      x,
      y,
      r
    );
    grad.addColorStop(0, "#ffffff");
    grad.addColorStop(0.24, colLight);
    grad.addColorStop(0.72, colMid);
    grad.addColorStop(1, colDark);

    ctx.fillStyle = grad;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  function drawJewelOrb(ctx, x, y, r, isUp, isFocus, pal, glyph) {
    if (r <= 0.6) return;
    ctx.save();

    // 1. Soft Optical Bioluminescent Bloom (proportional to orb radius, zero sticker border!)
    const bloomR = r * (pal.isDark ? 1.95 : 1.55);
    const bloom = ctx.createRadialGradient(x, y, r * 0.25, x, y, bloomR);
    if (isUp) {
      bloom.addColorStop(0, pal.isDark ? "rgba(16, 185, 129, 0.42)" : "rgba(16, 185, 129, 0.24)");
      bloom.addColorStop(0.55, pal.isDark ? "rgba(45, 212, 191, 0.16)" : "rgba(16, 185, 129, 0.08)");
      bloom.addColorStop(1, "rgba(16, 185, 129, 0)");
    } else {
      bloom.addColorStop(0, pal.isDark ? "rgba(244, 63, 94, 0.42)" : "rgba(244, 63, 94, 0.24)");
      bloom.addColorStop(0.55, pal.isDark ? "rgba(251, 113, 133, 0.16)" : "rgba(244, 63, 94, 0.08)");
      bloom.addColorStop(1, "rgba(244, 63, 94, 0)");
    }
    ctx.fillStyle = bloom;
    ctx.beginPath();
    ctx.arc(x, y, bloomR, 0, Math.PI * 2);
    ctx.fill();

    // 2. Refractive 3D Glass Jewel Sphere Body
    const body = ctx.createRadialGradient(
      x - r * 0.32,
      y - r * 0.34,
      r * 0.06,
      x + r * 0.1,
      y + r * 0.12,
      r * 1.05
    );
    if (isUp) {
      body.addColorStop(0, "#ecfdf5");
      body.addColorStop(0.24, "#6ee7b7");
      body.addColorStop(0.68, "#10b981");
      body.addColorStop(0.92, "#065f46");
      body.addColorStop(1, "#34d399");
    } else {
      body.addColorStop(0, "#fff1f2");
      body.addColorStop(0.24, "#fda4af");
      body.addColorStop(0.68, "#f43f5e");
      body.addColorStop(0.92, "#881337");
      body.addColorStop(1, "#fb7185");
    }
    ctx.fillStyle = body;
    ctx.beginPath();
    ctx.arc(x, y, r, 0, Math.PI * 2);
    ctx.fill();

    // 3. Delicate Glass Fresnel Rim + Specular Crescent
    ctx.strokeStyle = isUp ? "rgba(167, 243, 208, 0.72)" : "rgba(254, 205, 211, 0.72)";
    ctx.lineWidth = 1.15;
    ctx.beginPath();
    ctx.arc(x, y, r - 0.5, 0, Math.PI * 2);
    ctx.stroke();

    if (r >= 7) {
      ctx.fillStyle = "rgba(255, 255, 255, 0.52)";
      ctx.beginPath();
      ctx.ellipse(x - r * 0.28, y - r * 0.30, r * 0.28, r * 0.15, -0.65, 0, Math.PI * 2);
      ctx.fill();
    }

    // 4. Precision Focus Reticle Ring When Hovered or Selected
    if (isFocus) {
      ctx.strokeStyle = pal.focusRing;
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      ctx.arc(x, y, r + 4.5, 0, Math.PI * 2);
      ctx.stroke();
    }

    // 5. Crisp Polarity Glyph Inside Medium/Large Orbs
    if (glyph && r >= 10.5) {
      ctx.fillStyle = "#ffffff";
      ctx.font = "700 " + Math.round(Math.min(14, r * 0.80)) + "px 'Google Sans Mono', monospace";
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(glyph, x, y + 0.5);
    }

    ctx.restore();
  }

  // =========================================================================
  // 2. Confocal / Optical Biological Cell Illustration (Zero "Bread Icons"!)
  // =========================================================================
  function getMembraneWobble(th, phase) {
    return (
      1.0 +
      0.022 * Math.sin(3 * th + phase) +
      0.015 * Math.cos(4 * th - phase * 0.78) +
      0.008 * Math.sin(6 * th + phase * 0.45 + 1.1)
    );
  }

  function traceOrganicMembrane(ctx, cx, cy, baseR, phase) {
    const steps = 120;
    ctx.beginPath();
    for (let i = 0; i <= steps; i++) {
      const th = (i / steps) * Math.PI * 2;
      const r = baseR * getMembraneWobble(th, phase);
      const px = cx + Math.cos(th) * r;
      const py = cy + Math.sin(th) * r;
      if (i === 0) ctx.moveTo(px, py);
      else ctx.lineTo(px, py);
    }
    ctx.closePath();
  }

  function getMembranePoint(cx, cy, baseR, th, phase) {
    const r = baseR * getMembraneWobble(th, phase);
    return { x: cx + Math.cos(th) * r, y: cy + Math.sin(th) * r, r };
  }

  function drawSurfaceReceptorPins(ctx, cx, cy, R, phase, col, angles) {
    ctx.save();
    ctx.strokeStyle = col;
    ctx.fillStyle = col;
    ctx.lineWidth = 1.45;
    ctx.lineCap = "round";
    for (const th of angles) {
      const base = getMembranePoint(cx, cy, R, th, phase);
      const ux = Math.cos(th);
      const uy = Math.sin(th);
      const stalkX = base.x + ux * 7.5;
      const stalkY = base.y + uy * 7.5;

      ctx.beginPath();
      ctx.moveTo(base.x - ux * 2, base.y - uy * 2);
      ctx.lineTo(stalkX, stalkY);
      // Y-shaped extracellular glycoprotein fork
      const forkL = 4.2;
      ctx.moveTo(stalkX, stalkY);
      ctx.lineTo(stalkX + Math.cos(th - 0.58) * forkL, stalkY + Math.sin(th - 0.58) * forkL);
      ctx.moveTo(stalkX, stalkY);
      ctx.lineTo(stalkX + Math.cos(th + 0.58) * forkL, stalkY + Math.sin(th + 0.58) * forkL);
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawRoseChromatinCoils(ctx, cx, cy, nucR, spread, phase, colA, colB) {
    ctx.save();
    // Parametric multi-lobed rose-curve chromatin loops (condenses or blooms!)
    const drawStrand = (lobeFreq, rotOffset, scaleMul, strokeCol, lineW) => {
      ctx.strokeStyle = strokeCol;
      ctx.lineWidth = lineW;
      ctx.beginPath();
      const steps = 160;
      for (let i = 0; i <= steps; i++) {
        const t = (i / steps) * Math.PI * 2;
        const r =
          nucR *
          spread *
          scaleMul *
          (0.56 + 0.36 * Math.cos(lobeFreq * t + rotOffset) + 0.08 * Math.sin(7 * t - phase));
        const px = cx + Math.cos(t) * r;
        const py = cy + Math.sin(t) * r;
        if (i === 0) ctx.moveTo(px, py);
        else ctx.lineTo(px, py);
      }
      ctx.closePath();
      ctx.stroke();
    };

    drawStrand(3, phase * 0.4 + 0.3, 1.0, colA, 1.5);
    drawStrand(3, -phase * 0.3 + 1.35, 0.88, colB, 1.25);
    drawStrand(5, phase * 0.2 + 0.8, 0.64, colA, 1.05);
    ctx.restore();
  }

  function drawLivingCell(ctx, cx, cy, R, variant, phase, alpha, pal, surfaceOrbs) {
    const spec = variant === "untreated" ? pal.untreated : pal.predicted;
    const nucR = R * (0.39 + 0.005 * Math.cos(phase * 0.9));
    const midZoneR = R * (0.67 + 0.008 * Math.sin(phase * 0.85));

    ctx.save();
    ctx.globalAlpha = alpha;

    drawFloorShadow(ctx, cx, cy + R + 18, R * 0.84, 14, 0.09, pal);

    // 1. Outer Optical Aura / Confocal Glow
    ctx.save();
    ctx.shadowColor = spec.rimGlow;
    ctx.shadowBlur = pal.isDark ? 42 : 28;
    ctx.shadowOffsetY = pal.isDark ? 0 : 8;
    traceOrganicMembrane(ctx, cx, cy, R, phase);
    ctx.fillStyle = spec.core1;
    ctx.fill();
    ctx.restore();

    // 2. 3D Subsurface Spherical Cytoplasm Fill
    const cytoGrad = ctx.createRadialGradient(
      cx - R * 0.24,
      cy - R * 0.24,
      R * 0.06,
      cx,
      cy,
      R * 1.03
    );
    cytoGrad.addColorStop(0, spec.core0);
    cytoGrad.addColorStop(0.62, spec.core1);
    cytoGrad.addColorStop(1, spec.core2);
    traceOrganicMembrane(ctx, cx, cy, R, phase);
    ctx.fillStyle = cytoGrad;
    ctx.fill();

    // 3. Restored Subcellular Inner Architecture:
    //    (a) Concentric Perinuclear / Cytoplasmic Zone Ring (0.67 * R)
    ctx.save();
    ctx.strokeStyle = spec.cytoRing;
    ctx.lineWidth = 1.2;
    ctx.setLineDash([5, 6]);
    ctx.beginPath();
    ctx.arc(cx, cy, midZoneR, 0, Math.PI * 2);
    ctx.stroke();
    ctx.restore();

    //    (b) 12 Curved Geodesic Cytoskeletal Filaments + Junction Pearls
    ctx.save();
    ctx.strokeStyle = spec.filament;
    ctx.lineWidth = 1.15;
    const numFilaments = 12;
    for (let i = 0; i < numFilaments; i++) {
      const a0 = (i / numFilaments) * Math.PI * 2 + 0.18;
      const sway = Math.sin(phase * 0.72 + i * 0.85) * 0.032;
      const aMid = a0 + (i % 2 === 0 ? 0.14 : -0.14) + sway;
      const a1 = a0 + (i % 2 === 0 ? 0.06 : -0.06) + sway * 0.5;
      const sx = cx + Math.cos(a0) * (nucR + 3);
      const sy = cy + Math.sin(a0) * (nucR + 3);
      const qx = cx + Math.cos(aMid) * midZoneR;
      const qy = cy + Math.sin(aMid) * midZoneR;
      const pEnd = getMembranePoint(cx, cy, R - 9.5, a1, phase);

      ctx.beginPath();
      ctx.moveTo(sx, sy);
      ctx.quadraticCurveTo(qx, qy, pEnd.x, pEnd.y);
      ctx.stroke();

      // Geodesic cross-brace between adjacent mid-zone junctions
      const nextIdx = (i + 1) % numFilaments;
      const nextSway = Math.sin(phase * 0.72 + nextIdx * 0.85) * 0.032;
      const aNext =
        (nextIdx / numFilaments) * Math.PI * 2 +
        0.18 +
        (nextIdx % 2 === 0 ? 0.14 : -0.14) +
        nextSway;
      if (i % 2 === 0) {
        ctx.beginPath();
        ctx.moveTo(qx, qy);
        ctx.lineTo(cx + Math.cos(aNext) * midZoneR, cy + Math.sin(aNext) * midZoneR);
        ctx.stroke();
      }

      ctx.fillStyle = spec.junction;
      ctx.beginPath();
      ctx.arc(qx, qy, 2.0, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    // 4. Phospholipid Bilayer Membrane + Radial Lipid Ticks + Transmembrane Receptors
    ctx.strokeStyle = spec.lipidTick;
    ctx.lineWidth = 1.15;
    const numTicks = 72;
    ctx.beginPath();
    for (let i = 0; i < numTicks; i++) {
      const th = (i / numTicks) * Math.PI * 2;
      const pOut = getMembranePoint(cx, cy, R - 1, th, phase);
      const pIn = getMembranePoint(cx, cy, R - 8.5, th, phase);
      ctx.moveTo(pOut.x, pOut.y);
      ctx.lineTo(pIn.x, pIn.y);
    }
    ctx.stroke();

    traceOrganicMembrane(ctx, cx, cy, R - 8.5, phase);
    ctx.strokeStyle = spec.innerMem;
    ctx.lineWidth = 1.5;
    ctx.stroke();

    traceOrganicMembrane(ctx, cx, cy, R, phase);
    ctx.strokeStyle = spec.outerMem;
    ctx.lineWidth = 3.1;
    ctx.stroke();

    // Baseline Surface Glycoprotein Receptor Pins
    const receptorAngles = [0.22, 0.78, 1.38, 1.98, 2.58, 3.36, 3.98, 4.58, 5.18, 5.76];
    drawSurfaceReceptorPins(ctx, cx, cy, R, phase, spec.receptor, receptorAngles);

    // Polarized Active Surface Receptor Flags for Shifted Surface Genes (e.g. +CALR, +GYPB, -SERPINE1)
    if (surfaceOrbs && surfaceOrbs.length) {
      for (const so of surfaceOrbs) {
        if (so.loc !== "surface") continue;
        const ang = Math.atan2(so.y - cy, so.x - cx);
        const col = so.isUp ? "#10b981" : "#f43f5e";
        ctx.save();
        ctx.shadowColor = col;
        ctx.shadowBlur = 8;
        drawSurfaceReceptorPins(ctx, cx, cy, R + 2.5, phase, col, [ang - 0.08, ang + 0.08]);
        ctx.restore();
      }
    }

    // 5. 3D Nucleus Envelope + Parametric Rose-Curve Chromatin Coils
    ctx.save();
    ctx.shadowColor = spec.nucHalo;
    ctx.shadowBlur = 18;
    const nucGrad = ctx.createRadialGradient(
      cx - nucR * 0.25,
      cy - nucR * 0.25,
      3,
      cx,
      cy,
      nucR
    );
    nucGrad.addColorStop(0, spec.nucFill0);
    nucGrad.addColorStop(1, spec.nucFill1);
    ctx.fillStyle = nucGrad;
    ctx.beginPath();
    ctx.arc(cx, cy, nucR, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();

    // Soft Nucleolus Core
    ctx.fillStyle = pal.isDark ? "rgba(148, 163, 184, 0.14)" : "rgba(100, 116, 139, 0.12)";
    ctx.beginPath();
    ctx.arc(cx - nucR * 0.20, cy - nucR * 0.16, nucR * 0.22, 0, Math.PI * 2);
    ctx.fill();

    // Biologically Responsive Rose-Curve Chromatin (Unwinds on HDACi / DNMT1 knockdown!)
    const chromatinSpread =
      0.60;
    drawRoseChromatinCoils(
      ctx,
      cx,
      cy,
      nucR,
      chromatinSpread,
      phase,
      spec.chromatinA,
      spec.chromatinB
    );

    // Double Nuclear Envelope (Outer subtle ring + Nuclear Pore Complex dashed inner ring)
    ctx.strokeStyle = spec.cytoRing;
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.arc(cx, cy, nucR + 4.5, 0, Math.PI * 2);
    ctx.stroke();

    ctx.save();
    ctx.strokeStyle = spec.nucStroke;
    ctx.lineWidth = 2.1;
    ctx.setLineDash([12, 4.5]);
    ctx.beginPath();
    ctx.arc(cx, cy, nucR, 0, Math.PI * 2);
    ctx.stroke();
    ctx.restore();

    ctx.restore();
  }

  function drawBlueprintPlaceholderCell(ctx, cx, cy, cellR, pal) {
    const R = cellR;
    ctx.save();
    drawFloorShadow(ctx, cx, cy + R + 18, R * 0.78, 12, 0.05, pal);

    ctx.fillStyle = pal.placeholderFill;
    ctx.beginPath();
    ctx.arc(cx, cy, R, 0, Math.PI * 2);
    ctx.fill();

    // Outer Membrane Reticle
    ctx.setLineDash([7, 5]);
    ctx.strokeStyle = pal.placeholderStroke;
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    ctx.arc(cx, cy, R, 0, Math.PI * 2);
    ctx.stroke();

    // Cytoplasmic + Nuclear Precision Rings
    ctx.strokeStyle = pal.placeholderInner;
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.arc(cx, cy, R * 0.67, 0, Math.PI * 2);
    ctx.stroke();
    ctx.beginPath();
    ctx.arc(cx, cy, R * 0.39, 0, Math.PI * 2);
    ctx.stroke();
    ctx.setLineDash([]);

    // Blueprint Reference Scale Rings & Base Pill (drawn on top of membrane reticle so pill stays crisp!)
    

    // Subtle Compartment Guide Label
    ctx.fillStyle = pal.zoneMicroInk;
    ctx.font = "600 9px 'Google Sans Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("MEMBRANE", cx, cy - R + 16);

    // Floating Action Prompt Pill
    const txt = "Replay prediction";
    ctx.font = "600 12px 'Google Sans', sans-serif";
    const pw = ctx.measureText(txt).width + 24;
    ctx.fillStyle = pal.placeholderPillBg;
    ctx.strokeStyle = pal.placeholderPillBorder;
    ctx.lineWidth = 1.25;
    ctx.beginPath();
    ctx.roundRect(cx - pw * 0.5, cy - 14, pw, 28, 999);
    ctx.fill();
    ctx.stroke();

    ctx.fillStyle = pal.placeholderPillInk;
    ctx.fillText(txt, cx, cy + 0.5);
    ctx.restore();
  }

  // =========================================================================
  // 3. Elevated 3D Perturbation Optical Magnifier (Drug Conformer & STRING 3D)
  // =========================================================================
  function draw3DMoleculeInside(ctx, cx, cy, maxRadius, viz, yaw, pitch, isDark) {
    if (!viz || !viz.nodes || !viz.nodes.length) return;
    let maxCoord = 1.8;
    for (const n of viz.nodes) {
      const m = Math.hypot(n.x || 0, n.y || 0, n.z || 0);
      if (m > maxCoord) maxCoord = m;
    }
    const scale = (maxRadius * 0.80) / maxCoord;

    const proj = viz.nodes.map((n) => {
      const r = rotate3D(n.x || 0, n.y || 0, n.z || 0, yaw, pitch);
      const persp = 4.6 / (4.6 - r.z * 0.35);
      return {
        sx: cx + r.x * scale * persp,
        sy: cy + r.y * scale * persp,
        z: r.z,
        persp,
        elem: n.elem || "C",
      };
    });

    const items = [];
    for (const ed of viz.edges || []) {
      const a = proj[ed.a];
      const b = proj[ed.b];
      if (!a || !b) continue;
      items.push({ kind: "bond", z: (a.z + b.z) * 0.5 - 0.06, a, b, order: ed.order || 1 });
    }
    for (let i = 0; i < proj.length; i++) {
      items.push({ kind: "atom", z: proj[i].z, p: proj[i] });
    }
    items.sort((u, v) => u.z - v.z);

    const bondBase = isDark ? "#64748b" : "#64748b";
    const bondSpec = isDark ? "#cbd5e1" : "#e2e8f0";

    for (const it of items) {
      if (it.kind === "bond") {
        const dx = it.b.sx - it.a.sx;
        const dy = it.b.sy - it.a.sy;
        const len = Math.hypot(dx, dy) || 1;
        const nx = -dy / len;
        const ny = dx / len;

        ctx.lineCap = "round";
        if (it.order >= 2) {
          const off = 2.25;
          ctx.strokeStyle = bondBase;
          ctx.lineWidth = 2.1;
          ctx.beginPath();
          ctx.moveTo(it.a.sx + nx * off, it.a.sy + ny * off);
          ctx.lineTo(it.b.sx + nx * off, it.b.sy + ny * off);
          ctx.moveTo(it.a.sx - nx * off, it.a.sy - ny * off);
          ctx.lineTo(it.b.sx - nx * off, it.b.sy - ny * off);
          ctx.stroke();
        } else {
          ctx.strokeStyle = bondBase;
          ctx.lineWidth = 3.2;
          ctx.beginPath();
          ctx.moveTo(it.a.sx, it.a.sy);
          ctx.lineTo(it.b.sx, it.b.sy);
          ctx.stroke();

          ctx.strokeStyle = bondSpec;
          ctx.lineWidth = 1.0;
          ctx.beginPath();
          ctx.moveTo(it.a.sx - nx * 0.6, it.a.sy - ny * 0.6);
          ctx.lineTo(it.b.sx - nx * 0.6, it.b.sy - ny * 0.6);
          ctx.stroke();
        }
      } else {
        const st = CPK[it.p.elem] || CPK.C;
        const rad = st.r * it.p.persp * (maxRadius / 62);
        drawAtomSphere(ctx, it.p.sx, it.p.sy, rad, st.light, st.mid, st.dark);
      }
    }
  }

  function getEngineBoxMetrics(W, H, mx, my) {
    const bw0 = 268;
    const bh0 = 188;
    const scale = Math.min(1.0, Math.max(0.74, Math.min(W / 1480, (H - 56) / 235)));
    const bw = bw0 * scale;
    const bh = bh0 * scale;
    const inEnd = mx - (bw0 * 0.5 + 12) * scale;
    const portOutX = mx + (bw0 * 0.5 + 19) * scale;
    const portUpY = my - 31 * scale;
    const portDnY = my + 31 * scale;
    return { bw0, bh0, scale, bw, bh, inEnd, portOutX, portUpY, portDnY };
  }

  function getOutputBranchCurve(eng, my, rightCellEdge, cellR, isUp) {
    const startX = eng.portOutX;
    const startY = isUp ? eng.portUpY : eng.portDnY;
    const endX = rightCellEdge;
    const endY = isUp ? my - cellR * 0.25 : my + cellR * 0.25;
    const span = endX - startX;
    return {
      p0: { x: startX, y: startY },
      p1: { x: startX + span * 0.45, y: startY },
      p2: { x: startX + span * 0.55, y: endY },
      p3: { x: endX, y: endY },
    };
  }

  function drawOfficialWordmarkInCore(ctx, cx, cy, targetH) {
    const logoImg = document.getElementById("brand-logo-dark");
    if (logoImg && logoImg.complete && logoImg.naturalWidth > 0) {
      const aspect = logoImg.naturalWidth / logoImg.naturalHeight;
      const drawW = targetH * aspect;
      ctx.save();
      ctx.imageSmoothingEnabled = true;
      ctx.imageSmoothingQuality = "high";
      ctx.drawImage(logoImg, cx - drawW * 0.5, cy - targetH * 0.5, drawW, targetH);
      ctx.restore();
      return;
    }
    // Crisp immediate two-tone fallback on frame 0 before PNG decode completes
    ctx.save();
    ctx.font = "600 18px 'Google Sans', sans-serif";
    ctx.textBaseline = "middle";
    const wCell = ctx.measureText("Cell").width;
    const wGemma = ctx.measureText("Gemma").width;
    const startX = cx - (wCell + wGemma) * 0.5;
    ctx.textAlign = "left";
    ctx.fillStyle = "#ffffff";
    ctx.fillText("Cell", startX, cy);
    ctx.fillStyle = "#4285ff";
    ctx.fillText("Gemma", startX + wCell, cy);
    ctx.restore();
  }

  function drawGemmaStarReticleEmblem(ctx, cx, cy, S, running, after, nowMs) {
    // Euclidean geometry for the Gemma 4 Star-Reticle emblem:
    // - Outer circle radius Rc = 0.72 * S
    // - Inscribed square half-side a = Rc / sqrt(2)
    // - 4 quarter-circle concave star arcs centered at (+-a, +-a) with radius a
    // - Tangent grid lines x = +-a, y = +-a extending to +-0.86 * S
    // - Cardinal crosshair rays from +-1.0 * S inward to the 4 star cusps (0, +-a), (+-a, 0)
    // - Two 45-degree diagonal struts from (-a, -a) and (+a, +a) meeting the concave arcs perpendicularly!
    const Rc = S * 0.72;
    const a = Rc * Math.SQRT1_2;
    const gridExt = S * 0.86;

    ctx.save();

    // 1. Subtle Optical Aura Behind the Gemma Star
    const auraR = S * (running ? 1.15 + 0.08 * Math.sin(nowMs * 0.008) : 1.02);
    const aura = ctx.createRadialGradient(cx, cy, 2, cx, cy, auraR);
    if (running) {
      aura.addColorStop(0, "rgba(96, 165, 250, 0.52)");
      aura.addColorStop(0.5, "rgba(43, 116, 255, 0.22)");
      aura.addColorStop(1, "rgba(43, 116, 255, 0)");
    } else if (after) {
      aura.addColorStop(0, "rgba(56, 189, 248, 0.34)");
      aura.addColorStop(0.55, "rgba(43, 116, 255, 0.14)");
      aura.addColorStop(1, "rgba(43, 116, 255, 0)");
    } else {
      aura.addColorStop(0, "rgba(59, 130, 246, 0.24)");
      aura.addColorStop(1, "rgba(59, 130, 246, 0)");
    }
    ctx.fillStyle = aura;
    ctx.beginPath();
    ctx.arc(cx, cy, auraR, 0, Math.PI * 2);
    ctx.fill();

    // 2. Precision Reticle Construction Lines & Circle
    const lineCol = running
      ? "rgba(147, 197, 253, 0.76)"
      : after
      ? "rgba(125, 211, 252, 0.56)"
      : "rgba(148, 179, 224, 0.44)";

    ctx.strokeStyle = lineCol;
    ctx.lineWidth = 1.35;
    ctx.lineCap = "round";

    // Outer construction circle
    ctx.beginPath();
    ctx.arc(cx, cy, Rc, 0, Math.PI * 2);
    ctx.stroke();

    // 4 Tangent grid lines (x = +-a, y = +-a)
    ctx.beginPath();
    ctx.moveTo(cx - gridExt, cy - a);
    ctx.lineTo(cx + gridExt, cy - a);
    ctx.moveTo(cx - gridExt, cy + a);
    ctx.lineTo(cx + gridExt, cy + a);
    ctx.moveTo(cx - a, cy - gridExt);
    ctx.lineTo(cx - a, cy + gridExt);
    ctx.moveTo(cx + a, cy - gridExt);
    ctx.lineTo(cx + a, cy + gridExt);

    // 4 Cardinal crosshair rays (stopping cleanly at the 4 cusps so the star center glows pure!)
    ctx.moveTo(cx, cy - S);
    ctx.lineTo(cx, cy - a);
    ctx.moveTo(cx, cy + a);
    ctx.lineTo(cx, cy + S);
    ctx.moveTo(cx - S, cy);
    ctx.lineTo(cx - a, cy);
    ctx.moveTo(cx + a, cy);
    ctx.lineTo(cx + S, cy);

    // 2 Signature 45-degree Euclidean radius struts (top-left & bottom-right quadrants)
    const diagMid = a * (1 - Math.SQRT1_2);
    ctx.moveTo(cx - a, cy - a);
    ctx.lineTo(cx - diagMid, cy - diagMid);
    ctx.moveTo(cx + a, cy + a);
    ctx.lineTo(cx + diagMid, cy + diagMid);
    ctx.stroke();

    // Optional Rotating Optical Sweep Arc ONLY while running!
    if (running) {
      const sweepA = (nowMs * 0.0042) % (Math.PI * 2);
      ctx.strokeStyle = "#e0f2fe";
      ctx.lineWidth = 2.2;
      ctx.beginPath();
      ctx.arc(cx, cy, Rc, sweepA, sweepA + 1.05);
      ctx.stroke();
    }

    // 3. Iconic Concave 4-Point Gemma Star (4 tangent quarter-circle arcs!)
    const traceGemmaStar = () => {
      ctx.beginPath();
      ctx.moveTo(cx, cy - a);
      // Top cusp -> Right cusp (center at cx + a, cy - a; angles PI -> PI/2 anticlockwise)
      ctx.arc(cx + a, cy - a, a, Math.PI, Math.PI * 0.5, true);
      // Right cusp -> Bottom cusp (center at cx + a, cy + a; angles -PI/2 -> -PI anticlockwise)
      ctx.arc(cx + a, cy + a, a, -Math.PI * 0.5, -Math.PI, true);
      // Bottom cusp -> Left cusp (center at cx - a, cy + a; angles 0 -> -PI/2 anticlockwise)
      ctx.arc(cx - a, cy + a, a, 0, -Math.PI * 0.5, true);
      // Left cusp -> Top cusp (center at cx - a, cy - a; angles PI/2 -> 0 anticlockwise)
      ctx.arc(cx - a, cy - a, a, Math.PI * 0.5, 0, true);
      ctx.closePath();
    };

    const starFill = ctx.createRadialGradient(cx, cy, 1, cx, cy, a);
    if (running) {
      starFill.addColorStop(0, "rgba(224, 242, 254, 0.95)");
      starFill.addColorStop(0.55, "rgba(59, 130, 246, 0.55)");
      starFill.addColorStop(1, "rgba(37, 99, 235, 0.18)");
    } else {
      starFill.addColorStop(0, "rgba(186, 230, 253, 0.42)");
      starFill.addColorStop(0.65, "rgba(43, 116, 255, 0.20)");
      starFill.addColorStop(1, "rgba(30, 64, 175, 0.08)");
    }
    traceGemmaStar();
    ctx.fillStyle = starFill;
    ctx.fill();

    const starStroke = ctx.createLinearGradient(cx - a, cy - a, cx + a, cy + a);
    starStroke.addColorStop(0, "#ffffff");
    starStroke.addColorStop(0.48, "#60a5fa");
    starStroke.addColorStop(1, "#2b74ff");
    ctx.strokeStyle = starStroke;
    ctx.lineWidth = 2.6;
    ctx.stroke();

    ctx.restore();
  }

  function draw3DGeodesicCoreMesh(ctx, cx, cy, radius, running, nowMs) {
    const yaw = running ? 0.5 + nowMs * 0.0009 : 0.55;
    const pitch = running ? 0.28 + Math.sin(nowMs * 0.0012) * 0.08 : 0.28;

    const proj = GEODESIC.verts.map((v) => {
      const p = rotate3D(v[0], v[1], v[2], yaw, pitch);
      const persp = 3.6 / (3.6 - p.z * 0.45);
      return {
        x: cx + p.x * radius * 1.18 * persp,
        y: cy + p.y * radius * 0.92 * persp,
        z: p.z,
      };
    });

    ctx.save();
    for (const [u, v] of GEODESIC.edges) {
      const a = proj[u];
      const b = proj[v];
      const zAvg = (a.z + b.z) * 0.5;
      const alpha = running
        ? 0.14 + Math.max(0, zAvg + 0.6) * 0.24
        : 0.09 + Math.max(0, zAvg + 0.6) * 0.16;
      ctx.strokeStyle = "rgba(56, 152, 255, " + alpha.toFixed(3) + ")";
      ctx.lineWidth = zAvg > 0.2 ? 1.15 : 0.8;
      ctx.beginPath();
      ctx.moveTo(a.x, a.y);
      ctx.lineTo(b.x, b.y);
      ctx.stroke();
    }

    for (const p of proj) {
      if (p.z < -0.25) continue;
      const a = running ? 0.58 : 0.36;
      ctx.fillStyle = "rgba(125, 211, 252, " + a.toFixed(2) + ")";
      ctx.beginPath();
      ctx.arc(p.x, p.y, p.z > 0.35 ? 2.1 : 1.4, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();
  }

  function drawCellGemmaEngine(ctx, eng, mx, my, leftCellEdge, rightCellEdge, cellR, nowMs, pal) {
    const bw = eng.bw0;
    const bh = eng.bh0;
    const bx = mx - bw * 0.5;
    const by = my - bh * 0.5;
    const running = isTransmitting();
    const after = appState.stageMode === "after";

    drawFloorShadow(ctx, mx, my + eng.bh * 0.5 + 20, eng.bw * 0.52, 13, 0.11, pal);

    // 1. Left Input Optical Conduit (Single Cell + Perturbation -> CellGemma Encoder)
    const inEnd = eng.inEnd;
    ctx.save();
    const inCol = running ? pal.conduitActiveIn : pal.conduitIdle;
    ctx.fillStyle = inCol;
    ctx.beginPath();
    ctx.arc(leftCellEdge, my, 3.8, 0, Math.PI * 2);
    ctx.fill();

    ctx.strokeStyle = inCol;
    ctx.lineWidth = running ? 3.0 : 2.1;
    ctx.beginPath();
    ctx.moveTo(leftCellEdge, my);
    ctx.lineTo(inEnd, my);
    ctx.stroke();

    ctx.beginPath();
    ctx.moveTo(inEnd, my);
    ctx.lineTo(inEnd - 8.5, my - 5);
    ctx.lineTo(inEnd - 8.5, my + 5);
    ctx.closePath();
    ctx.fill();
    ctx.restore();

    // 2. Dual Bifurcated Output Optical Conduits (+UP Emerald & -DOWN Coral-Rose)
    const upCurve = getOutputBranchCurve(eng, my, rightCellEdge, cellR, true);
    const dnCurve = getOutputBranchCurve(eng, my, rightCellEdge, cellR, false);

    const drawBranch = (c, activeCol) => {
      const col = running || after ? activeCol : pal.conduitIdle;
      ctx.save();
      if (running) {
        ctx.shadowColor = activeCol;
        ctx.shadowBlur = 12;
      }
      ctx.strokeStyle = col;
      ctx.lineWidth = running ? 3.0 : 2.1;
      ctx.beginPath();
      ctx.moveTo(c.p0.x, c.p0.y);
      ctx.bezierCurveTo(c.p1.x, c.p1.y, c.p2.x, c.p2.y, c.p3.x, c.p3.y);
      ctx.stroke();

      const ang = Math.atan2(c.p3.y - c.p2.y, c.p3.x - c.p2.x);
      ctx.fillStyle = col;
      ctx.beginPath();
      ctx.moveTo(c.p3.x, c.p3.y);
      ctx.lineTo(c.p3.x - Math.cos(ang - 0.5) * 9, c.p3.y - Math.sin(ang - 0.5) * 9);
      ctx.lineTo(c.p3.x - Math.cos(ang + 0.5) * 9, c.p3.y - Math.sin(ang + 0.5) * 9);
      ctx.closePath();
      ctx.fill();
      ctx.restore();
    };
    drawBranch(upCurve, "#10b981");
    drawBranch(dnCurve, "#f43f5e");

    // Scale monolith body uniformly around (mx, my) so proportions stay razor-sharp on laptops
    ctx.save();
    ctx.translate(mx, my);
    ctx.scale(eng.scale, eng.scale);
    ctx.translate(-mx, -my);

    // 3. 3D Beveled Obsidian-Sapphire Optical Monolith
    ctx.fillStyle = "#030712";
    ctx.beginPath();
    ctx.roundRect(bx, by + 6, bw, bh, 24);
    ctx.fill();

    // Left Input Coupler Lug
    ctx.fillStyle = "#1e293b";
    ctx.strokeStyle = "#334155";
    ctx.lineWidth = 1.1;
    ctx.beginPath();
    ctx.roundRect(bx - 8, my - 15, 11, 30, 5);
    ctx.fill();
    ctx.stroke();

    ctx.save();
    ctx.shadowColor = running ? "rgba(43, 116, 255, 0.36)" : "rgba(3, 8, 20, 0.24)";
    ctx.shadowBlur = running ? 34 : 20;
    ctx.shadowOffsetY = 8;

    const chGrad = ctx.createLinearGradient(bx, by, bx, by + bh);
    chGrad.addColorStop(0, "#101e38");
    chGrad.addColorStop(0.52, "#071022");
    chGrad.addColorStop(1, "#040915");
    ctx.fillStyle = chGrad;
    ctx.beginPath();
    ctx.roundRect(bx, by, bw, bh, 24);
    ctx.fill();
    ctx.restore();

    const bezelGrad = ctx.createLinearGradient(bx, by, bx, by + bh);
    bezelGrad.addColorStop(0, running ? "#60a5fa" : "rgba(147, 197, 253, 0.46)");
    bezelGrad.addColorStop(0.45, running ? "#3b82f6" : "rgba(96, 165, 250, 0.26)");
    bezelGrad.addColorStop(1, "rgba(30, 58, 138, 0.22)");
    ctx.strokeStyle = bezelGrad;
    ctx.lineWidth = 1.5;
    ctx.beginPath();
    ctx.roundRect(bx + 0.75, by + 0.75, bw - 1.5, bh - 1.5, 23);
    ctx.stroke();

    // Right Output Optical Port Caps (+ Emerald, − Coral-Rose)
    const drawPortCap = (py, activeBg, glyph) => {
      const capX = bx + bw - 6;
      const capW = 24;
      const capH = 24;
      ctx.save();
      ctx.fillStyle = running || after ? activeBg : "#1e293b";
      ctx.strokeStyle = "#060d1c";
      ctx.lineWidth = 1.6;
      ctx.beginPath();
      ctx.roundRect(capX, py - capH * 0.5, capW, capH, 7);
      ctx.fill();
      ctx.stroke();

      ctx.fillStyle = "#ffffff";
      ctx.font = "700 13px 'Google Sans Mono', monospace";
      ctx.textAlign = "center";
      ctx.textBaseline = "middle";
      ctx.fillText(glyph, capX + capW * 0.5 + 0.5, py + 0.5);
      ctx.restore();
    };
    drawPortCap(my - 31, "#059669", "+");
    drawPortCap(my + 31, "#e11d48", "−");

    // 4. `CellGemma` Wordmark at Top of Core
    drawOfficialWordmarkInCore(ctx, mx - 14, by + 25, 18.0);

    // Subtle `E4B` Badge Beside Wordmark
    ctx.save();
    ctx.fillStyle = "rgba(43, 116, 255, 0.20)";
    ctx.strokeStyle = "rgba(96, 165, 250, 0.38)";
    ctx.lineWidth = 1.0;
    ctx.beginPath();
    ctx.roundRect(mx + 56, by + 17, 32, 18, 5);
    ctx.fill();
    ctx.stroke();
    ctx.fillStyle = "#93c5fd";
    ctx.font = "600 9.5px 'Google Sans Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("E4B", mx + 72, by + 26.5);
    ctx.restore();

    // 5. Recessed Optical Chamber:
    //    Left/Center: 3D Geodesic Gene-Network Halo + Gemma-4 Star-Reticle
    //    Right Strip: Slim Vertical `DECODER` Prism (Stage 2 Residual MLP)
    const winX = bx + 16;
    const winY = by + 46;
    const winW = bw - 34;
    const winH = 108;
    const decW = 34;
    const gemmaW = winW - decW - 6;

    ctx.save();
    ctx.fillStyle = "#030814";
    ctx.strokeStyle = "rgba(59, 130, 246, 0.20)";
    ctx.lineWidth = 1.1;
    ctx.beginPath();
    ctx.roundRect(winX, winY, gemmaW, winH, 14);
    ctx.fill();
    ctx.stroke();

    ctx.beginPath();
    ctx.roundRect(winX + 1, winY + 1, gemmaW - 2, winH - 2, 13);
    ctx.clip();

    const starCX = winX + gemmaW * 0.5;
    const starCY = winY + winH * 0.5;
    draw3DGeodesicCoreMesh(ctx, starCX, starCY, 46, running, nowMs);
    drawGemmaStarReticleEmblem(ctx, starCX, starCY, 38, running, after, nowMs);

    // Subtle Token Transfer Arrow Into Stage-2 Decoder While Running
    if (running) {
      const pulseX = starCX + 38 + ((nowMs * 0.08) % 26);
      ctx.fillStyle = "#7dd3fc";
      ctx.beginPath();
      ctx.arc(pulseX, starCY, 2.4, 0, Math.PI * 2);
      ctx.fill();
    }
    ctx.restore();

    // 3 Horizontal Latent-Embedding Micro-Traces Bridging Gemma 4 E4B -> Stage-2 Decoder Prism
    const decX = winX + gemmaW + 6;
    ctx.save();
    ctx.strokeStyle = running
      ? "#60a5fa"
      : after
      ? "rgba(96, 165, 250, 0.58)"
      : "rgba(148, 179, 224, 0.25)";
    ctx.lineWidth = 1.3;
    ctx.beginPath();
    for (const dy of [-20, 0, 20]) {
      ctx.moveTo(winX + gemmaW, starCY + dy);
      ctx.lineTo(decX, starCY + dy);
    }
    ctx.stroke();
    ctx.restore();

    // Slim Vertical Stage-2 Expression Reconstruction Decoder Prism
    ctx.save();
    const decGrad = ctx.createLinearGradient(decX, winY, decX, winY + winH);
    if (running || after) {
      decGrad.addColorStop(0, "rgba(16, 185, 129, 0.28)");
      decGrad.addColorStop(0.5, "rgba(37, 99, 235, 0.22)");
      decGrad.addColorStop(1, "rgba(244, 63, 94, 0.28)");
    } else {
      decGrad.addColorStop(0, "rgba(30, 41, 59, 0.7)");
      decGrad.addColorStop(1, "rgba(15, 23, 42, 0.7)");
    }
    ctx.fillStyle = decGrad;
    ctx.strokeStyle = running ? "rgba(96, 165, 250, 0.55)" : "rgba(148, 179, 224, 0.26)";
    ctx.lineWidth = 1.15;
    ctx.beginPath();
    ctx.roundRect(decX, winY, decW, winH, 11);
    ctx.fill();
    ctx.stroke();

    // Continuous Residual Spectrum Micro-Ticks inside Decoder Top (+UP) & Bottom (-DOWN)
    const tickActive = running || after;
    const drawSpectrumTicks = (baseY, dir, col) => {
      ctx.strokeStyle = col;
      ctx.lineWidth = 1.4;
      ctx.lineCap = "round";
      const widths = [14, 10, 6];
      ctx.beginPath();
      for (let k = 0; k < widths.length; k++) {
        const yk = baseY + dir * (k * 4.5);
        const hw = widths[k] * 0.5;
        ctx.moveTo(decX + decW * 0.5 - hw, yk);
        ctx.lineTo(decX + decW * 0.5 + hw, yk);
      }
      ctx.stroke();
    };
    drawSpectrumTicks(
      winY + 11,
      1,
      tickActive ? "rgba(52, 211, 153, 0.78)" : "rgba(148, 163, 184, 0.28)"
    );
    drawSpectrumTicks(
      winY + winH - 11,
      -1,
      tickActive ? "rgba(251, 113, 133, 0.78)" : "rgba(148, 163, 184, 0.28)"
    );

    // Vertical `DECODER` Typography
    ctx.translate(decX + decW * 0.5, winY + winH * 0.5);
    ctx.rotate(-Math.PI * 0.5);
    ctx.fillStyle = running || after ? "#f1f5f9" : "#94a3b8";
    ctx.font = "600 9.5px 'Google Sans Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("LOGITS", 0, 0.5);
    ctx.restore();

    // 6. Precision Status Footer Inside Core
    let statusStr = "Ready to replay";
    let dotCol = "#64748b";
    if (running) {
      const sec = ((performance.now() - appState.runStartedAtMs) / 1000).toFixed(1);
      if (appState.liveGeneCount > 0) {
        statusStr = "Streaming " + appState.liveGeneCount + " Genes · " + sec + "s";
      } else if (appState.runPhase === "loading_model") {
        statusStr = "Loading E4B · " + sec + "s";
      } else {
        statusStr = "Encoding Cell · " + sec + "s";
      }
      dotCol = "#38bdf8";
    } else if (after) {
      statusStr = "Saved prediction";
      dotCol = "#10b981";
    }

    ctx.save();
    ctx.font = "600 10.5px 'Google Sans Mono', monospace";
    const tw = ctx.measureText(statusStr).width;
    const stX = mx - (tw + 14) * 0.5;
    const stY = by + bh - 19;

    ctx.fillStyle = dotCol;
    ctx.beginPath();
    ctx.arc(stX + 4, stY, 3.6, 0, Math.PI * 2);
    ctx.fill();

    ctx.fillStyle = "#cbd5e1";
    ctx.textAlign = "left";
    ctx.textBaseline = "middle";
    ctx.fillText(statusStr, stX + 13, stY + 0.5);
    ctx.restore();

    // Restore outer unscaled canvas transform
    ctx.restore();
  }

  // =========================================================================
  // 5. Magnified Radial Sunburst Equalizer + Uniform Compartment Pins
  // =========================================================================
