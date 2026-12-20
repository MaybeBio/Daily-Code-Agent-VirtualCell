/* ── Interactive Step-by-Step Walkthroughs (learn-bio-ml) ────────────────────
   60fps Retina HTML5 Canvas animations paired with clickable right-hand step
   tiles, Prev/Next navigation, Play/Pause auto-advance. Zero dependencies.
   ─────────────────────────────────────────────────────────────────────────── */
(function () {
  "use strict";

  const C = {
    bg: "#ffffff",
    stage: "#f4f7f2",
    rule: "#cfd8ce",
    ink: "#182b2a",
    soft: "#495f59",
    faint: "#788d86",
    teal: "#195c4f",
    tealDk: "#124238",
    tealLt: "#4ea894",
    tealBg: "#e3f2ed",
    lime: "#6b8f2b",
    limeBg: "#eef6dc",
    amber: "#b86b14",
    amberLt: "#e5a044",
    amberBg: "#fef4e6",
    blue: "#22559c",
    blueBg: "#edf3fc",
    rose: "#b8293d",
    roseBg: "#fcecef",
    purple: "#6938a8",
    purpleBg: "#f4effc",
  };

  const clamp = (v, lo = 0, hi = 1) => Math.max(lo, Math.min(hi, v));
  const ease = (t) => { t = clamp(t); return t * t * (3 - 2 * t); };
  const lerp = (a, b, t) => a + (b - a) * t;

  function roundRect(ctx, x, y, w, h, r, fill, stroke, lw = 1.4) {
    ctx.beginPath();
    ctx.roundRect(x, y, w, h, r);
    if (fill) { ctx.fillStyle = fill; ctx.fill(); }
    if (stroke) { ctx.strokeStyle = stroke; ctx.lineWidth = lw; ctx.stroke(); }
  }

  function arrow(ctx, x1, y1, x2, y2, color, lw = 2.2, head = 7.5) {
    const ang = Math.atan2(y2 - y1, x2 - x1);
    ctx.save();
    ctx.strokeStyle = color;
    ctx.fillStyle = color;
    ctx.lineWidth = lw;
    ctx.lineCap = "round";
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2, y2);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(x2, y2);
    ctx.lineTo(x2 - head * Math.cos(ang - 0.45), y2 - head * Math.sin(ang - 0.45));
    ctx.lineTo(x2 - head * Math.cos(ang + 0.45), y2 - head * Math.sin(ang + 0.45));
    ctx.closePath();
    ctx.fill();
    ctx.restore();
  }

  function badge(ctx, cx, y, text, bg, stroke, color) {
    ctx.save();
    let sz = 11;
    ctx.font = `600 ${sz}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
    while (ctx.measureText(text).width > 410 && sz > 8.8) {
      sz -= 0.4;
      ctx.font = `600 ${sz}px -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif`;
    }
    const w = Math.min(432, Math.max(ctx.measureText(text).width + 22, 226));
    roundRect(ctx, cx - w / 2, y - 13, w, 25, 7, bg, stroke, 1.3);
    ctx.fillStyle = color;
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText(text, cx, y, w - 14);
    ctx.restore();
  }

  function label(ctx, x, y, text, opts = {}) {
    ctx.save();
    const weight = opts.weight || "600";
    const size = opts.size || 11;
    const fam = opts.mono
      ? "'IBM Plex Mono', ui-monospace, SFMono-Regular, Menlo, monospace"
      : "'DM Sans', -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif";
    ctx.font = `${weight} ${size}px ${fam}`;
    ctx.fillStyle = opts.color || C.ink;
    ctx.textAlign = opts.align || "center";
    ctx.textBaseline = opts.base || "middle";
    ctx.fillText(text, x, y);
    ctx.restore();
  }

  function dashedLine(ctx, x1, y1, x2, y2, color, lw = 1.5, dash = [4, 3]) {
    ctx.save();
    ctx.strokeStyle = color;
    ctx.lineWidth = lw;
    ctx.setLineDash(dash);
    ctx.beginPath();
    ctx.moveTo(x1, y1);
    ctx.lineTo(x2, y2);
    ctx.stroke();
    ctx.restore();
  }

  /* ═══════════════════════════════════════════════════════════════════════════
     4 INTERACTIVE BIO-ML WALKTHROUGHS
     ═══════════════════════════════════════════════════════════════════════════ */

  const SCENES = {};

  /* ── 1. Unit 06: RoPE Attention & Zero-Shot Variant Scoring ────────────── */
  SCENES["ml-rope-attention"] = {
    title: "Rotary Positional Embeddings (RoPE) & Zero-Shot ΔLLR",
    subtitle: "Click each tile to watch relative rotations preserve spacing and score variants",
    steps: [
      { title: "1. Raw Q & K lose order", desc: "Dot-product attention is a bag of residues without positional geometry" },
      { title: "2. RoPE rotates by mθ & nθ", desc: "Pairwise 2D rotations stamp sequence index directly into Qₘ and Kₙ" },
      { title: "3. Shift invariance (m−n)θ", desc: "Shifting both residues by +k keeps their inner product angle identical" },
      { title: "4. Co-evolutionary contact", desc: "Attention peaks link coevolving residues distant in 1D but close in 3D" },
      { title: "5. Masked ΔLLR variant score", desc: "Mask site i → compare log P(mut) − log P(WT) without clinical labels" },
    ],
    draw(ctx, W, H, s, t) {
      const p2 = ease(clamp(s, 0, 1));
      const p3 = ease(clamp(s - 1, 0, 1));
      const p4 = ease(clamp(s - 2, 0, 1));
      const p5 = ease(clamp(s - 3, 0, 1));
      const cur = Math.round(s);

      roundRect(ctx, 0, 0, W, H, 10, C.stage, C.rule, 1.2);
      label(ctx, 14, 18, "Protein LM: SequenceTransformer (Builder 2)", { size: 10, color: C.soft, align: "left" });

      // Top residue sequence strip
      const seq = ["M", "K", "A", "V", "L", "C", "G", "D", "R", "C", "Y", "F"];
      const sx0 = 38, sw = 32, sy = 44;
      const shiftDemo = p3 * (1 - p4) * Math.round(1.5 + 1.5 * Math.sin(t * 1.4));
      const iM = 5, iN = 9;
      for (let i = 0; i < seq.length; i++) {
        const x = sx0 + i * sw;
        const isM = i === iM, isN = i === iN;
        const isMask = p5 > 0.4 && isM;
        const bg = isMask ? C.roseBg : isM ? C.tealBg : isN ? C.amberBg : C.bg;
        const st = isMask ? C.rose : isM ? C.teal : isN ? C.amber : C.rule;
        roundRect(ctx, x - 13, sy - 13, 26, 26, 6, bg, st, isM || isN ? 2 : 1.1);
        label(ctx, x, sy, isMask ? "[M]" : seq[i], {
          size: isMask ? 9.5 : 11.5, mono: true, weight: "700",
          color: isMask ? C.rose : isM ? C.tealDk : isN ? C.amber : C.ink,
        });
        const idxDisp = i + 1 + (p3 > 0.3 && p4 < 0.5 ? Math.round(shiftDemo) : 0);
        label(ctx, x, sy + 20, String(idxDisp), { size: 8.5, mono: true, color: C.faint });
      }
      label(ctx, sx0 + iM * sw, sy - 21, p5 > 0.4 ? "masked site i" : "pos m (Qₘ)", { size: 8.5, color: p5 > 0.4 ? C.rose : C.teal });
      label(ctx, sx0 + iN * sw, sy - 21, "pos n (Kₙ)", { size: 8.5, color: C.amber });

      // Attention arc in step 4
      if (p4 > 0.05 && p5 < 0.7) {
        const a4 = p4 * (1 - p5);
        ctx.save();
        ctx.globalAlpha = a4;
        const x1 = sx0 + iM * sw, x2 = sx0 + iN * sw;
        ctx.strokeStyle = C.purple;
        ctx.lineWidth = 3;
        ctx.beginPath();
        ctx.moveTo(x1, sy + 14);
        ctx.bezierCurveTo(x1, sy + 56, x2, sy + 56, x2, sy + 14);
        ctx.stroke();
        label(ctx, (x1 + x2) / 2, sy + 50, "C6 ↔ C10 disulfide contact (α = 0.84)", { size: 9.5, color: C.purple });
        ctx.restore();
      }

      // Main panel: Steps 1-3 polar plane | Step 4 contact heatmap | Step 5 ΔLLR bars
      if (p4 < 0.55) {
        const aPol = 1 - clamp((p4 - 0.1) * 2.2, 0, 1);
        ctx.save();
        ctx.globalAlpha = aPol;
        const cx = 152, cy = 200, R = 74;
        ctx.fillStyle = C.bg;
        ctx.strokeStyle = C.rule;
        ctx.lineWidth = 1.3;
        ctx.beginPath(); ctx.arc(cx, cy, R, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        dashedLine(ctx, cx - R - 8, cy, cx + R + 8, cy, "#dce4dc", 1);
        dashedLine(ctx, cx, cy - R - 8, cx, cy + R + 8, "#dce4dc", 1);

        const baseRot = p3 * (0.55 * Math.sin(t * 1.4));
        const angQ = -0.35 - p2 * 0.65 - baseRot;
        const angK = -0.35 - p2 * 1.85 - baseRot;
        const len = R - 12;

        // Angle arc between Q and K
        if (p2 > 0.15) {
          ctx.fillStyle = "rgba(25,92,79,0.12)";
          ctx.beginPath();
          ctx.moveTo(cx, cy);
          ctx.arc(cx, cy, 34, angK, angQ);
          ctx.closePath();
          ctx.fill();
          const midA = (angQ + angK) / 2;
          label(ctx, cx + 48 * Math.cos(midA), cy + 48 * Math.sin(midA), "(m−n)θ", { size: 9.5, mono: true, color: C.tealDk });
        }

        arrow(ctx, cx, cy, cx + len * Math.cos(angQ), cy + len * Math.sin(angQ), C.teal, 2.8, 8);
        arrow(ctx, cx, cy, cx + len * Math.cos(angK), cy + len * Math.sin(angK), C.amber, 2.8, 8);
        label(ctx, cx + (len + 16) * Math.cos(angQ), cy + (len + 16) * Math.sin(angQ), "Rₘq", { size: 10, mono: true, color: C.tealDk });
        label(ctx, cx + (len + 16) * Math.cos(angK), cy + (len + 16) * Math.sin(angK), "Rₙk", { size: 10, mono: true, color: C.amber });

        // Right-side live dot-product card
        roundRect(ctx, 254, 128, 174, 144, 9, C.bg, C.rule, 1.3);
        label(ctx, 341, 148, "Inner Product Score", { size: 10.5, color: C.soft });
        const dotVal = Math.cos(angQ - angK);
        label(ctx, 341, 174, p2 < 0.2 ? "q · k  (no pos)" : "(Rₘq)ᵀ(Rₙk)", { size: 12, mono: true, color: C.tealDk });
        label(ctx, 341, 198, p2 < 0.2 ? "Order-blind!" : `= qᵀ R₍ₙ₋ₘ₎ k`, { size: 11.5, mono: true, color: p2 < 0.2 ? C.rose : C.ink });
        roundRect(ctx, 272, 218, 138, 38, 7, p3 > 0.3 ? C.limeBg : C.tealBg, p3 > 0.3 ? C.lime : C.teal, 1.2);
        label(ctx, 341, 232, `cos Δθ = ${dotVal.toFixed(3)}`, { size: 11.5, mono: true, color: C.tealDk });
        label(ctx, 341, 247, p3 > 0.3 ? "CONSTANT under +k shift!" : "Depends only on (m − n)", { size: 8.8, color: C.soft });
        ctx.restore();
      } else if (p5 < 0.45) {
        // Step 4: Attention Matrix -> 3D fold contact
        const aM = clamp((p4 - 0.3) * 2.2, 0, 1) * (1 - clamp(p5 * 2.5, 0, 1));
        ctx.save();
        ctx.globalAlpha = aM;
        const gx = 52, gy = 122, cell = 15, N = 10;
        roundRect(ctx, gx - 8, gy - 8, N * cell + 16, N * cell + 16, 8, C.bg, C.rule, 1.2);
        for (let r = 0; r < N; r++) {
          for (let c = 0; c < N; c++) {
            let v = Math.abs(r - c) <= 1 ? 0.45 : 0.08;
            if ((r === 4 && c === 8) || (r === 8 && c === 4)) v = 0.92;
            if ((r === 2 && c === 7) || (r === 7 && c === 2)) v = 0.65;
            ctx.fillStyle = v > 0.8 ? C.purple : v > 0.5 ? C.tealLt : v > 0.3 ? "#cde5de" : "#f2f6f2";
            ctx.fillRect(gx + c * cell, gy + r * cell, cell - 1.5, cell - 1.5);
          }
        }
        label(ctx, gx + (N * cell) / 2, gy + N * cell + 20, "Self-Attention Map (Head 4)", { size: 10, color: C.soft });

        // 3D folded hairpin on right showing C6-C10 touching
        roundRect(ctx, 232, 118, 194, 160, 8, C.bg, C.rule, 1.2);
        ctx.strokeStyle = C.teal; ctx.lineWidth = 4.5; ctx.lineCap = "round";
        ctx.beginPath();
        ctx.moveTo(262, 248);
        ctx.bezierCurveTo(268, 145, 396, 145, 392, 248);
        ctx.stroke();
        const cx1 = 294, cy1 = 196, cx2 = 362, cy2 = 196;
        dashedLine(ctx, cx1, cy1, cx2, cy2, C.purple, 2.4, [4, 3]);
        ctx.fillStyle = C.tealBg; ctx.strokeStyle = C.teal; ctx.lineWidth = 2;
        ctx.beginPath(); ctx.arc(cx1, cy1, 12, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        ctx.fillStyle = C.amberBg; ctx.strokeStyle = C.amber;
        ctx.beginPath(); ctx.arc(cx2, cy2, 12, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
        label(ctx, cx1, cy1, "C6", { size: 9, mono: true, color: C.tealDk });
        label(ctx, cx2, cy2, "C10", { size: 9, mono: true, color: C.amber });
        label(ctx, 329, 178, "S–S contact", { size: 9.5, color: C.purple });
        label(ctx, 329, 260, "3D spatial proximity", { size: 10, color: C.soft });
        ctx.restore();
      } else {
        // Step 5: Masked LLR bar chart
        const a5 = clamp((p5 - 0.35) * 2.2, 0, 1);
        ctx.save();
        ctx.globalAlpha = a5;
        roundRect(ctx, 32, 102, 386, 194, 9, C.bg, C.rule, 1.3);
        label(ctx, 225, 122, "Zero-Shot Masked Log-Likelihood Ratio at Site 6 (WT = Cys)", { size: 10.5, color: C.ink });
        const bars = [
          { aa: "Cys (WT)", p: 0.78, llr: "0.00", col: C.teal, tag: "reference" },
          { aa: "Ser (mild)", p: 0.14, llr: "−1.72", col: C.amber, tag: "tolerant" },
          { aa: "Arg (path.)", p: 0.004, llr: "−5.27", col: C.rose, tag: "disrupts S–S!" },
          { aa: "Pro (path.)", p: 0.001, llr: "−6.65", col: C.rose, tag: "helix break!" },
        ];
        bars.forEach((b, idx) => {
          const y = 148 + idx * 34;
          label(ctx, 118, y + 8, b.aa, { size: 10, align: "right", color: C.ink });
          const bw = Math.max(8, Math.round(b.p * 185 * a5));
          roundRect(ctx, 128, y - 2, bw, 20, 4, b.col, null);
          label(ctx, 128 + bw + 8, y + 8, `ΔLLR = ${b.llr}  (${b.tag})`, { size: 9.5, mono: true, align: "left", color: b.col });
        });
        ctx.restore();
      }

      const msgs = [
        "Without positional encoding, shuffling sequence tokens gives identical scores",
        "RoPE rotates 2D subspace pairs by angle mθ (query) and nθ (key)",
        "Shifting both indices by +k rotates both vectors equally — angle (m−n)θ is invariant",
        "Evolutionarily coupled pairs (C6–C10) light up off-diagonal attention weights",
        "Masking WT Cys predicts ΔLLR = log P(mut) − log P(WT): zero-shot pathogenicity!",
      ];
      badge(ctx, W / 2, H - 22, msgs[cur], C.bg, cur === 4 ? C.rose : C.teal, cur === 4 ? C.rose : C.tealDk);
    },
  };

  /* ── 2. Unit 09: Conditional Flow Matching for Protein Backbones ────────── */
  const FM_TARGET = [
    [102, 232], [116, 198], [134, 168], [156, 152], [174, 176], [190, 210],
    [212, 224], [234, 194], [252, 158], [274, 134], [296, 154], [312, 190],
    [332, 216], [354, 192], [372, 158],
  ];
  const FM_NOISE = [
    [68, 120], [344, 256], [196, 86], [84, 268], [378, 108], [260, 272],
    [138, 252], [320, 94], [92, 184], [386, 228], [216, 114], [154, 104],
    [298, 250], [72, 228], [346, 146],
  ];

  SCENES["ml-flow-matching"] = {
    title: "Conditional Flow Matching: Noise → Protein Backbone",
    subtitle: "Click any time step t to integrate straight-line ODE trajectories xₜ = (1−t)x₀ + t·x₁",
    steps: [
      { title: "1. t = 0.00 · Prior noise x₀", desc: "Isotropic 3D Gaussian cloud — zero secondary structure or chain order" },
      { title: "2. t = 0.25 · Velocity field v_θ", desc: "Network predicts constant straight-line displacement vector x₁ − x₀" },
      { title: "3. t = 0.50 · Midpoint transport", desc: "Residues travel straight paths (no zig-zagging diffusion SDE noise)" },
      { title: "4. t = 0.85 · Backbone coalesces", desc: "Local Cα–Cα spacings approach 3.8 Å; clash rate collapses toward zero" },
      { title: "5. t = 1.00 · Valid 3D fold x₁", desc: "Physical audit passes: Cα–Cα ≈ 3.8 Å, zero steric clashes, valid geometry" },
    ],
    draw(ctx, W, H, s, t) {
      const tVals = [0.0, 0.25, 0.5, 0.85, 1.0];
      const idxLo = Math.floor(clamp(s, 0, 3.999));
      const frac = clamp(s - idxLo, 0, 1);
      const tau = lerp(tVals[idxLo], tVals[Math.min(4, idxLo + 1)], ease(frac));
      const cur = Math.round(s);

      roundRect(ctx, 0, 0, W, H, 10, C.stage, C.rule, 1.2);
      label(ctx, 14, 18, "ODE: dx/dt = v_θ(xₜ, t)   ·   Target: uₜ = x₁ − x₀", { size: 10, mono: true, color: C.soft, align: "left" });

      // Live t-meter pill top right
      roundRect(ctx, W - 110, 8, 98, 22, 6, C.tealBg, C.teal, 1.2);
      label(ctx, W - 61, 19, `t = ${tau.toFixed(2)}`, { size: 11, mono: true, weight: "700", color: C.tealDk });

      // Faint ghost of target fold at t > 0.1
      if (tau > 0.08 && tau < 0.98) {
        ctx.save();
        ctx.strokeStyle = "rgba(25,92,79,0.16)";
        ctx.lineWidth = 3;
        ctx.setLineDash([4, 4]);
        ctx.beginPath();
        FM_TARGET.forEach(([x, y], i) => i === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y));
        ctx.stroke();
        ctx.restore();
      }

      // Compute current particle positions with tiny thermal breathing at low t
      const jitter = (1 - tau) * 2.5;
      const pts = FM_TARGET.map((tgt, i) => {
        const n0 = FM_NOISE[i];
        return [
          lerp(n0[0], tgt[0], tau) + jitter * Math.sin(t * 2.1 + i),
          lerp(n0[1], tgt[1], tau) + jitter * Math.cos(t * 1.9 + i * 1.3),
        ];
      });

      // Straight-line trajectory rays & velocity vectors when 0.05 < tau < 0.95
      if (tau > 0.05 && tau < 0.96) {
        const vecAlpha = clamp(Math.sin(tau * Math.PI) * 1.3, 0, 0.9);
        ctx.save();
        ctx.globalAlpha = vecAlpha;
        for (let i = 0; i < pts.length; i++) {
          const [px, py] = pts[i];
          const [tx, ty] = FM_TARGET[i];
          dashedLine(ctx, FM_NOISE[i][0], FM_NOISE[i][1], tx, ty, "rgba(184,107,20,0.22)", 1, [3, 3]);
          const dx = tx - px, dy = ty - py;
          const d = Math.hypot(dx, dy);
          if (d > 6) {
            const step = Math.min(d, 26);
            arrow(ctx, px, py, px + (dx / d) * step, py + (dy / d) * step, C.amber, 1.8, 5.5);
          }
        }
        ctx.restore();
      }

      // Backbone spline grows opaque as tau approaches 1
      if (tau > 0.35) {
        ctx.save();
        ctx.globalAlpha = ease((tau - 0.35) / 0.5);
        ctx.strokeStyle = C.teal;
        ctx.lineWidth = 5;
        ctx.lineCap = "round";
        ctx.lineJoin = "round";
        ctx.beginPath();
        pts.forEach(([x, y], i) => i === 0 ? ctx.moveTo(x, y) : ctx.lineTo(x, y));
        ctx.stroke();
        ctx.restore();
      }

      // Draw Cα residue spheres
      pts.forEach(([x, y], i) => {
        const fracChain = i / (pts.length - 1);
        const col = fracChain < 0.35 ? C.teal : fracChain < 0.7 ? C.blue : C.amber;
        ctx.fillStyle = tau > 0.75 ? col : "#ffffff";
        ctx.strokeStyle = col;
        ctx.lineWidth = 2.2;
        ctx.beginPath();
        ctx.arc(x, y, tau > 0.8 ? 7.5 : 6.2, 0, Math.PI * 2);
        ctx.fill();
        ctx.stroke();
        if (tau > 0.88 && (i === 0 || i === pts.length - 1)) {
          label(ctx, x, y - 16, i === 0 ? "N-term" : "C-term", { size: 9, mono: true, color: col });
        }
      });

      // Live Physical Audit readout strip
      const bondErr = lerp(6.8, 0.04, ease(tau));
      const caDist = 3.8 + bondErr * (tau < 0.99 ? 1 : 0);
      const clashes = Math.round(lerp(9, 0, ease(clamp(tau * 1.15, 0, 1))));
      const ok = tau > 0.92;
      roundRect(ctx, 20, 280, W - 40, 32, 7, C.bg, ok ? C.teal : C.rule, 1.3);
      label(ctx, 98, 296, `Mean Cα–Cα: ${caDist.toFixed(2)} Å`, { size: 10, mono: true, color: ok ? C.tealDk : C.amber });
      label(ctx, 232, 296, `Clashes: ${clashes}`, { size: 10, mono: true, color: clashes === 0 ? C.tealDk : C.rose });
      label(ctx, 354, 296, ok ? "PASS · Valid fold" : "Integrating ODE…", { size: 10, mono: true, color: ok ? C.lime : C.soft });

      const msgs = [
        "Start at t = 0: isotropic Gaussian noise x₀ ~ N(0, I) with invalid distances",
        "Flow matching learns straight conditional velocity v_θ(xₜ, t) ≈ x₁ − x₀",
        "Straight ODE paths need ~10× fewer steps than curved stochastic diffusion",
        "By t = 0.85 local backbone topology locks in and steric clashes vanish",
        "t = 1.0: always verify generated coordinates with Cα–Cα & clash geometry checks!",
      ];
      badge(ctx, W / 2, H - 18, msgs[cur], C.bg, ok ? C.teal : C.amber, ok ? C.tealDk : C.amber);
    },
  };

  /* ── 3. Unit 13: E(3)-Equivariant Graph Neural Network (EGNN) ─────────── */
  const EGNN_NODES = [
    [-64, -36, -18, "Cα1"], [-22, -52, 22, "Cα2"], [26, -34, -10, "Cα3"],
    [66, 8, 24, "Cα4"], [20, 48, -20, "Cα5"], [-42, 34, 16, "Cα6"],
  ];
  const EGNN_EDGES = [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0], [1, 4], [2, 5]];

  SCENES["ml-egnn-rotation"] = {
    title: "E(3)-Equivariant Message Passing on 3D Protein Graphs",
    subtitle: "Click tiles to rotate the 3D protein and verify invariant distances & equivariant vectors",
    steps: [
      { title: "1. 3D Cα residue graph", desc: "Each node carries scalar features hᵢ and 3D coordinates xᵢ ∈ ℝ³" },
      { title: "2. Apply 3D rotation R", desc: "Rotating a protein in space does not change its biology or fold" },
      { title: "3. Invariant edge scalars", desc: "Messages use squared distance ‖xᵢ − xⱼ‖² — strictly unchanged by R" },
      { title: "4. Equivariant 3D update", desc: "Coordinate updates scale (xᵢ − xⱼ) → vectors co-rotate identically with R" },
      { title: "5. Fold-family split audit", desc: "Equivariance fixes geometry, NOT homology leakage — split by fold family!" },
    ],
    draw(ctx, W, H, s, t) {
      const p2 = ease(clamp(s, 0, 1));
      const p3 = ease(clamp(s - 1, 0, 1));
      const p4 = ease(clamp(s - 2, 0, 1));
      const p5 = ease(clamp(s - 3, 0, 1));
      const cur = Math.round(s);

      roundRect(ctx, 0, 0, W, H, 10, C.stage, C.rule, 1.2);
      label(ctx, 14, 18, "EGNNLayer (Builder 5):  f(R·x + t) = R·f(x) + t", { size: 10, mono: true, color: C.soft, align: "left" });

      if (p5 < 0.55) {
        const aG = 1 - clamp((p5 - 0.1) * 2.2, 0, 1);
        ctx.save();
        ctx.globalAlpha = aG;
        const cx = 158, cy = 166;
        const angY = p2 * (t * 0.75 + 0.6);
        const angX = p2 * 0.32 * Math.sin(t * 0.55);

        const rot = ([x, y, z]) => {
          const x1 = x * Math.cos(angY) - z * Math.sin(angY);
          const z1 = x * Math.sin(angY) + z * Math.cos(angY);
          const y2 = y * Math.cos(angX) - z1 * Math.sin(angX);
          const z2 = y * Math.sin(angX) + z1 * Math.cos(angX);
          const scale = 280 / (280 - z2);
          return [cx + x1 * scale, cy + y2 * scale, z2, x1, y2];
        };

        const proj = EGNN_NODES.map(rot);

        // Draw edges
        EGNN_EDGES.forEach(([a, b], idx) => {
          const pa = proj[a], pb = proj[b];
          const isHi = p3 > 0.25 && idx === 6;
          ctx.strokeStyle = isHi ? C.amber : "#9fb5ad";
          ctx.lineWidth = isHi ? 3.2 : 1.8;
          ctx.beginPath(); ctx.moveTo(pa[0], pa[1]); ctx.lineTo(pb[0], pb[1]); ctx.stroke();
          if (isHi) {
            const mx = (pa[0] + pb[0]) / 2, my = (pa[1] + pb[1]) / 2;
            roundRect(ctx, mx - 34, my - 10, 68, 20, 5, C.amberBg, C.amber, 1.2);
            label(ctx, mx, my, "d = 5.42 Å", { size: 9, mono: true, color: C.amber });
          }
        });

        // Draw equivariant update vectors along (x_i - x_j)
        if (p4 > 0.1) {
          const pa = proj[1], pb = proj[4];
          const dx = pa[0] - pb[0], dy = pa[1] - pb[1];
          const len = Math.hypot(dx, dy) || 1;
          const ux = (dx / len) * 34 * p4, uy = (dy / len) * 34 * p4;
          arrow(ctx, pa[0], pa[1], pa[0] + ux, pa[1] + uy, C.rose, 2.8, 7.5);
          arrow(ctx, pb[0], pb[1], pb[0] - ux, pb[1] - uy, C.rose, 2.8, 7.5);
          label(ctx, pa[0] + ux + 14, pa[1] + uy - 8, "Δxᵢ", { size: 10, mono: true, color: C.rose });
        }

        // Depth-sorted nodes
        const order = proj.map((p, i) => ({ p, i })).sort((a, b) => a.p[2] - b.p[2]);
        for (const { p, i } of order) {
          const r = lerp(9, 13, (p[2] + 60) / 120);
          ctx.fillStyle = (i === 1 || i === 4) && p3 > 0.2 ? C.tealBg : C.bg;
          ctx.strokeStyle = (i === 1 || i === 4) && p3 > 0.2 ? C.teal : C.tealDk;
          ctx.lineWidth = 2.2;
          ctx.beginPath(); ctx.arc(p[0], p[1], r, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
          label(ctx, p[0], p[1], EGNN_NODES[i][3], { size: 8.5, mono: true, color: C.ink });
        }

        // Right-hand telemetry box
        roundRect(ctx, 272, 60, 162, 212, 9, C.bg, C.rule, 1.3);
        label(ctx, 353, 80, "Live Symmetry Audit", { size: 10.5, color: C.ink });
        const deg = Math.round(((angY * 180) / Math.PI) % 360);
        label(ctx, 353, 106, `Rotation θ = ${deg}°`, { size: 11, mono: true, color: C.tealDk });

        roundRect(ctx, 284, 122, 138, 48, 7, p3 > 0.25 ? C.amberBg : C.stage, p3 > 0.25 ? C.amber : C.rule, 1.2);
        label(ctx, 353, 138, "Edge ‖x₂ − x₅‖", { size: 9.5, mono: true, color: C.soft });
        label(ctx, 353, 156, "5.4200 Å (Δ = 0.000)", { size: 9.8, mono: true, color: C.amber });

        roundRect(ctx, 284, 182, 138, 52, 7, p4 > 0.25 ? C.roseBg : C.stage, p4 > 0.25 ? C.rose : C.rule, 1.2);
        label(ctx, 353, 198, "Update x′ = x + Σ φ(m)·Δ", { size: 8.8, mono: true, color: C.soft });
        label(ctx, 353, 217, p4 > 0.25 ? "Rotates exactly by R!" : "Waiting for step 4…", { size: 9.5, color: p4 > 0.25 ? C.rose : C.faint });

        label(ctx, 353, 255, "Zero coordinate leakage", { size: 9, color: C.teal });
        ctx.restore();
      } else {
        // Step 5: Chain ID vs Fold Family split comparison
        const a5 = clamp((p5 - 0.35) * 2.2, 0, 1);
        ctx.save();
        ctx.globalAlpha = a5;
        roundRect(ctx, 22, 54, 196, 224, 9, C.roseBg, C.rose, 1.4);
        label(ctx, 120, 76, "BAD: Random Chain Split", { size: 10.5, color: C.rose });
        label(ctx, 120, 96, "Train & test share same fold", { size: 9, color: C.soft });
        for (let i = 0; i < 4; i++) {
          const y = 118 + i * 32;
          roundRect(ctx, 38, y, 74, 22, 5, C.bg, C.teal, 1.1);
          label(ctx, 75, y + 11, `Fold A #${i + 1}`, { size: 8.8, mono: true, color: C.tealDk });
          roundRect(ctx, 126, y, 74, 22, 5, C.bg, C.rose, 1.1);
          label(ctx, 163, y + 11, `Fold A #${i + 5}`, { size: 8.8, mono: true, color: C.rose });
        }
        label(ctx, 120, 260, "Fake AUROC: 0.97 (memorised!)", { size: 9.5, weight: "700", color: C.rose });

        roundRect(ctx, 232, 54, 196, 224, 9, C.tealBg, C.teal, 1.4);
        label(ctx, 330, 76, "GOOD: Fold-Family Split", { size: 10.5, color: C.tealDk });
        label(ctx, 330, 96, "Unseen CATH/SCOP folds in test", { size: 9, color: C.soft });
        for (let i = 0; i < 4; i++) {
          const y = 118 + i * 32;
          roundRect(ctx, 248, y, 74, 22, 5, C.bg, C.teal, 1.1);
          label(ctx, 285, y + 11, `Fold A/B`, { size: 8.8, mono: true, color: C.tealDk });
          roundRect(ctx, 336, y, 74, 22, 5, C.bg, C.blue, 1.1);
          label(ctx, 373, y + 11, `Fold X/Y`, { size: 8.8, mono: true, color: C.blue });
        }
        label(ctx, 330, 260, "Honest generalization test!", { size: 9.5, weight: "700", color: C.tealDk });
        ctx.restore();
      }

      const msgs = [
        "3D protein graph: residue features hᵢ live on nodes, coordinates xᵢ in ℝ³",
        "Rotate the fold smoothly — naive MLPs on raw (x,y,z) break immediately",
        "Squared distances ‖xᵢ − xⱼ‖² stay 100% invariant under any 3D rotation R",
        "Radial vectors (xᵢ − xⱼ) scaled by invariant weights rotate equivariantly with R",
        "Geometry is only half the battle: hold out whole fold families to audit leakage!",
      ];
      badge(ctx, W / 2, H - 22, msgs[cur], C.bg, cur === 4 ? C.teal : C.amber, cur === 4 ? C.tealDk : C.amber);
    },
  };

  /* ── 4. Unit 15: Closed-Loop Active Learning (Greedy vs. UCB) ─────────── */
  SCENES["ml-active-learning"] = {
    title: "Lab-in-the-Loop Active Learning: Greedy vs. UCB",
    subtitle: "Click through wet-lab assay rounds to see why uncertainty-guided exploration wins",
    steps: [
      { title: "1. Round 0 · Sparse assays", desc: "Only 3 variants measured; GP uncertainty band σ(x) is huge on the right" },
      { title: "2. Greedy trap (β = 0)", desc: "Pure exploitation re-samples near the known local peak — misses the optimum" },
      { title: "3. UCB picks μ + βσ", desc: "High uncertainty on the right drives UCB to select the untested candidate" },
      { title: "4. Wet-lab assay updates GP", desc: "Assaying the candidate uncovers the hidden global peak & collapses σ(x)" },
      { title: "5. Round 3 · Global optimum", desc: "Uncertainty-aware batch finds 1.8× higher enzyme activity in fewer assays" },
    ],
    draw(ctx, W, H, s, t) {
      const p2 = ease(clamp(s, 0, 1));
      const p3 = ease(clamp(s - 1, 0, 1));
      const p4 = ease(clamp(s - 2, 0, 1));
      const p5 = ease(clamp(s - 3, 0, 1));
      const cur = Math.round(s);

      roundRect(ctx, 0, 0, W, H, 10, C.stage, C.rule, 1.2);
      label(ctx, 14, 18, "Enzyme Fitness Landscape · Gaussian Process Surrogate", { size: 10, color: C.soft, align: "left" });

      const x0 = 46, y0 = 264, pw = 374, ph = 200;
      const toX = (u) => x0 + u * pw;
      const toY = (v) => y0 - v * ph;

      // Plot frame
      roundRect(ctx, x0, y0 - ph, pw, ph, 6, C.bg, C.rule, 1.2);
      label(ctx, x0 + pw / 2, y0 + 18, "Protein Variant Space (embedding coordinate x)", { size: 9.5, color: C.soft });
      ctx.save();
      ctx.translate(18, y0 - ph / 2);
      ctx.rotate(-Math.PI / 2);
      label(ctx, 0, 0, "Activity", { size: 9.5, color: C.soft });
      ctx.restore();

      // True hidden landscape: local peak at u=0.28 (0.58), global peak at u=0.78 (0.92)
      const fTrue = (u) => 0.16 + 0.44 * Math.exp(-Math.pow((u - 0.28) / 0.14, 2)) + 0.76 * Math.exp(-Math.pow((u - 0.78) / 0.13, 2));

      // Surrogate mean & sigma evolve with p4 (assay at u=0.76) and p5 (assay at u=0.80)
      const mu = (u) => {
        const base = 0.20 + 0.39 * Math.exp(-Math.pow((u - 0.28) / 0.16, 2)) + 0.10 * u;
        const bump1 = p4 * 0.56 * Math.exp(-Math.pow((u - 0.77) / 0.15, 2));
        const bump2 = p5 * 0.10 * Math.exp(-Math.pow((u - 0.79) / 0.11, 2));
        return clamp(base + bump1 + bump2, 0.05, 0.96);
      };
      const sig = (u) => {
        const anchors = [0.12, 0.28, 0.42];
        if (p4 > 0.3) anchors.push(0.76);
        if (p5 > 0.3) anchors.push(0.81);
        let minD = 1;
        for (const a of anchors) minD = Math.min(minD, Math.abs(u - a));
        return clamp(0.03 + 0.36 * (1 - Math.exp(-minD * 5.2)), 0.03, 0.34);
      };

      const N = 80;
      // Uncertainty band μ ± 1.5σ
      ctx.fillStyle = "rgba(25,92,79,0.14)";
      ctx.beginPath();
      for (let i = 0; i <= N; i++) {
        const u = i / N;
        const y = toY(clamp(mu(u) + sig(u), 0, 0.99));
        i === 0 ? ctx.moveTo(toX(u), y) : ctx.lineTo(toX(u), y);
      }
      for (let i = N; i >= 0; i--) {
        const u = i / N;
        ctx.lineTo(toX(u), toY(clamp(mu(u) - sig(u), 0.01, 0.99)));
      }
      ctx.closePath();
      ctx.fill();

      // True hidden curve (dashed)
      ctx.save();
      ctx.strokeStyle = "#8aa09a";
      ctx.lineWidth = 1.6;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      for (let i = 0; i <= N; i++) {
        const u = i / N;
        i === 0 ? ctx.moveTo(toX(u), toY(fTrue(u))) : ctx.lineTo(toX(u), toY(fTrue(u)));
      }
      ctx.stroke();
      ctx.restore();

      // Surrogate mean μ(x)
      ctx.strokeStyle = C.teal;
      ctx.lineWidth = 2.6;
      ctx.beginPath();
      for (let i = 0; i <= N; i++) {
        const u = i / N;
        i === 0 ? ctx.moveTo(toX(u), toY(mu(u))) : ctx.lineTo(toX(u), toY(mu(u)));
      }
      ctx.stroke();

      // UCB curve μ + βσ in Step 3
      if (p3 > 0.1 && p4 < 0.8) {
        ctx.save();
        ctx.globalAlpha = p3 * (1 - p4 * 0.85);
        ctx.strokeStyle = C.amber;
        ctx.lineWidth = 2.2;
        ctx.beginPath();
        for (let i = 0; i <= N; i++) {
          const u = i / N;
          const y = toY(clamp(mu(u) + 1.45 * sig(u), 0, 0.98));
          i === 0 ? ctx.moveTo(toX(u), y) : ctx.lineTo(toX(u), y);
        }
        ctx.stroke();
        label(ctx, toX(0.68), toY(0.84), "UCB = μ + βσ", { size: 9.5, mono: true, color: C.amber });
        ctx.restore();
      }

      // Observed assays
      const obs = [[0.12, fTrue(0.12)], [0.28, fTrue(0.28)], [0.42, fTrue(0.42)]];
      if (p4 > 0.35) obs.push([0.76, fTrue(0.76)]);
      if (p5 > 0.35) obs.push([0.80, fTrue(0.80)]);
      obs.forEach(([u, v], idx) => {
        const isNew = idx >= 3;
        ctx.fillStyle = isNew ? C.lime : C.tealDk;
        ctx.strokeStyle = "#ffffff";
        ctx.lineWidth = 1.8;
        ctx.beginPath(); ctx.arc(toX(u), toY(v), isNew ? 6.5 : 5.2, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
      });

      // Step 2: Greedy trap marker
      if (p2 > 0.25 && p3 < 0.7) {
        const a2 = p2 * (1 - p3);
        ctx.save();
        ctx.globalAlpha = a2;
        const gx = toX(0.30), gy = toY(fTrue(0.30));
        ctx.strokeStyle = C.rose; ctx.lineWidth = 2.2;
        ctx.beginPath(); ctx.arc(gx, gy, 11 + 2 * Math.sin(t * 4), 0, Math.PI * 2); ctx.stroke();
        label(ctx, gx + 48, gy - 20, "Greedy stuck here!", { size: 9.5, color: C.rose });
        ctx.restore();
      }

      // Step 3: UCB acquisition selection marker at u=0.76
      if (p3 > 0.25 && p4 < 0.7) {
        const a3 = p3 * (1 - p4);
        ctx.save();
        ctx.globalAlpha = a3;
        const ux = toX(0.76), uy = toY(clamp(mu(0.76) + 1.45 * sig(0.76), 0, 0.96));
        ctx.fillStyle = C.amber;
        ctx.beginPath(); ctx.arc(ux, uy, 7 + 2 * Math.sin(t * 4), 0, Math.PI * 2); ctx.fill();
        dashedLine(ctx, ux, uy, ux, y0, C.amber, 1.5, [3, 3]);
        label(ctx, ux - 4, uy - 15, "UCB picks x*", { size: 9.5, weight: "700", color: C.amber });
        ctx.restore();
      }

      // Step 5: Global optimum callout
      if (p5 > 0.45) {
        const gx = toX(0.79), gy = toY(fTrue(0.79));
        roundRect(ctx, gx - 58, gy + 16, 116, 20, 5, C.limeBg, C.lime, 1.1);
        label(ctx, gx, gy + 26, "Global peak found!", { size: 9.2, weight: "700", color: C.lime });
      }

      // Legend top-left inside plot
      label(ctx, x0 + 8, y0 - ph + 13, "— GP mean μ   --- True landscape   █ ±σ", { size: 8.8, align: "left", color: C.soft });

      const msgs = [
        "Round 0: 3 measured variants leave the right half of sequence space unexplored",
        "Greedy (β = 0) only exploits the known local peak — never discovers the true optimum",
        "UCB scores μ(x) + βσ(x): wide uncertainty pulls the next assay to x* = 0.76",
        "One wet-lab assay reveals the hidden peak and collapses local uncertainty σ",
        "Round 3: active learning reaches the global optimum using 3× fewer wet-lab assays!",
      ];
      badge(ctx, W / 2, H - 18, msgs[cur], C.bg, cur === 1 ? C.rose : C.teal, cur === 1 ? C.rose : C.tealDk);
    },
  };

  /* ═══════════════════════════════════════════════════════════════════════════
     INTERACTIVE MOUNTING ENGINE
     ═══════════════════════════════════════════════════════════════════════════ */

  function mountWalkthrough(el) {
    const id = el.dataset.walkthrough;
    const spec = SCENES[id];
    if (!spec || el.dataset.swMounted) return;
    el.dataset.swMounted = "1";

    let targetStep = 0;
    let displayStep = 0;
    let playing = false;
    let playTimer = 0;
    let lastTs = 0;

    el.innerHTML = "";
    el.classList.add("sw-card");

    const head = document.createElement("div");
    head.className = "sw-head";
    head.innerHTML = `
      <div class="sw-titles">
        <div class="sw-title">${spec.title}</div>
        <div class="sw-sub">${spec.subtitle}</div>
      </div>
      <div class="sw-controls">
        <button type="button" class="sw-btn" data-act="prev" title="Previous step">←</button>
        <span class="sw-counter">1 / ${spec.steps.length}</span>
        <button type="button" class="sw-btn" data-act="next" title="Next step">→</button>
        <button type="button" class="sw-btn sw-play" data-act="play" title="Auto-play walkthrough">▶ Play</button>
      </div>
    `;
    el.appendChild(head);

    const prog = document.createElement("div");
    prog.className = "sw-prog";
    const segs = spec.steps.map(() => {
      const sp = document.createElement("span");
      prog.appendChild(sp);
      return sp;
    });
    el.appendChild(prog);

    const body = document.createElement("div");
    body.className = "sw-body";
    const stageWrap = document.createElement("div");
    stageWrap.className = "sw-stage";
    const canvas = document.createElement("canvas");
    canvas.setAttribute("role", "img");
    canvas.setAttribute("aria-label", spec.title);
    stageWrap.appendChild(canvas);

    const rail = document.createElement("div");
    rail.className = "sw-rail";
    const tiles = spec.steps.map((st, idx) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "sw-tile";
      btn.innerHTML = `
        <span class="sw-dot" aria-hidden="true"></span>
        <span class="sw-tile-txt">
          <strong>${st.title}</strong>
          <span>${st.desc}</span>
        </span>
      `;
      btn.addEventListener("click", () => {
        playing = false;
        syncPlayBtn();
        setStep(idx);
      });
      rail.appendChild(btn);
      return btn;
    });

    body.appendChild(stageWrap);
    body.appendChild(rail);
    el.appendChild(body);

    const counter = head.querySelector(".sw-counter");
    const playBtn = head.querySelector('[data-act="play"]');

    function syncPlayBtn() {
      playBtn.textContent = playing ? "⏸ Pause" : "▶ Play";
      playBtn.classList.toggle("is-playing", playing);
    }

    function setStep(idx) {
      targetStep = clamp(idx, 0, spec.steps.length - 1);
      playTimer = 0;
      counter.textContent = `${targetStep + 1} / ${spec.steps.length}`;
      tiles.forEach((b, i) => {
        b.classList.toggle("is-active", i === targetStep);
        b.classList.toggle("is-done", i < targetStep);
        b.setAttribute("aria-current", i === targetStep ? "step" : "false");
      });
      segs.forEach((sp, i) => {
        sp.classList.toggle("is-active", i === targetStep);
        sp.classList.toggle("is-done", i < targetStep);
      });
    }

    head.querySelector('[data-act="prev"]').addEventListener("click", () => {
      playing = false; syncPlayBtn();
      setStep((targetStep - 1 + spec.steps.length) % spec.steps.length);
    });
    head.querySelector('[data-act="next"]').addEventListener("click", () => {
      playing = false; syncPlayBtn();
      setStep((targetStep + 1) % spec.steps.length);
    });
    playBtn.addEventListener("click", () => {
      playing = !playing;
      if (playing && targetStep === spec.steps.length - 1) setStep(0);
      syncPlayBtn();
    });

    const ctx = canvas.getContext("2d");
    const LOG_W = 450, LOG_H = 350;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.width = LOG_W * dpr;
    canvas.height = LOG_H * dpr;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    setStep(0);

    function tick(ts) {
      const dt = lastTs ? Math.min(0.05, (ts - lastTs) / 1000) : 0.016;
      lastTs = ts;
      // Only animate when the SPA section containing this walkthrough is currently visible
      if (canvas.offsetParent !== null) {
        if (playing) {
          playTimer += dt;
          if (playTimer >= 3.2) {
            playTimer = 0;
            setStep((targetStep + 1) % spec.steps.length);
          }
        }
        const diff = targetStep - displayStep;
        displayStep += Math.abs(diff) < 0.002 ? diff : diff * Math.min(1, dt * 6.5);
        ctx.clearRect(0, 0, LOG_W, LOG_H);
        spec.draw(ctx, LOG_W, LOG_H, displayStep, ts / 1000);
      }
      requestAnimationFrame(tick);
    }
    requestAnimationFrame(tick);
  }

  function initAll() {
    document.querySelectorAll(".step-walkthrough[data-walkthrough]").forEach(mountWalkthrough);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initAll);
  } else {
    initAll();
  }
})();
