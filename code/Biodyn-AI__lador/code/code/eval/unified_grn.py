"""ONE harness: every model x every probe x both nulls, on ONE fixed setup.

Replaces the incremental scripts (35_enets2_apples / scale_score / attn_grn / gpl_attn_grn), which each
answered their own question correctly but drifted apart. Specific inconsistencies this fixes:

  * DIFFERENT GENE POOLS per probe. cosine scored 6,866 universal targets; FFN/attention scored only the
    ~2,600 genes with enough occurrences for contextual reps. Columns were therefore not comparable even
    in principle. Here ALL probes use ONE pool. (The pool is model-INDEPENDENT: which genes occur often
    enough is a property of the eval cells, not of the model — so one pool is fair to everybody.)
  * ONLY ONE NULL PER PROBE. cosine/FFN were raw-only, attention was matched-only. Here every probe gets
    BOTH raw (universal-target negatives) and co-expression-MATCHED negatives.
  * NO CO-EXPRESSION REFERENCE. A raw score near ~0.55 is meaningless without knowing what co-expression
    alone scores on the same pool. Computed here, once, and reported as its own row.
  * BEST-LAYER SELECTION BIAS, unquantified. Deeper models get more draws. We report mean / best / top-3
    AND the null-max (E[best of N] under permuted labels) so the selection component is visible.
  * Different cells/seeds/permutation counts. All fixed here.

  python unified_grn.py --models ours52M_3M=path.pt,ours315M=path.pt --cells 800 --out unified.json
"""
import os, sys, json, math, argparse, csv
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

EXCLUDE_TFS = {"CTCF", "RAD21", "SMC3", "POLR2A", "TBP", "TAF1", "TAF7", "EP300", "CREBBP", "BRD4",
               "HDAC1", "HDAC2", "HDAC6", "SIRT6", "KDM1A", "EZH2", "SUZ12", "PHF8", "RCOR1",
               "SIN3A", "SIN3B", "CHD1", "CHD2"}
SEED, MIN_OCC, MATCH_WIN, N_PERM = 20260801, 10, 40, 300


# ---------------------------------------------------------------- model adapters
class OursAdapter:
    """our ScratchSCGPT (masked-value or GPL-trained): bilinear FFN + sqnorm attention."""
    has_ffn = True

    def __init__(self, path, V, dev):
        ck = torch.load(path, map_location="cpu"); c = ck["config"]
        self.m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
        sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}
        self.m.load_state_dict(sd); self.m.to(dev).eval()
        self.dev, self.NL = dev, c["layers"]
        self.meta = dict(params=sum(p.numel() for p in self.m.parameters()),
                         n_cells=c.get("n_cells"), layers=c["layers"], d=c["d"])

    def embedding(self):
        E = self.m.gene_emb.weight.detach().float().cpu().numpy()
        return E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)

    @torch.no_grad()
    def forward_capture(self, gid, vbin, pad):
        """-> (attn per layer (B,L,L) head-mean, ffn-input reps per layer (B,L,d))."""
        x = self.m.gene_emb(gid) + self.m.val_emb(vbin)
        attns, reps = [], []
        for blk in self.m.blocks:
            att = blk.attn
            B, L, _ = x.shape
            q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
            k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
            v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
            s = s.masked_fill(pad[:, None, None, :], 0.0)
            a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
            attns.append(a.mean(1).float().cpu().numpy())
            out = att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d))
            x1 = blk.norm1(x + out)
            reps.append(x1.float().cpu())
            x = blk.norm2(x1 + blk.ffn(x1))
        return attns, reps

    def ffn_interaction(self, L, Xg, Xh):
        f = self.m.blocks[L].ffn
        A = f.linear1a.weight.detach().cpu(); B = f.linear1b.weight.detach().cpu()
        W2 = f.linear2.weight.detach().cpu()
        ag = Xg @ A.t(); bg = Xg @ B.t(); ah = Xh @ A.t(); bh = Xh @ B.t()
        return (0.5 * (ag * bh + ah * bg) @ W2.t()).norm(dim=1).numpy()


def _stub_torchtext_if_broken():
    """scgpt/__init__.py imports .tokenizer, which does `from torchtext.vocab import Vocab` — but
    model/model.py, the only thing we need, never touches torchtext. torchtext ships compiled against
    one exact torch version and raises OSError loading libtorchtext.so against any other, so the whole
    scGPT row dies for a dependency it does not use. Install a minimal stub in that case; GeneVocab
    subclasses Vocab, so the stub must be a real class, but we never instantiate it (ScgptAdapter
    passes a plain dict as the vocab)."""
    try:
        import torchtext.vocab  # noqa: F401
        return False
    except Exception:
        import types
        tt = types.ModuleType("torchtext"); vv = types.ModuleType("torchtext.vocab")

        class Vocab:                      # subclassable placeholder, never instantiated here
            pass

        vv.Vocab = Vocab
        vv.build_vocab_from_iterator = None
        tt.vocab = vv
        sys.modules["torchtext"] = tt; sys.modules["torchtext.vocab"] = vv
        return True


class ScgptAdapter:
    """real whole-human scGPT: standard MHA + GELU FFN -> attention only, no bilinear FFN."""
    has_ffn = False

    def __init__(self, repo, ckpt, vocab, dev):
        sys.path.insert(0, repo)
        if _stub_torchtext_if_broken():
            print("[uni]  (torchtext unusable -> stubbed; scGPT model code does not use it)", flush=True)
        from scgpt.model.model import TransformerModel
        self.m = TransformerModel(ntoken=len(vocab), d_model=512, nhead=8, d_hid=512, nlayers=12,
                                  vocab=vocab, dropout=0.2, pad_token="<pad>", pad_value=-2.0,
                                  input_emb_style="continuous", use_fast_transformer=False,
                                  do_mvc=False, do_dab=False, use_batch_labels=False,
                                  cell_emb_style="avg-pool", n_cls=1)
        ck = torch.load(ckpt, map_location="cpu")
        sd = {k.replace("Wqkv.", "in_proj_"): v for k, v in ck.items()}
        self.m.load_state_dict(sd, strict=False)
        self.m.transformer_encoder.enable_nested_tensor = False
        self.m.transformer_encoder.use_nested_tensor = False
        self.m.to(dev).eval()
        torch.backends.mha.set_fastpath_enabled(False)
        self.dev, self.NL = dev, 12
        self.store = {}
        for li, layer in enumerate(self.m.transformer_encoder.layers):
            layer.self_attn.forward = self._wrap(layer.self_attn.forward, li)
        self.meta = dict(params=sum(p.numel() for p in self.m.parameters()), layers=12, d=512)

    def _wrap(self, orig, li):
        def w(q, k, v, **kw):
            kw["need_weights"] = True; kw["average_attn_weights"] = False
            out, ww = orig(q, k, v, **kw)
            self.store[li] = ww.detach()
            return out, ww
        return w

    def embedding(self):
        E = self.m.encoder.embedding.weight.detach().float().cpu().numpy()
        return E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)

    @torch.no_grad()
    def forward_capture(self, gid, vbin, pad):
        vals = vbin.float()
        _ = self.m._encode(src=gid, values=vals, src_key_padding_mask=pad)
        return [self.store[li].mean(1).float().cpu().numpy() for li in range(self.NL)], None

    def ffn_interaction(self, *a):
        raise NotImplementedError



class GplAdapter:
    """GPL-objective model (gpl_tensor). Differs from ours in three ways that matter here:
      * NO value embedding — expression rank enters via RoPE, so `vbin` is ignored.
      * CAUSAL attention over a RANDOMLY PERMUTED gene sequence (that is how it was trained).
      * therefore attention must be UN-PERMUTED back to the caller's gene order before it can be
        indexed like every other model's — otherwise rows/cols refer to different genes.
    Permuting (rather than feeding expression-sorted order) matters: under a causal mask, sorted order
    would let a gene attend only to MORE-expressed genes, which would bias TF->target coverage.

    CAUSAL-MASK COVERAGE (n_perms). Under ONE permutation the pair (TF g -> target h) is structurally
    zero unless h precedes g, which happens with probability exactly 1/2 for every pair. So the
    single-permutation estimator ATT/CNT is UNBIASED up to the global factor 1/2 (AUROC is
    scale-invariant, so the old numbers are not *biased*) — but its per-pair variance is enormous and
    heteroscedastic: a pair seen in CNT cells gets Binomial(CNT,1/2) usable observations, so pairs at
    the CNT>=3 floor keep as few as 0. Heteroscedastic noise attenuates AUROC toward 0.5, which is a
    live alternative explanation for "GPL attention is dead (z~0)".
    Compounding it, sqnorm attention from permuted position p is normalised over p+1 candidates, so its
    magnitude scales ~1/p — which cells dominate a pair's mean is decided by where the TF randomly fell.
    Fix: average over n_perms permutations with a MASKED mean (divide by how many perms actually
    covered the pair, not by n_perms). Same estimand as the bidirectional models — mean attention
    g->h — just estimated with ~sqrt(n_perms/2) less noise and no position lottery. Reps are averaged
    over the same perms for the same reason (a gene's contextual rep depends on how much precedes it).
    n_perms=1 reproduces the old behaviour exactly.
    """
    has_ffn = True

    def __init__(self, path, V, dev, n_perms=1):
        from gpl_model import GPLTensor, build_rope, apply_rope
        self._rope, self._apply = build_rope, apply_rope
        ck = torch.load(path, map_location="cpu"); c = ck["config"]
        self.m = GPLTensor(V, c["d"], c["layers"], c["heads"], c["dff"])
        sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}
        self.m.load_state_dict(sd); self.m.to(dev).eval()
        self.dev, self.NL, self.n_perms = dev, c["layers"], n_perms
        # ONE generator for the whole model, seeded ONCE. It used to be re-seeded to SEED inside
        # forward_capture, i.e. once per batch — so every batch replayed the same permutations. With
        # scale_lib truncating to MAXLEN=512, 99%+ of cells have n==512 exactly, so randperm(n) returned
        # the IDENTICAL rank->position map for every cell at a given batch slot: a 600-cell run had only
        # B*n_perms distinct permutations, not 600*n_perms. Averaging over cells then does NOT average
        # the position lottery — it freezes it, and a TF whose rank is stable across cells lands at the
        # same permuted position every time (early position => sqnorm normalises over few candidates =>
        # a systematic magnitude spike). Seeding once here keeps the run reproducible AND identical
        # across models (each adapter starts from SEED), while making the draws independent across cells.
        self.gen = torch.Generator(device="cpu").manual_seed(SEED)
        self.uncovered = 0; self.pairs_seen = 0     # diagnostic: pairs still never covered after n_perms
        self.meta = dict(params=sum(p.numel() for p in self.m.parameters()),
                         layers=c["layers"], d=c["d"], objective="GPL", n_perms=n_perms)

    def embedding(self):
        E = self.m.gene_emb.weight.detach().float().cpu().numpy()
        return E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)

    @torch.no_grad()
    def _one_perm(self, gid, pad, gen):
        """Run one random permutation; return (per-layer attn in CALLER order, per-layer reps, cover)."""
        B, L = gid.shape
        dev = gid.device
        perm = torch.arange(L).repeat(B, 1)
        inv = torch.arange(L).repeat(B, 1)
        for b in range(B):
            n = int((~pad[b]).sum())
            if n > 1:
                pm = torch.randperm(n, generator=gen)
                perm[b, :n] = pm
                inv[b, pm] = torch.arange(n)
        perm_d = perm.to(dev); iv = inv.to(dev)
        gid_p = torch.gather(gid, 1, perm_d)
        pad_p = torch.gather(pad, 1, perm_d)
        ranks = perm_d                                    # original index == expression rank
        x = self.m.gene_emb(gid_p)
        cos, sin = self._rope(self.m.d // self.m.nh, ranks)
        causal = torch.triu(torch.ones(L, L, device=dev, dtype=torch.bool), diagonal=1)
        # cover[b,i,j] = 1 iff j is visible to i under this permutation (inv[j] <= inv[i]), both real
        real = ~pad
        cover = ((iv[:, None, :] <= iv[:, :, None]) & real[:, None, :] & real[:, :, None]).float()
        idx_r = iv[:, :, None].expand(B, L, L)
        idx_c = iv[:, None, :].expand(B, L, L)
        attns, reps = [], []
        for blk in self.m.blocks:
            att = blk.attn
            q = att.Wq(x).view(B, L, att.h, att.dh).transpose(1, 2)
            k = att.Wk(x).view(B, L, att.h, att.dh).transpose(1, 2)
            v = att.Wv(x).view(B, L, att.h, att.dh).transpose(1, 2)
            q = self._apply(q, cos, sin); k = self._apply(k, cos, sin)
            s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
            s = s.masked_fill(causal[None, None] | pad_p[:, None, None, :], 0.0)
            a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
            A = a.mean(1).float()                          # (B,L,L) in PERMUTED order
            # un-permute on GPU: A_orig[b,i,j] = A_perm[b, inv[b,i], inv[b,j]]
            attns.append(torch.gather(torch.gather(A, 1, idx_r), 2, idx_c))
            out = att.Wo((a @ v).transpose(1, 2).reshape(B, L, att.d))
            x1 = blk.norm1(x + out)
            reps.append(torch.gather(x1.float(), 1, iv[:, :, None].expand(-1, -1, x1.shape[-1])))
            x = blk.norm2(x1 + blk.ffn(x1))
        return attns, reps, cover

    @torch.no_grad()
    def forward_capture(self, gid, vbin, pad):
        Asum = Rsum = None; Csum = None
        for _ in range(self.n_perms):
            attns, reps, cover = self._one_perm(gid, pad, self.gen)
            if Asum is None:
                Asum = attns; Rsum = reps; Csum = cover
            else:
                for Li in range(self.NL):
                    Asum[Li] += attns[Li]; Rsum[Li] += reps[Li]
                Csum += cover
        real = (~pad).float()
        npair = float((real[:, :, None] * real[:, None, :]).sum())
        self.uncovered += float(((Csum == 0).float() * real[:, :, None] * real[:, None, :]).sum())
        self.pairs_seen += npair
        den = Csum.clamp(min=1.0)                          # MASKED mean: only perms that covered the pair
        attns = [(Asum[Li] / den).cpu().numpy() for Li in range(self.NL)]
        reps = [(Rsum[Li] / self.n_perms).cpu() for Li in range(self.NL)]
        return attns, reps

    def ffn_interaction(self, L, Xg, Xh):
        f = self.m.blocks[L].ffn
        A = f.linear1a.weight.detach().cpu(); B = f.linear1b.weight.detach().cpu()
        W2 = f.linear2.weight.detach().cpu()
        ag = Xg @ A.t(); bg = Xg @ B.t(); ah = Xh @ A.t(); bh = Xh @ B.t()
        return (0.5 * (ag * bh + ah * bg) @ W2.t()).norm(dim=1).numpy()


# ---------------------------------------------------------------- scoring
def auroc_pair(pos, neg):
    y = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    return roc_auc_score(y, np.r_[pos, neg])


def matched_pairs(cp, cn, pos, neg, ap=None, an=None):
    """Pick, for each positive, an unused negative at the CLOSEST co-expression (and, if `ap`/`an` are
    given, the closest ABUNDANCE too — standardised 2-D nearest neighbour inside the co-expression
    window).

    WHY ABUNDANCE. Matching on co-expression alone leaves a second confound wide open: true TF-targets
    are 1.26x more frequently observed and 1.59 expression-bins higher than their co-expression-matched
    negatives. Scored ALONE on those matched sets, occurrence count reaches AUROC 0.5496 and mean
    expression bin 0.5487 — which BEATS GPL's FFN (0.5441) and our attention (0.5315) and comes within
    +0.018 of scGPT's attention (0.5677). A probe correlated with abundance therefore collects that for
    free. It also plausibly explains GPL's NEGATIVE attention: positives sit at lower within-cell rank
    (rank-alone AUROC 0.4560) and expression rank via RoPE is GPL's only positional input.

    Returns explicit (positive_col, negative_col) PAIRS. Returning only the negatives and letting the
    caller zip them against pos[:n] silently misaligns whenever a positive is skipped for want of a
    free candidate: the survivors get paired with the FIRST n positives rather than the ones they were
    matched to, which quietly de-matches the sets. Small in practice, but free to remove.

    The previous version scanned the window from k-MATCH_WIN UPWARD and took the FIRST unused
    candidate, which systematically returned a negative ~MATCH_WIN sorted-ranks BELOW the positive's
    co-expression. That left positives with a residual co-expression advantage — i.e. the
    "co-expression-matched" null still leaked the very confound it exists to remove. Measured on the
    real 600-cell / 2193-target / 44-TF setup, scoring CO-EXPRESSION ITSELF against its own matched
    negatives (which must be 0.5 if the matching is clean) gave 0.5389, z=+3.09, mean COEX gap
    +0.01167. With nearest-unused it gives 0.5010, z=+0.08, gap +0.00011.
    """
    order = np.argsort(cn); cs = cn[order]
    two = ap is not None and an is not None
    if two:
        asort = np.asarray(an, float)[order]
        sc = float(np.std(cn)) + 1e-9
        sa = float(np.std(an)) + 1e-9
        win = MATCH_WIN * 3          # wider window: 2-D matching needs more candidates to choose from
    else:
        win = MATCH_WIN
    pairs, used = [], set()
    for pi, c in enumerate(cp):
        k = int(np.searchsorted(cs, c))
        lo, hi = max(0, k - win), min(len(order), k + win)
        cand = [jj for jj in range(lo, hi) if int(order[jj]) not in used]
        if not cand:
            continue
        if two:
            a0 = float(ap[pi])
            jj = min(cand, key=lambda t: ((cs[t] - c) / sc) ** 2 + ((asort[t] - a0) / sa) ** 2)
        else:
            jj = min(cand, key=lambda t: abs(cs[t] - c))
        used.add(int(order[jj])); pairs.append((pos[pi], neg[int(order[jj])]))
    return pairs


def score_matrix(S, valid, tf_rows, pool_cols, tf2t_cols, COEX, rng, n_perm=N_PERM, abund=None):
    """S:(n_tf,P) scores. Returns raw + matched mean-per-TF AUROC, with a permutation null on matched."""
    raw, per_tf = [], []
    for tf, r in tf_rows.items():
        ok = valid[r]
        pos = [j for j in tf2t_cols[tf] if ok[j]]
        neg = [j for j in range(len(pool_cols)) if j not in tf2t_cols[tf] and ok[j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        raw.append(auroc_pair(S[r, pos], S[r, neg]))
        pairs = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg,
                              None if abund is None else np.asarray(abund)[pos],
                              None if abund is None else np.asarray(abund)[neg])
        if len(pairs) >= 3:
            pp = [a for a, _ in pairs]; nn = [b for _, b in pairs]
            per_tf.append((np.r_[S[r, pp], S[r, nn]],
                           np.r_[np.ones(len(pp)), np.zeros(len(nn))]))
    if not per_tf:
        return dict(raw=float(np.mean(raw)) if raw else float("nan"), matched=float("nan"), n_tf=len(raw))
    matched = float(np.mean([roc_auc_score(y, s) for s, y in per_tf]))
    null = np.array([np.mean([roc_auc_score(rng.permutation(y), s) for s, y in per_tf])
                     for _ in range(n_perm)])
    return dict(raw=float(np.mean(raw)), matched=matched, n_tf=len(per_tf),
                null_mean=float(null.mean()), null_sd=float(null.std()),
                z=float((matched - null.mean()) / (null.std() + 1e-9)),
                p=float((np.sum(null >= matched) + 1) / (n_perm + 1)))


def layer_summary(per_layer, key="matched"):
    v = np.array([d[key] for d in per_layer if not np.isnan(d[key])])
    if v.size == 0:
        return {}
    sd = np.mean([d.get("null_sd", 0.0) for d in per_layer]) or 0.02
    # E[best of N] under the null, so the selection component of "best layer" is visible
    rng = np.random.default_rng(0)
    null_max = float(np.mean([rng.normal(0.5, sd, len(v)).max() for _ in range(20000)]))
    return dict(mean=float(v.mean()), best=float(v.max()), top3=float(np.sort(v)[-3:].mean()),
                n_layers=int(v.size), null_max_expected=null_max,
                best_minus_nullmax=float(v.max() - null_max))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True, help="label=path,label=path (path 'SCGPT' = real scGPT)")
    ap.add_argument("--vocab", default="vocab.json"); ap.add_argument("--enets2", default="enets2_edges.tsv")
    ap.add_argument("--cache", required=True); ap.add_argument("--cells", type=int, default=800)
    ap.add_argument("--scgpt-repo", default="/workspace/scGPT")
    ap.add_argument("--scgpt-ckpt", default="/workspace/best_model.pt")
    ap.add_argument("--out", default="unified_grn.json")
    ap.add_argument("--attn-perms", type=int, default=1,
                    help="GPL only: permutations to average attention over (masked mean). 1 = old behaviour.")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
    vocab = json.load(open(args.vocab)); V = len(vocab)

    # ---- ground truth (fixed) ----
    tf2t = defaultdict(set)
    with open(args.enets2) as f:
        rd = csv.reader(f, delimiter="\t"); h = next(rd); ti, gi = h.index("tf"), h.index("target")
        for row in rd:
            a, b = row[ti], row[gi]
            if a in vocab and b in vocab and a not in EXCLUDE_TFS and vocab[a] != vocab[b]:
                tf2t[a].add(b)

    # ---- eval cells (fixed) + gene occurrence -> ONE pool, model-independent ----
    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    idx = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(SEED))[:Nc]
    gidA = data["gid"][idx].numpy(); valA = data["val"][idx].numpy(); nA = data["n"][idx].numpy()
    occ = defaultdict(int)
    for i in range(Nc):
        for t in range(int(nA[i])):
            occ[int(gidA[i, t])] += 1
    univ = sorted({t for ts in tf2t.values() for t in ts})
    pool_syms = [g for g in univ if occ.get(vocab[g], 0) >= MIN_OCC]      # THE common pool
    pool_ids = [vocab[g] for g in pool_syms]
    col = {g: j for j, g in enumerate(pool_syms)}
    tf_syms = [tf for tf in sorted(tf2t) if occ.get(vocab[tf], 0) >= MIN_OCC]
    tf_rows = {tf: i for i, tf in enumerate(tf_syms)}
    tf2t_cols = {tf: {col[g] for g in tf2t[tf] if g in col} for tf in tf_syms}
    inv = {vocab[g]: g for g in set(pool_syms) | set(tf_syms)}   # vocab id -> symbol
    P, T = len(pool_syms), len(tf_syms)
    print(f"[uni] {Nc} cells | ONE pool: {P} targets x {T} TFs (>= {MIN_OCC} occurrences) | dev={dev}", flush=True)

    # ---- co-expression on the pool, from the same cells (matching variable AND its own baseline) ----
    allc = sorted(set(pool_ids) | set(vocab[t] for t in tf_syms))
    ci = {v: j for j, v in enumerate(allc)}
    M = np.zeros((Nc, len(allc)), np.float32)
    for i in range(Nc):
        for t in range(int(nA[i])):
            j = ci.get(int(gidA[i, t]))
            if j is not None:
                M[i, j] = valA[i, t]
    Mc = (M - M.mean(0)) / (M.std(0) + 1e-8)
    COEX = np.zeros((T, P), np.float32)
    for tf, r in tf_rows.items():
        COEX[r] = (Mc[:, ci[vocab[tf]]] @ Mc[:, [ci[v] for v in pool_ids]]) / Nc
    valid_all = np.ones((T, P), bool)
    rng = np.random.default_rng(SEED)
    results = {"setup": dict(cells=Nc, pool=P, tfs=T, min_occ=MIN_OCC, n_perm=N_PERM,
                             pool_syms=pool_syms, tf_syms=tf_syms,
                             tf2t_cols={k: sorted(v) for k, v in tf2t_cols.items()}), "models": {}}
    results["models"]["co-expression baseline"] = {
        "cosine": score_matrix(COEX, valid_all, tf_rows, pool_syms, tf2t_cols, COEX, rng)}
    cb = results["models"]["co-expression baseline"]["cosine"]
    print(f"[uni] CO-EXPRESSION baseline: raw={cb['raw']:.4f} (matched is trivially ~0.5 by construction)", flush=True)

    for spec in args.models.split(","):
        label, path = spec.split("=", 1)
        print(f"\n[uni] === {label} ===", flush=True)
        if path == "SCGPT":
            ad = ScgptAdapter(args.scgpt_repo, args.scgpt_ckpt, vocab, dev)
        elif torch.load(path, map_location="cpu").get("config", {}).get("kind") == "gpl_tensor":
            ad = GplAdapter(path, V, dev, n_perms=args.attn_perms)
        else:
            ad = OursAdapter(path, V, dev)
        rec = {"meta": ad.meta}
        # --- cosine on the common pool ---
        En = ad.embedding()
        Scos = np.stack([En[[vocab[g] for g in pool_syms]] @ En[vocab[tf]] for tf in tf_syms])
        rec["cosine"] = score_matrix(Scos, valid_all, tf_rows, pool_syms, tf2t_cols, COEX, rng)
        print(f"[uni]  cosine     raw={rec['cosine']['raw']:.4f} matched={rec['cosine']['matched']:.4f} "
              f"(z={rec['cosine'].get('z',float('nan')):.2f})  [FULL pool]", flush=True)
        # --- attention (+ FFN reps) ---
        NL = ad.NL
        ATT = [np.zeros((T, P), np.float64) for _ in range(NL)]
        CNT = np.zeros((T, P), np.float64)
        REP = [defaultdict(lambda: None) for _ in range(NL)] if ad.has_ffn else None
        RCNT = defaultdict(int)
        B = 8
        for b0 in range(0, Nc, B):
            sl = slice(b0, min(b0 + B, Nc))
            gid = torch.from_numpy(gidA[sl]).long().to(dev)
            val = torch.from_numpy(valA[sl]).to(dev); n = torch.from_numpy(nA[sl]).long().to(dev)
            L = gid.shape[1]
            pad = torch.arange(L, device=dev)[None, :] >= n[:, None]
            vb = val.clamp(0, N_BINS - 1).long()
            vb = torch.where(pad, torch.full_like(vb, N_BINS + 1), vb)
            attns, reps = ad.forward_capture(gid, vb, pad)
            for bb in range(gid.shape[0]):
                k = int(nA[b0 + bb]); gg = gidA[b0 + bb, :k]
                tp = [(p, tf_rows[inv[int(gg[p])]]) for p in range(k)
                      if int(gg[p]) in inv and inv[int(gg[p])] in tf_rows]
                gp = [(p, col[inv[int(gg[p])]]) for p in range(k)
                      if int(gg[p]) in inv and inv[int(gg[p])] in col]
                if not tp or not gp:
                    continue
                tpa = np.array([p for p, _ in tp]); tra = np.array([r for _, r in tp])
                gpa = np.array([p for p, _ in gp]); gca = np.array([c for _, c in gp])
                rr, cc = np.meshgrid(tra, gca, indexing="ij")
                np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
                for Li in range(NL):
                    np.add.at(ATT[Li], (rr.ravel(), cc.ravel()),
                              attns[Li][bb][np.ix_(tpa, gpa)].ravel())
                if ad.has_ffn:
                    for Li in range(NL):
                        xi = reps[Li][bb]
                        for p in range(k):
                            g = int(gg[p])
                            REP[Li][g] = xi[p].clone() if REP[Li][g] is None else REP[Li][g] + xi[p]
                    for p in range(k):
                        RCNT[int(gg[p])] += 1
            if b0 % 200 == 0:
                print(f"[uni]   {b0}/{Nc} cells", flush=True)
        if getattr(ad, "pairs_seen", 0):
            frac = ad.uncovered / ad.pairs_seen
            rec["meta"]["causal_uncovered_frac"] = frac
            print(f"[uni]  causal coverage: {frac*100:.3f}% of in-cell pairs never covered "
                  f"in {ad.n_perms} perm(s) (expected {0.5**ad.n_perms*100:.3f}%)", flush=True)
        cnt = np.maximum(CNT, 1.0)
        va = CNT >= 3
        # Cosine is defined for EVERY gene pair; attention/FFN exist only where the pair actually
        # co-occurs (CNT>=3). So `rec["cosine"]` (full pool) has never been on the same subset as the
        # attention/FFN columns, and the "ONE common pool" promise held for the TARGET LIST but not for
        # the per-TF validity mask. It matters: scGPT's cosine verdict FLIPS between the two
        # (matched z=+4.00 on the full pool vs +0.50 on CNT>=3) — its static-embedding advantage lives
        # in the less-expressed genes the co-occurrence restriction removes. Report BOTH; compare
        # cosine_cnt3 (not cosine) against attention/FFN.
        rec["cosine_cnt3"] = score_matrix(Scos, va, tf_rows, pool_syms, tf2t_cols, COEX, rng)
        print(f"[uni]  cosine     raw={rec['cosine_cnt3']['raw']:.4f} "
              f"matched={rec['cosine_cnt3']['matched']:.4f} "
              f"(z={rec['cosine_cnt3'].get('z',float('nan')):.2f})  [CNT>=3 pool, like-for-like with "
              f"attention/FFN]", flush=True)
        # the same gate the harness used to assert away: co-expression against its OWN matched
        # negatives, on THIS subset. Must be ~0.5; if it is not, the null is leaking again.
        gate = score_matrix(COEX, va, tf_rows, pool_syms, tf2t_cols, COEX, rng)
        rec["null_gate_cnt3"] = gate
        flag = "OK" if abs(gate["matched"] - 0.5) < 0.015 else "*** NULL LEAKING ***"
        print(f"[uni]  null gate  co-exp vs its own matched negs = {gate['matched']:.4f} "
              f"(z={gate.get('z',float('nan')):+.2f})  {flag}", flush=True)
        att_layers = [score_matrix(ATT[Li] / cnt, va, tf_rows, pool_syms, tf2t_cols, COEX, rng)
                      for Li in range(NL)]
        rec["attention"] = dict(per_layer=att_layers, summary_matched=layer_summary(att_layers, "matched"),
                                summary_raw=layer_summary(att_layers, "raw"))
        s = rec["attention"]["summary_matched"]
        print(f"[uni]  attention  matched mean={s.get('mean',float('nan')):.4f} best={s.get('best',float('nan')):.4f} "
              f"(null-max {s.get('null_max_expected',float('nan')):.4f} -> excess {s.get('best_minus_nullmax',float('nan')):+.4f})", flush=True)
        # --- FFN ---
        FFN_MATS = []
        if ad.has_ffn:
            ffn_layers = []
            for Li in range(NL):
                reps_n = {g: (REP[Li][g] / RCNT[g]) for g in RCNT if REP[Li][g] is not None}
                reps_n = {g: v / (v.norm() + 1e-8) for g, v in reps_n.items()}
                have = [g for g in pool_ids if g in reps_n]
                if len(have) < 50:
                    ffn_layers.append(dict(raw=float("nan"), matched=float("nan"))); continue
                Xp = torch.stack([reps_n[g] for g in pool_ids if g in reps_n])
                cols = [col[s] for s in pool_syms if vocab[s] in reps_n]
                S = np.full((T, P), np.nan, np.float64)
                for tf, r in tf_rows.items():
                    tid = vocab[tf]
                    if tid not in reps_n:
                        continue
                    X1 = reps_n[tid].unsqueeze(0).expand(Xp.shape[0], -1)
                    S[r, cols] = ad.ffn_interaction(Li, X1, Xp)
                vf = va & ~np.isnan(S)
                FFN_MATS.append(np.nan_to_num(S))
                ffn_layers.append(score_matrix(np.nan_to_num(S), vf, tf_rows, pool_syms, tf2t_cols, COEX, rng))
            rec["ffn"] = dict(per_layer=ffn_layers, summary_matched=layer_summary(ffn_layers, "matched"),
                              summary_raw=layer_summary(ffn_layers, "raw"))
            sf = rec["ffn"]["summary_matched"]
            print(f"[uni]  FFN        matched mean={sf.get('mean',float('nan')):.4f} best={sf.get('best',float('nan')):.4f} "
                  f"(null-max {sf.get('null_max_expected',float('nan')):.4f} -> excess {sf.get('best_minus_nullmax',float('nan')):+.4f})", flush=True)
        results["models"][label] = rec
        # persist raw per-pair matrices: combination analysis needs the SCORES, not the summaries
        np.savez_compressed(os.path.splitext(args.out)[0] + f"__{label}.npz",
                            cosine=Scos, attention=np.stack([ATT[i] / cnt for i in range(NL)]),
                            valid=va, coex=COEX,
                            **({"ffn": np.stack(FFN_MATS)} if ad.has_ffn and FFN_MATS else {}))
        json.dump(results, open(args.out, "w"), indent=1)
        del ad
    print(f"\n[uni] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
