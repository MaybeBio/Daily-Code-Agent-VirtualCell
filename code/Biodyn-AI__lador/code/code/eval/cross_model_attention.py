"""Cross-model ATTENTION-GRN with NATIVE tokenization per model family.

Consumes native_prep.py's npz: one cell set, raw counts, tokenized the way each family was trained.
Every model sees its own top-512 ranking, so sequence length is MATCHED across models (removing a
context-length confound) while the ORDERING stays native to each.

Scored with the same machinery as everywhere else: co-expression-matched (1-D) and
co-expression+abundance-matched (2-D) negatives, permutation null, and DEPTH-FAIR excess
(best layer − E[best of N under null]) so models of different depth are comparable.
"""
import os, sys, json, math, pickle, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED, matched_pairs  # noqa: E402
from score_2d import score, build_sets, layer_excess  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

GF = "/Volumes/Crucial X6/MacBook/Code/neuro-mechinterp/models/Geneformer"
MT = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/maxtoki/setup"
L = 512


class HFAdapter:
    """Geneformer (BERT) / MaxToki (Llama) via transformers, output_attentions=True."""

    def __init__(self, path, dev):
        from transformers import AutoModel, AutoModelForCausalLM, AutoConfig
        # MaxToki-1B ships the newer llama3 rope_scaling schema; transformers 4.37's LlamaConfig
        # validates the old two-field {type, factor} form and raises inside from_pretrained, before
        # the config object exists to patch. Its factor is 1.0 — no scaling is actually applied — so
        # suppressing the validator is a no-op for the forward pass, not a change of model.
        try:
            from transformers.models.llama.configuration_llama import LlamaConfig
            if not getattr(LlamaConfig, "_rope_patched", False):
                LlamaConfig._rope_scaling_validation = lambda self: None
                LlamaConfig._rope_patched = True
        except Exception:
            pass
        cfg = AutoConfig.from_pretrained(path)
        rs = getattr(cfg, "rope_scaling", None)
        if isinstance(rs, dict) and set(rs) != {"type", "factor"}:
            assert float(rs.get("factor", 1.0)) == 1.0, f"rope factor != 1.0, cannot ignore: {rs}"
            cfg.rope_scaling = None
            print(f"    (rope_scaling factor=1.0 -> dropped, no-op)", flush=True)
        self.causal = cfg.model_type == "llama"
        Loader = AutoModelForCausalLM if self.causal else AutoModel
        self.m = Loader.from_pretrained(path, config=cfg, attn_implementation="eager",
                                        torch_dtype=torch.float32).to(dev).eval()
        self.NL = cfg.num_hidden_layers
        self.dev = dev

    @torch.no_grad()
    def attn(self, tok, mask):
        out = self.m(input_ids=tok, attention_mask=mask, output_attentions=True)
        # head-mean per layer -> (B,L,L); same reduction the other adapters use
        return [a.mean(1).float().cpu().numpy() for a in out.attentions]


class OursAdapterNative:
    def __init__(self, path, V, dev, gpl=False):
        if gpl:
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(
                os.path.abspath(__file__))), "gpl_tensor"))
            from gpl_model import GPLTensor
            ck = torch.load(path, map_location="cpu"); c = ck["config"]
            self.m = GPLTensor(V, c["d"], c["layers"], c["heads"], c["dff"])
        else:
            ck = torch.load(path, map_location="cpu"); c = ck["config"]
            self.m = ScratchSCGPT(V, "bilinear", c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
        sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}
        self.m.load_state_dict(sd); self.m.to(dev).eval()
        self.NL, self.dev, self.gpl = c["layers"], dev, gpl

    def embedding(self):
        E = self.m.gene_emb.weight.detach().float().cpu().numpy()
        return E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)

    def ffn_interaction(self, Li, Xg, Xh):
        f = self.m.blocks[Li].ffn
        A = f.linear1a.weight.detach().cpu(); B = f.linear1b.weight.detach().cpu()
        W2 = f.linear2.weight.detach().cpu()
        ag = Xg @ A.t(); bg = Xg @ B.t(); ah = Xh @ A.t(); bh = Xh @ B.t()
        return (0.5 * (ag * bh + ah * bg) @ W2.t()).norm(dim=1).numpy()

    @torch.no_grad()
    def attn(self, gid, vbin, pad, want_reps=False):
        if self.gpl:
            # This hand-rolled block omits BOTH things that make a GPL block a GPL block: RoPE-on-rank
            # applied to q/k, and the causal mask. GPLTensor has no val_emb, so RoPE is the ONLY channel
            # through which expression reaches the model — dropping it scores a static, context-free
            # e_g^T Wq^T Wk e_h on the gene embeddings, not the model's attention. Measured cost on
            # gpl1M: 0.6452 -> 0.6049 with the combiner (paired -0.0403 [-0.0591, -0.0208]).
            raise NotImplementedError(
                "GPL attention must be extracted with runpod_scale/gpl_attn_fixed.py (RoPE + causal). "
                "Every GPL number produced through this path before 2026-08-06 is invalid.")
        x = self.m.gene_emb(gid) + self.m.val_emb(vbin)
        outs, reps = [], []
        for blk in self.m.blocks:
            att = blk.attn
            B, Ln, _ = x.shape
            q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
            s = s.masked_fill(pad[:, None, None, :], 0.0)
            a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
            outs.append(a.mean(1).float().cpu().numpy())
            out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
            x1 = blk.norm1(x + out)
            if want_reps:
                reps.append(x1.float().cpu())
            x = blk.norm2(x1 + blk.ffn(x1))
        return (outs, reps) if want_reps else outs

    @torch.no_grad()
    def _unused(self, gid, vbin, pad):
        x = self.m.gene_emb(gid) + (0 if self.gpl else self.m.val_emb(vbin))
        outs = []
        for blk in self.m.blocks:
            att = blk.attn
            B, Ln, _ = x.shape
            q = att.Wq(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            k = att.Wk(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            v = att.Wv(x).view(B, Ln, att.h, att.dh).transpose(1, 2)
            s = (q @ k.transpose(-2, -1)) / math.sqrt(att.dh)
            s = s.masked_fill(pad[:, None, None, :], 0.0)
            a = s * s; a = a / (a.sum(-1, keepdim=True) + 1e-6)
            outs.append(a.mean(1).float().cpu().numpy())
            out = att.Wo((a @ v).transpose(1, 2).reshape(B, Ln, att.d))
            x1 = blk.norm1(x + out)
            x = blk.norm2(x1 + blk.ffn(x1))
        return outs


def accumulate(get_attn, seqs, lens, pos2row, pos2col, T, P, NL, B=2, reps_out=None, seq_ids=None):
    """reps_out/seq_ids: when given, also accumulate per-gene contextual reps for the FFN probe."""
    ATT = [np.zeros((T, P)) for _ in range(NL)]
    CNT = np.zeros((T, P))
    RSUM = [dict() for _ in range(NL)] if reps_out is not None else None
    RCNT = dict()
    for b0 in range(0, len(seqs), B):
        sl = slice(b0, min(b0 + B, len(seqs)))
        got = get_attn(sl)
        A, R = got if isinstance(got, tuple) else (got, None)
        if R is not None and RSUM is not None:
            for bb in range(A[0].shape[0]):
                i = b0 + bb; n = int(lens[i])
                ids = seq_ids[i, :n]
                for Li in range(NL):
                    xi = R[Li][bb]
                    for p in range(n):
                        g = int(ids[p])
                        RSUM[Li][g] = xi[p].clone() if g not in RSUM[Li] else RSUM[Li][g] + xi[p]
                for p in range(n):
                    g = int(ids[p]); RCNT[g] = RCNT.get(g, 0) + 1
        for bb in range(A[0].shape[0]):
            i = b0 + bb; n = int(lens[i])
            tp = [(p, pos2row[i][p]) for p in range(n) if p in pos2row[i]]
            gp = [(p, pos2col[i][p]) for p in range(n) if p in pos2col[i]]
            if not tp or not gp:
                continue
            tpa = np.array([p for p, _ in tp]); tra = np.array([r for _, r in tp])
            gpa = np.array([p for p, _ in gp]); gca = np.array([c for _, c in gp])
            rr, cc = np.meshgrid(tra, gca, indexing="ij")
            np.add.at(CNT, (rr.ravel(), cc.ravel()), 1.0)
            for Li in range(NL):
                np.add.at(ATT[Li], (rr.ravel(), cc.ravel()), A[Li][bb][np.ix_(tpa, gpa)].ravel())
        if b0 % 100 == 0:
            print(f"    {b0}/{len(seqs)}", flush=True)
    if reps_out is not None:
        reps_out.append((RSUM, RCNT))
    return ATT, np.maximum(CNT, 1.0), CNT


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--models", default="all"); ap.add_argument("--out", default="cross_attn.json")
    ap.add_argument("--no-ffn", action="store_true",
                    help="skip the bilinear FFN probe. At 654 TFs x 11,741 targets x 24 layers it is ~1.5 PFLOP (hours); attention is the probe every model shares.")
    ap.add_argument("--dump-only", action="store_true",
                    help="dump per-pair matrices and skip per-layer permutation scoring. With "
                         "hundreds of TFs the null costs ~n_perm*n_tf AUROC calls PER LAYER; the "
                         "bootstrap computes per-TF AUROCs itself and needs only the matrices.")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else ("mps" if torch.backends.mps.is_available() else "cpu")
    d = np.load(args.prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = {int(k): v for k, v in json.loads(str(d["tf2t"])).items()} if False else \
           {tfs.index(k): v for k, v in json.loads(str(d["tf2t"])).items() if k in tfs}
    COEX, ABUND = d["coex"], d["abund"]
    T, P = len(tfs), len(pool)
    scv = json.load(open(args.vocab))
    name2id = pickle.load(open(f"{GF}/geneformer/gene_name_id_dict_gc104M.pkl", "rb"))
    gftok = pickle.load(open(f"{GF}/geneformer/token_dictionary_gc104M.pkl", "rb"))
    col = {g: j for j, g in enumerate(pool)}; row = {t: i for i, t in enumerate(tfs)}
    print(f"[xa] pool {P} x {T} TFs | dev={dev}", flush=True)

    valid_all = np.ones((T, P), bool)
    S1 = [] if args.dump_only else build_sets(COEX, valid_all, tf2t, T, P, None)
    S2 = [] if args.dump_only else build_sets(COEX, valid_all, tf2t, T, P, ABUND)
    rng = np.random.default_rng(SEED)
    if args.dump_only:
        g2 = a1 = a2 = {'auroc': float('nan'), 'z': float('nan')}
    else:
        g2 = score(COEX, S2, rng); a2 = score(np.tile(ABUND, (T, 1)), S2, rng)
        a1 = score(np.tile(ABUND, (T, 1)), S1, rng)
    print(f"[xa] GATES 2-D: coexpr {g2['auroc']:.4f} (z={g2['z']:+.2f})  "
          f"abundance {a2['auroc']:.4f} (z={a2['z']:+.2f})  [1-D abundance {a1['auroc']:.4f} "
          f"z={a1['z']:+.2f}]", flush=True)

    # position -> (tf row / pool col) maps, per cell, per tokenizer
    ens_tok, ens_n = d["ens_tok"][:, :L], d["ens_n"].clip(max=L)
    o_gid, o_val, o_n = d["ours_gid"], d["ours_val"], d["ours_n"]
    tok2sym = {}
    for s in set(pool) | set(tfs):
        e = name2id.get(s)
        if e in gftok:
            tok2sym[gftok[e]] = s
    vid2sym = {scv[s]: s for s in set(pool) | set(tfs) if s in scv}

    def maps(seq, lens, id2sym):
        pr, pc = [], []
        for i in range(len(seq)):
            r, c = {}, {}
            for p in range(int(lens[i])):
                s = id2sym.get(int(seq[i, p]))
                if s is None:
                    continue
                if s in row:
                    r[p] = row[s]
                if s in col:
                    c[p] = col[s]
            pr.append(r); pc.append(c)
        return pr, pc

    ens_r, ens_c = maps(ens_tok, ens_n, tok2sym)
    our_r, our_c = maps(o_gid, o_n, vid2sym)

    HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    SCR = ("/private/tmp/claude-501/-Volumes-Crucial-X6-MacBook-Code-biomi-automation-"
           "projects-biotensor/7896eb7d-ed18-4fa0-957e-6757341f0d91/scratchpad/local")
    # Paths as of 2026-08-06. The scratchpad copies used in the 2026-08-02 run were in a temp dir that
    # has since been cleared; the GPL checkpoints live in the repo at gpl_tensor/results/ and
    # gplOPT52M no longer exists anywhere on disk. Ordered cheapest-first so that a run which is
    # interrupted still leaves the most informative matrices on disk (one npz is written per model).
    GPL = f"{HERE}/gpl_tensor/results"
    specs = [("ours52M_71k", "ours", f"{HERE}/ckpt/scratch_bilinear_d512L8.pt"),
             ("ours314M", "ours", f"{HERE}/runpod_scale/results_314M/scratch_bilinear_314M.pt"),
             ("gpl71k", "gpl", f"{GPL}/gpl_tensor_71k.pt"),
             ("gpl1M", "gpl", f"{GPL}/gpl_tensor_1M.pt"),
             ("gpl3M", "gpl", f"{GPL}/gpl_tensor_3M.pt"),
             ("scGPT", "scgpt", "SCGPT"),
             ("Geneformer-30M(18L)", "hf", GF),
             ("MaxToki-217M", "hf", f"{MT}/MaxToki-217M-HF"),
             ("Geneformer-V2-104M", "hf", f"{GF}/Geneformer-V2-104M"),
             ("MaxToki-1B", "hf", f"{MT}/MaxToki-1B-HF")]
    if args.models != "all":
        want = set(args.models.split(","))
        specs = [s for s in specs if s[0] in want]

    out = {"pool": P, "tfs": T, "gates": {"coexpression_2d": g2, "abundance_1d": a1, "abundance_2d": a2}}
    for label, kind, path in specs:
        if kind == "ours" and not os.path.exists(path):
            print(f"[xa] SKIP {label}: {path} absent", flush=True); continue
        print(f"\n[xa] === {label} ===", flush=True)
        bilinear = False
        try:
            if kind == "hf":
                ad = HFAdapter(path, dev)
                tk = torch.from_numpy(ens_tok.astype(np.int64))
                mk = (torch.arange(L)[None, :] < torch.from_numpy(ens_n)[:, None]).long()
                fn = lambda sl: ad.attn(tk[sl].to(dev), mk[sl].to(dev))
                pr, pc = ens_r, ens_c; lens = ens_n
            elif kind == "scgpt":
                from unified_grn import ScgptAdapter
                SG = ("/Volumes/Crucial X6/MacBook/biomechinterp/biodyn-work/"
                      "single_cell_mechinterp/external")
                ad = ScgptAdapter(f"{SG}/scGPT", f"{SG}/scGPT_checkpoints/whole-human/best_model.pt",
                                  scv, dev)
                gg = torch.from_numpy(o_gid.astype(np.int64))
                vv = torch.from_numpy(o_val)
                nn_ = torch.from_numpy(o_n.astype(np.int64))
                pad = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
                fn = lambda sl: ad.forward_capture(gg[sl].to(dev), vv[sl].to(dev), pad[sl].to(dev))[0]
                pr, pc = our_r, our_c; lens = o_n
            else:
                ad = OursAdapterNative(path, len(scv), dev, gpl=(kind == "gpl"))
                gg = torch.from_numpy(o_gid.astype(np.int64))
                vv = torch.from_numpy(o_val).clamp(0, N_BINS - 1).long()
                nn_ = torch.from_numpy(o_n.astype(np.int64))
                pad = torch.arange(o_gid.shape[1])[None, :] >= nn_[:, None]
                vv = torch.where(pad, torch.full_like(vv, N_BINS + 1), vv)
                _wr = not args.no_ffn
                fn = lambda sl: ad.attn(gg[sl].to(dev), vv[sl].to(dev), pad[sl].to(dev), want_reps=_wr)
                pr, pc = our_r, our_c; lens = o_n
                bilinear = not args.no_ffn
            reps_box = [] if bilinear else None
            ATT, cnt, CNT = accumulate(fn, range(len(lens)), lens, pr, pc, T, P, ad.NL,
                                       reps_out=reps_box,
                                       seq_ids=(o_gid if bilinear else None))
        except Exception as e:
            print(f"[xa] FAILED {label}: {type(e).__name__} {str(e)[:120]}", flush=True); continue
        va = CNT >= 3
        s1 = [] if args.dump_only else build_sets(COEX, va, tf2t, T, P, None)
        s2 = [] if args.dump_only else build_sets(COEX, va, tf2t, T, P, ABUND)
        if args.dump_only:
            e1 = e2 = {"excess": float("nan"), "best": float("nan"), "best_layer": -1,
                       "z_at_best": float("nan"), "null_max_expected": float("nan"),
                       "n_layers": ad.NL, "layers_z_gt2": -1, "mean_all": float("nan")}
            per2 = []
        else:
            per1 = [score(ATT[i] / cnt, s1, rng) for i in range(ad.NL)]
            per2 = [score(ATT[i] / cnt, s2, rng) for i in range(ad.NL)]
            e1, e2 = layer_excess(per1), layer_excess(per2)
        out[label] = {"attention": {"1d": e1, "2d": e2,
                                    "per_layer_2d": [dict(auroc=p["auroc"], z=p["z"]) for p in per2]}}
        # persist the raw per-pair matrices: point estimates alone cannot support a paired test or a
        # bootstrap CI, and the probe/layer SELECTION must be re-done inside each resample.
        _mdir = os.path.join(os.path.dirname(args.out), "mats")
        os.makedirs(_mdir, exist_ok=True)
        _saved = {"attention": np.stack([ATT[i] / cnt for i in range(ad.NL)]), "cnt": CNT}
        # --- cosine, straight off the embedding table (no tokenization, no layer selection) ---
        try:
            if kind == "hf":
                from safetensors import safe_open
                mfile = os.path.join(path, "model.safetensors")
                ekey = "model.embed_tokens.weight" if ad.causal else "bert.embeddings.word_embeddings.weight"
                with safe_open(mfile, "pt") as fh:
                    E = fh.get_tensor(ekey).float().numpy()
                En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-8)
                cols = [gftok[name2id[s]] for s in pool]
                Scos = np.stack([En[cols] @ En[gftok[name2id[t]]] for t in tfs])
            elif kind == "scgpt":
                En = ad.embedding(); cols = [scv[s] for s in pool]
                Scos = np.stack([En[cols] @ En[scv[t]] for t in tfs])
            else:
                En = ad.embedding(); cols = [scv[s] for s in pool]
                Scos = np.stack([En[cols] @ En[scv[t]] for t in tfs])
            # TWO pools, and they answer different questions:
            #   fixed  = the full pool, IDENTICAL for every model -> the CROSS-MODEL comparable number
            #   cnt3   = this model's own coverage mask -> comparable to THIS model's attention only
            # Reporting only one of them is how cosine and attention silently stopped being on the
            # same ruler in the previous table.
            out[label]["cosine"] = {} if args.dump_only else {
                "fixed_1d": score(Scos, S1, rng), "fixed_2d": score(Scos, S2, rng),
                "cnt3_1d": score(Scos, s1, rng), "cnt3_2d": score(Scos, s2, rng)}
            if args.dump_only:
                raise KeyboardInterrupt if False else Exception("skip-print")
            cf, cc = out[label]["cosine"]["fixed_2d"], out[label]["cosine"]["cnt3_2d"]
            print(f"[xa] {label}: cosine 2-D fixed-pool {cf['auroc']:.4f} (z={cf['z']:+.2f}) "
                  f"| own-coverage {cc['auroc']:.4f} (z={cc['z']:+.2f})", flush=True)
        except Exception as e:
            print(f"[xa] {label}: cosine FAILED {type(e).__name__} {str(e)[:70]}", flush=True)
        # --- FFN interaction: bilinear architectures only (ours / GPL). scGPT, Geneformer and
        # MaxToki have standard FFNs, so this probe does not exist for them — empty, not zero.
        if bilinear and reps_box and not args.no_ffn:
            try:
                RSUM, RCNT = reps_box[0]
                ffn_layers = []; _ffn_mats = []
                for Li in range(ad.NL):
                    reps_n = {g: (RSUM[Li][g] / RCNT[g]) for g in RCNT if g in RSUM[Li]}
                    reps_n = {g: v / (v.norm() + 1e-8) for g, v in reps_n.items()}
                    have = [scv[s_] for s_ in pool if scv.get(s_) in reps_n]
                    if len(have) < 50:
                        ffn_layers.append(dict(auroc=float("nan"), z=0.0, null_sd=0.02, null_mean=0.5))
                        _ffn_mats.append(np.zeros((T, P)))
                        continue
                    Xp = torch.stack([reps_n[g] for g in have])
                    cols_ = [col[s_] for s_ in pool if scv.get(s_) in reps_n]
                    S = np.full((T, P), np.nan)
                    for t_, r_ in row.items():
                        tid = scv.get(t_)
                        if tid not in reps_n:
                            continue
                        X1 = reps_n[tid].unsqueeze(0).expand(Xp.shape[0], -1)
                        S[r_, cols_] = ad.ffn_interaction(Li, X1, Xp)
                    _ffn_mats.append(S)
                    ffn_layers.append(dict(auroc=float('nan'), z=0.0, null_sd=0.02, null_mean=0.5) if args.dump_only else score(np.nan_to_num(S), s2, rng))
                fe = layer_excess(ffn_layers)
                out[label]["ffn"] = {"2d": fe}
                print(f"[xa] {label}: FFN 2-D EXCESS {fe['excess']:+.4f} (best {fe['best']:.4f} "
                      f"L{fe['best_layer']} z={fe['z_at_best']:+.2f} vs E[best of {fe['n_layers']}]="
                      f"{fe['null_max_expected']:.4f}; {fe['layers_z_gt2']}/{fe['n_layers']} z>2)", flush=True)
                _saved["ffn"] = np.stack([np.nan_to_num(m) for m in _ffn_mats])
            except Exception as e:
                print(f"[xa] {label}: FFN FAILED {type(e).__name__} {str(e)[:90]}", flush=True)
        try:
            _saved["cosine"] = Scos
        except Exception:
            pass
        np.savez_compressed(os.path.join(_mdir, f"{label}.npz"), **_saved)
        print(f"[xa] {label}: matrices -> mats/{label}.npz", flush=True)
        print(f"[xa] {label}: 2-D EXCESS {e2['excess']:+.4f} (best {e2['best']:.4f} L{e2['best_layer']} "
              f"z={e2['z_at_best']:+.2f} vs E[best of {e2['n_layers']}]={e2['null_max_expected']:.4f}; "
              f"{e2['layers_z_gt2']}/{e2['n_layers']} layers z>2)  [1-D excess {e1['excess']:+.4f}]",
              flush=True)
        json.dump(out, open(args.out, "w"), indent=1)
        del ad
    print(f"\n[xa] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
