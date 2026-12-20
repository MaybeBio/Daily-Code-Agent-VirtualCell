"""Master Statistical Suite & True 3-Assay Leave-One-Assay-Out (LOAO) Evaluation.

Covers ALL 5 CellGemma-E4B splits (215 real conditions across 3 cell lines & 2 perturbation modalities):
  1. norman/both_genes_seen    (N=36, K562 CRISPRa, prior_mode=additive)
  2. norman/both_genes_unseen  (N=10, K562 CRISPRa, prior_mode=mean_global)
  3. norman/one_gene_seen      (N=89, K562 CRISPRa, prior_mode=cell)
  4. nadig_hepg2/unseen_gene   (N=40, HepG2 CRISPRi, prior_mode=cell)
  5. nadig_jurkat/unseen_gene  (N=40, Jurkat T-cell CRISPRi, prior_mode=cell)

Experiments:
  A. Paired Wilcoxon Signed-Rank Test + Benjamini-Hochberg FDR across all 215 conditions
     (Occ m=32 vs Step-1 m=1, for both LogRatio and LogitDiff, Total DEG and Residual DEG).
  B. True Multi-Source 3-Assay LOAO (all sharing prior_mode="cell", task_slot=2):
     - Train on 2 source assays -> Zero-Shot Test on the 3rd held-out unseen cell line!
     - All 3 rotations:
       (1) HepG2 + Jurkat  -> Norman K562 (one_gene_seen, N=89; cross-cell-line & cross-modality CRISPRi->CRISPRa!)
       (2) Norman + Jurkat -> HepG2       (unseen_gene, N=40; cross-cell-line!)
       (3) Norman + HepG2  -> Jurkat      (unseen_gene, N=40; cross-cell-line!)
     - Compares: Prior Only, Zero-Shot Occ (m=32), LOAO No-FiLM, LOAO Control-Set FiLM,
       LOAO Control-Set FiLM + ScaleNorm, and In-Domain 4-Fold CV Oracle (3 seeds each).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import torch
from scipy.stats import wilcoxon
from sklearn.metrics import average_precision_score, roc_auc_score

sys.path.insert(0, ".")
from module2_film_readout import (
    ControlSetFiLMReadout,
    build_gene_features,
    combined_loss,
    compute_assay_context,
    eval_predictions,
)


def load_cache(path: str, pmi_center: bool = False) -> dict:
    d = np.load(path)
    Pp = d["p_plus"].astype(np.float32)
    Pm = d["p_minus"].astype(np.float32)
    Lp = d["logit_plus"].astype(np.float32)
    Lm = d["logit_minus"].astype(np.float32)
    H = d["h_last"].astype(np.float32)
    TD = d["true_delta"].astype(np.float32)
    PD = d["prior_delta"].astype(np.float32)
    TR = d["true_res"].astype(np.float32)
    C = d["ctrls"].astype(np.float32)
    base = np.maximum(0.0, C + PD)
    X = build_gene_features(Pp, Pm, Lp, Lm, C, PD, pmi_center=pmi_center)
    assay_ctx = compute_assay_context(C)
    Op_g95 = d["Op_g95"].astype(np.float32) if "Op_g95" in d else None
    Om_g95 = d["Om_g95"].astype(np.float32) if "Om_g95" in d else None
    return {
        "X": X,
        "base": base,
        "H": H,
        "TD": TD,
        "PD": PD,
        "TR": TR,
        "C": C,
        "Pp": Pp,
        "Pm": Pm,
        "Lp": Lp,
        "Lm": Lm,
        "Op_g95": Op_g95,
        "Om_g95": Om_g95,
        "assay_ctx": assay_ctx,
    }


def subset_ds(ds: dict, idxs: np.ndarray) -> dict:
    return {
        k: (v[idxs] if isinstance(v, np.ndarray) and v.ndim >= 2 and v.shape[0] == ds["X"].shape[0] else v)
        for k, v in ds.items()
    }


def per_cond_auc(score_mat: np.ndarray, truth_mat: np.ndarray, top_k: int = 100) -> np.ndarray:
    out = []
    G = truth_mat.shape[1]
    for i in range(truth_mat.shape[0]):
        sc, tr = score_mat[i], truth_mat[i]
        ui = np.argsort(tr)[-top_k:]
        di = np.argsort(tr)[:top_k]
        yu = np.zeros(G, dtype=np.int32)
        yu[ui] = 1
        yd = np.zeros(G, dtype=np.int32)
        yd[di] = 1
        out.append(0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc)))
    return np.array(out, dtype=np.float64)


def run_wilcoxon_all(entries: list[tuple[str, str, str]]) -> dict:
    print("================ MASTER PAIRED WILCOXON SUITE (OCC m=32 vs STEP-1 m=1) ================")
    stats_out = {}
    pvals, keys = [], []
    total_n = 0
    total_wins_lr = 0
    for name, path, mode in entries:
        if not Path(path).exists():
            print(f"  [SKIP missing] {name}: {path}")
            continue
        d = np.load(path)
        Lp = d["logit_plus"].astype(np.float32)
        Lm = d["logit_minus"].astype(np.float32)
        Pp = d["p_plus"].astype(np.float32)
        Pm = d["p_minus"].astype(np.float32)
        TD = d["true_delta"].astype(np.float32)
        TR = d["true_res"].astype(np.float32)
        N = TD.shape[0]
        total_n += N

        disc32 = (0.95 ** np.arange(Pp.shape[1], dtype=np.float32))[None, :, None]
        lr1 = np.log((Pp[:, 0, :] + 1e-8) / (Pm[:, 0, :] + 1e-8))
        if "Op_g95" in d:
            lr32 = np.log((d["Op_g95"].astype(np.float32) + 1e-8) / (d["Om_g95"].astype(np.float32) + 1e-8))
        else:
            lr32 = np.log((np.sum(disc32 * Pp, axis=1) + 1e-8) / (np.sum(disc32 * Pm, axis=1) + 1e-8))
        lg1 = Lp[:, 0, :] - Lm[:, 0, :]
        lg32 = np.mean(Lp - Lm, axis=1)

        targets = [("total_DEG", TD)] if mode == "total" else [("total_DEG", TD), ("residual_DEG", TR)]
        for tname, Tmat in targets:
            a1 = per_cond_auc(lr1, Tmat)
            a32 = per_cond_auc(lr32, Tmat)
            _, p = wilcoxon(a32, a1, alternative="greater")
            wins = int(np.sum(a32 > a1))
            if tname == "total_DEG":
                total_wins_lr += wins
            key = f"{name} | {tname} (LogRatio)"
            stats_out[key] = {
                "N": N,
                "m1": float(a1.mean()),
                "m32": float(a32.mean()),
                "delta": float((a32 - a1).mean()),
                "wins": wins,
                "win_rate": float(wins / N),
                "p_raw": float(p),
            }
            pvals.append(p)
            keys.append(key)

            b1 = per_cond_auc(lg1, Tmat)
            b32 = per_cond_auc(lg32, Tmat)
            _, p_lg = wilcoxon(b32, b1, alternative="greater")
            wins_lg = int(np.sum(b32 > b1))
            key2 = f"{name} | {tname} (LogitDiff)"
            stats_out[key2] = {
                "N": N,
                "m1": float(b1.mean()),
                "m32": float(b32.mean()),
                "delta": float((b32 - b1).mean()),
                "wins": wins_lg,
                "win_rate": float(wins_lg / N),
                "p_raw": float(p_lg),
            }
            pvals.append(p_lg)
            keys.append(key2)

    m_tests = len(pvals)
    order = np.argsort(pvals)
    bh = np.empty(m_tests)
    prev = 1.0
    for rank_rev, idx in enumerate(order[::-1]):
        rk = m_tests - rank_rev
        val = min(prev, pvals[idx] * m_tests / rk)
        bh[idx] = val
        prev = val
    for k, q in zip(keys, bh):
        stats_out[k]["p_bh"] = float(q)
        s = stats_out[k]
        print(
            f"  {k:58s} | m1={s['m1']:.4f} -> m32={s['m32']:.4f} ({s['delta']:+.4f}) "
            f"win={s['wins']:2d}/{s['N']:2d} ({s['win_rate']*100:5.1f}%)  p_BH={s['p_bh']:.2e}"
        )
    print(f"  >>> AGGREGATE TOTAL-DEG WIN RATE (LogRatio m=32 vs m=1): {total_wins_lr}/{total_n} ({100.0*total_wins_lr/max(total_n,1):.1f}%)")
    stats_out["_aggregate"] = {"total_n": total_n, "total_wins_lr_total_deg": total_wins_lr}
    return stats_out


def train_multi_assay(
    train_sets: list[dict],
    use_film: bool = True,
    epochs: int = 25,
    lr: float = 3e-3,
    seed: int = 42,
) -> ControlSetFiLMReadout:
    torch.manual_seed(seed)
    np.random.seed(seed)
    in_dim = train_sets[0]["X"].shape[-1]
    model = ControlSetFiLMReadout(in_dim=in_dim, assay_dim=12, h_dim=0, hidden=48, use_film=use_film)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=1e-2)

    steps_per_ep = 6
    model.train()
    for _ in range(epochs):
        for _ in range(steps_per_ep):
            for ds in train_sets:
                N, G, _ = ds["X"].shape
                idx = np.random.choice(N, size=min(12, N), replace=False)
                B = len(idx)
                top_g = np.unique(np.concatenate([np.argsort(np.abs(ds["TR"][i]))[-128:] for i in idx]))
                rem = np.random.choice(G, size=min(1024, G), replace=False)
                g_sub = np.unique(np.concatenate([top_g, rem]))

                xb = torch.tensor(ds["X"][idx][:, g_sub, :], dtype=torch.float32)
                bb = torch.tensor(ds["base"][idx][:, g_sub], dtype=torch.float32)
                yb = torch.tensor(ds["TR"][idx][:, g_sub], dtype=torch.float32)
                cb = torch.tensor(ds["assay_ctx"], dtype=torch.float32).unsqueeze(0).expand(B, -1)

                opt.zero_grad()
                pred = model(xb, bb, cb, None)
                loss = combined_loss(pred, yb, lambda_rank=0.35)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
                opt.step()
    model.eval()
    return model


@torch.no_grad()
def predict_ds(model: ControlSetFiLMReadout, ds: dict) -> np.ndarray:
    N = ds["X"].shape[0]
    ctx_t = torch.tensor(ds["assay_ctx"], dtype=torch.float32).unsqueeze(0)
    preds = []
    for i in range(N):
        xb = torch.tensor(ds["X"][i : i + 1], dtype=torch.float32)
        bb = torch.tensor(ds["base"][i : i + 1], dtype=torch.float32)
        preds.append(model(xb, bb, ctx_t, None).numpy()[0])
    return np.stack(preds)


def zero_shot_occ_pred(ds: dict, c_scale: float = 0.25) -> np.ndarray:
    if ds["Op_g95"] is not None:
        Op, Om = ds["Op_g95"], ds["Om_g95"]
    else:
        disc = (0.95 ** np.arange(ds["Pp"].shape[1], dtype=np.float32))[None, :, None]
        Op = np.sum(disc * ds["Pp"], axis=1)
        Om = np.sum(disc * ds["Pm"], axis=1)
    lr = np.log((Op + 1e-8) / (Om + 1e-8))
    if lr.shape[0] >= 30:
        lr = lr - lr.mean(axis=0, keepdims=True)
    return lr * (c_scale * np.std(ds["PD"], axis=1, keepdims=True) / (np.std(lr, axis=1, keepdims=True) + 1e-8))


def scale_norm(raw: np.ndarray, pd: np.ndarray, c_scale: float = 0.35) -> np.ndarray:
    return raw * (c_scale * np.std(pd, axis=1, keepdims=True) / (np.std(raw, axis=1, keepdims=True) + 1e-8))


def run_3assay_loao(assay_paths: dict[str, str]) -> dict:
    print("\n================ TRUE 3-ASSAY LEAVE-ONE-ASSAY-OUT (prior_mode='cell') ================", flush=True)
    loaded_pmi = {}
    for name, path in assay_paths.items():
        if not Path(path).exists():
            print(f"  [ERROR] Missing assay cache for {name}: {path}")
            return {}
        loaded_pmi[name] = load_cache(path, pmi_center=True)
        ctx = loaded_pmi[name]["assay_ctx"]
        print(f"  Loaded {name:16s}: N={loaded_pmi[name]['X'].shape[0]:2d}, G={loaded_pmi[name]['X'].shape[1]:5d}, sparsity={ctx[7]:.3f}, std_all={ctx[9]:.3f}, q95={ctx[5]:.2f}", flush=True)

    results = {}
    names = list(assay_paths.keys())
    for target in names:
        sources = [n for n in names if n != target]
        print(f"\n--- LOAO TARGET: {target} (Zero-Shot from {' + '.join(sources)}) ---")
        tgt_ds = loaded_pmi[target]
        src_sets = [loaded_pmi[s] for s in sources]

        # 1. Prior Only
        ev_prior = eval_predictions(np.zeros_like(tgt_ds["PD"]), tgt_ds["PD"], tgt_ds["TD"])
        print(f"  {'Prior Only (Mean Shift)':34s} | P_Δ={ev_prior['pearson_delta']:.4f}  r2@20={ev_prior['r2_20']:.4f}  r2@100={ev_prior['r2_100']:.4f}  AUC_tot={ev_prior['auc_dir_total']:.4f}  AUC_res={ev_prior['auc_dir_res']:.4f}  PR_res={ev_prior['pr_dir_res']:.4f}")

        # 2. Zero-Shot Occ (m=32, no readout weights)
        ev_zs = eval_predictions(zero_shot_occ_pred(tgt_ds, c_scale=0.30), tgt_ds["PD"], tgt_ds["TD"])
        print(f"  {'Zero-Shot Occ (m=32, no weights)':34s} | P_Δ={ev_zs['pearson_delta']:.4f}  r2@20={ev_zs['r2_20']:.4f}  r2@100={ev_zs['r2_100']:.4f}  AUC_tot={ev_zs['auc_dir_total']:.4f}  AUC_res={ev_zs['auc_dir_res']:.4f}  PR_res={ev_zs['pr_dir_res']:.4f}")

        tgt_res = {"prior": ev_prior, "zero_shot_occ": ev_zs}

        # 3. LOAO No-FiLM vs LOAO Control-Set FiLM (raw & ScaleNorm, 3 seeds)
        for label, use_film in [("LOAO No-FiLM (Raw)", False), ("LOAO Control-Set FiLM (Raw)", True)]:
            evs_raw, evs_sn = [], []
            for sd in (42, 43, 44):
                m = train_multi_assay(src_sets, use_film=use_film, epochs=25, lr=3e-3, seed=sd)
                pr = predict_ds(m, tgt_ds)
                evs_raw.append(eval_predictions(pr, tgt_ds["PD"], tgt_ds["TD"]))
                evs_sn.append(eval_predictions(scale_norm(pr, tgt_ds["PD"], c_scale=0.35), tgt_ds["PD"], tgt_ds["TD"]))
            for tag, evs in [(label, evs_raw), (label.replace("(Raw)", "(+ScaleNorm)"), evs_sn)]:
                avg = {k: float(np.mean([e[k] for e in evs])) for k in evs[0]}
                std = {k: float(np.std([e[k] for e in evs])) for k in evs[0]}
                print(
                    f"  {tag:34s} | P_Δ={avg['pearson_delta']:.4f}±{std['pearson_delta']:.4f}  "
                    f"r2@20={avg['r2_20']:.4f}  r2@100={avg['r2_100']:.4f}  "
                    f"AUC_tot={avg['auc_dir_total']:.4f}  AUC_res={avg['auc_dir_res']:.4f}  PR_res={avg['pr_dir_res']:.4f}"
                )
                tgt_res[tag] = {"mean": avg, "std": std}

        # 4. In-Domain 4-Fold CV Oracle on target assay
        folds = np.array_split(np.arange(tgt_ds["X"].shape[0]), 4)
        oof = np.zeros_like(tgt_ds["TR"])
        for fi in range(4):
            vi = folds[fi]
            ti = np.concatenate([folds[j] for j in range(4) if j != fi])
            m = train_multi_assay([subset_ds(tgt_ds, ti)], use_film=True, epochs=25, lr=3e-3, seed=42 + fi)
            oof[vi] = predict_ds(m, subset_ds(tgt_ds, vi))
        ev_ora = eval_predictions(oof, tgt_ds["PD"], tgt_ds["TD"])
        print(f"  {'In-Domain 4-Fold CV Oracle':34s} | P_Δ={ev_ora['pearson_delta']:.4f}  r2@20={ev_ora['r2_20']:.4f}  r2@100={ev_ora['r2_100']:.4f}  AUC_tot={ev_ora['auc_dir_total']:.4f}  AUC_res={ev_ora['auc_dir_res']:.4f}  PR_res={ev_ora['pr_dir_res']:.4f}")
        tgt_res["in_domain_oracle"] = ev_ora

        results[target] = tgt_res
    return results


if __name__ == "__main__":
    all_entries = [
        ("norman/both_genes_seen (N=36)", "./norman_seen_cache.npz", "total"),
        ("norman/both_genes_unseen (N=10)", "./norman_unseen_cache.npz", "both"),
        ("norman/one_gene_seen (N=89)", "./norman_one_gene_seen_cache.npz", "both"),
        ("nadig_hepg2/unseen_gene (N=40)", "./results_hepg2_m3/hepg2_m3_out/hepg2_cache.npz", "both"),
        ("nadig_jurkat/unseen_gene (N=40)", "./results_jurkat/jurkat_out/jurkat_cache.npz", "both"),
    ]
    wilc = run_wilcoxon_all(all_entries)
    loao = run_3assay_loao(
        {
            "Norman_K562": "./norman_one_gene_seen_cache.npz",
            "Nadig_HepG2": "./results_hepg2_m3/hepg2_m3_out/hepg2_cache.npz",
            "Nadig_Jurkat": "./results_jurkat/jurkat_out/jurkat_cache.npz",
        }
    )
    out_path = Path("./final_3assay_loao_and_wilcoxon.json")
    out_path.write_text(json.dumps({"wilcoxon": wilc, "loao_3assay": loao}, indent=2))
    print(f"\nSaved complete 215-condition Wilcoxon + 3-assay LOAO results to {out_path}")
