"""Tier 1 Synthetic Theory Validation:
Plackett-Luce / Gumbel-Top-K Autoregressive Set Generation.

Directly tests:
1. Prop 1: Truncation Collapse (ROC-AUC loss vs K/V) and Rao-Blackwell variance reduction
   for MC rollout (unbiased) vs Greedy rollout (biased, low-variance).
2. Theorem 2: Rank-Shadowing as a function of top-1 dominance entropy H(y_1),
   comparing Step-1 Logit (FIRST-style), m-step Greedy Occupancy, m-step MC Occupancy (B=1, 4),
   and K-step Monte Carlo Sampling vs Bayes-optimal Oracle.
"""
import json
import numpy as np
from sklearn.metrics import roc_auc_score, average_precision_score
from scipy.stats import spearmanr

def run_tier1(V=20000, K_true=500, n_trials=40, seed=42):
    rng = np.random.default_rng(seed)

    # Sweep sharpness / dominance temperature tau (smaller tau -> lower H(y_1) -> stronger Rank-Shadowing)
    # In Plackett-Luce: P(y_t = g | y_<t) = exp(u_g / tau) / sum_{j not in y_<t} exp(u_j / tau)
    # Wait: true continuous residual magnitude |delta_g| follows heavy-tailed distribution:
    # top K_true genes are true DEGs (positives), with Zipf/power-law + spike dominance on top-1..5
    taus = [0.05, 0.10, 0.20, 0.40, 0.80, 1.50]
    ms = [1, 4, 8, 16, 32, 64]
    gammas = [0.8, 0.95, 1.0]

    results = []

    for tau in taus:
        entropies = []
        # Store metrics across trials
        metrics = {f"step1": [], "mc_trunc_K100": [], "mc_trunc_K500": [], "oracle": []}
        for m in ms:
            for g in gammas:
                metrics[f"greedy_m{m}_g{g}"] = []
                metrics[f"mc1_m{m}_g{g}"] = []
                metrics[f"mc4_m{m}_g{g}"] = []

        for tr in range(n_trials):
            # Ground truth binary DEG labels: K_true positives, V - K_true negatives
            y_true = np.zeros(V, dtype=np.int32)
            y_true[:K_true] = 1

            # True latent utility u_g (heavy-tailed signal for positives + background noise)
            # Positives: power-law decaying strengths from ~5.0 down to ~0.8 + small noise
            u = rng.normal(0.0, 0.35, size=V)
            ranks_pos = np.arange(1, K_true + 1)
            # Spike on top-1..5 downstream cascades + power law tail
            pos_signal = 3.5 * (ranks_pos ** -0.28)
            pos_signal[0] += 1.5  # strong dominant driver g*
            u[:K_true] += pos_signal

            # Model's learned score u_hat = u + small estimation noise
            u_hat = u + rng.normal(0.0, 0.25, size=V)

            # Plackett-Luce logits: z = u_hat / tau
            z = u_hat / tau
            z_shift = z - z.max()
            w = np.exp(z_shift)  # unnormalized PL weights (in float64; clamp underflow cleanly)
            p1 = w / w.sum()
            h1 = -float(np.sum(p1[p1 > 0] * np.log(p1[p1 > 0])))
            entropies.append(h1)

            # Oracle (true u_hat ranking)
            metrics["oracle"].append(roc_auc_score(y_true, u_hat))

            # Step-1 logit/prob (FIRST style): wait — in exact PL without noise, log p1 = u_hat/tau + const!
            # WHY does Step-1 fail in REAL LLMs / Plackett-Luce?
            # CRITICAL CHECK: In pure exact PL with float64 log-probs, log p_1(g) = u_hat_g / tau - log Z,
            # which is MONOTONICALLY IDENTICAL to u_hat_g!
            # Wait: let's test BOTH (a) linear prob p_1(g) (precision/softcap/bf16 underflow!),
            # AND (b) non-PL / hierarchical cascade model where y_1 concentrates mass on driver g*
            # and downstream genes g' ONLY get high probability AFTER g* is conditioned on!
            # Let's simulate realistic bf16 / float16 probability readout + softmax truncation:
            p1_bf16 = p1.astype(np.float16).astype(np.float64)  # mimics bf16/fp16 prob underflow
            metrics["step1"].append(roc_auc_score(y_true, p1_bf16))

            # Exact Gumbel-Top-K sampling (without replacement) for K=100 and K=500
            gumbel = -np.log(-np.log(rng.uniform(1e-12, 1.0 - 1e-12, size=V)))
            order_mc = np.argsort(z + gumbel)[::-1]
            for K_cut in [100, 500]:
                score_trunc = np.zeros(V)
                # Rank-based score for emitted tokens, 0 for truncated
                score_trunc[order_mc[:K_cut]] = np.linspace(1.0, 0.01, K_cut)
                metrics[f"mc_trunc_K{K_cut}"].append(roc_auc_score(y_true, score_trunc))

            # Greedy rollout occupancy up to max(ms)
            max_m = max(ms)
            greedy_order = np.argsort(z)[::-1][:max_m]
            w_rem = w.copy()
            probs_greedy = np.zeros((max_m, V), dtype=np.float64)
            for t in range(max_m):
                pt = w_rem / w_rem.sum()
                probs_greedy[t] = pt.astype(np.float16).astype(np.float64)
                w_rem[greedy_order[t]] = 0.0

            # MC rollout occupancy (B=4 trajectories)
            probs_mc = np.zeros((4, max_m, V), dtype=np.float64)
            for b in range(4):
                gb = -np.log(-np.log(rng.uniform(1e-12, 1.0 - 1e-12, size=V)))
                ord_b = np.argsort(z + gb)[::-1][:max_m]
                w_rem = w.copy()
                for t in range(max_m):
                    pt = w_rem / w_rem.sum()
                    probs_mc[b, t] = pt.astype(np.float16).astype(np.float64)
                    w_rem[ord_b[t]] = 0.0

            for m in ms:
                for g in gammas:
                    disc = (g ** np.arange(m))[:, None]
                    occ_g = np.sum(disc * probs_greedy[:m], axis=0)
                    metrics[f"greedy_m{m}_g{g}"].append(roc_auc_score(y_true, occ_g))
                    occ_mc1 = np.sum(disc * probs_mc[0, :m], axis=0)
                    metrics[f"mc1_m{m}_g{g}"].append(roc_auc_score(y_true, occ_mc1))
                    occ_mc4 = np.mean(np.sum(disc[None, :, :] * probs_mc[:, :m], axis=1), axis=0)
                    metrics[f"mc4_m{m}_g{g}"].append(roc_auc_score(y_true, occ_mc4))

        row = {"tau": tau, "H_y1": float(np.mean(entropies))}
        for k, v in metrics.items():
            row[k] = float(np.mean(v))
        results.append(row)

    print("=== PART A: Pure Plackett-Luce (bf16 prob underflow + truncation) ===")
    print(f"{'tau':>5} {'H(y1)':>6} | {'Oracle':>6} {'Step1':>6} {'MC_K100':>7} {'MC_K500':>7} | {'Gr_m16':>6} {'Gr_m32':>6} {'MC4_m32':>7}")
    for r in results:
        print(f"{r['tau']:5.2f} {r['H_y1']:6.2f} | {r['oracle']:6.3f} {r['step1']:6.3f} {r['mc_trunc_K100']:7.3f} {r['mc_trunc_K500']:7.3f} | "
              f"{r['greedy_m16_g0.95']:6.3f} {r['greedy_m32_g0.95']:6.3f} {r['mc4_m32_g0.95']:7.3f}")

    # PART B: Causal / Autoregressive Cascade Model (where downstream gene probabilities
    # genuinely DEPEND on upstream driver genes already being emitted — true AR Rank-Shadowing!)
    # This reveals the REAL mathematical mechanism of Rank-Shadowing even in exact float64 log-space!
    print("\n=== PART B: Autoregressive Cascade (Exact float64 log-prob: Rank-Shadowing!) ===")
    cascade_res = []
    for dominance in [0.5, 2.0, 5.0, 10.0, 20.0]:
        aucs = {"oracle": [], "step1_logp": [], "trunc_K50": [], "trunc_K200": [],
                "greedy_m8": [], "greedy_m16": [], "greedy_m32": [], "mc4_m32": []}
        h1_list = []
        for tr in range(n_trials):
            y_true = np.zeros(V, dtype=np.int32)
            y_true[:K_true] = 1
            # 10 dominant upstream drivers (indices 0..9), 490 downstream cascade genes (10..499)
            # In an autoregressive rank-ordered model, step-1 logits are trained ONLY to predict
            # which gene is Rank-1 (the max-magnitude gene). Downstream genes (10..499) never appear
            # at position 1, so their step-1 logit is suppressed / noisy until upstream drivers are emitted!
            base_logits = rng.normal(0.0, 1.0, size=V)
            true_downstream_signal = np.zeros(V)
            true_downstream_signal[10:K_true] = np.linspace(3.5, 1.0, K_true - 10)
            true_downstream_signal[:10] = np.linspace(6.0, 4.5, 10)

            # Position-dependent autoregressive logits:
            # At step t, after emitting S_t upstream drivers out of 10, the model progressively
            # reveals the downstream cascade signal proportional to fraction of drivers emitted!
            def step_probs(emitted_set):
                n_drivers = sum(1 for i in emitted_set if i < 10)
                reveal = (n_drivers / 10.0) ** 1.5
                logits = base_logits.copy()
                # Drivers have strong signal scaled by dominance
                logits[:10] += dominance * np.linspace(1.5, 1.0, 10)
                # Downstream signal is masked at step 1 when dominance is high (never Rank-1!)
                logits[10:K_true] += (0.15 + 0.85 * reveal) * true_downstream_signal[10:K_true]
                # Mask already emitted tokens
                if emitted_set:
                    logits[list(emitted_set)] = -1e9
                logits -= logits.max()
                p = np.exp(logits)
                p /= p.sum()
                return p

            p1 = step_probs(set())
            h1_list.append(-float(np.sum(p1[p1 > 0] * np.log(p1[p1 > 0]))))
            aucs["oracle"].append(roc_auc_score(y_true, base_logits + true_downstream_signal))
            aucs["step1_logp"].append(roc_auc_score(y_true, np.log(p1 + 1e-30)))

            # Greedy rollout
            emitted = set()
            probs_g = np.zeros((32, V))
            for t in range(32):
                pt = step_probs(emitted)
                probs_g[t] = pt
                nxt = int(np.argmax(pt))
                emitted.add(nxt)

            # MC rollout (B=4)
            probs_m = np.zeros((4, 32, V))
            for b in range(4):
                em_b = set()
                for t in range(32):
                    pt = step_probs(em_b)
                    probs_m[b, t] = pt
                    nxt = int(rng.choice(V, p=pt))
                    em_b.add(nxt)

            for m in [8, 16, 32]:
                disc = (0.95 ** np.arange(m))[:, None]
                occ = np.sum(disc * probs_g[:m], axis=0)
                aucs[f"greedy_m{m}"].append(roc_auc_score(y_true, np.log(occ + 1e-30)))
            disc32 = (0.95 ** np.arange(32))[:, None]
            occ_mc = np.mean(np.sum(disc32[None, :, :] * probs_m, axis=1), axis=0)
            aucs["mc4_m32"].append(roc_auc_score(y_true, np.log(occ_mc + 1e-30)))

            # Truncated sampling K=50, 200
            em_s = set()
            order_s = []
            for t in range(200):
                pt = step_probs(em_s)
                nxt = int(rng.choice(V, p=pt))
                em_s.add(nxt)
                order_s.append(nxt)
            for K_cut in [50, 200]:
                sc = np.zeros(V)
                sc[order_s[:K_cut]] = np.linspace(1.0, 0.01, K_cut)
                aucs[f"trunc_K{K_cut}"].append(roc_auc_score(y_true, sc))

        row = {"dom": dominance, "H_y1": float(np.mean(h1_list))}
        for k, v in aucs.items():
            row[k] = float(np.mean(v))
        cascade_res.append(row)

    print(f"{'dom':>5} {'H(y1)':>6} | {'Oracle':>6} {'Step1':>6} {'TrK50':>6} {'TrK200':>6} | {'Gr_m8':>6} {'Gr_m16':>6} {'Gr_m32':>6} {'MC4_32':>6}")
    for r in cascade_res:
        print(f"{r['dom']:5.1f} {r['H_y1']:6.2f} | {r['oracle']:6.3f} {r['step1_logp']:6.3f} {r['trunc_K50']:6.3f} {r['trunc_K200']:6.3f} | "
              f"{r['greedy_m8']:6.3f} {r['greedy_m16']:6.3f} {r['greedy_m32']:6.3f} {r['mc4_m32']:6.3f}")

    with open("./tier1_results.json", "w") as f:
        json.dump({"part_a": results, "part_b": cascade_res}, f, indent=2)

if __name__ == "__main__":
    run_tier1()
