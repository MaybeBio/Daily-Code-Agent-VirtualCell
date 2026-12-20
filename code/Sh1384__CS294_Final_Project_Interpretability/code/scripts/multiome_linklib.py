"""Shared helpers for the feature <-> chromatin-score link analyses added after scripts/07_multiome_link.py
(13_chipseq_multiome.py, 07_multiome_pbmc10x_link.py). Same statistics as 07_multiome_link.py:
Spearman pooled; Spearman within strata (ranks inside each stratum, standardised, pooled); the same after
partialling out within-stratum ranks of depth covariates; t-test p -> BH per score kind over features x scores;
per-feature max-T permutation p (score rows shuffled inside strata)."""
import numpy as np
from scipy import stats


def rankz(M):
    r = stats.rankdata(M, axis=0).astype(np.float32)
    r -= r.mean(0)
    sd = r.std(0)
    return r / np.where(sd > 0, sd, np.inf)


def rankz_within(M, strata):
    out = np.zeros(M.shape, np.float32)
    for s in np.unique(strata):
        m = strata == s
        out[m] = rankz(M[m])
    return out


def resid(M, Cw):
    R = M - Cw @ np.linalg.lstsq(Cw, M, rcond=None)[0]
    sd = R.std(0)
    return R / np.where(sd > 1e-6, sd, np.inf)


def bh(pv):
    pv = np.asarray(pv, float).ravel()
    o = np.argsort(pv)
    r = pv[o] * len(pv) / (np.arange(len(pv)) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(len(pv))
    q[o] = np.minimum(r, 1)
    return q


def pval(r, df):
    r = np.clip(r, -0.999999, 0.999999)
    return 2 * stats.t.sf(np.abs(r) * np.sqrt(df / (1 - r * r)), df)


def make_perms(strata, n_perm, seed=0):
    rng = np.random.default_rng(seed)
    perms = []
    for _ in range(n_perm):
        pm = np.arange(len(strata))
        for s in np.unique(strata):
            m = np.where(strata == s)[0]
            pm[m] = rng.permutation(m)
        perms.append(pm)
    return perms


class Scores:
    """Chromatin scores B [n, P] with a `kind` label per column, pre-ranked."""

    def __init__(self, B, kind, names, strata, C, perms):
        self.kind, self.names, self.strata, self.perms = np.asarray(kind), np.asarray(names), strata, perms
        self.N, self.S = len(strata), len(np.unique(strata))
        self.Bp, self.Bw = rankz(B), rankz_within(B, strata)
        self.Cw = rankz_within(C, strata)
        self.Bwa = resid(self.Bw, self.Cw)
        self.kinds = list(dict.fromkeys(self.kind))

    def link(self, A):
        """A [n, K] feature activity (alive columns). Returns dict of [K, P] arrays + per-kind max-T results."""
        N, S = self.N, self.S
        Ap, Aw = rankz(A), rankz_within(A, self.strata)
        Awa = resid(Aw, self.Cw)
        R, Rw, Rwa = (Ap.T @ self.Bp) / N, (Aw.T @ self.Bw) / N, (Awa.T @ self.Bwa) / N
        Pw, Pwa = pval(Rw, N - S - 1), pval(Rwa, N - S - 1 - self.Cw.shape[1])
        Qw, Qwa = np.ones_like(Pw), np.ones_like(Pw)
        for k in self.kinds:
            c = self.kind == k
            Qw[:, c] = bh(Pw[:, c]).reshape(A.shape[1], -1)
            Qwa[:, c] = bh(Pwa[:, c]).reshape(A.shape[1], -1)
        obsmax = {k: np.abs(Rw[:, self.kind == k]).max(1) for k in self.kinds}
        ge = {k: np.zeros(A.shape[1]) for k in self.kinds}
        nullmx = {k: [] for k in self.kinds}
        for pm in self.perms:
            Rn = np.abs((Aw.T @ self.Bw[pm]) / N)
            for k in self.kinds:
                mx = Rn[:, self.kind == k].max(1)
                ge[k] += mx >= obsmax[k]
                nullmx[k].append(mx)
        pmax = {k: (1 + ge[k]) / (1 + len(self.perms)) for k in self.kinds}
        null95 = {k: float(np.quantile(np.concatenate(nullmx[k]), 0.95)) for k in self.kinds}
        return dict(R=R, Rw=Rw, Rwa=Rwa, Pw=Pw, Qw=Qw, Qwa=Qwa, pmax=pmax, null95=null95)

    def method_row(self, L):
        """per-method summary columns for every kind (same definitions as 07_multiome_link.method_summary)."""
        row = {}
        for k in self.kinds:
            c = self.kind == k
            for tag, RR, QQ in (("", L["Rw"], L["Qw"]), ("_adj", L["Rwa"], L["Qwa"])):
                ab = np.abs(RR[:, c])
                ns = (QQ[:, c] < 0.05).sum(1)
                ns10 = ((QQ[:, c] < 0.05) & (ab >= 0.1)).sum(1)
                mx = ab.max(1)
                row.update({f"{k}_frac_sig{tag}": float((ns > 0).mean()), f"{k}_frac_sig_r10{tag}": float((ns10 > 0).mean()),
                            f"{k}_maxrho_q25{tag}": float(np.quantile(mx, .25)), f"{k}_maxrho_median{tag}": float(np.median(mx)),
                            f"{k}_maxrho_q75{tag}": float(np.quantile(mx, .75)), f"{k}_maxrho_max{tag}": float(mx.max()),
                            f"{k}_n_linked_median{tag}": float(np.median(ns[ns > 0])) if (ns > 0).any() else np.nan,
                            f"{k}_frac_scores_linked_median{tag}": float(np.median(ns[ns > 0]) / c.sum()) if (ns > 0).any() else np.nan})
            row[f"{k}_frac_maxT_p05"] = float((L["pmax"][k] < 0.05).mean())
            row[f"{k}_frac_maxT_q05"] = float((bh(L["pmax"][k]) < 0.05).mean())
            row[f"{k}_null95_max_abs_rho"] = L["null95"][k]
            row[f"{k}_n_tested"] = int(c.sum())
        return row
