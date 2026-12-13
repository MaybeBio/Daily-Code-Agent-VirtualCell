"""Spearman with TIES AVERAGED, and its partial. Separate module on purpose.

The `spearman` of `chemistry_for_real.py` uses `argsort` of `argsort`, which breaks ties by
position in the array. In the raw chemistry statistic it makes almost no difference (2 ties out of 66: +0,3812
versus +0.3822), but `signature size` values are integers with many ties and the partial moved from
+0,365 to +0,415 depending on the order. Fixed on 06/12/2026.

It lives here, and not inside `chemistry_pairs.py`, because importing it from there re-ran the
whole analysis (and rewrote `results/chemistry_pairs.json`) every time another script needed it.
"""
import numpy as np


def rangos(v):
    """Ranks from 1 to n, averaging ties."""
    v = np.asarray(v, float)
    o = np.argsort(v, kind='stable')
    r = np.empty(len(v))
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[o[j + 1]] == v[o[i]]:
            j += 1
        r[o[i:j + 1]] = (i + j) / 2.0 + 1
        i = j + 1
    return r


def spearman(x, y):
    rx, ry = rangos(x), rangos(y)
    rx = rx - rx.mean(); ry = ry - ry.mean()
    d = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
    return float((rx * ry).sum() / d) if d else 0.0


def parcial(x, y, zs):
    """Partial Spearman of x with y removing the covariates `zs`, by rank residuals."""
    Z = np.column_stack([np.ones(len(x))] + [rangos(z) for z in zs])
    res = lambda a: a - Z @ np.linalg.lstsq(Z, a, rcond=None)[0]
    return spearman(res(rangos(x)), res(rangos(y)))
