"""Spatial diagnostics in metres, with no interpolation across missing cells."""
import numpy as np
import pandas as pd
from scipy.signal import correlate

from pipeline.drivers_models import SEED


def lattice(xy):
    xy = np.asarray(xy)
    if len(xy) == 0 or not np.isfinite(xy).all():
        raise ValueError("Missing grid")
    centred = (xy - xy.min(axis=0))/100
    if not np.equal(centred, np.round(centred)).all() or len(np.unique(xy, axis=0)) != len(xy):
        raise ValueError("Duplicate or misaligned 100 m centres")
    x, y = centred.astype(int).T
    return x, y, (y.max()+1, x.max()+1)


def rook(xy, groups=None):
    x, y, shape = lattice(xy)
    idx = np.full(shape, -1)
    idx[y, x] = np.arange(len(x))
    lhs = np.r_[idx[:, :-1].ravel(), idx[:-1, :].ravel()]
    rhs = np.r_[idx[:, 1:].ravel(), idx[1:, :].ravel()]
    ok = (lhs >= 0) & (rhs >= 0)
    if groups is not None:
        g = np.asarray(groups)
        ok &= g[lhs] == g[rhs]
    return lhs[ok], rhs[ok]


def moran(errors, edges, permutations=999, seed=SEED):
    a, b = edges
    ids, inverse = np.unique(np.r_[a, b], return_inverse=True)
    n = len(ids)
    result = {"connected": n, "isolates": len(errors)-n, "edges": len(a),
              "I": None, "null_I": None, "p_upper": None, "permutations": permutations}
    if n < 2:
        return result
    z = np.asarray(errors, float)[ids]
    if not np.isfinite(z).all():
        raise ValueError("Missing residual")
    z -= z.mean()
    if (z*z).sum() == 0:
        return result
    f = n/(len(a)*(z*z).sum())
    left, right = np.split(inverse, 2)
    def statistic(v):
        return float(f*np.sum(v[left]*v[right]))
    obs = statistic(z)
    result.update(I=obs, null_I=-1/(n-1))
    if permutations:
        rng = np.random.default_rng(seed)
        exceed = sum(statistic(rng.permutation(z)) >= obs-1e-14 for _ in range(permutations))
        result["p_upper"] = (1+exceed)/(1+permutations)
    return result


def holm(p):
    p = np.asarray(p, float)
    if not np.isfinite(p).all() or not ((p >= 0) & (p <= 1)).all():
        raise ValueError("Invalid probabilities")
    order = np.argsort(p)
    adjusted = np.empty_like(p)
    adjusted[order] = np.minimum(1, np.maximum.accumulate(p[order]*np.arange(len(p), 0, -1)))
    return adjusted


def variogram(xy, errors, maximum=10000):
    """Exact pair counts on the observed lattice, via non-circular correlations."""
    x, y, shape = lattice(xy)
    if not np.isfinite(errors).all():
        raise ValueError("Missing residual")
    mask, z = np.zeros(shape), np.zeros(shape)
    mask[y, x], z[y, x] = 1., errors
    def corr(a, b):
        return correlate(a, b, mode="full", method="fft")
    count = np.rint(corr(mask, mask)).astype(np.int64)
    terms = corr(z*z, mask)
    sums = .5*(terms+terms[::-1, ::-1])-corr(z, z)
    dy, dx = np.indices(count.shape)
    dy -= shape[0]-1
    dx -= shape[1]-1
    distance = 100*np.hypot(dx, dy)
    selected = ((dy > 0) | ((dy == 0) & (dx > 0))) & (count > 0) & (distance <= maximum)
    bins = np.ceil(distance[selected]/100).astype(int)
    totals = np.bincount(bins, weights=count[selected]).astype(int)
    numerator = np.bincount(bins, weights=sums[selected])
    weighted = np.bincount(bins, weights=distance[selected]*count[selected])
    return [{"upper_m": int(i*100), "mean_m": weighted[i]/totals[i], "pairs": int(totals[i]),
             "gamma": max(0., numerator[i]/totals[i])} for i in np.flatnonzero(totals)]


def intervals(xy, actual, pred, width, repetitions=2000):
    """Paired cluster bootstrap. Model fitting and observation dates remain fixed."""
    _, ids = np.unique(np.asarray(xy)//width, axis=0, return_inverse=True)
    ids = ids.ravel()
    err = np.asarray(pred)-actual
    counts = np.bincount(ids)
    out = {"width": width, "regions": len(counts), "regions30": int((counts >= 30).sum())}
    rng = np.random.default_rng(SEED+width)
    draw = rng.integers(len(counts), size=(repetitions, len(counts)))
    n = counts[draw].sum(axis=1)
    def total(v):
        return np.bincount(ids, weights=v)[draw].sum(axis=1)
    mae = total(abs(err))/n
    stats = {"mae": mae, "bias": total(err)/n, "rmse": np.sqrt(total(err**2)/n),
             "gain": total(abs(actual))/n-mae}
    for k, v in stats.items():
        out[k+"_lo"], out[k+"_hi"] = np.quantile(v, [.025, .975])
    return out
