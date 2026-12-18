"""Rician / noncentral-chi noise-floor corrections (pure numpy/scipy). sigma = SD of each of the real and imaginary
Gaussian components (so E[M^2] = A^2 + 2*L*sigma^2 for L-channel sum-of-squares)."""
import numpy as np
from scipy import special as sp

def mean_ratio(a, L=1):
    """E[M]/sigma for true amplitude a = A/sigma (array), noncentral chi with 2L dof."""
    a = np.asarray(a, float)
    if L == 1:
        x = a ** 2 / 4.0
        # e^{-x}[(1+2x) I0(x) + 2x I1(x)] with scaled Bessel
        return np.sqrt(np.pi / 2) * ((1 + 2 * x) * sp.ive(0, x) + 2 * x * sp.ive(1, x))
    lam = a ** 2 / 2.0
    # E[M] for chi (2L dof, scale sigma) at a=0 is sigma*sqrt(2)*Gamma(L+1/2)/Gamma(L); hyp1f1(-1/2;L;0)=1
    return np.sqrt(2.0) * np.exp(sp.gammaln(L + 0.5) - sp.gammaln(L)) * sp.hyp1f1(-0.5, L, -lam)

_TAB = {}
def _table(L):
    if L not in _TAB:
        a = np.concatenate([np.linspace(0, 8, 1601), np.linspace(8.01, 60, 3000)])
        m = mean_ratio(a, L)
        if L > 1:     # hyp1f1 can lose accuracy for large argument: keep the part that is finite and monotone
            ok = np.isfinite(m)
            a, m = a[ok], m[ok]
            keep = np.concatenate([[True], np.diff(m) > 0])
            a, m = a[keep], m[keep]
        _TAB[L] = (a, m)
    return _TAB[L]

def koay_basser(M, sigma, L=1):
    """Single-sample mean-matching inversion: A such that E[M | A, sigma, L] = M (clamped to 0 below the zero-signal mean)."""
    M = np.maximum(np.asarray(M, np.float64), 0.0)
    a, m = _table(L)
    r = M / sigma
    out = np.interp(r, m, a)
    hi = r > m[-1]
    if np.any(hi):
        out = np.where(hi, np.sqrt(np.maximum(r ** 2 - 2 * L, 0.0)), out)
    return (out * sigma).astype(np.float32)

def second_moment(M, sigma, L=1):
    """sqrt(max(M^2 - 2 L sigma^2, 0))."""
    M = np.asarray(M, np.float64)
    return np.sqrt(np.maximum(M ** 2 - 2 * L * sigma ** 2, 0.0)).astype(np.float32)

def correct(M, sigma, method, L=1):
    return {"kb": koay_basser, "m2": second_moment}[method](M, sigma, L)
