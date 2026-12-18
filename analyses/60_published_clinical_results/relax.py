"""Relaxation sensitivity value (manuscript Sec 2.4 / S-M13). numpy-free core."""
import math
T2IN, T2EN = 82.5, 52.0   # ms, control compartmental T2

def logit(p):
    return math.log(p / (1.0 - p))

def row(ndi_ctrl, ndi_pat, te_ms, t2in=T2IN, t2en=T2EN):
    d = logit(ndi_pat) - logit(ndi_ctrl)
    s = d / (te_ms / 1000.0)                      # s^-1
    inv_en = 1000.0 / t2en + s                    # s^-1
    ext = ((1000.0 / inv_en) / t2en - 1.0) * 100.0 if inv_en > 0 else None
    delta = 1000.0 / t2en - 1000.0 / t2in
    invk = 1.0 + s / delta
    both = (1.0 / invk - 1.0) * 100.0 if invk > 0 else None
    return dict(d=d, d_per_TE=s, ext_pct=ext, both_pct=both)
