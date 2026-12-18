"""A2 — per-pair slopes · leave one pair out (exploratory)."""
import common as C, pipeline as P, numpy as np, json
Sx, _ = C.wong_slopes("COMMON", 0); beta = Sx.mean(0)
subs, A = C.load_onh((0,)); by = C.onh_design(); pt = C.pair_table(by)
tup = lambda p: (p["long"], p["short"], p["dTE"], p["n_common"])
b_ = [tup(p) for p in pt if p["dTE"] >= 4 and p["same_vendor"]]; a_ = [tup(p) for p in pt if p["dTE"] > 0]
out = {}
def per(pairs):
    r = []
    for p in pairs:
        D = P.deltas(A[0], [p], np.ones(len(subs)))
        r.append(dict(long=p[0], short=p[1], dTE=p[2], n_common=p[3], b=C.slope_b(D, np.array([p[2]]), beta), spearman=C.spearman_mean(D, beta)))
    return r
out["per_pair_b_subset"] = per(b_); out["per_pair_a_subset"] = per(a_)
loo = []
for i in range(len(b_)):
    pp = [p for j, p in enumerate(b_) if j != i]
    loo.append(dict(left_out=f"{b_[i][0]}-{b_[i][1]}", b=C.slope_b(P.deltas(A[0], pp, np.ones(len(subs))), np.array([p[2] for p in pp]), beta)))
out["leave_one_pair_out_b"] = loo
# weight contribution: share of n_k dTE^2 Sxx_k
D = P.deltas(A[0], b_, np.ones(len(subs))); n, sxy, sxx = P.sxy_sxx(D, beta); t = np.array([p[2] for p in b_])
w = n * t * t * sxx; out["weight_share_b_subset"] = dict(zip([f"{p[0]}-{p[1]}" for p in b_], map(float, w / w.sum())))
(C.OUT / "extra_results.json").write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))
