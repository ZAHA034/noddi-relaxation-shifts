"""PLAN §6 (ii): synthetic recovery of the noise-free TE slope of x. Own NODDI-type forward model + Rician noise at the measured sigma_E2,
S0 = WM-median b0 of each series; AMICO fit (same settings); corrections as in nfcorr. Run with envs/reference python.
-> out/synthetic_control.json"""
import json, os, pathlib, shutil, sys, time
import numpy as np
sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import nflib as L, nfcorr, nfplan as P

STATES = [(0.35, 0.05, 0.20), (0.50, 0.05, 0.30), (0.65, 0.10, 0.15), (0.45, 0.20, 0.40), (0.55, 0.15, 0.25), (0.30, 0.10, 0.50)]
NVOX, NREP = 150, 6
T2 = dict(i=82.5, e=52.0, iso=1000.0)
DPAR, DISO = 1.7e-3, 3.0e-3
CLIP = 1e-4

def fib_sphere(n):
    i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)

def tables(odi, bvals_unique, nu):
    """E_ic(c), E_ec(c) for c = cos(angle between gradient and ODF axis z), Watson ODF with the NODDI kappa; per b. -> dict b -> (cgrid, Eic, Eec)"""
    kappa = 1.0 / np.tan(np.pi * odi / 2.0)
    N = fib_sphere(4000)
    w = np.exp(kappa * N[:, 2] ** 2); w /= w.sum()
    cg = np.linspace(0, 1, 401)
    out = {}
    dperp = DPAR * (1 - nu)
    for b in bvals_unique:
        Eic = np.zeros_like(cg); Eec = np.zeros_like(cg)
        for k, c in enumerate(cg):
            g = np.array([np.sqrt(1 - c ** 2), 0.0, c])
            q = (N @ g) ** 2
            Eic[k] = (w * np.exp(-b * DPAR * q)).sum()
            Eec[k] = (w * np.exp(-b * (dperp + (DPAR - dperp) * q))).sum()
        out[b] = (cg, Eic, Eec)
    return out

def clean_signal(bvals, bvecs, state, te, rng, nvox):
    nu, fiso, odi = state
    tabs = tables(odi, sorted(set(np.round(bvals).astype(int))), nu)
    mu = rng.standard_normal((nvox, 3)); mu /= np.linalg.norm(mu, axis=1, keepdims=True)
    g = bvecs.copy(); nr = np.linalg.norm(g, axis=1); g[nr > 0] /= nr[nr > 0, None]
    c = np.abs(mu @ g.T)                          # (nvox, V)
    Eic = np.ones_like(c); Eec = np.ones_like(c)
    for b in tabs:
        sel = np.round(bvals).astype(int) == b
        cg, a, e = tabs[b]
        Eic[:, sel] = np.interp(c[:, sel], cg, a); Eec[:, sel] = np.interp(c[:, sel], cg, e)
    win = (1 - fiso) * nu * np.exp(-te / T2["i"]); wen = (1 - fiso) * (1 - nu) * np.exp(-te / T2["e"]); wis = fiso * np.exp(-te / T2["iso"])
    Eiso = np.exp(-bvals * DISO)[None, :]
    S = win * Eic + wen * Eec + wis * Eiso
    S0 = win + wen + wis
    return S / S0                                   # b0-normalised (b0 -> 1)

def amico_fit(study, name, vol, bvals, bvecs, nth, first):
    import amico, nibabel as nib
    d = pathlib.Path(study) / name; d.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(vol.astype(np.float32), np.eye(4)), str(d / "DWI.nii.gz"))
    nib.save(nib.Nifti1Image(np.ones(vol.shape[:3], np.uint8), np.eye(4)), str(d / "mask.nii.gz"))
    g = bvecs.copy(); nr = np.linalg.norm(g, axis=1); g[nr > 0] /= nr[nr > 0, None]
    np.savetxt(d / "DWI.scheme", np.c_[g, bvals], fmt="%.6f", header="VERSION: BVECTOR", comments="")
    ae = amico.Evaluation(str(study), name)
    ae.set_config("nthreads", nth); ae.set_config("BLAS_nthreads", 1)
    ae.load_data(dwi_filename="DWI.nii.gz", scheme_filename="DWI.scheme", mask_filename="mask.nii.gz", b0_thr=P.AMICO_B0_THR)
    ae.set_model("NODDI"); ae.model.set(dPar=P.DPAR, dIso=P.DISO)
    ae.generate_kernels(regenerate=first); ae.load_kernels(); ae.fit(); ae.save_results()
    o = d / "AMICO" / "NODDI"
    r = [nib.load(str(o / f"fit_{k}.nii.gz")).get_fdata()[:, 0, 0] for k in ("NDI", "FWF")]
    shutil.rmtree(d)
    return r

def slope(te, x):
    t = np.asarray(te, float) - 97.0
    return float(np.polyfit(t, x, 1)[0])

def main():
    import amico
    nth = int(os.environ.get("NF_AMICO_THREADS", "4"))
    sig = json.loads((L.HERE / "out" / "sigma.json").read_text(encoding="utf-8"))["series"]
    amico.setup()
    rng = np.random.default_rng(20261128)
    conds = ["clean", "unc", "kb_sigma", "kb_2sigma", "kb_half_sigma", "m2_sigma"]
    res = {"design": dict(states=STATES, nvox=NVOX, nrep=NREP, T2=T2, sigma="sigma_E2 measured per series", S0="WM median b0 per series", L=1), "participants": {}}
    for sub in L.SUBJECTS:
        # per TE: ROI-mean x per state, replicate, condition
        X = {c: np.zeros((len(L.TES), len(STATES), NREP)) for c in conds}
        for ti, te in enumerate(L.TES):
            s = f"TE{te}"; base = L.dwi_base(sub, s)
            bv = np.loadtxt(L.logread(str(base) + ".bval", "synthetic: scheme")).ravel()
            bc = np.loadtxt(L.logread(str(base) + ".bvec", "synthetic: scheme")); bc = bc.T if bc.shape[0] == 3 else bc
            sg = sig[sub][s]["sigma_E2"]; S0 = sig[sub][s]["s0_wm_median"]
            study = L.HERE / "wk" / f"synth_{sub}_{s}"
            clean = np.concatenate([clean_signal(bv, bc, st, te, rng, NVOX) for st in STATES])        # (6*NVOX, V)
            tile = np.tile(clean, (NREP, 1))                                                          # rep-major
            Sabs = tile * S0
            n1 = rng.standard_normal(Sabs.shape); n2 = rng.standard_normal(Sabs.shape)
            Mn = np.sqrt((Sabs + sg * n1) ** 2 + (sg * n2) ** 2).astype(np.float32)
            vols = {"clean": Sabs, "unc": Mn, "kb_sigma": nfcorr.koay_basser(Mn, sg, 1), "kb_2sigma": nfcorr.koay_basser(Mn, 2 * sg, 1),
                    "kb_half_sigma": nfcorr.koay_basser(Mn, 0.5 * sg, 1), "m2_sigma": nfcorr.second_moment(Mn, sg, 1)}
            first = True
            for c in conds:
                v = vols[c].reshape(-1, 1, 1, vols[c].shape[-1])
                ndi, fwf = amico_fit(study, c, v, bv, bc, nth, first); first = False
                ndi = ndi.reshape(NREP, len(STATES), NVOX).mean(-1); fwf = fwf.reshape(NREP, len(STATES), NVOX).mean(-1)
                n = np.clip(ndi, CLIP, 1 - CLIP)
                X[c][ti] = np.log(n / (1 - n)).T
            shutil.rmtree(study, ignore_errors=True)
            print(sub, s, "ok", flush=True)
        out = {}
        for c in conds:
            sl = np.array([[slope(L.TES, X[c][:, k, r]) for r in range(NREP)] for k in range(len(STATES))])    # (states, reps)
            out[c] = dict(pooled_slope_per_ms=float(sl.mean()), by_state_per_ms=sl.mean(1).tolist(), pooled_by_rep=sl.mean(0).tolist())
        bt = out["clean"]["pooled_slope_per_ms"]
        err = {c: out[c]["pooled_slope_per_ms"] - bt for c in conds}
        crit = dict(
            c1_truth_positive=bool(bt > 0.003), c1_uncorrected_differs_20pct=bool(abs(err["unc"]) >= 0.2 * abs(bt)),
            c2_kb_removes_half=bool(abs(err["kb_sigma"]) <= 0.5 * abs(err["unc"])),
            c3_wrong_sigma_x2_worse=bool(abs(err["kb_2sigma"]) > abs(err["kb_sigma"])))
        crit["pass"] = bool(all(crit.values()))
        res["participants"][sub] = dict(conds=out, error_vs_truth=err, criteria=crit)
    res["pass_all"] = bool(all(v["criteria"]["pass"] for v in res["participants"].values()))
    (L.HERE / "out" / "synthetic_control.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps({sb: dict(v["criteria"], **{c: round(v["conds"][c]["pooled_slope_per_ms"], 5) for c in conds}) for sb, v in res["participants"].items()}, indent=1))

if __name__ == "__main__":
    main()
