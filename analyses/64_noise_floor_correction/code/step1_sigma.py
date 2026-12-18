"""PLAN §4 — noise sigma per participant x series (E1 b0-difference, E2 CSF Rayleigh floor). -> out/sigma.json"""
import json, sys, pathlib
import numpy as np, nibabel as nib
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import nflib as L
rng = np.random.default_rng(0)
def mad_sigma(d):
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)
out = {"series": {}, "notes": "sigma = SD of each Gaussian component; E1 b0 differences in WM voxels; E2 CSF Rayleigh median/1.1774"}
for sub in L.SUBJECTS:
    own = set(json.loads((L.WORK / "wong" / sub / "DONE.json").read_text(encoding="utf-8"))["따로_정합"])
    out["series"][sub] = {}
    for s in L.SERIES:
        sd = L.WORK / "wong" / sub / (f"own_{s}" if s in own else "")
        base = L.dwi_base(sub, s)
        bv = np.loadtxt(L.logread(str(base) + ".bval", f"{sub} {s} bval")).ravel()
        d = np.asarray(nib.load(str(L.logread(str(base) + ".nii.gz", f"{sub} {s} DWI for noise estimation"))).dataobj, dtype=np.float32)
        mk = np.asarray(nib.load(str(L.logread(sd / "nodif_brain_mask.nii.gz", f"{sub} {s} mask"))).dataobj) > 0
        fa = np.asarray(nib.load(str(L.logread(sd / f"f2_{s}_FA.nii.gz", f"{sub} {s} native FA"))).dataobj)
        fw = np.asarray(nib.load(str(L.logread(sd / f"f2_{s}_FWF.nii.gz", f"{sub} {s} native FWF"))).dataobj)
        ib0 = np.flatnonzero(bv <= 50); assert len(ib0) == 4 and list(ib0[:2]) == [0, ib0[1]] and ib0[2] == 62 and ib0[3] == 63, ib0
        b0 = d[..., ib0]; m0 = b0.mean(-1)
        wm = mk & (fa >= 0.4) & (m0 > 0)
        dap = (b0[..., 0] - b0[..., 1])[wm]; dpa = (b0[..., 2] - b0[..., 3])[wm]
        s_ap, s_pa = mad_sigma(dap), mad_sigma(dpa)
        s1 = float(np.sqrt((s_ap ** 2 + s_pa ** 2) / 2))
        # voxel bootstrap of E1
        n = len(dap); bs = []
        for _ in range(200):
            i = rng.integers(0, n, n)
            bs.append(np.sqrt((mad_sigma(dap[i]) ** 2 + mad_sigma(dpa[i]) ** 2) / 2))
        pooled = float(np.sqrt(np.mean(np.var(b0[wm], axis=1, ddof=1))))
        cs = mk & (fw >= 0.9)
        hi = bv >= 1500
        s2 = float(np.median(d[..., hi][cs]) / 1.1774) if cs.sum() >= 100 else None
        s0 = float(np.median(m0[wm])); b2 = d[..., hi]
        out["series"][sub][s] = dict(sigma_E1=s1, sigma_E1_ci95=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))],
            sigma_AP=float(s_ap), sigma_PA=float(s_pa), pooled_b0_sd=pooled, sigma_E2=s2, n_csf_vox=int(cs.sum()), n_wm_vox=int(wm.sum()),
            s0_wm_median=s0, snr_b0=s0 / s1, snr_b2000_wm_median=float(np.median(b2[wm]) / s1), snr_b0_E2=(s0 / s2 if s2 else None),
            e2_over_e1=(s2 / s1 if s2 else None))
        print(sub, s, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out["series"][sub][s].items() if k in ("sigma_E1", "sigma_AP", "sigma_PA", "sigma_E2", "snr_b0", "n_csf_vox", "e2_over_e1")}, flush=True)
(L.HERE / "out" / "sigma.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
