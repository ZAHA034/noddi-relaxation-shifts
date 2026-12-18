"""Fixed constants of the plan (PLAN.md section 3)."""
DPAR = 1.7e-3
DISO = 3.0e-3
AMICO_B0_THR = 10
# variant -> correction. sigma key refers to out/sigma.json["series"][sub][series][key]
# AMENDMENT 1 (AMENDMENTS.md): primary sigma = E2 (CSF Rayleigh floor); E1 (b0 differences) becomes a sensitivity variant.
VARIANTS = {
    "raw":        dict(method=None, L=1, sigma=None, mult=1.0),            # uncorrected reproduction
    "kb_L1":      dict(method="kb", L=1, sigma="sigma_E2", mult=1.0),      # PRIMARY: Koay-Basser inversion, L=1, sigma_E2
    "m2_L1":      dict(method="m2", L=1, sigma="sigma_E2", mult=1.0),      # sqrt(M^2 - 2 sigma^2)
    "kb_L1_E1":   dict(method="kb", L=1, sigma="sigma_E1", mult=1.0),      # sigma from the within-series b0 differences (planned primary)
    "kb_L4":      dict(method="kb", L=4, sigma="sigma_E2", mult=1.0),      # larger effective channel number
    "kb_L1_s08":  dict(method="kb", L=1, sigma="sigma_E2", mult=0.8),      # sigma 20 % smaller
    "kb_L1_s125": dict(method="kb", L=1, sigma="sigma_E2", mult=1.25),     # sigma 25 % larger
}
PRIMARY = "kb_L1"
