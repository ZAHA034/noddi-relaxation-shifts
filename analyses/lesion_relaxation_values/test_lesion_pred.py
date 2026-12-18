import unittest, numpy as np
import lesion_pred as lp
C = lp.PAPER_CTRL
def lengthen_en(pct): return (C[0], C[1] * (1 + pct))
class T(unittest.TestCase):
    # manuscript Section 2.4 / Table S11 (stated to 3 decimals)
    def test_extra_only_9p84(self):
        for te, exp in ((70, -0.030), (80, -0.033), (90, -0.037), (100, -0.041)):
            d = lp.delta_ndi_raw(0.46, te, lengthen_en(0.0984), C)
            self.assertAlmostEqual(d, exp, delta=0.0006, msg=f"TE {te}: {d}")
    def test_both_9p84(self):
        for te, exp in ((70, -0.011), (80, -0.012), (90, -0.014), (100, -0.015)):
            d = lp.delta_ndi_raw(0.46, te, (C[0] * 1.0984, C[1] * 1.0984), C)
            self.assertAlmostEqual(d, exp, delta=0.0006, msg=f"TE {te}: {d}")
    def test_sensitivity_example(self):
        L = lp.lengthening_for_deficit(0.02, 0.46, 90, *C)
        self.assertGreater(L, 0.04); self.assertLess(L, 0.06)   # "about 5 %"
        d = lp.delta_ndi_raw(0.46, 90, lengthen_en(L), C)
        self.assertAlmostEqual(d, -0.02, places=9)
    def test_logit_exact(self):
        # Eq. (4): logit shift = TE*(R2en-R2in) difference, independent of nu
        for nu in (0.3, 0.46, 0.7):
            les = (71.0, 149.0)
            dl = lp.logit(lp.app_ndi(nu, 71, *les)) - lp.logit(lp.app_ndi(nu, 71, *C))
            self.assertAlmostEqual(dl, lp.delta_logit(71, les, C), places=10)
    def test_raw_from_observed(self):
        les = (71.0, 149.0); nu = 0.5
        a_ref = lp.app_ndi(nu, 71, *C)
        self.assertAlmostEqual(lp.raw_from_observed_nawm(a_ref, lp.delta_logit(71, les, C)),
                               lp.delta_ndi_raw(nu, 71, les, C), places=10)
    def test_plan_table_values(self):  # plan 10-1, TE 71, logit NDI
        self.assertAlmostEqual(lp.delta_logit(71, (C[0], C[1] * 1.0984), C), -0.122, delta=0.001)
        self.assertAlmostEqual(lp.delta_logit(71, (C[0] * 1.0984, C[1] * 1.0984), C), -0.045, delta=0.001)
        self.assertAlmostEqual(lp.delta_logit(71, (C[0] * 1.02, C[1] * 2.1), C), -0.698, delta=0.002)
        self.assertAlmostEqual(lp.delta_logit(71, (C[0] * 0.77, C[1] * 3.4), C), -1.221, delta=0.002)
    def test_table_s11_focal(self):  # raw within-site TE 70: -0.170 / -0.288
        self.assertAlmostEqual(lp.delta_ndi_raw(0.46, 70, (C[0] * 1.02, C[1] * 2.1), C), -0.170, delta=0.001)
        self.assertAlmostEqual(lp.delta_ndi_raw(0.46, 70, (C[0] * 0.77, C[1] * 3.4), C), -0.288, delta=0.001)
    def test_identity_no_change(self):
        self.assertEqual(lp.delta_logit(71, C, C), 0.0)
        self.assertAlmostEqual(lp.b0_ratio(0.08, 0.46, 71, C, C), 1.0)
        self.assertAlmostEqual(lp.delta_fiso(0.08, 0.46, 71, C, C), 0.0)
    def test_fiso_falls_when_tissue_t2_lengthens(self):
        # manuscript S-M9.7: starting from an apparent FISO of 0.080 AT EACH TE, both compartments +9.84 %:
        # fall of 0.007 (TE 70) to 0.009 (TE 100)
        both = (C[0] * 1.0984, C[1] * 1.0984)
        def f_for(te):
            lo, hi = 1e-4, 0.5
            for _ in range(80):
                m = (lo + hi) / 2
                if lp.app_fiso(m, 0.46, te, *C) < 0.08: lo = m
                else: hi = m
            return lo
        d70 = lp.delta_fiso(f_for(70), 0.46, 70, both, C); d100 = lp.delta_fiso(f_for(100), 0.46, 100, both, C)
        self.assertAlmostEqual(d70, -0.007, delta=0.0006); self.assertAlmostEqual(d100, -0.009, delta=0.0006)
    def test_can_fail_wrong_model(self):
        # a deliberately wrong (T1-free swap) assignment must NOT reproduce the extra-only value
        d = lp.delta_ndi_raw(0.46, 70, (C[0] * 1.0984, C[1]), C)
        self.assertGreater(d, 0)   # intra lengthening raises NDI (S-M2: +0.018..+0.025)
        self.assertAlmostEqual(d, 0.018, delta=0.001)
    def test_mc_median_close_to_point(self):
        q = lp.mc(71, (71, 149), (1e-6, 1e-6), (69, 60), (1e-6, 1e-6), n=2000)
        self.assertAlmostEqual(q[1], lp.delta_logit(71, (71, 149), (69, 60)), places=5)
    def test_band(self):
        b = lp.build()["registered_band"]
        self.assertAlmostEqual(b["pure_min_mag"], lp.delta_logit(71, (84.0, 110.0), (69.0, 60.0)), places=12)
        self.assertLess(b["outer_upper_end"], b["lower_end_PV"])       # more negative
        self.assertLess(b["lower_end_PV"], 0)
if __name__ == "__main__": unittest.main()
