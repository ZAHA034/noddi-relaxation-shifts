"""Small synthetic test of the mask · ROI logic — must fail if the common mask is not an intersection (e.g. a union). Run: python -B test_mask_logic.py"""
import sys, pathlib
import numpy as np
sys.dont_write_bytecode = True
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mte_lib as L

rng = np.random.default_rng(1)
shape = (6, 6, 6)
labels = np.zeros(shape, int); labels[:3] = 1; labels[3:, :3] = 2; labels[3:, 3:] = 3      # labels 1 · 2 · 3
base = np.ones(shape, bool)
# valid masks of three series — each with different holes
v = [np.ones(shape, bool) for _ in range(3)]
v[0][0, 0, :] = False; v[1][1, 1, :] = False; v[2][0, 0, 0] = False; v[2][4, 4, :] = False
common = L.common_mask(base, v)
L.assert_is_intersection(common, base, v)
union_holes = ~(v[0] & v[1] & v[2])
assert (common == ~union_holes).all()                                   # the union of the holes is removed
holes = set(map(tuple, np.argwhere(~v[0]))) | set(map(tuple, np.argwhere(~v[1]))) | set(map(tuple, np.argwhere(~v[2])))
assert int(common.sum()) == 216 - len(holes)
# negative control: given a mask that is not the intersection, the check function must fail
wrong_intersection_of_two = L.common_mask(base, v[:2])                 # leaves out one series
try:
    L.assert_is_intersection(wrong_intersection_of_two, base, v); raise SystemExit("⛔ 시험 실패: 계열 누락을 못 잡았다")
except AssertionError:
    pass
wrong_union = v[0] | v[1] | v[2]                                         # union
try:
    L.assert_is_intersection(wrong_union, base, v); raise SystemExit("⛔ 시험 실패: 합집합을 못 잡았다")
except AssertionError:
    pass
# ROI means use common voxels only
ndi = rng.uniform(0.3, 0.9, shape)
ndi_poison = ndi.copy(); ndi_poison[~common] = 99.0                      # poison value outside the common mask — shows up if it enters the mean
cnt, means = L.label_stats({"NDI": ndi_poison}, labels, common)
for i in (1, 2, 3):
    sel = common & (labels == i)
    assert cnt[i - 1] == sel.sum() and abs(means["NDI"][i - 1] - ndi[sel].mean()) < 1e-12 and means["NDI"][i - 1] < 1.0
# ROI unit rule: left-right mean · labels below the minimum voxel count are dropped
lu = ["A L", "A R", "B"]; names = ["A", "B"]
lu = [x.replace(" L", "").replace(" R", "") for x in lu]                 # ['A','A','B'] — labels 1,2 form ROI unit A
cnt2 = np.array([3, 50, 40]); mm = {"NDI": np.array([0.2, 0.6, 0.5])}
t1 = L.unit_table(cnt2, mm, lu, names, min_n=10)
assert abs(t1["A"]["NDI"] - 0.6) < 1e-12 and t1["A"]["화소"] == 53       # label 1 (3 voxels) is below the minimum of 10 → dropped
t2 = L.unit_table(cnt2, mm, lu, names, min_n=1)
assert abs(t2["A"]["NDI"] - 0.4) < 1e-12
t3 = L.unit_table(np.array([3, 4, 40]), mm, lu, names, min_n=10)
assert t3["A"]["NDI"] is None                                             # a ROI unit with no surviving label has no value
# the common mask can only shrink as series are added (monotone)
assert L.common_mask(base, v[:2]).sum() >= common.sum()
print("test_mask_logic: OK")
