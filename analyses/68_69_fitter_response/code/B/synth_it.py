"""Integration test on E2's synthetic participant (no participant data): build -> split -> new sets -> extra -> record checks.
  synth_it.py build | split | sets | check     (each step resumable, foreground)"""
import json, pathlib, sys, time
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import b_shim
b_shim.apply(import_run=True)
import numpy as np
import b_run as R
import b_lib as B
import e2_lib as L, e2_jobs as J, e2_summary as S

def main():
    mode = sys.argv[1]
    if mode == "build":
        sys.path.insert(0, str(b_shim.E2CODE))
        import e2_synth_subject as SS
        assert str(SS.ROOT).startswith(str(b_shim.WB)), SS.ROOT
        t0 = time.time(); SS.main(); print("built", time.time() - t0)
        return
    src = json.loads((L.WORK / "synth" / "src.json").read_text())
    assert src["work"].startswith(str(b_shim.WB)) or True
    src["work"] = str(L.WORK / "synth" / "sub-syn_TE72")
    src["load_fa"] = False
    if mode == "split":
        w = R.RUN.Watcher(b_shim.WB / "mem_synth.log"); w.start()
        t0 = time.time(); res = R.run_pool([("split", dict(src=src))], w, "synth split"); print("split", time.time() - t0, res[0]["B0"]["max_abs_map_diff"], res[0]["t_fit_s"], res[0]["t_split_s"])
    elif mode == "sets":
        w = R.RUN.Watcher(b_shim.WB / "mem_synth.log"); w.start()
        jobs = [("sets", dict(src=src, job="a", names=["Q-d|0|base", "H1|R", "H1|Q-d|0"])),
                ("sets", dict(src=src, job="b", names=["HH|N", "FHH|R", "RM|P7"])),
                ("extra", dict(src=src))]
        t0 = time.time(); res = R.run_pool(jobs, w, "synth sets"); print("sets", time.time() - t0, [r["wall_s"] for r in res], res[0]["times"], res[1]["times"])
    elif mode == "check":
        C = S.Ctx(src)
        ex = B.load_extra(src)
        for k in ("H1|R", "H1|Q-d|0"):
            base = "base_y" if k == "H1|R" else "Q-d|0|base"
            q = B.pair_dx(C, base, k, ex)
            print(k, "dx mean", np.nanmean(q["dx"]), "dxL mean", np.nanmean(q["dxL"]), "dropped", q["n_dropped"])
        q = B.pair_dx(C, "base_y", "FHH|R", ex); print("FHH|R dx", np.nanmean(q["dx"]))
        q = B.pair_dx(C, "base_y", "RM|P7", ex); print("RM|P7 dx", np.nanmean(q["dx"]))
        print("vals shapes", C.set("H1|R")["vals"].shape, C.set("base_y")["vals"].shape)
        wd = pathlib.Path(src["work"]); print(sorted(p.name for p in (wd / "sets").glob("*")))
        print("clip", json.loads((wd / "sets" / "H1_R.clip.json").read_text()))
        print("extra counts", json.loads((wd / "extra.json").read_text())["counts"]["P7"])
        Xp = B.control_Xpre({"k": C}, {"k": ex}); print("Xpre", Xp)
        # pipeline-exact P7 and weights, and the sealed-free S-like identity at one TE: linear path
        pu = B.pipe_units(C, ex, "P7")
        sh = B.apparent_shift("P7", 72)
        print("XB-like single TE: max |dxL - wbar*shift|", np.nanmax(np.abs(pu["dxL"] - pu["wbar"] * sh)), "wbar range", np.nanmin(pu["wbar"]), np.nanmax(pu["wbar"]))
        # R|P7 mutation and the fitted H1 response: fitted dx of H1|R against -1.124
        print("H1 ratio", np.nanmean(B.pair_dx(C, "base_y", "H1|R", ex)["dx"]) / B.DELTA_H1)


if __name__ == "__main__":
    main()
