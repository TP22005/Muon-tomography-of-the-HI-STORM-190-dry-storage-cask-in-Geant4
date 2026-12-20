#!/usr/bin/env python3
"""Scattering radiography: <theta^2> without lower angle threshold as a function of the entry coordinates (y0, z0) of the incoming line
at the plane x = 0 (independent of PoCA localisation), and per-cell <theta^2> in PoCA coordinates (normalised by the number of tracks).
Statistic S = < min(theta^2, c) > with c = 98th percentile of theta^2 of the reference sample (upper 2 % clipped).
ROI of a removed assembly i at (xi, yi): |y0 - yi| < w, |dy/dx| < sy_max, |z0 - zc| < zw.  usage: radiography.py <samples_dir> [--out DIR]"""
import argparse, glob, os, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("root"); ap.add_argument("--out", default="."); ap.add_argument("--smears", type=float, nargs="+", default=[0.15, 1.0, 3.0, 5.0])
ap.add_argument("--w", type=float, default=60.0); ap.add_argument("--sy", type=float, default=0.15); ap.add_argument("--zw", type=float, default=2000.0)
ap.add_argument("--zwd", type=float, default=700.0, help="z half-window for equal-mass dummies (they are shorter)")
a = ap.parse_args(); ZC = -112.5; rng = np.random.default_rng(3)
Y = {0: 0, 1: 250, 2: -250, 3: 500, 27: 125, 29: 125}
SC = {  # scenario -> (ROI centres y_i, zhalf kind)
 "template": None, "test": ([0], "a"), "scen_miss1_near": ([125], "a"), "scen_miss1_far": ([125], "a"), "scen_miss2": ([0, 250], "a"),
 "scen_miss4": ([0, 250, -250, 500], "a"), "scen_dummy_steel": ([0], "d"), "scen_dummy_lead": ([0], "d"), "scen_empty": ([0], "a")}
NAME = {"test": "1 ТВЗ (№0, центр)", "scen_miss1_near": "1 ТВЗ (№27, ближня)", "scen_miss1_far": "1 ТВЗ (№29, дальня)", "scen_miss2": "2 ТВЗ", "scen_miss4": "4 ТВЗ",
        "scen_dummy_steel": "Імітатор, сталь", "scen_dummy_lead": "Імітатор, свинець", "scen_empty": "Порожній контейнер"}
def read(grp, smear):
    out = []
    for f in sorted(glob.glob(f"{a.root}/{grp}_*/muon_tracks.csv")):
        d = pd.read_csv(f); P = np.stack([d[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], 1)
        P[:, :, 1:] += rng.normal(0, smear, P[:, :, 1:].shape)
        exp = float(open(os.path.dirname(f) + "/exposure.txt").read().split()[2]); out.append((P, exp))
    return out
def feats(P):
    d1 = P[:, 2] - P[:, 3]; d2 = P[:, 0] - P[:, 1]; n1 = d1 / np.linalg.norm(d1, axis=1, keepdims=True); n2 = d2 / np.linalg.norm(d2, axis=1, keepdims=True)
    cos = np.clip((n1 * n2).sum(1), -1, 1); th = np.arccos(cos); sy = d1[:, 1] / d1[:, 0]; sz = d1[:, 2] / d1[:, 0]
    t = -P[:, 3, 0] / d1[:, 0]; y0 = P[:, 3, 1] + t * d1[:, 1]; z0 = P[:, 3, 2] + t * d1[:, 2]
    # POCA
    p1, p2 = P[:, 3], P[:, 1]; b = cos; w0 = p1 - p2; dd = (n1 * w0).sum(1); e = (n2 * w0).sum(1); den = np.maximum(1 - b * b, 1e-12)
    s = (b * e - dd) / den; tt = (e - b * dd) / den; q = 0.5 * ((p1 + s[:, None] * n1) + (p2 + tt[:, None] * n2))
    return dict(th2=(th * 1e3) ** 2, y0=y0, z0=z0, sy=sy, qy=q[:, 1], qz=q[:, 2])
def cat(lst):
    F = [feats(P) for P, _ in lst]; return {k: np.concatenate([f[k] for f in F]) for k in F[0]}, sum(e for _, e in lst)
def roi(F, ys, zh):
    m = np.zeros(len(F["y0"]), bool)
    for y in ys: m |= np.abs(F["y0"] - y) < a.w
    return m & (np.abs(F["sy"]) < a.sy) & (np.abs(F["z0"] - ZC) < zh)
def meanerr(x): return x.mean(), x.std(ddof=1) / np.sqrt(len(x))
rows = []; scan = []
for sm in a.smears:
    R = {g: cat(read(g, sm)) for g in SC}; Ft, Tt = R["template"]; c = np.percentile(Ft["th2"], 98)
    for g, (F, T) in R.items():
        if g == "template": continue
        ys, kind = SC[g]; zh = a.zwd if kind == "d" else a.zw
        mt, ms = roi(Ft, ys, zh), roi(F, ys, zh); xt, xs = np.minimum(Ft["th2"][mt], c), np.minimum(F["th2"][ms], c)
        St, et = meanerr(xt); Ss, es = meanerr(xs); d = Ss - St; err = np.hypot(et, es); z = d / err
        # time to k sigma: reference fixed (Tt) / ideal reference
        def tk(k, ref_fixed):
            if abs(d) == 0: return np.inf
            e_ref2 = et ** 2 if ref_fixed else 0.0
            need = (abs(d) / k) ** 2 - e_ref2
            return np.inf if need <= 0 else T * es ** 2 / need
        rows.append(dict(scenario=g, name=NAME[g], smear_mm=sm, exposure_min=round(T, 1), n_roi=int(ms.sum()), S_ref=round(St, 1), S_scen=round(Ss, 1), delta_pct=round(100 * d / St, 2),
                         err_pct=round(100 * err / St, 2), z=round(z, 2), T3_ref_fixed_min=round(tk(3, True), 1), T5_ref_fixed_min=round(tk(5, True), 1),
                         T3_ideal_min=round(tk(3, False), 1), T5_ideal_min=round(tk(5, False), 1)))
    if sm == a.smears[0]:   # ROI scan for the central assembly, test vs reference
        Fs, Ts = R["test"]
        for w in (40, 60, 80, 117):
            for sy in (0.10, 0.15, 0.30, 9.9):
                m1 = (np.abs(Ft["y0"]) < w) & (np.abs(Ft["sy"]) < sy) & (np.abs(Ft["z0"] - ZC) < a.zw); m2 = (np.abs(Fs["y0"]) < w) & (np.abs(Fs["sy"]) < sy) & (np.abs(Fs["z0"] - ZC) < a.zw)
                x1, x2 = np.minimum(Ft["th2"][m1], c), np.minimum(Fs["th2"][m2], c); s1, e1 = meanerr(x1); s2, e2 = meanerr(x2)
                scan.append(dict(w_mm=w, sy_max=sy if sy < 9 else "none", n_ref=int(m1.sum()), n_test=int(m2.sum()), delta_pct=round(100 * (s2 - s1) / s1, 2), err_pct=round(100 * np.hypot(e1, e2) / s1, 2), z=round((s2 - s1) / np.hypot(e1, e2), 2)))
        # z versus exposure (fractions of the test tracks, reference fixed)
        zt = []
        mt0 = roi(Ft, [0], a.zw); xt0, et0 = np.minimum(Ft["th2"][mt0], c), None
        St0, et0 = meanerr(xt0); idx = np.flatnonzero(roi(Fs, [0], a.zw))
        for fr in (0.125, 0.25, 0.5, 1.0):
            xs0 = np.minimum(Fs["th2"][idx[: int(len(idx) * fr)]], c); Ss0, es0 = meanerr(xs0)
            zt.append(dict(T_min=round(Ts * fr, 1), delta_pct=round(100 * (Ss0 - St0) / St0, 2), z=round((Ss0 - St0) / np.hypot(et0, es0), 2)))
        pd.DataFrame(zt).to_csv(f"{a.out}/radiography_zT.csv", index=False)
        # maps
        yb = np.linspace(-1200, 1200, 17); zb = np.linspace(-2700, 2700, 19)
        def cellmap(F, ycol, zcol):
            H, _, _ = np.histogram2d(F[ycol], F[zcol], bins=[yb, zb]); Hs, _, _ = np.histogram2d(F[ycol], F[zcol], bins=[yb, zb], weights=np.minimum(F["th2"], c))
            Hq, _, _ = np.histogram2d(F[ycol], F[zcol], bins=[yb, zb], weights=np.minimum(F["th2"], c) ** 2)
            with np.errstate(all="ignore"): m = Hs / H; v = (Hq / H - m ** 2) / H
            return H, m, v
        np.savez(f"{a.out}/radiography_maps.npz", yb=yb, zb=zb, c=c, **{f"{k}_{g}": v for g in ("template", "test", "scen_empty") for k, v in zip(("N_entry", "S_entry", "V_entry"), cellmap(R[g][0], "y0", "z0"))},
                 **{f"{k}_{g}": v for g in ("template", "test", "scen_empty") for k, v in zip(("N_poca", "S_poca", "V_poca"), cellmap(R[g][0], "qy", "qz"))})
pd.DataFrame(rows).to_csv(f"{a.out}/radiography_roi.csv", index=False); pd.DataFrame(scan).to_csv(f"{a.out}/radiography_scan.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(pd.DataFrame(rows).drop(columns="name").to_string(index=False)); print(); print(pd.DataFrame(scan).to_string(index=False))
