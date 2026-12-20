#!/usr/bin/env python3
"""Truth-trajectory check (item 1 of the supervisor's remarks): <theta^2> WITHOUT angle threshold (upper 2 % trimmed) of muons whose
incoming line (planes 4->3) passes through assembly #0, for the reference (template_*) and test (test_*, #0 removed) samples, and for the empty cask.
Pooled over all samples of a group; error by bootstrap over tracks.   usage: python3 -I analysis/truth_check.py <samples_dir> [--nboot 300]"""
import argparse, glob, numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument("root"); ap.add_argument("--nboot", type=int, default=300); ap.add_argument("--trim", type=float, default=2.0)
a = ap.parse_args(); ZC = -112.5; rng = np.random.default_rng(1)
def load(grp):
    out = []
    for f in sorted(glob.glob(f"{a.root}/{grp}_*/muon_tracks.csv")):
        d = pd.read_csv(f); P = [d[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)]; out.append((P, d.theta_rad.to_numpy()))
    return out
def feats(P):
    d = P[2] - P[3]; sy = d[:, 1] / d[:, 0]; sz = d[:, 2] / d[:, 0]; t = -P[3][:, 0] / d[:, 0]
    return P[3][:, 1] + t * d[:, 1], P[3][:, 2] + t * d[:, 2], sy
def trim(x): x = np.sort(x); return x[: int(len(x) * (1 - a.trim / 100))].mean() * 1e6
def pooled(grp, sel):
    r = []
    for P, th in load(grp):
        y0, z0, sy = feats(P); r.append(th[sel(y0, z0, sy)] ** 2)
    return np.concatenate(r)
def boot(x): return np.array([trim(rng.choice(x, len(x))) for _ in range(a.nboot)])
SEL = {"all lines touching #0 (|y0|<100 mm)": lambda y, z, sy: (np.abs(y) < 100) & (np.abs(z - ZC) < 2000),
       "central lines (|y0|<40 mm, |dy/dx|<0.1)": lambda y, z, sy: (np.abs(y) < 40) & (np.abs(sy) < 0.1) & (np.abs(z - ZC) < 2000)}
for name, s in SEL.items():
    t, e, m = pooled("template", s), pooled("test", s), pooled("scen_empty", s); bt, be, bm = boot(t), boot(e), boot(m)
    print(f"{name}: N reference {len(t)}, test {len(e)}, empty {len(m)}; <theta^2> [mrad^2] reference {trim(t):.0f}, test {trim(e):.0f}, empty {trim(m):.0f}")
    print(f"   test/reference - 1 = {100*((be/bt).mean()-1):+.1f} +- {100*(be/bt).std():.1f} %;  empty/reference - 1 = {100*((bm/bt).mean()-1):+.1f} +- {100*(bm/bt).std():.1f} %")
