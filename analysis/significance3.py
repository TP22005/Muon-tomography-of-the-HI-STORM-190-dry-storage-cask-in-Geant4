#!/usr/bin/env python3
"""Third estimator: ROI around the (known) position of removed assemblies.
R = mean theta (theta>thr) of POCA points with |z|<zmax inside discs (radius --roi) around removed assemblies.
z = (R0 - R)/sigma_R ; z~sqrt(T) -> T(k sigma) = T0 (k/c)^2.   usage: significance3.py <samples>"""
import argparse, glob, os, re, collections, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument("root")
ap.add_argument("--config", default="config/models/full.json")
ap.add_argument("--smears", type=float, nargs="+", default=[0.15, 1.0, 3.0, 5.0])
ap.add_argument("--thr", type=float, default=50.0); ap.add_argument("--roi", type=float, default=200.0)
ap.add_argument("--zmax", type=float, default=2200.0)
ap.add_argument("--mode", default="strip", choices=["disc", "strip"], help="disc: x-y disc; strip: y-strip through the cask (|y-y_i|<roi, |z-z0|<L/2)")
a = ap.parse_args(); rng = np.random.default_rng(5)
HP = np.array(json.load(open(a.config))["hex_positions"])[:, :2]
SC = {"miss1_center": [0], "miss2": [0, 1], "miss4": [0, 1, 2, 3], "miss1_near": [27], "miss1_far": [29],
      "dummy_steel": [0], "dummy_lead": [0], "empty": list(range(31))}
def raw(d):
    t = pd.read_csv(os.path.join(d, "muon_tracks.csv"))
    return np.stack([t[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], axis=1)
def poca(P0, sm):
    P = P0.copy(); P[:, :, 1:] += rng.normal(0, sm, P[:, :, 1:].shape)
    p1, p2 = P[:, 3], P[:, 1]
    d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True)
    d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
    c = np.clip((d1 * d2).sum(1), -1, 1); th = np.arccos(c) * 1e3
    w = p1 - p2; den = 1 - c * c; ok = den > 1e-12; dn = np.where(ok, den, 1)
    s = (c * (d2 * w).sum(1) - (d1 * w).sum(1)) / dn; t = ((d2 * w).sum(1) - c * (d1 * w).sum(1)) / dn
    q = 0.5 * ((p1 + s[:, None] * d1) + (p2 + t[:, None] * d2))
    m = ok & (th > a.thr) & (np.abs(q[:, 2]) < a.zmax)
    return th[m], q[m]
def roi(q, idx):
    m = np.zeros(len(q), bool)
    for i in idx:
        if a.mode == "disc": m |= np.hypot(q[:, 0] - HP[i, 0], q[:, 1] - HP[i, 1]) < a.roi
        else: m |= (np.abs(q[:, 1] - HP[i, 1]) < a.roi) & (np.abs(q[:, 0]) < 1000) & (np.abs(q[:, 2] + 112.5) < 1700)
    return m
G = collections.defaultdict(list)
for d in sorted(glob.glob(os.path.join(a.root, "*_*"))):
    b = os.path.basename(d)
    if not os.path.exists(os.path.join(d, "exposure.txt")): continue
    mnt = float(open(os.path.join(d, "exposure.txt")).read().split()[2])
    n = "template" if re.match(r"template_\d+$", b) else ("miss1_center" if re.match(r"test_\d+$", b) else None)
    if not n:
        m = re.match(r"scen_(.+)_\d+$", b); n = m.group(1) if m else None
    if n: G[n].append((raw(d), mnt))
T = G.pop("template", [])
if len(T) < 3: raise SystemExit("need >=3 templates")
rows = []; fr = [0.25, 0.5, 1.0]
for sm in a.smears:
    TT = [poca(P, sm) for P, _ in T]
    for name, lst in G.items():
        if name not in SC: continue
        idx = SC[name]
        t0 = np.concatenate([th[roi(q, idx)] for th, q in TT])   # pooled template ROI sample
        R0 = t0.mean(); nT = len(t0) / len(TT)                    # points per template sample
        zs = {f: [] for f in fr}; Rs = []; Ns = []
        for P, mnt in lst:
            th, q = poca(P, sm); x = th[roi(q, idx)]; Rs.append(x.mean()); Ns.append(len(x))
            for f in fr:
                sig = t0.std(ddof=1) / np.sqrt(max(f * len(x), 2))   # error of mean at fraction f
                for _ in range(20):
                    sub = x[rng.random(len(x)) < f]; zs[f].append((R0 - sub.mean()) / sig)
        z = np.array([np.mean(zs[f]) for f in fr]); xx = np.sqrt(fr)
        c = (xx * z).sum() / (xx * xx).sum(); mins = np.mean([m for _, m in lst])
        t3 = mins * (3 / c) ** 2 if c > 0 else np.inf; t5 = mins * (5 / c) ** 2 if c > 0 else np.inf
        rows.append(dict(scenario=name, smear_mm=sm, exposure_min=round(mins, 1), n_roi_points=int(np.mean(Ns)),
                         n_roi_template=int(nT), R0=round(R0, 1), R=round(np.mean(Rs), 1),
                         dR_pct=round(100 * (np.mean(Rs) / R0 - 1), 1), z_full=round(z[-1], 2),
                         T3sigma_min=round(t3, 1), T5sigma_min=round(t5, 1)))
df = pd.DataFrame(rows); df.to_csv(os.path.join(a.root, f"significance_roi_{a.mode}.csv"), index=False)
pd.set_option("display.width", 220); print(df.to_string(index=False))
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for name in G:
    d = df[df.scenario == name]
    if len(d) and name != "empty": ax.plot(d.smear_mm, d.T3sigma_min.replace(np.inf, np.nan), "o-", label=name)
ax.set_yscale("log"); ax.set_xlabel("tracker resolution, mm"); ax.set_ylabel("time to 3 sigma, min"); ax.axhline(60, color="k", ls="--"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(a.root, f"significance_roi_{a.mode}.png"), dpi=130)
