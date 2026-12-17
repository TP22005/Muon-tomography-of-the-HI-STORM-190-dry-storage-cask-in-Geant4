#!/usr/bin/env python3
"""Figures: scattering-angle distributions and POCA x-y maps for every scenario.  usage: make_figures.py <samples_dir>"""
import glob, os, re, sys, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
root = sys.argv[1]; R = 1800.0; edges = np.linspace(-R, R, 41)
G = collections.defaultdict(list)
for d in sorted(glob.glob(os.path.join(root, "*_*"))):
    b = os.path.basename(d)
    if not os.path.exists(os.path.join(d, "exposure.txt")): continue
    m = re.match(r"(template|test)_\d+$", b); n = {"template": "template", "test": "miss1_center"}.get(m.group(1)) if m else None
    if not n:
        m = re.match(r"scen_(.+)_\d+$", b); n = m.group(1) if m else None
    if n: G[n].append(os.path.join(d, "muon_tracks.csv"))
order = ["template"] + [k for k in G if k != "template"]
def poca(P):
    p1, p2 = P[:, 3], P[:, 1]
    d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True)
    d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
    c = np.clip((d1 * d2).sum(1), -1, 1); th = np.arccos(c) * 1e3
    w = p1 - p2; den = np.maximum(1 - c * c, 1e-12)
    s = (c * (d2 * w).sum(1) - (d1 * w).sum(1)) / den; t = ((d2 * w).sum(1) - c * (d1 * w).sum(1)) / den
    return 0.5 * ((p1 + s[:, None] * d1) + (p2 + t[:, None] * d2)), th
data = {}
for n in order:
    P = np.concatenate([np.stack([pd.read_csv(f)[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], 1) for f in G[n]])
    data[n] = poca(P)
fig, ax = plt.subplots(figsize=(7, 4.5))
for n in order:
    th = data[n][1]; ax.hist(th[th < 300], bins=60, range=(0, 300), histtype="step", density=True, label=f"{n} (N={len(th)})")
ax.set_yscale("log"); ax.set_xlabel("scattering angle, mrad"); ax.set_ylabel("normalised"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(root, "angles.png"), dpi=130)
nc = 4; nr = int(np.ceil(len(order) / nc)); fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 3.6 * nr)); axs = np.atleast_1d(axs).ravel()
for ax, n in zip(axs, order):
    q, th = data[n]; m = (th > 50) & (np.hypot(q[:, 0], q[:, 1]) < R) & (np.abs(q[:, 2]) < 2700)
    H = np.histogram2d(q[m, 0], q[m, 1], bins=[edges, edges], weights=th[m])[0]; H /= H.sum()
    ax.imshow(H.T, origin="lower", extent=[-R, R, -R, R]); ax.set_title(n, fontsize=9); ax.set_xlabel("x, mm"); ax.set_ylabel("y, mm")
for ax in axs[len(order):]: ax.axis("off")
plt.tight_layout(); plt.savefig(os.path.join(root, "poca_all.png"), dpi=110); print("saved angles.png, poca_all.png")
