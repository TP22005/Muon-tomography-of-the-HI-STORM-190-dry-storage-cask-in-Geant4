#!/usr/bin/env python3
"""Main pair of scenarios: full cask (templates) vs cask without the central assembly (#0).
POCA y-z maps, difference in sigma units and the ratio of the y-profiles.  usage: central_pair.py <samples_dir> [out.png]"""
import glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 10})
S = sys.argv[1]; out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(S, "central_pair.png")
rng = np.random.default_rng(1)
def pts(pattern, sm=0.15, thr=50):
    Q = []; mins = 0
    for d in sorted(glob.glob(os.path.join(S, pattern))):
        t = pd.read_csv(os.path.join(d, "muon_tracks.csv")); mins += float(open(os.path.join(d, "exposure.txt")).read().split()[2])
        P = np.stack([t[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], 1); P[:, :, 1:] += rng.normal(0, sm, P[:, :, 1:].shape)
        p1, p2 = P[:, 3], P[:, 1]; d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True); d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
        c = np.clip((d1 * d2).sum(1), -1, 1); th = np.arccos(c) * 1e3; w = p1 - p2; den = 1 - c * c; ok = den > 1e-12; dn = np.where(ok, den, 1)
        s = (c * (d2 * w).sum(1) - (d1 * w).sum(1)) / dn; tt = ((d2 * w).sum(1) - c * (d1 * w).sum(1)) / dn
        q = 0.5 * ((p1 + s[:, None] * d1) + (p2 + tt[:, None] * d2)); m = ok & (th > thr) & (np.abs(q[:, 0]) < 1500) & (np.abs(q[:, 1]) < 1800) & (np.abs(q[:, 2]) < 2700)
        Q.append(q[m])
    return np.concatenate(Q), mins
A, ta = pts("template_*"); B, tb = pts("test_*")
ey = np.linspace(-1800, 1800, 25); ez = np.linspace(-2700, 2700, 25)
HA = np.histogram2d(A[:, 1], A[:, 2], bins=[ey, ez])[0] * (tb / ta); HB = np.histogram2d(B[:, 1], B[:, 2], bins=[ey, ez])[0]
sig = np.sqrt(HA * (tb / ta) + HB + 1e-9); Z = np.where(HA > 20, (HB - HA) / sig, np.nan)
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
for a, H, ti in ((ax[0], HA, f"повний контейнер (норм. на {tb:.0f} хв)"), (ax[1], HB, f"без центральної ТВЗ ({tb:.0f} хв)")):
    im = a.imshow(H.T, origin="lower", extent=[-1800, 1800, -2700, 2700], aspect="auto"); a.set_title(ti, fontsize=9); a.set_xlabel("y, мм"); a.set_ylabel("z, мм"); plt.colorbar(im, ax=a)
im = ax[2].imshow(Z.T, origin="lower", extent=[-1800, 1800, -2700, 2700], aspect="auto", cmap="RdBu_r", vmin=-4, vmax=4)
ax[2].set_title("різниця, у одиницях σ (статистична)", fontsize=9); ax[2].set_xlabel("y, мм"); ax[2].set_ylabel("z, мм"); plt.colorbar(im, ax=ax[2])
ax[2].add_patch(plt.Rectangle((-117, -112.5 - 2285), 234, 4570, fill=False, ec="k", ls="--", lw=.8))
plt.tight_layout(); plt.savefig(out, dpi=140)
fin = np.isfinite(Z); print("pixels:", fin.sum(), " rms(Z) =", np.sqrt(np.nanmean(Z[fin] ** 2)), " (1 = pure statistics)")
