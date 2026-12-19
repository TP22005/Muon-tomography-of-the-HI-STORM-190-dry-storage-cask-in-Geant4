#!/usr/bin/env python3
"""POCA + KS-test + ROC analysis following arXiv:2112.03274 (Georgadze).

usage: python3 analyze.py <samples_dir> [--merge 1|2] [--thr 50] [--smear 0.15] [--bins 40]
  <samples_dir> contains template_*/ and test_*/ folders, each with muon_tracks.csv (+ exposure.txt)
  --merge 2 : glue consecutive pairs of samples (30 min -> 60 min)
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
from scipy.special import kolmogorov
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("root"); ap.add_argument("--merge", type=int, default=1)
ap.add_argument("--thr", type=float, default=50.0, help="scattering angle cut, mrad")
ap.add_argument("--smear", type=float, default=0.15, help="hit resolution, mm")
ap.add_argument("--bins", type=int, default=40)
ap.add_argument("--R", type=float, default=1800.0, help="half-width of x-y histogram, mm")
ap.add_argument("--zmax", type=float, default=2700.0)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--proj", default="yz", choices=["xy", "yz"], help="projection of the PoCA map (x is the muon direction)")
ap.add_argument("--split", type=int, default=1, help="split every run into this many equal sub-samples")
ap.add_argument("--nboot", type=int, default=2000, help="bootstrap replicas for the AUC error")
a = ap.parse_args()
rng = np.random.default_rng(a.seed)

def load(path):
    d = pd.read_csv(path)
    P = np.stack([d[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], axis=1)  # (n,4,3)
    P[:, :, 1:] += rng.normal(0, a.smear, P[:, :, 1:].shape)   # smear in-plane coordinates (planes normal to x)
    return P

def poca(P):
    """incoming line: planes 4->3 (idx 3,2); outgoing: planes 2->1 (idx 1,0). Muons travel towards -x."""
    p1, p2 = P[:, 3], P[:, 1]
    d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True)
    d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
    cos = np.clip((d1 * d2).sum(1), -1, 1); theta = np.arccos(cos)
    w0 = p1 - p2; b = cos; d = (d1 * w0).sum(1); e = (d2 * w0).sum(1)
    den = 1 - b * b
    ok = den > 1e-12
    s = np.where(ok, (b * e - d) / np.where(ok, den, 1), 0)
    t = np.where(ok, (e - b * d) / np.where(ok, den, 1), 0)
    q = 0.5 * ((p1 + s[:, None] * d1) + (p2 + t[:, None] * d2))
    return q, theta * 1e3, ok

edges = np.linspace(-a.R, a.R, a.bins + 1)
IA, IB = (0, 1) if a.proj == "xy" else (1, 2)   # axes of the map
LAB = ("x", "y") if a.proj == "xy" else ("y", "z")
def histo(path):
    P = load(path); q, th, ok = poca(P)
    m = ok & (th > a.thr) & (np.hypot(q[:, 1], q[:, 2]) < a.R) & (np.abs(q[:, 0]) < a.zmax) if a.proj == "yz" else \
        ok & (th > a.thr) & (np.hypot(q[:, 0], q[:, 1]) < a.R) & (np.abs(q[:, 2]) < a.zmax)
    n = len(th); out = []
    for c in range(a.split):                       # sub-samples of equal size
        sl = np.zeros(n, bool); sl[c * n // a.split:(c + 1) * n // a.split] = True
        mm = m & sl
        H, _, _ = np.histogram2d(q[mm, IA], q[mm, IB], bins=[edges, edges], weights=th[mm])
        out.append((H, int(mm.sum()), int(sl.sum())))
    return out

def collect(prefix):
    dirs = sorted(glob.glob(os.path.join(a.root, prefix + "_*")), key=lambda s: int(s.split("_")[-1]))
    out, mins = [], []
    for d in dirs:
        f = os.path.join(d, "muon_tracks.csv")
        if not os.path.exists(os.path.join(d, "exposure.txt")): continue   # unfinished run
        mn = float(open(os.path.join(d, "exposure.txt")).read().split()[2])
        for h in histo(f): out.append(h); mins.append(mn / a.split)
    k = a.merge; res = []
    for i in range(0, len(out) - k + 1, k):
        g = out[i:i + k]
        res.append((sum(x[0] for x in g), sum(x[1] for x in g), sum(x[2] for x in g), sum(mins[i:i + k])))
    return res

def ks_prob(H1, n1, H2, n2):
    c1 = np.cumsum(H1.ravel()) / H1.sum(); c2 = np.cumsum(H2.ravel()) / H2.sum()
    D = np.max(np.abs(c1 - c2)); ne = n1 * n2 / (n1 + n2)
    return float(kolmogorov(D * np.sqrt(ne))), float(D)

T = collect("template"); S = collect("test")
if len(T) < 2 or len(S) < 1: sys.exit(f"need >=2 template and >=1 test samples, got {len(T)} / {len(S)}")
print(f"samples: {len(T)} template, {len(S)} test; exposure per sample ~ {np.mean([x[3] for x in T]):.1f} min")
print(f"complete tracks per sample: {np.mean([x[2] for x in T]):.0f}; POCA points after cuts: {np.mean([x[1] for x in T]):.0f}")

s_tt, s_ts, d_tt, d_ts = [], [], [], []
for i in range(len(T)):
    for j in range(len(T)):
        if i < j:
            p, D = ks_prob(T[i][0], T[i][1], T[j][0], T[j][1]); s_tt.append(p); d_tt.append(D)
    for k in range(len(S)):
        p, D = ks_prob(S[k][0], S[k][1], T[i][0], T[i][1]); s_ts.append(p); d_ts.append(D)
s_tt, s_ts = np.array(s_tt), np.array(s_ts)

# ROC: positive = missing assembly; classifier score = -KS probability
def roc(neg, pos):
    th = np.unique(np.concatenate([neg, pos, [-1, 2]]))
    tpr = np.array([(pos <= t).mean() for t in th]); fpr = np.array([(neg <= t).mean() for t in th])
    o = np.argsort(fpr, kind="stable"); fpr, tpr = fpr[o], tpr[o]
    return fpr, tpr, (getattr(np, "trapezoid", None) or np.trapz)(tpr, fpr)
fpr, tpr, auc = roc(s_tt, s_ts)
# bootstrap: resample the compared pairs with replacement (error of AUC from the finite number of samples)
bs = np.array([roc(rng.choice(s_tt, len(s_tt)), rng.choice(s_ts, len(s_ts)))[2] for _ in range(a.nboot)])
auc_err = float(bs.std()); auc_lo, auc_hi = np.percentile(bs, [16, 84])
print(f"AUC bootstrap: {100*auc:.1f} +- {100*auc_err:.1f} %  (68 % interval {100*auc_lo:.1f}-{100*auc_hi:.1f} %), "
      f"pairs: {len(s_tt)} (reference-reference), {len(s_ts)} (reference-test)")
print(f"KS prob  template-vs-template: mean {s_tt.mean():.3f}   test-vs-template: mean {s_ts.mean():.3f}")
print(f"KS D     template-vs-template: mean {np.mean(d_tt):.4f}   test-vs-template: mean {np.mean(d_ts):.4f}")
print(f"AUC = {100*auc:.1f} %   (paper: ~80 % for 30 min, ~96 % for 60 min)")

tag = f"merge{a.merge}_{a.proj}_split{a.split}"
np.savez(os.path.join(a.root, f"ks_{tag}.npz"), tt=s_tt, ts=s_ts, auc=auc, err=auc_err, exposure=np.mean([x[3] for x in T]))
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
bins = np.linspace(0, 1, 21)
ax[0].hist(s_tt, bins, alpha=.6, label="template vs template", color="C0")
ax[0].hist(s_ts, bins, alpha=.6, label="test vs template", color="C3")
ax[0].set_xlabel("KS probability"); ax[0].legend(); ax[0].set_title(f"{np.mean([x[3] for x in T]):.0f} min samples")
ax[1].plot(fpr, tpr, lw=2); ax[1].plot([0, 1], [0, 1], "k:"); ax[1].set_title(f"ROC, AUC = {100*auc:.1f} +- {100*auc_err:.1f} %")
ax[1].set_xlabel("false positive rate"); ax[1].set_ylabel("true positive rate")
Tm = sum(x[0] for x in T) / len(T); Sm = sum(x[0] for x in S) / len(S)
Tm /= Tm.sum(); Sm /= Sm.sum()
v = np.abs(Sm - Tm).max()
im = ax[2].imshow((Sm - Tm).T, origin="lower", extent=[-a.R, a.R, -a.R, a.R], cmap="RdBu_r", vmin=-v, vmax=v)
ax[2].set_title("normalised POCA density: test - template"); ax[2].set_xlabel(LAB[0] + ", mm"); ax[2].set_ylabel(LAB[1] + ", mm")
plt.colorbar(im, ax=ax[2]); plt.tight_layout(); plt.savefig(os.path.join(a.root, f"result_{tag}.png"), dpi=130)

fig, ax = plt.subplots(1, 2, figsize=(10, 4.4))
for k, (M, name) in enumerate(((Tm, "template (full cask)"), (Sm, "test (assembly missing)"))):
    im = ax[k].imshow(M.T, origin="lower", extent=[-a.R, a.R, -a.R, a.R]); ax[k].set_title(name)
    ax[k].set_xlabel(LAB[0] + ", mm"); ax[k].set_ylabel(LAB[1] + ", mm"); plt.colorbar(im, ax=ax[k])
plt.tight_layout(); plt.savefig(os.path.join(a.root, f"poca_{a.proj}_{tag}.png"), dpi=130)
open(os.path.join(a.root, f"summary_{tag}.txt"), "w").write(
    f"merge={a.merge} samples T={len(T)} S={len(S)} exposure={np.mean([x[3] for x in T]):.1f} min thr={a.thr} mrad\n"
    f"KS prob template-template {s_tt.mean():.3f}, test-template {s_ts.mean():.3f}\nAUC {100*auc:.1f} +- {100*auc_err:.1f} % (bootstrap, {a.nboot} replicas)\n")
print("saved:", os.path.join(a.root, f"result_{tag}.png"))
