#!/usr/bin/env python3
"""Detection significance vs exposure time for every scenario, for several tracker resolutions.

Statistic: chi2 between the POCA x-y histogram (theta>thr, inside the cask) of a sample and the
reference built from the template (fully loaded) samples. Null distribution: leave-one-out templates.
z = (chi2_scenario - <chi2_null>) / sqrt(2 ndf). The excess of chi2 grows linearly with the number of
muons, so z(T) = k*T; T(3 sigma) = 3/k, T(5 sigma) = 5/k. Linearity is checked by sub-sampling
each sample to 25/50/100 % of its tracks.

usage: python3 significance.py <samples_dir> [--smears 0.15 1 3 5] [--thr 50] [--bins 16]
"""
import argparse, glob, os, re, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ap = argparse.ArgumentParser(); ap.add_argument("root")
ap.add_argument("--smears", type=float, nargs="+", default=[0.15, 1.0, 3.0, 5.0])
ap.add_argument("--thr", type=float, default=50.0); ap.add_argument("--bins", type=int, default=16)
ap.add_argument("--proj", default="yz", choices=["xy", "yz"]); ap.add_argument("--R", type=float, default=1800.0); ap.add_argument("--zmax", type=float, default=2700.0)
a = ap.parse_args(); rng = np.random.default_rng(7)
edges = np.linspace(-a.R, a.R, a.bins + 1)
edgesZ = np.linspace(-a.zmax, a.zmax, a.bins + 1)

def raw(d):
    t = pd.read_csv(os.path.join(d, "muon_tracks.csv"))
    return np.stack([t[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], axis=1)

def poca_points(P0, sm):
    P = P0.copy(); P[:, :, 1:] += rng.normal(0, sm, P[:, :, 1:].shape)
    p1, p2 = P[:, 3], P[:, 1]
    d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True)
    d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
    c = np.clip((d1 * d2).sum(1), -1, 1); th = np.arccos(c) * 1e3
    w = p1 - p2; den = 1 - c * c; ok = den > 1e-12; dn = np.where(ok, den, 1)
    s = (c * (d2 * w).sum(1) - (d1 * w).sum(1)) / dn; t = ((d2 * w).sum(1) - c * (d1 * w).sum(1)) / dn
    q = 0.5 * ((p1 + s[:, None] * d1) + (p2 + t[:, None] * d2))
    if a.proj == "xy":
        m = ok & (th > a.thr) & (np.hypot(q[:, 0], q[:, 1]) < a.R) & (np.abs(q[:, 2]) < a.zmax)
        return q[m, 0], q[m, 1]
    m = ok & (th > a.thr) & (np.abs(q[:, 0]) < 1500) & (np.abs(q[:, 1]) < a.R) & (np.abs(q[:, 2]) < a.zmax)
    return q[m, 1], q[m, 2]

groups = collections.defaultdict(list)   # name -> list of (P, minutes)
for d in sorted(glob.glob(os.path.join(a.root, "*_*"))):
    b = os.path.basename(d)
    if not os.path.exists(os.path.join(d, "exposure.txt")): continue
    mnt = float(open(os.path.join(d, "exposure.txt")).read().split()[2])
    m = re.match(r"template_(\d+)$", b); name = "template" if m else None
    if not name:
        m = re.match(r"test_(\d+)$", b); name = "miss1_center" if m else None
    if not name:
        m = re.match(r"scen_(.+)_(\d+)$", b); name = m.group(1) if m else None
    if name: groups[name].append((raw(d), mnt))
T = groups.pop("template", [])
if len(T) < 3: raise SystemExit(f"need >=3 template samples, have {len(T)}")
texp = np.mean([m for _, m in T]); print(f"templates: {len(T)}, mean exposure {texp:.1f} min")

def hist(x, y): return np.histogram2d(x, y, bins=[edges, edges if a.proj == "xy" else edgesZ])[0]
def chi2(H, Href):
    N = H.sum(); Nr = Href.sum(); e = Href * N / Nr; v = e * (1 + N / Nr); ok = e >= 3
    return float((((H - e) ** 2)[ok] / v[ok]).sum()), int(ok.sum())

fracs = [0.25, 0.5, 1.0]; rows = []; curves = {}
for sm in a.smears:
    PT = [poca_points(P, sm) for P, _ in T]; HT = [hist(*p) for p in PT]; Href = sum(HT)
    for f in fracs:
        sub = lambda xy: (lambda k: (xy[0][k], xy[1][k]))(rng.random(len(xy[0])) < f)
        null = []
        for i in range(len(T)):
            Hr = sum(H for j, H in enumerate(HT) if j != i); c, ndf = chi2(hist(*sub(PT[i])), Hr); null.append(c)
        mu0 = np.mean(null); sig = np.sqrt(2 * ndf)
        curves[(sm, "null", f)] = (mu0 / ndf)
        for name, lst in groups.items():
            # reference of the same size as in the null test (all templates but one, averaged over the omitted one);
            # the null chi2/ndf is scaled to the number of bins of the tested sample (samples differ in size)
            zs = []
            for P, _ in lst:
                Hs = hist(*sub(poca_points(P, sm))); cs_, ns_ = [], []
                for i in range(len(T)):
                    c_, n_ = chi2(Hs, sum(H for j, H in enumerate(HT) if j != i)); cs_.append(c_); ns_.append(n_)
                zs.append((np.mean(cs_) - (mu0 / ndf) * np.mean(ns_)) / np.sqrt(2 * np.mean(ns_)))
            curves[(sm, name, f)] = np.mean(zs)
    for name, lst in groups.items():
        mins = np.mean([m for _, m in lst]); T_ = np.array([f * mins for f in fracs]); z = np.array([curves[(sm, name, f)] for f in fracs])
        k = (T_ * z).sum() / (T_ ** 2).sum()            # z = k*T through the origin
        t3 = 3 / k if k > 0 else np.inf; t5 = 5 / k if k > 0 else np.inf
        rows.append(dict(scenario=name, smear_mm=sm, n_samples=len(lst), exposure_min=round(mins, 1),
                         z_quarter=round(z[0], 2), z_half=round(z[1], 2), z_full=round(z[2], 2),
                         T3sigma_min=round(t3, 1), T5sigma_min=round(t5, 1), null_chi2_ndf=round(curves[(sm, "null", 1.0)], 2)))
df = pd.DataFrame(rows); df.to_csv(os.path.join(a.root, f"significance_{a.proj}.csv"), index=False)
pd.set_option("display.width", 200); print(df.to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5)); sm0 = a.smears[0]
for name in groups:
    Tt = [f * np.mean([m for _, m in groups[name]]) for f in fracs]
    ax[0].plot(Tt, [curves[(sm0, name, f)] for f in fracs], "o-", label=name)
tt = np.linspace(0, 70, 50)
for k in (3, 5): ax[0].axhline(k, color="k", ls=":")
ax[0].set_xlabel("exposure, min"); ax[0].set_ylabel("significance z"); ax[0].set_title(f"resolution {sm0} mm (points) "); ax[0].legend(fontsize=7)
for name in groups:
    d = df[df.scenario == name]; ax[1].plot(d.smear_mm, d.T3sigma_min, "o-", label=name)
ax[1].set_yscale("log"); ax[1].set_xlabel("tracker resolution, mm"); ax[1].set_ylabel("time to 3 sigma, min"); ax[1].axhline(60, color="k", ls="--"); ax[1].legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(a.root, f"significance_{a.proj}.png"), dpi=130); print("saved significance.csv / .png")
