#!/usr/bin/env python3
"""Second estimator: mean scattering angle of POCA points inside the fuel region (theta > thr, r < Rfuel).

R = <theta>_fuel; z = (R0 - R)/sigma > 0 when scattering is reduced. Template ensemble gives R0; the statistical error of R at exposure fraction f is found by
bootstrapping tracks of each template. z_f = (R_scenario - R0)/sigma_f. A fixed shift against an error ~ 1/sqrt(T)
gives z ~ c*sqrt(T/T0), hence T(k sigma) = T0 * (k/c)^2.   usage: significance2.py <samples_dir> [--smears ...]
"""
import argparse, glob, os, re, collections
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ap = argparse.ArgumentParser(); ap.add_argument("root")
ap.add_argument("--smears", type=float, nargs="+", default=[0.15, 1.0, 3.0, 5.0])
ap.add_argument("--thr", type=float, default=50.0); ap.add_argument("--rfuel", type=float, default=920.0)
ap.add_argument("--zmax", type=float, default=2700.0); ap.add_argument("--boot", type=int, default=300)
a = ap.parse_args(); rng = np.random.default_rng(11)

def raw(d):
    t = pd.read_csv(os.path.join(d, "muon_tracks.csv"))
    return np.stack([t[[f"x{i}_mm", f"y{i}_mm", f"z{i}_mm"]].to_numpy() for i in (1, 2, 3, 4)], axis=1)
def thetas(P0, sm):
    """returns theta (mrad) of fuel-region POCA points with theta>thr, and total number of tracks"""
    P = P0.copy(); P[:, :, 1:] += rng.normal(0, sm, P[:, :, 1:].shape)
    p1, p2 = P[:, 3], P[:, 1]
    d1 = P[:, 2] - P[:, 3]; d1 /= np.linalg.norm(d1, axis=1, keepdims=True)
    d2 = P[:, 0] - P[:, 1]; d2 /= np.linalg.norm(d2, axis=1, keepdims=True)
    c = np.clip((d1 * d2).sum(1), -1, 1); th = np.arccos(c) * 1e3
    w = p1 - p2; den = 1 - c * c; ok = den > 1e-12; dn = np.where(ok, den, 1)
    s = (c * (d2 * w).sum(1) - (d1 * w).sum(1)) / dn; t = ((d2 * w).sum(1) - c * (d1 * w).sum(1)) / dn
    q = 0.5 * ((p1 + s[:, None] * d1) + (p2 + t[:, None] * d2))
    m = ok & (th > a.thr) & (np.hypot(q[:, 0], q[:, 1]) < a.rfuel) & (np.abs(q[:, 2]) < a.zmax)
    return th[m], len(th)

G = collections.defaultdict(list)
for d in sorted(glob.glob(os.path.join(a.root, "*_*"))):
    b = os.path.basename(d)
    if not os.path.exists(os.path.join(d, "exposure.txt")): continue
    mnt = float(open(os.path.join(d, "exposure.txt")).read().split()[2])
    m = re.match(r"template_\d+$", b); n = "template" if m else None
    if not n: n = "miss1_center" if re.match(r"test_\d+$", b) else None
    if not n:
        m = re.match(r"scen_(.+)_\d+$", b); n = m.group(1) if m else None
    if n: G[n].append((raw(d), mnt))
T = G.pop("template", [])
if len(T) < 3: raise SystemExit("need >=3 templates")
rows = []; fr = [0.25, 0.5, 1.0]
for sm in a.smears:
    TT = [thetas(P, sm) for P, _ in T]
    R0 = np.mean([x[0].mean() for x in TT])
    sig = {}
    for f in fr:   # bootstrap error of <theta> at fraction f of a sample
        v = []
        for th, nt in TT:
            n = max(int(f * len(th)), 2)
            v += [rng.choice(th, n).mean() for _ in range(a.boot // len(TT) + 1)]
        sig[f] = np.std(v)
    # template-to-template scatter, for calibration of the null
    null_sd = np.std([x[0].mean() for x in TT], ddof=1)
    for name, lst in G.items():
        zs = {f: [] for f in fr}; Rs = []; Ns = []
        for P, mnt in lst:
            th, nt = thetas(P, sm); Rs.append(th.mean()); Ns.append(len(th))
            for f in fr:
                for _ in range(10):
                    sub = th[rng.random(len(th)) < f]; zs[f].append((R0 - sub.mean()) / sig[f])
        z = np.array([np.mean(zs[f]) for f in fr]); x = np.sqrt(fr)
        c = (x * z).sum() / (x * x).sum(); mins = np.mean([m for _, m in lst])
        # fall back to the f=1 estimate if the fit is negative
        t3 = mins * (3 / c) ** 2 if c > 0 else np.inf; t5 = mins * (5 / c) ** 2 if c > 0 else np.inf
        rows.append(dict(scenario=name, smear_mm=sm, n_samples=len(lst), exposure_min=round(mins, 1), R0_mrad=round(R0, 2),
                         R_mrad=round(np.mean(Rs), 2), dR_pct=round(100 * (np.mean(Rs) / R0 - 1), 2), z_full=round(z[-1], 2),
                         T3sigma_min=round(t3, 1), T5sigma_min=round(t5, 1), sigmaR_full=round(sig[1.0], 2), template_scatter=round(null_sd, 2)))
df = pd.DataFrame(rows); df.to_csv(os.path.join(a.root, "significance_theta.csv"), index=False)
pd.set_option("display.width", 220); print(df.to_string(index=False))
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for name in G:
    d = df[df.scenario == name]; ax.plot(d.smear_mm, d.T3sigma_min.replace(np.inf, np.nan), "o-", label=name)
ax.set_yscale("log"); ax.set_xlabel("tracker resolution, mm"); ax.set_ylabel("time to 3 sigma, min"); ax.axhline(60, color="k", ls="--"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(a.root, "significance_theta.png"), dpi=130)
