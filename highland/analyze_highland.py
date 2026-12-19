#!/usr/bin/env python3
"""Compare Geant4 multiple scattering width with the Highland formula (PDG form).
theta0(G4) = sigma of a Gaussian fitted (truncated maximum likelihood) to the central 98 % of the projected-angle
distribution, as in the PDG definition of the Highland formula.
usage: analyze_highland.py <dir_with_csv> [outprefix]"""
import glob, os, sys, re
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import norm

def core_sigma(a):
    L = np.percentile(np.abs(a), 98); b = a[np.abs(a) < L]; q = (np.percentile(a, 84) - np.percentile(a, 16)) / 2
    nll = lambda s: len(b) * np.log(s * (2 * norm.cdf(L / s) - 1)) + (b ** 2).sum() / (2 * s * s)
    return minimize_scalar(nll, bounds=(q * .5, q * 2), method="bounded").x
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif"})
X0 = {"G4_Al": 88.97, "G4_Fe": 17.57, "G4_Pb": 5.612}   # mm, PDG radiation lengths (24.01 / 13.84 / 6.37 g/cm2)
NAME = {"G4_Al": "Al", "G4_Fe": "Fe", "G4_Pb": "Pb"}
mmu = 0.105658
rows = []
for f in sorted(glob.glob(os.path.join(sys.argv[1], "*.csv"))):
    m = re.match(r"(G4_\w+?)_([\d.]+)_([\d.]+)\.csv", os.path.basename(f)); mat, t, p = m.group(1), float(m.group(2)), float(m.group(3))
    d = pd.read_csv(f); a = np.concatenate([d.tx, d.ty]) * 1e3   # mrad
    th = core_sigma(a); tail = (np.percentile(a, 99) - np.percentile(a, 1)) / 2 / 2.326
    # statistical error of the 98 % width: bootstrap
    rng = np.random.default_rng(1); bs = []
    for _ in range(100):
        s = rng.choice(a, len(a)); bs.append(core_sigma(s))
    x = t / X0[mat]; beta = p / np.hypot(p, mmu)
    hl = 13.6 / (beta * p * 1e3) * np.sqrt(x) * (1 + 0.038 * np.log(x)) * 1e3
    rows.append(dict(material=NAME[mat], thickness_mm=t, x_over_X0=round(x, 3), p_GeV=p, N=len(d),
                     theta0_G4_mrad=round(th, 3), err_mrad=round(np.std(bs), 3), theta0_Highland_mrad=round(hl, 3), width98_over_core=round(tail / th, 3),
                     ratio=round(th / hl, 3), ratio_err=round(np.std(bs) / hl, 3)))
df = pd.DataFrame(rows); pd.set_option("display.width", 200); print(df.to_string(index=False))
out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(sys.argv[1], "highland")
df.to_csv(out + "_table.csv", index=False)
print("ratio G4/Highland: mean %.3f, min %.3f, max %.3f, rms deviation %.1f %%" % (df.ratio.mean(), df.ratio.min(), df.ratio.max(), 100 * df.ratio.std()))
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for mat, mk in (("Al", "o"), ("Fe", "s"), ("Pb", "^")):
    for p, c in ((1, "C0"), (3, "C1"), (10, "C2")):
        d = df[(df.material == mat) & (df.p_GeV == p)].sort_values("x_over_X0")
        ax[0].errorbar(d.theta0_Highland_mrad, d.theta0_G4_mrad, d.err_mrad, fmt=mk, color=c, mfc="none", label=f"{mat}, {p} ГеВ/c")
        ax[1].errorbar(d.x_over_X0, d.ratio, d.ratio_err, fmt=mk + "-", color=c, mfc="none")
lim = [df.theta0_Highland_mrad.min() * .8, df.theta0_Highland_mrad.max() * 1.2]
ax[0].plot(lim, lim, "k:"); ax[0].plot(lim, [l * 1.11 for l in lim], "k--", lw=.6); ax[0].plot(lim, [l / 1.11 for l in lim], "k--", lw=.6)
ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_xlabel(r"$\theta_0$ за формулою Гайленда, мрад"); ax[0].set_ylabel(r"$\theta_0$ Geant4 (гауссів фіт ядра), мрад"); ax[0].legend(fontsize=6, ncol=2)
ax[1].axhline(1, color="k", ls=":"); ax[1].axhspan(1 / 1.11, 1.11, color="gray", alpha=.15); ax[1].set_xscale("log")
ax[1].set_xlabel(r"$x/X_0$"); ax[1].set_ylabel(r"$\theta_0^{G4}/\theta_0^{Highland}$"); plt.tight_layout(); plt.savefig(out + ".png", dpi=140)
