#!/usr/bin/env python3
"""Figures for the scattering radiography: usage make_radiography_figures.py <dir with radiography_*.csv/npz> <out dir>"""
import sys, numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Serif"})
d, out = sys.argv[1], sys.argv[2]; M = np.load(f"{d}/radiography_maps.npz"); yb, zb = M["yb"], M["zb"]; ext = [zb[0], zb[-1], yb[0], yb[-1]]
fig, ax = plt.subplots(2, 3, figsize=(13, 7.2))
for r, (k, ttl) in enumerate((("entry", "за координатою входу (y₀, z₀) вхідної прямої"), ("poca", "за координатами точки PoCA (y, z)"))):
    St, Vt, Nt = M[f"S_{k}_template"], M[f"V_{k}_template"], M[f"N_{k}_template"]
    im = ax[r, 0].imshow(St, origin="lower", extent=ext, aspect="auto", cmap="viridis", vmin=0, vmax=np.nanpercentile(St, 90)); plt.colorbar(im, ax=ax[r, 0], label="⟨θ²⟩, мрад² (шкала до 90-го перцентиля)")
    ax[r, 0].set_title(f"Еталон: ⟨θ²⟩ {ttl}", fontsize=9)
    for c, (g, nm) in enumerate((("test", "без ТВЗ №0 (248 хв) мінус еталон"), ("scen_empty", "порожній контейнер (62 хв) мінус еталон")), 1):
        S, V = M[f"S_{k}_{g}"], M[f"V_{k}_{g}"]
        with np.errstate(all="ignore"): z = (S - St) / np.sqrt(V + Vt)
        im = ax[r, c].imshow(z, origin="lower", extent=ext, aspect="auto", cmap="coolwarm", vmin=-5, vmax=5); plt.colorbar(im, ax=ax[r, c], label="різниця, σ")
        ax[r, c].set_title(nm, fontsize=9)
    for c in range(3): ax[r, c].set_xlabel("z, мм"); ax[r, c].set_ylabel("y₀, мм" if k == "entry" else "y, мм"); ax[r, c].axhline(0, color="w", lw=.4, ls=":")
for c in range(3): ax[0, c].set_xlim(-1800, 1800)
plt.tight_layout(); plt.savefig(f"{out}/fig_radiography.png", dpi=150); plt.close()
R = pd.read_csv(f"{d}/radiography_roi.csv"); R = R[R.smear_mm == 0.15]
order = ["scen_empty", "test", "scen_miss2", "scen_miss4", "scen_miss1_far", "scen_miss1_near", "scen_dummy_steel", "scen_dummy_lead"]; R = R.set_index("scenario").loc[order]
fig, ax = plt.subplots(figsize=(8, 4.4))
ax.barh(range(len(R)), R.delta_pct, xerr=R.err_pct, color=["C3"] + ["C0"] * 5 + ["C2"] * 2, capsize=3); ax.set_yticks(range(len(R))); ax.set_yticklabels(R.name + " (" + R.exposure_min.round(0).astype(int).astype(str) + " хв)")
ax.invert_yaxis(); ax.axvline(0, color="k", lw=.8); ax.set_xlabel("Зміна ⟨θ²⟩ в області інтересу відносно еталона, % (±1σ)"); ax.set_title("Усі сценарії, роздільна здатність 0,15 мм")
plt.tight_layout(); plt.savefig(f"{out}/fig_roi_delta.png", dpi=150); plt.close()
