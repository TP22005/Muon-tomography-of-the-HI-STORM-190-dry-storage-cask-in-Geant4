#!/usr/bin/env python3
"""Figures of the report (Ukrainian labels).  usage: make_report_figures.py <samples_dir> <out_dir>
needs: angles from muon_tracks.csv, ks_*.npz (analyze.py), significance_yz.csv, pooled_roi.csv (optional)"""
import glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "serif", "font.size": 10})
S, O = sys.argv[1], sys.argv[2]; os.makedirs(O, exist_ok=True)
rng = np.random.default_rng(2)
def tracks(pat):
    return pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(S, pat, "muon_tracks.csv")))])
# 1. angular distributions
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for pat, lab in (("template_*", "повний контейнер"), ("test_*", "без центральної ТВЗ"), ("scen_miss4_*", "без 4 ТВЗ"),
                 ("scen_dummy_steel_*", "сталевий імітатор"), ("scen_dummy_lead_*", "свинцевий імітатор"), ("scen_empty_*", "порожній контейнер")):
    t = tracks(pat); th = t.theta_mrad.to_numpy(); h, e = np.histogram(th, bins=60, range=(0, 300), density=True)
    ax.step(e[:-1], h, where="post", label=f"{lab} (N = {len(t)})")
ax.set_yscale("log"); ax.set_xlabel("кут розсіяння, мрад"); ax.set_ylabel("нормована щільність, мрад$^{-1}$"); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(os.path.join(O, "fig_angles.png"), dpi=150); plt.close()
# 2. ROC and AUC versus exposure
fig, ax = plt.subplots(1, 3, figsize=(14, 4))
def roc(neg, pos):
    th = np.unique(np.concatenate([neg, pos, [-1, 2]])); tpr = np.array([(pos <= t).mean() for t in th]); fpr = np.array([(neg <= t).mean() for t in th])
    o = np.argsort(fpr, kind="stable"); return fpr[o], tpr[o]
for k, (proj, col) in enumerate((("yz", "C0"), ("xy", "C3"))):
    d = np.load(os.path.join(S, f"ks_merge1_{proj}_split2.npz")); f, t = roc(d["tt"], d["ts"])
    ax[0].plot(f, t, color=col, label=f"площина {proj[0]}–{proj[1]}: AUC = {100*d['auc']:.0f} ± {100*d['err']:.0f} %")
ax[0].plot([0, 1], [0, 1], "k:"); ax[0].set_xlabel("частка хибних спрацьовувань"); ax[0].set_ylabel("частка вірних виявлень"); ax[0].set_title("ROC, вибірки по 31 хв", fontsize=10); ax[0].legend(fontsize=8)
for proj, col, mk in (("yz", "C0", "o"), ("xy", "C3", "s")):
    ex, au, er = [], [], []
    for sp in (4, 2, 1):
        d = np.load(os.path.join(S, f"ks_merge1_{proj}_split{sp}.npz")); ex.append(float(d["exposure"])); au.append(100 * float(d["auc"])); er.append(100 * float(d["err"]))
    ax[1].errorbar(ex, au, er, fmt=mk + "-", color=col, capsize=3, label=f"площина {proj[0]}–{proj[1]}")
ax[1].axhline(50, color="k", ls=":"); ax[1].plot([30, 60], [80, 96], "g^", ms=8, label="стаття (Georgadze)")
ax[1].set_xlabel("експозиція однієї вибірки, хв"); ax[1].set_ylabel("AUC, %"); ax[1].set_ylim(30, 100); ax[1].legend(fontsize=8)
ax[1].set_title("AUC залежно від експозиції", fontsize=10)
d = np.load(os.path.join(S, "ks_merge1_yz_split2.npz")); b = np.linspace(0, 1, 11)
ax[2].hist(d["tt"], b, alpha=.6, label="еталонна – еталонна"); ax[2].hist(d["ts"], b, alpha=.6, color="C3", label="тестова – еталонна")
ax[2].set_xlabel("p-значення критерію Колмогорова–Смірнова"); ax[2].set_ylabel("кількість пар"); ax[2].legend(fontsize=8); ax[2].set_title("площина y–z, 31 хв", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(O, "fig_roc.png"), dpi=150); plt.close()
# 3. significance by scenario
sg = pd.read_csv(os.path.join(S, "significance_yz.csv")); sg = sg[sg.smear_mm == 0.15]
pr = pd.read_csv(os.path.join(os.path.dirname(S), "out", "pooled_roi.csv")) if os.path.exists(os.path.join(os.path.dirname(S), "out", "pooled_roi.csv")) else None
names = {"miss1_center": "1 ТВЗ (центр)", "miss1_near": "1 ТВЗ (ближня)", "miss1_far": "1 ТВЗ (дальня)", "miss2": "2 ТВЗ", "miss4": "4 ТВЗ", "dummy_steel": "імітатор сталь", "dummy_lead": "імітатор свинець"}
order = list(names); fig, ax = plt.subplots(1, 2, figsize=(12, 4))
z = [float(sg[sg.scenario == s].z_full.iloc[0]) for s in order]; ax[0].bar(range(len(order)), z, color="C0")
ax[0].axhspan(-3, 3, color="gray", alpha=.2); ax[0].set_xticks(range(len(order))); ax[0].set_xticklabels([names[s] for s in order], rotation=40, ha="right", fontsize=8)
ax[0].set_ylabel("значущість z (χ², площина y–z), σ"); ax[0].set_title(f"статистика χ²; для порожнього контейнера z = {float(sg[sg.scenario=='empty'].z_full.iloc[0]):.0f}", fontsize=9); ax[0].set_ylim(-5, 5)
if pr is not None:
    p = pr[pr["mode"] == "strip"].set_index("scenario"); ax[1].errorbar(range(len(order)), [p.loc[s, "dR_pct"] for s in order], [p.loc[s, "err_pct"] for s in order], fmt="o", capsize=3)
    ax[1].axhline(0, color="k", ls=":"); ax[1].axhline(-8.4, color="r", ls="--", lw=.8); ax[1].text(0.1, -8.0, "порожній контейнер: −8,4 %", color="r", fontsize=8)
    ax[1].set_xticks(range(len(order))); ax[1].set_xticklabels([names[s] for s in order], rotation=40, ha="right", fontsize=8)
    ax[1].set_ylabel("зміна середнього кута в області інтересу, %"); ax[1].set_title("область інтересу (смуга по y), ±1σ", fontsize=9); ax[1].set_ylim(-10, 5)
plt.tight_layout(); plt.savefig(os.path.join(O, "fig_signif.png"), dpi=150); plt.close()
# 4. empty cask: z vs exposure (chi2, y-z) and 3 sigma time
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8)); e = sg[sg.scenario == "empty"].iloc[0]
T = np.array([0.25, .5, 1]) * float(e.exposure_min); Z = [e.z_quarter, e.z_half, e.z_full]
ax[0].plot(T, Z, "o-"); tt = np.linspace(0, 35, 50); k = (T * np.array(Z)).sum() / (T ** 2).sum(); ax[0].plot(tt, k * tt, "k--", lw=.7, label="лінійна залежність $z = kT$")
for v in (3, 5): ax[0].axhline(v, color="gray", ls=":")
ax[0].set_xlabel("експозиція, хв"); ax[0].set_ylabel("z, σ"); ax[0].legend(fontsize=8); ax[0].set_title("порожній контейнер, χ², площина y–z", fontsize=9)
sm = pd.read_csv(os.path.join(S, "significance_yz.csv")); sm = sm[sm.scenario == "empty"]
ax[1].plot(sm.smear_mm, sm.T3sigma_min, "o-", label="3σ"); ax[1].plot(sm.smear_mm, sm.T5sigma_min, "s-", label="5σ"); ax[1].set_xlabel("просторова роздільна здатність трекера, мм"); ax[1].set_ylabel("час експозиції, хв"); ax[1].set_ylim(0, 10); ax[1].legend(fontsize=8)
ax[1].set_title("час виявлення порожнього контейнера", fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(O, "fig_empty.png"), dpi=150); plt.close()
print("ok")
