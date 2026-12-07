"""Figures du rapport (PDF vectoriels). A lancer apres analyse.py, dans le meme dossier.

Usage : python3 figures.py <dossier Monte Carlo>
"""
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, Polygon
from matplotlib.lines import Line2D

SRC = sys.argv[1] if len(sys.argv) > 1 else "."
plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
    "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.0,
    "axes.linewidth": 0.6, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02, "hatch.linewidth": 0.5,
})
W = 6.3      # largeur du texte [in]

res = pd.read_csv(f"{SRC}/resultats.csv")
S = pd.read_csv("resume_cas.csv").set_index(["mode", "r"])
P = pd.read_csv("profils_moyens.csv")
Sp = pd.read_csv("spectre_moyen.csv")
RAYONS = [0.0, 3.5, 6.0, 8.5, 15.0]
STY = {0.0: ("-", "o"), 3.5: ("--", "s"), 6.0: ("-.", "^"), 8.5: (":", "D"), 15.0: ((0, (6, 1.5, 1, 1.5, 1, 1.5)), "v")}
GRIS = {0.0: "0.0", 3.5: "0.25", 6.0: "0.0", 8.5: "0.35", 15.0: "0.0"}

# ======================================================================= 1. geometrie
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 3.1), gridspec_kw=dict(width_ratios=[1.25, 1]))
PE = dict(facecolor="0.88", edgecolor="0.4", hatch="////", lw=0.4)
FE = dict(facecolor="0.55", edgecolor="0.2", lw=0.4)
CD = dict(facecolor="black", edgecolor="black", lw=0)


def murs(ax):
    # blocs de PE boré : carre de 100 cm moins cavite et renfoncement
    ax.add_patch(Polygon([(-50, -50), (50, -50), (50, 50), (5.1, 50), (5.1, 40.1), (40.1, 40.1),
                          (40.1, -40.1), (-40.1, -40.1), (-40.1, 40.1), (-5.1, 40.1), (-5.1, 50),
                          (-50, 50)], closed=True, **PE))
    # porte : PE 40.1-45 (deja dans le carre), fer 45-55
    ax.add_patch(Rectangle((45, -20), 10, 40, **FE))
    # cadmium (1 mm, cote cavite)
    for (x0, y0, w, h) in [(-40.1, -40.1, 80.2, 0.1), (-40.1, 40, 35.0, 0.1), (5.1, 40, 35.0, 0.1),
                           (-40.1, -40.1, 0.1, 80.2), (40, -40.1, 0.1, 80.2),
                           (-5.1, 40, 0.1, 10), (5, 40, 0.1, 10)]:
        ax.add_patch(Rectangle((x0, y0), w, h, **CD))
    # lignes de perte
    ax.plot([50, 50, -50, -50, 50, 50], [20, 50, 50, -50, -50, -20], "k--", lw=0.9)
    ax.plot([50, 80, 80, 50], [20, 20, -20, -20], "k--", lw=0.9)
    ax.add_patch(Circle((60, 0), 1.0, facecolor="white", edgecolor="black", lw=0.8))


murs(a)
for r in [1.25, 3.5, 6, 8.5, 15]:
    a.add_patch(Circle((0, 0), r, fill=False, ls=(0, (2, 1.5)), lw=0.6, ec="0.2"))
a.plot(0, 0, "k.", ms=2)
a.plot(0, 45, marker="*", color="black", ms=8)
a.annotate("S (0, 45)", (0, 45), (12, 46), fontsize=7.5, va="center",
           arrowprops=dict(arrowstyle="-", lw=0.5))
a.annotate("T + spheres\n$r$ = 3.5, 6, 8.5, 15", (10.6, -10.6), (-36, -30), fontsize=7.5,
           arrowprops=dict(arrowstyle="-", lw=0.5))
a.annotate("D", (61, 1), (66, 10), fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5))
a.text(-30, 44.5, "borated PE", fontsize=7.5, ha="center", va="center",
       bbox=dict(fc="white", ec="none", pad=0.6))
a.text(0, 25, "cavity (vacuum)", fontsize=7.5, ha="center")
a.annotate("Cd (1 mm)", (-40, 10), (-34, 16), fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5))
a.text(50, -18, "Fe", fontsize=7.5, ha="center", color="white")
a.text(50, 23, "door", fontsize=7.5, ha="center")
a.text(66, -27, "loss lines", fontsize=7.5, ha="center")
a.set(xlim=(-53, 83), ylim=(-53, 53), aspect="equal", xlabel="$x$ (cm)", ylabel="$y$ (cm)")
a.set_title("(a) 2D geometry", fontsize=9)

# zoom sur la porte
murs(b)
bords = [40.0, 42.5, 45.0, 47.0, 49.0, 51.0, 53.0, 55.0]
imp = [1.0, 2.75, 8.85, 11.6, 15.3, 20.3, 27.2, 39.0]
for x in np.arange(45.5, 55.0, 0.5):
    b.plot([x, x], [-20, 20], color="0.85", lw=0.25)
for x in bords:
    b.plot([x, x], [-20, 20], color="black", lw=0.9)
centres = [(u + v) / 2 for u, v in zip(bords[:-1], bords[1:])] + [57.0]
for c, I, k in zip(centres, imp, range(1, 9)):
    b.text(c, 22.5, f"{I:g}", rotation=90, fontsize=7, ha="center", va="bottom",
           bbox=dict(fc="white", ec="none", pad=0.3))
    b.text(c, -23.0, f"{k}" if k < 8 else "after Fe", fontsize=7, ha="center", va="top")
b.text(38.9, 22.5, "$I$:", fontsize=7, ha="right", va="bottom")
b.text(38.9, -23.0, "layer:", fontsize=7, ha="right", va="top")
b.annotate("Fe slices\n(0.5 cm)", (52.2, 10), (58.5, 13), fontsize=7, ha="center",
           arrowprops=dict(arrowstyle="-", lw=0.5))
b.annotate("D", (60.5, 0.9), (61, 5), fontsize=7.5, arrowprops=dict(arrowstyle="-", lw=0.5))
b.set(xlim=(37.5, 62), ylim=(-30, 33), xlabel="$x$ (cm)", ylabel="$y$ (cm)")
b.text(42.7, 0, "borated PE", rotation=90, fontsize=7, ha="center", va="center",
       bbox=dict(fc="white", ec="none", pad=0.5))
b.text(50, -16, "Fe", fontsize=7.5, ha="center", color="white")
b.set_title("(b) door, not to scale: layers and importances $I$", fontsize=9)
fig.tight_layout(w_pad=0.6)
fig.savefig("fig/geometrie.pdf")
plt.close(fig)

# ======================================================================= 2. z(r)
fig, ax = plt.subplots(figsize=(3.4, 2.5))
sp = S.loc["split"]
an = S.loc["analogue"]
for r in RAYONS:
    g = res[(res["mode"] == "split") & (res["r"] == r)]
    ax.plot(np.full(len(g), r) - 0.35, g["z"] * 1e4, ".", color="0.6", ms=2.5)
ax.errorbar(RAYONS, sp["z_m"] * 1e4, yerr=sp["z_sm"] * 1e4, fmt="o-", color="black", ms=4, capsize=2.5,
            label="splitting, mean of 10 runs")
ax.errorbar(np.array([0.0, 15.0]) + 0.4, an["z_m"] * 1e4, yerr=an["z_sm"] * 1e4, fmt="s", mfc="white",
            color="black", ms=4, capsize=2.5, label="analogue, mean of 10 runs")
ax.plot([], [], ".", color="0.6", label="single runs ($10^7$ histories)")
ax.set(xlabel="outer radius of the PE sphere $r$ (cm)", ylabel="capture in target $z$ ($10^{-4}$ per source n)",
       xticks=RAYONS, xticklabels=["none", "3.5", "6", "8.5", "15"], ylim=(0, 3.3))
ax.legend(loc="upper right")
fig.savefig("fig/capture_r.pdf")
plt.close(fig)

# ======================================================================= 3. spectre
fig, ax = plt.subplots(figsize=(W, 3.2))
for r in RAYONS:
    g = Sp[(Sp["mode"] == "split") & (Sp["r"] == r)].sort_values("bin")
    g = g[g["E_bas"] >= 1e-4]
    E = np.append(g["E_bas"].values, g["E_haut"].values[-1])
    y = g["m"].values
    ls, mk = STY[r]
    lab = "no sphere" if r == 0 else f"$r$ = {r:g} cm"
    ax.stairs(np.where(y > 0, y, np.nan), E, color=GRIS[r], ls=ls, lw=1.0, label=lab)
    ok = y > 0
    ax.errorbar(g["E_milieu"].values[ok], y[ok], yerr=g["sm"].values[ok], fmt="none",
                ecolor=GRIS[r], elinewidth=0.5, capsize=0)
    ax.plot(g["E_milieu"].values[ok][::6], y[ok][::6], mk, color=GRIS[r], mfc="white", ms=3.2, mew=0.7)
for x, t in [(0.125, "0.125 eV\n(D: thermal)"), (0.5, "0.5 eV\n(Cd cut-off)"), (4.9, "4.9 eV\n(Au resonance)")]:
    ax.axvline(x, color="0.5", lw=0.6, ls=(0, (1, 1.5)))
    ax.text(x * 1.1, 1.5e-7, t.replace("\n", " "), fontsize=6.5, va="bottom", rotation=90)
ax.set(xscale="log", yscale="log", xlim=(1e-4, 1.2e7), ylim=(1e-7, 3e-2),
       xlabel="neutron energy $E$ (eV)",
       ylabel=r"$E\,\phi(E)$ (cm$^{-1}$ per source n)")
h, l = ax.get_legend_handles_labels()
from matplotlib.lines import Line2D
h = [Line2D([], [], color=GRIS[r], ls=STY[r][0], marker=STY[r][1], mfc="white", ms=3.2, mew=0.7) for r in RAYONS]
ax.legend(h, l, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=5, handlelength=3.2)
fig.savefig("fig/spectre.pdf")
plt.close(fig)

# ======================================================================= 4. profil d'activation
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.9), gridspec_kw=dict(width_ratios=[1.5, 1]))
reacs = [("Fe54_MT102", r"$^{54}$Fe(n,$\gamma$)$^{55}$Fe", "o"),
         ("Fe58_MT102", r"$^{58}$Fe(n,$\gamma$)$^{59}$Fe", "s"),
         ("Fe54_MT103", r"$^{54}$Fe(n,p)$^{54}$Mn", "^")]
for reac, lab, mk in reacs:
    for r, ls, mf in [(0.0, "-", "black"), (15.0, "--", "white")]:
        g = P[(P["mode"] == "split") & (P["r"] == r) & (P["reaction"] == reac)].sort_values("tranche")
        a.errorbar(g["x_milieu"], g["m"], yerr=g["sm"], fmt=mk, ls=ls, color="black", mfc=mf,
                   ms=3, mew=0.7, capsize=1.5, elinewidth=0.6,
                   label=lab + (" (no sphere)" if r == 0 else " ($r$ = 15 cm)"))
a.set(yscale="log", xlabel="depth in the door $x$ (cm)", ylabel="reactions per cm per source n",
      xlim=(44.8, 55.2))
sec = a.secondary_xaxis("top", functions=(lambda x: x - 45, lambda d: d + 45))
sec.set_xlabel("depth in iron (cm)", fontsize=8)
sec.tick_params(direction="in", labelsize=7)
hr = [Line2D([], [], color="black", marker=mk, ls="none", ms=3) for _, _, mk in reacs]
hc = [Line2D([], [], color="black", ls="-", marker="o", ms=3), Line2D([], [], color="black", ls="--", marker="o", mfc="white", ms=3)]
a.legend(hr + hc, [l for _, l, _ in reacs] + ["no sphere (filled)", "$r$ = 15 cm (open)"],
         loc="lower left", fontsize=6.3, ncol=2, columnspacing=1.0)
a.set_ylim(3e-10, 1e-4)
# panneau b : analogue / splitting pour Fe55
for r, mk, mf, dx_ in [(0.0, "o", "black", -0.06), (15.0, "s", "white", 0.06)]:
    ga = P[(P["mode"] == "analogue") & (P["r"] == r) & (P["reaction"] == "Fe54_MT102")].sort_values("tranche")
    gs = P[(P["mode"] == "split") & (P["r"] == r) & (P["reaction"] == "Fe54_MT102")].sort_values("tranche")
    q = ga["m"].values / gs["m"].values
    dq = q * np.hypot(ga["sm"].values / ga["m"].values, gs["sm"].values / gs["m"].values)
    b.errorbar(gs["x_milieu"].values + dx_, q, yerr=dq, fmt=mk, color="black", mfc=mf, ms=3, mew=0.7,
               capsize=1.5, elinewidth=0.6, label="no sphere" if r == 0 else "$r$ = 15 cm")
b.axhline(1, color="0.4", lw=0.6)
b.set(xlabel="$x$ (cm)", ylabel=r"analogue / splitting ($^{55}$Fe)", xlim=(44.8, 55.2), ylim=(0.95, 1.05))
b.legend(loc="upper left")
fig.tight_layout(w_pad=1.2)
fig.savefig("fig/activation.pdf")
plt.close(fig)

# ======================================================================= 5. efficacite
fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.8), gridspec_kw=dict(width_ratios=[1.15, 1]))
for k, (mode, mk, mf, lab) in enumerate([("analogue", "s", "white", "analogue"),
                                          ("split", "o", "black", "splitting")]):
    for j, r in enumerate([0.0, 15.0]):
        g = res[(res["mode"] == mode) & (res["r"] == r)].reset_index(drop=True)
        x = np.arange(1, len(g) + 1) + 11 * j + (0.18 if mode == "split" else -0.18)
        a.errorbar(x, g["C"] * 1e6, yerr=g["C"] * g["eps_C"] * 1e6, fmt=mk, color="black", mfc=mf,
                   ms=3, mew=0.7, capsize=1.5, elinewidth=0.6, label=lab if j == 0 else None)
        m = S.loc[("split", r), "C_m"] * 1e6
        a.plot([11 * j + 0.5, 11 * j + 10.5], [m, m], color="0.5", lw=0.6, ls="--")
a.set(xticks=[5.5, 16.5], xticklabels=["no sphere\n(runs 1 to 10)", "$r$ = 15 cm\n(runs 1 to 10)"],
      ylabel=r"$C$ per run ($10^{-6}$ per source n)")
ymin = (res["C"] * (1 - res["eps_C"])).min() * 1e6
ymax = (res["C"] * (1 + res["eps_C"])).max() * 1e6
a.set_ylim(ymin - 0.05 * (ymax - ymin), ymax + 0.35 * (ymax - ymin))
a.legend(loc="upper center", ncol=2)
a.set_title("(a) detector counts, one point per run", fontsize=9)
# FOM
import json
labels = ["$C$ (D)", "$z$ (target)", r"$^{55}$Fe, last slice"]
fom = {}
prof = pd.read_csv(f"{SRC}/profils_fe.csv").merge(res[["graine", "t"]], on="graine")
for mode in ["analogue", "split"]:
    for r in [0.0, 15.0]:
        g = prof[(prof["mode"] == mode) & (prof["r"] == r) & (prof["reaction"] == "Fe54_MT102") & (prof["tranche"] == 19)]
        fom[(mode, r)] = [S.loc[(mode, r), "C_fom_med"], S.loc[(mode, r), "z_fom_med"],
                          (1 / (g["eps_r"] ** 2 * g["t"])).median()]
xs = np.arange(3)
wb = 0.2
for k, (mode, r, hatch, fc, lab) in enumerate([
        ("analogue", 0.0, "", "white", "analogue, no sphere"),
        ("split", 0.0, "", "0.3", "splitting, no sphere"),
        ("analogue", 15.0, "////", "white", "analogue, $r$ = 15"),
        ("split", 15.0, "\\\\\\\\", "0.7", "splitting, $r$ = 15")]):
    b.bar(xs + (k - 1.5) * wb, fom[(mode, r)], wb, color=fc, edgecolor="black", hatch=hatch, lw=0.6, label=lab)
b.set(yscale="log", xticks=xs, xticklabels=labels, ylabel=r"FOM $=1/(\varepsilon_r^2 T)$ (s$^{-1}$)",
      ylim=(1, 1e4))
b.legend(loc="upper left", fontsize=6.3, ncol=2)
b.set_title("(b) figure of merit (median of 10 runs)", fontsize=9)
fig.tight_layout(w_pad=1.0)
fig.savefig("fig/efficacite.pdf")
plt.close(fig)
print("figures ecrites")
