"""Analyse des runs de run_all.ps1 pour le rapport MATH-H410.

Lit resultats.csv, profils_fe.csv, spectre_cible.csv et les tables de donnees_xs,
ecrit les nombres du rapport dans chiffres.tex (macros LaTeX) et les tableaux
dans tab_*.tex. Aucun nombre du rapport n'est tape a la main.

Usage : python3 analyse.py <dossier Monte Carlo>
"""
import sys
import math
import numpy as np
import pandas as pd
from scipy import stats

SRC = sys.argv[1] if len(sys.argv) > 1 else "."
OUT = "."
N_HIST = 10_000_000          # histoires par run (N_MAX dans main.c)
RAYONS = [0.0, 3.5, 6.0, 8.5, 15.0]

res = pd.read_csv(f"{SRC}/resultats.csv")
prof = pd.read_csv(f"{SRC}/profils_fe.csv")
spec = pd.read_csv(f"{SRC}/spectre_cible.csv")

# cible de 0.5 mm de rayon : z doit etre de l'ordre de 1e-5 a 1e-4
assert res["z"].between(1e-6, 1e-3).all(), "z hors de l'ordre attendu : mauvais fichier ?"
assert (prof["N"] == N_HIST).all() and (spec["N"] == N_HIST).all()

macros = {}


def mac(nom, val):
    macros[nom] = val


def num(x, chiffres=3):
    """nombre -> chaine pour \\num{} (notation e si petit ou grand)"""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    if -2 <= e <= 3:
        dec = max(chiffres - 1 - e, 0)
        return f"{x:.{dec}f}"
    return f"{x:.{chiffres - 1}e}".replace("e-0", "e-").replace("e+0", "e")


def valerr(m, s):
    """moyenne et ecart type -> chaine siunitx 'm(s)eX' avec 2 chiffres sur l'incertitude"""
    e = math.floor(math.log10(abs(m)))
    es = math.floor(math.log10(s))
    dec = max(e - es + 1, 0)          # chiffres apres la virgule de la mantisse
    mm, ss = m / 10**e, s / 10**e
    if round(ss * 10**dec) >= 100:      # 99.6 -> 100 : un chiffre de moins
        dec -= 1
    txt = f"{mm:.{dec}f}({round(ss * 10**dec):d})"
    return txt + (f"e{e}" if e != 0 else "")


def pct(x, d=1):
    return f"{100 * x:.{d}f}"


nom_r = {0.0: "Zero", 3.5: "Trois", 6.0: "Six", 8.5: "Huit", 15.0: "Quinze"}

# ------------------------------------------------------------------ resume par cas
lignes = []
for (mode, r), g in res.groupby(["mode", "r"]):
    n = len(g)
    d = dict(mode=mode, r=r, n=n)
    for q in ["z", "C"]:
        m = g[q].mean()
        s = g[q].std(ddof=1)                   # dispersion entre runs
        eps_ann = g[f"eps_{q}"].mean()         # erreur relative annoncee par run
        sig_i = g[q] * g[f"eps_{q}"]           # incertitude absolue annoncee par run
        chi2 = (((g[q] - m) / sig_i) ** 2).sum()
        d.update({
            f"{q}_m": m, f"{q}_s": s, f"{q}_sm": s / math.sqrt(n),
            f"{q}_eps_ann": eps_ann, f"{q}_disp": s / m,
            f"{q}_ratio": (s / m) / eps_ann, f"{q}_chi2": chi2,
            f"{q}_p": stats.chi2.sf(chi2, n - 1),
            f"{q}_fom_med": (1 / (g[f"eps_{q}"] ** 2 * g["t"])).median(),
        })
    d.update(t_med=g["t"].median(), t_tot_med=g["t_total"].median(),
             nth_m=g["n_th"].mean(), nth_min=g["n_th"].min(), nth_max=g["n_th"].max(),
             nepi_m=g["n_epi"].mean(), nrap_m=g["n_rap"].mean(),
             epsC_min=g["eps_C"].min(), epsC_max=g["eps_C"].max())
    lignes.append(d)
S = pd.DataFrame(lignes).set_index(["mode", "r"])
S.to_csv(f"{OUT}/resume_cas.csv")

sp = S.loc["split"]
an = S.loc["analogue"]
z0 = sp.loc[0.0, "z_m"]

# ------------------------------------------------------------------ macros generales
mac("NHist", r"\num{1e7}")
mac("NRuns", f"{sp.loc[0.0, 'n']:d}")
mac("NHistCas", r"\num{1e8}")
mac("NRunsTot", f"{len(res):d}")
temps = pd.read_csv(f"{SRC}/temps_run_all.csv", header=None)
mac("TempsCampagne", f"{temps.iloc[-1, 1] / 60:.0f}")   # min, derniere campagne

for r in RAYONS:
    k = nom_r[r]
    mac(f"z{k}", valerr(sp.loc[r, "z_m"], sp.loc[r, "z_sm"]))
    mac(f"zRel{k}", f"{sp.loc[r, 'z_m'] / z0:.2f}")
    mac(f"zEps{k}", pct(sp.loc[r, "z_eps_ann"]))
    mac(f"C{k}", valerr(sp.loc[r, "C_m"], sp.loc[r, "C_sm"]))

rmax = sp["z_m"].idxmax()
mac("zRmax", f"{rmax:g}")
mac("zDmax", f"{2 * rmax:g}")
mac("zRatioMax", f"{sp['z_m'].max() / z0:.1f}")
mac("zEpsMin", pct(sp["z_eps_ann"].min()))
mac("zEpsMax", pct(sp["z_eps_ann"].max()))
mac("CEpsSplitMin", pct(sp["C_eps_ann"].min()))
mac("CEpsSplitMax", pct(sp["C_eps_ann"].max()))
mac("CQuinzeSurZero", f"{sp.loc[15.0, 'C_m'] / sp.loc[0.0, 'C_m']:.3f}")
mac("CBaisseQuinze", pct(1 - sp.loc[15.0, 'C_m'] / sp.loc[0.0, 'C_m'], 1))
dC = sp.loc[0.0, "C_m"] - sp.loc[15.0, "C_m"]
mac("CDiffSig", f"{dC / math.hypot(sp.loc[0.0, 'C_sm'], sp.loc[15.0, 'C_sm']):.1f}")

# analogue contre splitting
for r in [0.0, 15.0]:
    k = nom_r[r]
    mac(f"CAn{k}", valerr(an.loc[r, "C_m"], an.loc[r, "C_sm"]))
    mac(f"zAn{k}", valerr(an.loc[r, "z_m"], an.loc[r, "z_sm"]))
    ecart = (an.loc[r, "C_m"] - sp.loc[r, "C_m"]) / math.hypot(an.loc[r, "C_sm"], sp.loc[r, "C_sm"])
    mac(f"CEcartSig{k}", f"{ecart:+.1f}")
    ecz = (an.loc[r, "z_m"] - sp.loc[r, "z_m"]) / math.hypot(an.loc[r, "z_sm"], sp.loc[r, "z_sm"])
    mac(f"zEcartSig{k}", f"{ecz:+.1f}")
    for q in ["C", "z"]:
        g = sp.loc[r, f"{q}_fom_med"] / an.loc[r, f"{q}_fom_med"]
        mac(f"{q}Gain{k}", f"{g:.1f}" if g < 10 else f"{g:.0f}")
        mac(f"{q}FomSp{k}", num(sp.loc[r, f"{q}_fom_med"], 2))
        mac(f"{q}FomAn{k}", num(an.loc[r, f"{q}_fom_med"], 2))
    mac(f"tSp{k}", f"{sp.loc[r, 't_med']:.1f}")
    mac(f"tAn{k}", f"{an.loc[r, 't_med']:.1f}")
    mac(f"tRatio{k}", f"{sp.loc[r, 't_med'] / an.loc[r, 't_med']:.2f}")
    mac(f"tPlus{k}", f"{100 * (sp.loc[r, 't_med'] / an.loc[r, 't_med'] - 1):.0f}")

mac("CEpsAnMin", pct(an["epsC_min"].min()))
mac("CEpsAnMax", pct(an["epsC_max"].max()))
mac("NthAnMin", f"{an['nth_min'].min():d}")
mac("NthAnMax", f"{an['nth_max'].max():d}")
mac("NthSpMin", f"{sp['nth_min'].min():d}")
mac("NthSpMax", f"{sp['nth_max'].max():d}")
mac("NepiAn", f"{an['nepi_m'].mean():.0f}")
mac("NepiSp", f"{sp['nepi_m'].mean():.0f}")
mac("NthAnMoy", f"{an['nth_m'].mean():.1f}")
mac("NthSpMoy", f"{sp['nth_m'].mean():.0f}")

# runs analogues : C et eps_C en fonction du nombre de thermiques
ra = res[res["mode"] == "analogue"]
mac("CorrNthC", f"{np.corrcoef(ra['n_th'], ra['C'])[0, 1]:.2f}")
r0 = ra[ra["n_th"] == 0]
mac("NRunsZeroTh", f"{len(r0):d}")
mac("EpsZeroThMax", pct(r0["eps_C"].max()))
hi = ra[ra["n_th"] >= 5]
mac("EpsManyThMin", pct(hi["eps_C"].min()))
mac("NRunsManyTh", f"{len(hi):d}")

# part des thermiques dans C et dans sa variance (runs analogues sans sphere, poids 1)
g0 = ra[ra["r"] == 0.0]
c_th, c_ep, c_fa = 0.9 * g0["n_th"].mean(), 0.1 * g0["n_epi"].mean(), 1e-3 * g0["n_rap"].mean()
v_th, v_ep, v_fa = 0.81 * g0["n_th"].mean(), 0.01 * g0["n_epi"].mean(), 1e-6 * g0["n_rap"].mean()
mac("ThCShare", f"{100 * c_th / (c_th + c_ep + c_fa):.0f}")
mac("ThVarShare", f"{100 * v_th / (v_th + v_ep + v_fa):.0f}")
ec = [abs((an.loc[r, "C_m"] - sp.loc[r, "C_m"]) / math.hypot(an.loc[r, "C_sm"], sp.loc[r, "C_sm"])) for r in [0.0, 15.0]]
mac("CEcartMax", f"{max(ec):.1f}")
mac("zHuitBaisse", f"{100 * (1 - sp.loc[8.5, 'z_m'] / sp.loc[6.0, 'z_m']):.1f}")
mac("EpsRatioAnSp", f"{an['C_eps_ann'].mean() / sp.loc[[0.0, 15.0], 'C_eps_ann'].mean():.0f}")

# comparaison avec le premier modele de diffusion (direction uniforme dans le labo)
import os
if os.path.exists("resultats_premier_modele.csv"):
    old = pd.read_csv("resultats_premier_modele.csv")
    o = old[old["mode"] == "split"].groupby("r")[["z", "C"]].mean()
    mac("CHausseModele", f"{100 * (sp.loc[0.0, 'C_m'] / o.loc[0.0, 'C'] - 1):.0f}")
    mac("zQuinzeModele", f"{sp.loc[15.0, 'z_m'] / o.loc[15.0, 'z']:.1f}")

# dispersion observee contre erreur annoncee (tous les cas)
rat = pd.concat([S["z_ratio"], S["C_ratio"]])
mac("RatioMin", f"{rat.min():.2f}")
mac("RatioMax", f"{rat.max():.2f}")
pv = pd.concat([S["z_p"], S["C_p"]])
mac("PvalMin", f"{pv.min():.2f}")
mac("NTestsChi", f"{len(pv):d}")
lo, hi_ = stats.chi2.ppf([0.025, 0.975], sp.loc[0.0, "n"] - 1) / (sp.loc[0.0, "n"] - 1)
for r in [0.0, 15.0]:
    mac(f"CpAn{nom_r[r]}", f"{an.loc[r, 'C_p']:.3f}")
    mac(f"CRatioAn{nom_r[r]}", f"{an.loc[r, 'C_ratio']:.2f}")
mac("zRatioSpMin", f"{sp['z_ratio'].min():.2f}")
mac("zRatioSpMax", f"{sp['z_ratio'].max():.2f}")
mac("CRatioSpMin", f"{sp['C_ratio'].min():.2f}")
mac("CRatioSpMax", f"{sp['C_ratio'].max():.2f}")
mac("CpSpMin", f"{sp['C_p'].min():.2f}")
mac("zpMin", f"{S['z_p'].min():.2f}")
mac("SpreadPrec", f"{100 / math.sqrt(2 * (sp.loc[0.0, 'n'] - 1)):.0f}")
mac("ChiBandeLo", f"{math.sqrt(lo):.2f}")
mac("ChiBandeHi", f"{math.sqrt(hi_):.2f}")

# ------------------------------------------------------------------ tableaux
def ligne_r(r):
    return "no sphere" if r == 0 else f"{2 * r:g}"


with open(f"{OUT}/tab_capture.tex", "w") as f:
    for r in RAYONS:
        x = sp.loc[r]
        f.write(f"{r:g} & {ligne_r(r)} & \\num{{{valerr(x.z_m, x.z_sm)}}} & "
                f"{x.z_m / z0:.2f} & {pct(x.z_eps_ann)} & {pct(x.z_disp)} & "
                f"{pct(x.z_sm / x.z_m, 2)} \\\\\n")
    for r in [0.0, 15.0]:
        x = an.loc[r]
        f.write(f"{r:g} (analogue) & {ligne_r(r)} & \\num{{{valerr(x.z_m, x.z_sm)}}} & "
                f"{x.z_m / z0:.2f} & {pct(x.z_eps_ann)} & {pct(x.z_disp)} & "
                f"{pct(x.z_sm / x.z_m, 2)} \\\\\n")

with open(f"{OUT}/tab_detecteur.tex", "w") as f:
    for mode, lab in [("split", "splitting"), ("analogue", "analogue")]:
        rr = RAYONS if mode == "split" else [0.0, 15.0]
        for r in rr:
            x = S.loc[(mode, r)]
            f.write(f"{lab} & {r:g} & \\num{{{valerr(x.C_m, x.C_sm)}}} & {pct(x.C_eps_ann)} & "
                    f"{pct(x.C_disp)} & {pct(x.C_sm / x.C_m, 2)} & "
                    f"{int(x.nth_min)}--{int(x.nth_max)} \\\\\n")
        if mode == "split":
            f.write("\\midrule\n")

with open(f"{OUT}/tab_fom.tex", "w") as f:
    for r in [0.0, 15.0]:
        for mode, lab in [("analogue", "analogue"), ("split", "splitting")]:
            x = S.loc[(mode, r)]
            f.write(f"{r:g} & {lab} & {x.t_med:.1f} & {pct(x.C_eps_ann)} & "
                    f"\\num{{{num(x.C_fom_med, 2)}}} & {pct(x.z_eps_ann)} & "
                    f"\\num{{{num(x.z_fom_med, 2)}}} & FOMFE{mode}{nom_r[r]} \\\\\n")
        f.write("\\addlinespace\n" if r == 0.0 else "")

with open(f"{OUT}/tab_verif.tex", "w") as f:
    for (mode, r), x in S.iterrows():
        lab = "split" if mode == "split" else "analogue"
        f.write(f"{lab} & {r:g} & {pct(x.z_eps_ann)} & {pct(x.z_disp)} & {x.z_ratio:.2f} & "
                f"{pct(x.C_eps_ann)} & {pct(x.C_disp)} & {x.C_ratio:.2f} \\\\\n")

# ------------------------------------------------------------------ profils du fer
prof = prof.merge(res[["graine", "t"]], on="graine")
P = (prof.groupby(["mode", "r", "reaction", "produit", "tranche", "x_milieu"])
     .agg(m=("taux_par_cm", "mean"), s=("taux_par_cm", "std"), n=("taux_par_cm", "size"),
          eps_ann=("eps_r", "mean"))
     .reset_index())
P["sm"] = P["s"] / np.sqrt(P["n"])
P.to_csv(f"{OUT}/profils_moyens.csv", index=False)

dx = 0.5
fom_fe = {}
for r in [0.0, 15.0]:
    for mode in ["analogue", "split"]:
        g = prof[(prof["mode"] == mode) & (prof["r"] == r) & (prof["reaction"] == "Fe54_MT102")
                 & (prof["tranche"] == prof["tranche"].max())]
        fom = (1 / (g["eps_r"] ** 2 * g["t"])).median()
        fom_fe[(mode, r)] = fom
        mac(f"FeEpsDeep{'Sp' if mode == 'split' else 'An'}{nom_r[r]}", pct(g["eps_r"].mean()))
    mac(f"FeGain{nom_r[r]}", f"{fom_fe[('split', r)] / fom_fe[('analogue', r)]:.0f}")

# FOM du fer dans le tableau des FOM
txt = open(f"{OUT}/tab_fom.tex").read()
for (mode, r), v in fom_fe.items():
    txt = txt.replace(f"FOMFE{mode}{nom_r[r]}", f"\\num{{{num(v, 2)}}}")
open(f"{OUT}/tab_fom.tex", "w").write(txt)

demi_vie = {"Fe55": r"\SI{2.74}{y}", "Fe59": r"\SI{44.5}{d}", "Mn54": r"\SI{312}{d}",
            "Mn56": r"\SI{2.58}{h}"}
nom_reac = {"Fe54_MT102": r"$^{54}$Fe(n,$\gamma$)", "Fe58_MT102": r"$^{58}$Fe(n,$\gamma$)",
            "Fe54_MT103": r"$^{54}$Fe(n,p)", "Fe56_MT103": r"$^{56}$Fe(n,p)"}
prod_tex = {"Fe55": r"$^{55}$Fe", "Fe59": r"$^{59}$Fe", "Mn54": r"$^{54}$Mn", "Mn56": r"$^{56}$Mn"}
with open(f"{OUT}/tab_activation.tex", "w") as f:
    for reac in ["Fe54_MT102", "Fe58_MT102", "Fe54_MT103", "Fe56_MT103"]:
        for j, r in enumerate([0.0, 15.0]):
            g = P[(P["mode"] == "split") & (P["r"] == r) & (P["reaction"] == reac)].sort_values("tranche")
            produit = g["produit"].iloc[0]
            tete = f"{nom_reac[reac]} & {prod_tex[produit]} & {demi_vie[produit]}" if j == 0 else "& &"
            cas = "none" if r == 0 else f"{r:g}"
            if reac == "Fe56_MT103":
                lim = g["m"].max() + 2 * g["sm"].max()
                f.write(f"{tete} & {cas} & \\multicolumn{{3}}{{c}}{{not resolved: $<\\num{{{num(lim, 1)}}}$ per cm}} \\\\\n")
                continue
            av, ar = g.iloc[0], g.iloc[-1]
            tr = prof[(prof["mode"] == "split") & (prof["r"] == r) & (prof["reaction"] == reac)]
            par_run = tr.groupby("graine")["taux_par_cm"].sum() * dx
            tot, tot_s = par_run.mean(), par_run.std(ddof=1) / math.sqrt(len(par_run))
            f.write(f"{tete} & {cas} & \\num{{{valerr(av.m, av.sm)}}} & \\num{{{valerr(ar.m, ar.sm)}}} & "
                    f"\\num{{{valerr(tot, tot_s)}}} \\\\\n")
        if reac != "Fe56_MT103":
            f.write("\\addlinespace[2pt]\n")

for reac, k in [("Fe54_MT102", "FeCinq"), ("Fe58_MT102", "FeNeuf"), ("Fe54_MT103", "MnQuatre")]:
    for r in [0.0, 15.0]:
        g = P[(P["mode"] == "split") & (P["r"] == r) & (P["reaction"] == reac)].sort_values("tranche")
        mac(f"Att{k}{nom_r[r]}", f"{g['m'].iloc[0] / g['m'].iloc[-1]:.0f}")
        # longueur de relaxation par ajustement exponentiel sur les 10 tranches les plus profondes
        x, y = g["x_milieu"].values[10:], np.log(g["m"].values[10:])
        mac(f"Lrel{k}{nom_r[r]}", f"{-1 / np.polyfit(x, y, 1)[0]:.1f}")
g0 = P[(P["mode"] == "split") & (P["r"] == 0.0)]
ng = g0[g0["reaction"] == "Fe54_MT102"]["m"].values
np_ = g0[g0["reaction"] == "Fe54_MT103"]["m"].values
mac("RapportNgNpAvant", f"{ng[0] / np_[0]:.0f}")
mac("RapportNgNpFond", f"{ng[-1] / np_[-1]:.0f}")
# rapport r=15 / r=0 sur l'activation totale Fe55
t15 = P[(P["mode"] == "split") & (P["r"] == 15.0) & (P["reaction"] == "Fe54_MT102")]["m"].sum()
t00 = ng.sum()
mac("FeCinqQuinzeSurZero", f"{t15 / t00:.2f}")
mac("FeCinqBaisseQuinze", f"{100 * (1 - t15 / t00):.0f}")
eps_all = prof[(prof["mode"] == "split") & (prof["reaction"] != "Fe56_MT103")]["eps_r"]
mac("FeEpsSpMax", pct(eps_all.max()))
fe55 = prof[prof["reaction"] == "Fe54_MT102"]
dern = fe55[fe55["tranche"] == fe55["tranche"].max()]
prem = fe55[fe55["tranche"] == 0]
mac("FeEpsAnFond", pct(dern[dern["mode"] == "analogue"]["eps_r"].mean()))
mac("FeEpsAnAvant", pct(prem[prem["mode"] == "analogue"]["eps_r"].mean()))
mac("FeEpsSpFond", pct(dern[dern["mode"] == "split"]["eps_r"].mean()))
# analogue contre splitting sur le profil Fe55 (tranche par tranche)
dev = []
for r in [0.0, 15.0]:
    a = P[(P["mode"] == "analogue") & (P["r"] == r) & (P["reaction"] == "Fe54_MT102")].sort_values("tranche")
    s_ = P[(P["mode"] == "split") & (P["r"] == r) & (P["reaction"] == "Fe54_MT102")].sort_values("tranche")
    dev += list((a["m"].values - s_["m"].values) / np.hypot(a["sm"].values, s_["sm"].values))
dev = np.array(dev)
mac("FeDevMax", f"{np.abs(dev).max():.1f}")
dint = []
dpct = 0.0
for r in [0.0, 15.0]:
    vals = {}
    for mode in ["analogue", "split"]:
        g = prof[(prof["mode"] == mode) & (prof["r"] == r) & (prof["reaction"] == "Fe54_MT102")]
        pr = g.groupby("graine")["taux_par_cm"].sum() * dx
        vals[mode] = (pr.mean(), pr.std(ddof=1) / math.sqrt(len(pr)))
    dint.append(abs(vals["analogue"][0] - vals["split"][0]) / math.hypot(vals["analogue"][1], vals["split"][1]))
    dpct = max(dpct, 100 * abs(vals["analogue"][0] / vals["split"][0] - 1))
mac("FeIntSig", f"{max(dint):.1f}")
mac("FeIntPct", f"{dpct:.1f}")
mac("FeDevRms", f"{np.sqrt((dev ** 2).mean()):.2f}")

# ------------------------------------------------------------------ spectre
Sp = (spec.groupby(["mode", "r", "bin", "E_bas", "E_haut", "E_milieu"])
      .agg(m=("flux_par_lethargie", "mean"), s=("flux_par_lethargie", "std"),
           n=("flux_par_lethargie", "size"))
      .reset_index())
Sp["sm"] = Sp["s"] / np.sqrt(Sp["n"])
Sp.to_csv(f"{OUT}/spectre_moyen.csv", index=False)


def part(r, emin, emax):
    g = Sp[(Sp["mode"] == "split") & (Sp["r"] == r)]
    du = math.log(10) / 10
    tot = (g["m"] * du).sum()
    sel = g[(g["E_bas"] >= emin * 0.999) & (g["E_haut"] <= emax * 1.001)]
    return (sel["m"] * du).sum() / tot, tot


for r in RAYONS:
    k = nom_r[r]
    fth, tot = part(r, 1e-5, 0.5)
    fepi, _ = part(r, 0.5, 1e5)
    mac(f"SpTh{k}", pct(fth))
    mac(f"SpEpi{k}", pct(fepi))
    mac(f"SpFast{k}", pct(1 - fth - fepi))
    mac(f"SpTot{k}", num(tot, 3))
g0s = Sp[(Sp["mode"] == "split") & (Sp["r"] == 0.0) & (Sp["m"] > 0)]
mac("EminZero", f"{g0s['E_bas'].min():.2f}")
fth0, _ = part(0.0, 1e-5, 0.5)
mac("SpThZeroTxt", "$<0.1$" if fth0 < 5e-4 else pct(fth0))
# pic thermique : energie du maximum de E phi(E) sous 1 eV pour r = 6
g6 = Sp[(Sp["mode"] == "split") & (Sp["r"] == 6.0) & (Sp["E_haut"] < 1.0)]
mac("PicThSix", f"{g6.loc[g6['m'].idxmax(), 'E_milieu']:.3f}")

# ------------------------------------------------------------------ source
E = np.linspace(0, 10, 200001)
chi = 13.287 * E ** 1.05 * np.exp(-E / 0.28)
F = np.concatenate([[0], np.cumsum((chi[1:] + chi[:-1]) / 2 * np.diff(E))])
mac("SrcNorme", f"{F[-1]:.3f}")
mac("SrcMoy", f"{np.trapezoid(E * chi, E) / F[-1]:.2f}")
mac("SrcSupDeux", f"{100 * (1 - np.interp(2.0, E, F) / F[-1]):.1f}")
mac("SrcPerte", f"{100 * (1 - F[-1]):.1f}")
mac("SrcPic", f"{E[np.argmax(chi)]:.2f}")

# ------------------------------------------------------------------ densites (memes formules que extraction.h)
NA = 6.02214076e23
MM = dict(H=1.008, C=12.011, B=10.811, Fe=55.845, Cd=112.414, Au=196.966569)
RHO = dict(PE=0.94, B=2.32, Fe=7.874, Cd=8.65, Au=19.30)
W_B = 0.05
AB = dict(H1=0.999885, C12=0.9893, B10=0.199, B11=0.801, Fe54=0.05845, Fe56=0.91754, Fe58=0.00282)
ab_cd = dict(zip(["Cd106", "Cd108", "Cd110", "Cd111", "Cd112", "Cd113", "Cd114", "Cd116"],
                 [0.0125, 0.0089, 0.1249, 0.1280, 0.2413, 0.1222, 0.2873, 0.0749]))
MM_PE = 2 * MM["C"] + 4 * MM["H"]
Nm = RHO["PE"] * NA / MM_PE
rho_pb = 1 / ((1 - W_B) / RHO["PE"] + W_B / RHO["B"])
N_pe = (1 - W_B) * rho_pb * NA / MM_PE
N_b = W_B * rho_pb * NA / MM["B"]
N_fe = RHO["Fe"] * NA / MM["Fe"]
N_cd = RHO["Cd"] * NA / MM["Cd"]
N_au = RHO["Au"] * NA / MM["Au"]
dens = {
    "PE": {"H1": 4 * Nm * AB["H1"], "C12": 2 * Nm * AB["C12"]},
    "BPE": {"H1": 4 * N_pe * AB["H1"], "C12": 2 * N_pe * AB["C12"],
            "B10": N_b * AB["B10"], "B11": N_b * AB["B11"]},
    "Fe": {"Fe56": N_fe},
    "Cd": {k: N_cd * v for k, v in ab_cd.items()},
    "Au": {"Au197": N_au},
}
mac("RhoBPE", f"{rho_pb:.4f}")
nom_iso = {"H1": "H", "C12": "C", "B10": "Bdix", "B11": "Bonze", "Fe56": "Fe", "Au197": "Au"}
for mat, d in dens.items():
    for iso, v in d.items():
        if iso in nom_iso:
            mac(f"N{mat}{nom_iso[iso]}", f"\\num{{{num(v, 3)}}}")
mac("NCdTot", f"\\num{{{num(N_cd, 3)}}}")
mac("NFeQuatre", f"\\num{{{num(N_fe * AB['Fe54'], 3)}}}")
mac("NFeHuit", f"\\num{{{num(N_fe * AB['Fe58'], 3)}}}")

# ------------------------------------------------------------------ sections efficaces
XS = f"{SRC}/donnees_xs"


def lit(nom):
    try:
        a = np.loadtxt(f"{XS}/{nom}.dat", comments="#")
        return a[:, 0], a[:, 1]
    except OSError:
        return None


def sig(nom, E):
    t = lit(nom)
    E = np.atleast_1d(np.asarray(E, dtype=float))
    return np.zeros_like(E) if t is None else np.interp(E, *t)


Ea, sa = lit("Au197_MT102")
m = (Ea > 3) & (Ea < 7)
i = np.argmax(sa[m])
mac("AuResE", f"{Ea[m][i]:.2f}")
mac("AuResSig", f"{float(f'{sa[m][i]:.3g}'):.0f}")
mac("AuTh", f"{sig('Au197_MT102', 0.0253)[0]:.1f}")
mac("CdTh", f"{float(f'{sig('Cd113_MT102', 0.0253)[0]:.3g}'):.0f}")
mac("BTh", f"{sig('B10_MT107', 0.0253)[0]:.4g}")
# libre parcours dans l'or
mac("AuLpmRes", f"{1e4 / (N_au * sa[m][i] * 1e-24):.0f}")       # micrometres
mac("AuLpmTh", f"{10 / (N_au * sig('Au197_MT102', 0.0253)[0] * 1e-24):.1f}")  # mm (capture seule)
# transmission thermique de la feuille de Cd (incidence normale, 1 mm)
Sig_cd = sum(N_cd * f_ * sig(f"{k}_MT102", 0.0253)[0] * 1e-24 for k, f_ in ab_cd.items())
mac("CdTrans", f"\\num{{{num(math.exp(-Sig_cd * 0.1), 1)}}}")
Sig_cd1 = sum(N_cd * f_ * sig(f"{k}_MT102", 1.0)[0] * 1e-24 for k, f_ in ab_cd.items())
mac("CdTransUn", f"{math.exp(-Sig_cd1 * 0.1):.2f}")


def ecart_somme(iso, mts, emax):
    E1, s1 = lit(f"{iso}_MT1")
    sel = (E1 <= emax)
    som = sum(sig(f"{iso}_MT{mt}", E1[sel]) for mt in mts)
    return np.max(np.abs(som / s1[sel] - 1))


emax_ok = 3e6
ec = max(ecart_somme("H1", [2, 102], emax_ok), ecart_somme("C12", [2, 102, 4], emax_ok),
         ecart_somme("Fe56", [2, 102, 4], emax_ok))
mac("SommeMax", f"\\num{{{num(ec, 1)}}}")


def manque(iso, mts, E0=1e6):
    s1 = sig(f"{iso}_MT1", E0)[0]
    return 1 - sum(sig(f"{iso}_MT{mt}", E0)[0] for mt in mts) / s1


mq = {"Au197": manque("Au197", [2, 102]), "B10": manque("B10", [2, 102, 107]),
      "B11": manque("B11", [2, 102])}
mq_cd = [manque(k, [2, 102]) for k in ab_cd]
mac("ManqueAu", pct(mq["Au197"], 0))
mac("ManqueBdix", pct(mq["B10"], 1))
mac("ManqueBdixDeux", pct(manque("B10", [2, 102, 107], 2e6), 0))
mac("ManqueCdMin", pct(min(mq_cd), 0))
mac("ManqueCdMax", pct(max(mq_cd), 0))

# part des chocs inelastiques dans le fer au-dessus de l'ouverture du 2e niveau (2.12 MeV),
# pondere par le spectre source (borne haute : le flux dans la porte est plus mou)
Ef4, s4f = lit("Fe56_MT4")
Eg = np.linspace(1e-6, 10, 200001)
wg = 13.287 * Eg ** 1.05 * np.exp(-Eg / 0.28) * np.interp(Eg * 1e6, Ef4, s4f, left=0.0)
m1, m2 = Eg >= 0.862, Eg >= 2.12
mac("FeInelHaut", f"{100 * np.trapezoid(wg[m2], Eg[m2]) / np.trapezoid(wg[m1], Eg[m1]):.0f}")

# ------------------------------------------------------------------ geometrie / importances
imp = [1.0, 1.0, 2.75, 8.85, 11.6, 15.3, 20.3, 27.2, 39.0]
mac("ImpRapMax", f"{max(b / a for a, b in zip(imp[:-1], imp[1:])):.1f}")
mac("FracCible", f"{100 * (0.05 / 1.25) ** 2:.2f}")

# ------------------------------------------------------------------ ecriture
with open(f"{OUT}/chiffres.tex", "w") as f:
    f.write("% genere par analyse.py -- ne pas modifier a la main\n")
    for k, v in macros.items():
        f.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")
print(f"{len(macros)} macros ecrites")
print(S[["z_m", "z_sm", "z_eps_ann", "z_disp", "C_m", "C_sm", "C_eps_ann", "C_disp",
         "C_fom_med", "z_fom_med", "t_med"]].to_string())
