# Construit les tables du fer naturel (FeNat_MT2, MT102, MT4) a partir des tables JANIS
# ENDF/B-VIII.0 des isotopes, ponderees par les abondances atomiques (extraction.h).
#   elastique : a56*Fe56_MT2 + somme_i a_i*(MT1_i - MT102_i), i = Fe54, Fe57, Fe58
#               (toutes les reactions autres que la capture de ces isotopes traitees en diffusion elastique)
#   capture   : somme_i a_i*MT102_i (4 isotopes)
#   inelastique : a56*Fe56_MT4 (premier niveau de Fe56, comme avant)
# Sigma_t = somme des trois = section totale du fer naturel.
import numpy as np, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "donnees_xs")
a = {"Fe54": 0.05845, "Fe56": 0.91754, "Fe57": 0.02119, "Fe58": 0.00282}

def lit(nom):
    d = np.loadtxt(os.path.join(D, nom + ".dat"), comments="#")
    return d[:, 0], d[:, 1]

T = {n: lit(n) for n in ["Fe56_MT2", "Fe56_MT102", "Fe56_MT4",
                         "Fe54_MT1", "Fe54_MT102", "Fe57_MT1", "Fe57_MT102", "Fe58_MT1", "Fe58_MT102"]}
E = np.unique(np.concatenate([T[n][0] for n in T if not n.endswith("MT4")]))
f = lambda n: np.interp(E, T[n][0], T[n][1], left=T[n][1][0], right=T[n][1][-1])
f4 = lambda n: np.interp(E, T[n][0], T[n][1], left=0.0, right=T[n][1][-1])   # 0 sous le seuil

el = a["Fe56"] * f("Fe56_MT2")
cap = a["Fe56"] * f("Fe56_MT102")
for i in ("Fe54", "Fe57", "Fe58"):
    el += a[i] * np.maximum(f(i + "_MT1") - f(i + "_MT102"), 0.0)
    cap += a[i] * f(i + "_MT102")
ine = a["Fe56"] * f4("Fe56_MT4")

for nom, s, note in (("FeNat_MT2", el, "a56*Fe56 MT2 + sum a_i (MT1-MT102), i=54,57,58"),
                     ("FeNat_MT102", cap, "sum a_i MT102, i=54,56,57,58"),
                     ("FeNat_MT4", ine, "a56*Fe56 MT4")):
    with open(os.path.join(D, nom + ".dat"), "w") as fo:
        fo.write(f"# E [eV]  sigma [b]  ({nom}, natural iron, ENDF/B-VIII.0 via JANIS: {note})\n")
        for e, v in zip(E, s):
            fo.write(f"{e:.6E} {v:.6E}\n")
    print(nom, len(E), "points")

tot56 = f("Fe56_MT2") + f("Fe56_MT102") + f4("Fe56_MT4")
for e0 in (0.0253, 1.0, 24.4e3, 1e6):
    k = np.argmin(abs(E - e0))
    print(f"E = {e0:9.4g} eV : sigma_t Fe56 = {tot56[k]:7.3f} b, fer naturel = {el[k]+cap[k]+ine[k]:7.3f} b, sigma_el {el[k]:.3f} b")
