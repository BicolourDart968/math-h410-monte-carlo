# MATH-H410 Monte Carlo project: neutron transport in a shielded cavity

Maxime Ribant, ULB, academic year 2026-2027.
Assigned case: source 1 (Am-Li), sphere set 2 (outer diameters 7, 12, 17, 30 cm), target 2 (Au-197).

2D Monte Carlo neutron transport code in C (OpenMP) with splitting and Russian roulette in the door.
It computes (a) the radiative capture in the gold target with and without the hollow PE spheres,
(b) the counts in detector D, (c) the activation profile of the iron of the door, and the
spectrum at the target position. The report is in [`rapport/rapport.pdf`](rapport/rapport.pdf).

## Files

| Path | Content |
|---|---|
| `main.c` | history loop, free flight, collisions, scores, statistics, CSV output |
| `functions.h` | source spectrum, geometry (`region`, `prochaine_coupure`), importances and `changer_importance`, RNG (xoshiro256**), cross-section lookup, collision sampling, detector efficiency |
| `extraction.h` | materials and number densities, reading of the ENDF tables, ln E index, activation tables |
| `donnees_xs/` | ENDF/B-VIII.0 pointwise cross sections from JANIS (OECD-NEA), one file per isotope and MT |
| `run_all.ps1` | runs the full campaign: 10 runs per case (5 radii with splitting, 2 analogue cases) |
| `resultats.csv`, `profils_fe.csv`, `spectre_cible.csv` | results of the campaign used in the report |
| `rapport/` | LaTeX report, figures, and the Python scripts that compute every number of the report |

## Build and run

```
gcc -O3 -march=native -fopenmp main.c -o mc -lm
./mc 15      # splitting, sphere of outer radius 15 cm
./mc 15 a    # analogue run (all importances = 1)
./mc 0       # no sphere
```

Each run uses 10^7 histories (`N_MAX` in `main.c`), prints a `CSV,...` line and appends the activation
profile and the spectrum to `profils_fe.csv` and `spectre_cible.csv`. On Windows, `run_all.ps1`
runs the 70 runs and writes `resultats.csv`.

## Report

```
cd rapport
python3 analyse.py ..     # writes chiffres.tex and tab_*.tex from the CSV files
python3 figures.py ..     # writes fig/*.pdf
pdflatex rapport.tex      # twice, for the references
```

Requires pandas, matplotlib, scipy, and the LaTeX packages siunitx, algorithms, algorithmicx and tikz.
