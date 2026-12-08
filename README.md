# Ultrasound-assisted Stöber silica: computational analysis

This repository holds the code and data for the computational part of:

> P. S. Dhavale, P. Patil, A. A. Dhere, H. A. Patil, P. B. Nazare, N. M. More.
> *Ultrasound-Assisted Stöber Synthesis of Amorphous Silica Spheres: Effect of TEOS
> Concentration on Yield, Particle Size and Colloidal Stability.* (submitted to the
> Journal of Sol-Gel Science and Technology)

Running it reproduces every calculated number, Figs. 2 and 8, and the figures in
Online Resources 1 and 2.

## Quick start
```bash
pip install -r requirements.txt
python run_all.py          # results and figures are written to ./outputs
```
It runs in under ten minutes on a laptop.

## What each script does
| Script | Purpose | Evidence type |
|---|---|---|
| `src/wp1_mass_balance.py` | Stoichiometry, theoretical SiO₂, molar ratios, water requirement | Experimental records |
| `src/wp2_particle_number.py` | Particles formed per batch from mass and DLS size; Fig. 2 | Experimental data + literature density |
| `src/wp3_kinetics.py` | Rate law fitted to Giesche (1994); consecutive hydrolysis–condensation ODEs; reaction-order projections; Fig. 8 | Literature parameters → theoretical predictions |
| `src/wp4_cavitation.py` | Keller–Miksis (Rayleigh–Plesset family) single-bubble model with vapour trapping; solvent, vapour-pressure, frequency and pressure studies | Theory with stated assumptions |
| `src/wp5_energy.py` | Sonication energy per kg SiO₂ from measured electrical input | Measured input; drying/stirring assumed (labelled) |

## Data
- `data/giesche1994_table1.csv`: published first-order rate constants and induction
  times, transcribed from H. Giesche, *J. Eur. Ceram. Soc.* 14 (1994) 189–204,
  [doi:10.1016/0955-2219(94)90087-6](https://doi.org/10.1016/0955-2219(94)90087-6).
- `data/solvent_properties.csv`: liquid properties at 25 °C (approximate CRC Handbook
  values). The `reaction_mixture` row is an assumed estimate.
- The batch recipes, weighed masses, DLS/zeta results and sonicator panel readings
  are experimental records of this study; they're defined in `src/common.py`.

## What these models are not
- No rate constant is derived from this study's end-point data. The kinetic curves
  are predictions from published rate laws, and the water concentration used here
  (~18.5 mol L⁻¹) lies above the fitted literature range (3–13 mol L⁻¹).
- The bubble model gives trends between cases, not absolute collapse temperatures.
- The ultrasound "rate enhancement" is a scenario (sensitivity study), not a
  measurement. No stirring-only control experiment was performed.

## AI assistance
The code in this repository was written with the help of an AI assistant (Claude,
Anthropic). The authors checked the inputs, equations and results and are responsible
for them. This matches the AI-use statement in the paper's Methods section.

## Requirements
Python ≥ 3.10, NumPy, SciPy, Matplotlib (see `requirements.txt`).

## Licence
MIT (see `LICENSE`).
