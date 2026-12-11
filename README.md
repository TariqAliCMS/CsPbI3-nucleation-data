# CsPbI3 nucleation data

Simulation output data and analysis scripts for the paper

**Elastic constraint and δ-phase nucleation in metastable γ-CsPbI3 films**

The repository contains the elastic formation energies computed by the Fourier-spectral
elastic solver, plus the Python scripts that turn them into every figure in the main text
and the Supplementary Material. The solver itself is not included; it is available from
the corresponding authors on reasonable request.

<p align="center"><img src="figures/Figure_2b.png" width="70%"></p>

## Contents

```
data/
  elastic_energies.txt      575 elastic solves: E_case, E_ref, ΔE_el, V_δ for every
                            configuration, nucleus radius and clamping strain
  thick_cap_energies.csv    thick-cap sweep used in Fig. S7
  dsc_steele2019.in         DSC transformation enthalpy and temperature (Steele et al. 2019)
  parameters.in             γ_γδ, |Δg_chem|, T, kinetic cutoff, cap moduli
scripts/
  fit_elastic_energies.py   zero-intercept fits ΔE_el = Δg_el V_δ and the thresholds
  figure_*.py               one script per figure (see table below)
  run_all.py                runs everything in order
results/                    tables written by the scripts
figures/                    every figure as PNG and PDF
```

## Reproducing the figures

```bash
pip install -r requirements.txt
python3 scripts/run_all.py
```

This rewrites `results/` and `figures/` in about 15 seconds. Every number comes from
`data/`; no value is typed into a figure script by hand.

| Figure | Script | Content |
|---|---|---|
| 1 | `figure_1.py` | schematic: clamping strain, nucleus geometries, energy landscape |
| 2a | `figure_2a.py` | ΔE_el vs nucleus volume at 1 % clamping strain |
| 2b | `figure_2b.py` | CNT barrier vs clamping strain with sensitivity ranges |
| 3a | `figure_3a.py` | Δg_el vs clamping strain; zero-net-driving-force limits |
| 3b | `figure_3b_S1.py` | ΔG*/k_BT vs clamping strain; kinetic thresholds |
| 4 | `figure_4.py` | critical strains vs areal stiffness S = E_cap t_cap |
| 5 | `figure_5.py` | kinetic threshold over the cap modulus–thickness plane |
| S1 | `figure_3b_S1.py` | critical nucleus radius R*(ε) |
| S2 | `figure_S2.py` | Δg_el vs clamping strain for P3HT and CuSCN caps |
| S3 | `figure_S3.py` | nucleation barrier in eV |
| S4 | `figure_S4.py` | parity plot, real configurations |
| S5 | `figure_S5.py` | parity plot, model-overlayer grid |
| S6 | `figure_S6_S7.py` | individual Δg_el,i relative to the fit |
| S7 | `figure_S6_S7.py` | Δg_el vs t_cap/R for thick CuSCN caps |
| S8 | `figure_S8.py` | chemical free-energy difference from DSC |

## Figures

### Main text

**Figure 1.** Origin of the clamping strain and the elastic cost of δ-phase nucleation.
<p align="center"><img src="figures/Figure_1.png" width="100%"></p>

**Figure 2.** (a) Elastic formation energy ΔE_el versus nucleus volume at 1 % clamping strain.
(b) CNT barrier versus clamping strain, with the kinetic thresholds and their sensitivity ranges.
<p align="center"><img src="figures/Figure_2a.png" width="45%"> <img src="figures/Figure_2b.png" width="52%"></p>

**Figure 3.** (a) Elastic energy density Δg_el versus clamping strain and the zero-net-driving-force
limits. (b) CNT barrier on a linear scale and the kinetic thresholds.
<p align="center"><img src="figures/Figure_3a.png" width="48%"> <img src="figures/Figure_3b.png" width="48%"></p>

**Figure 4.** Critical clamping strain versus areal stiffness S = E_cap × t_cap for P3HT and CuSCN caps.
<p align="center"><img src="figures/Figure_4.png" width="70%"></p>

**Figure 5.** Kinetic threshold over the cap modulus–thickness plane, from the saturating fit to
the 15 model overlayers.
<p align="center"><img src="figures/Figure_5.png" width="70%"></p>

### Supplementary Material

**Figure S1.** Critical nucleus radius R*(ε): (a) interior and near-surface; (b) interior with the
minimum-size criterion.
<p align="center"><img src="figures/Figure_S1a.png" width="48%"> <img src="figures/Figure_S1b.png" width="48%"></p>

**Figure S2.** Δg_el versus clamping strain for P3HT and CuSCN caps.
**Figure S3.** Nucleation barrier on an absolute energy scale (eV).
<p align="center"><img src="figures/Figure_S2.png" width="48%"> <img src="figures/Figure_S3.png" width="48%"></p>

**Figure S4.** Parity plot, real configurations.
**Figure S5.** Parity plot, model-overlayer grid.
<p align="center"><img src="figures/Figure_S4.png" width="48%"> <img src="figures/Figure_S5.png" width="48%"></p>

**Figure S6.** Individual elastic energy densities relative to the zero-intercept fit.
<p align="center"><img src="figures/Figure_S6.png" width="100%"></p>

**Figure S7.** Saturation of the capped elastic energy density with cap thickness.
**Figure S8.** Chemical free-energy difference from DSC.
<p align="center"><img src="figures/Figure_S7.png" width="48%"> <img src="figures/Figure_S8.png" width="48%"></p>

## Data format

`data/elastic_energies.txt` lists one static elastic solve per row:

| Column | Meaning |
|---|---|
| Material | `NO_CAP` (interior sphere or uncapped near-surface hemisphere), `P3HT`, `CuSCN`, or `CAP_E1`–`CAP_E5` (model overlayers, E = 0.5, 2, 8, 32, 128 GPa, ν = 0.35) |
| Thick | cap thickness (nm) |
| Position | `CENTER` (sphere, V = 4/3 πR³) or `SURFACE` (hemisphere, V = 2/3 πR³) |
| Ppt r | nucleus radius R (nm): 36, 45, 51, 69, 90 |
| Case | clamping strain: case1 = 0 %, case4 = 0.5 %, case2 = 1 %, case5 = 1.5 %, case3 = 2 % |
| E_case, E_ref | elastic energy with and without the nucleus, same stack and strain (J) |
| dE | ΔE_el = E_case − E_ref (J) |
| V, dE/V | nominal nucleus volume (m³) and ΔE_el / V (J m⁻³) |

## Main results

| Quantity | Interior | Near-surface (no cap) |
|---|---|---|
| Δg_el at 1 % clamping strain | 5.27 × 10⁷ J m⁻³ | 3.94 × 10⁷ J m⁻³ |
| Zero-net-driving-force limit ε_c^th | 0.76 % | 1.30 % |
| Kinetic threshold ε_c^kin | 0.28 % | 0.82 % |

With |Δg_chem| = 4.70 × 10⁷ J m⁻³, γ_γδ = 14 mJ m⁻², T = 300 K and (ΔG*/k_BT)_c = 80.
Thresholds for all 23 configurations are in `results/thresholds.csv`, and the fit of
Eq. (S30) behind Fig. 5 is in `results/figure_5_fit.txt`.
