# Code and data for "Polarization-Dependent Orbital-Mode Redistribution of Radio Emission in Earth's Magnetized Plasma: Predicting OAM Signatures"

N. Moriya, siOnet – Applied Modeling Research. Manuscript submitted to *Radio Science*.

This repository contains the reference-ray profile and the scripts that reproduce every
numerical result, table value, and figure of the manuscript and its Supporting Information (SI).
Section, equation, table, and figure numbers below refer to the revised manuscript.

## 1. Requirements

| Package | Needed by | Tested version |
|---|---|---|
| Python | all scripts | 3.13 |
| numpy | all scripts | 2.5 |
| matplotlib | `figures_1.py`, `figures_S1.py` | 3.11 |
| scipy | `compare_archive.py` | 1.18 |
| sympy | `proj_check.py` | 1.14 |
| PyIRI, ppigrf | `generate_profile.py`, `final_checks.py` | PyIRI 0.1.6 and 0.1.7; ppigrf 2.2 (with IGRF-14 coefficients) |

```
pip install numpy scipy matplotlib sympy
pip install PyIRI ppigrf            # only for the regeneration checks of Section 6
```

All scripts are run from the repository folder and write their output to the current folder.
Run times on a two-core machine are given in brackets.

## 2. Files

| File | Purpose | Manuscript item |
|---|---|---|
| `iri_igrf_lofar_profile.csv` | Archived IRI/IGRF reference-ray profile, 93 altitudes, 80–1000 km | SI S11, Table S1 |
| `channels.py` | Module: first-order channel weights and scalar baseline for a profile | used by the next two scripts |
| `channel_table.py` | Channel weights for one frequency and mode width | Table 2; SI S9, S11 |
| `figures_1.py` | Figures 1 and 2 | Figures 1, 2; SI S12 |
| `figures_S1.py` | Fixed-profile frequency dependence of the channels | Figure S1; SI S12 |
| `prescribed_kernel_check.py` | Tests of the first-order amplitude integral | SI S10 |
| `proj_check.py` | Symbolic circular projection | SI S7, test 1 |
| `bpm_isotropic.py` | Split-step test, isotropic linear gradient, and power check | SI S7, test 2; S7 "Formal adjoint and power" |
| `mode_elements.py` | Mode elements of the derived operator | SI S7, test 3; Eq. (25) |
| `bpm_aniso.py` | Split-step test of the anisotropic operator | SI S7, test 3 |
| `bpm_aniso_power.py` | Power check of the anisotropic operator, with refraction | SI S7, "Formal adjoint and power" |
| `uniform_exact.py` | Exact Maxwell-eigenmode propagation in a uniform magnetized plasma | SI S7, test 4 |
| `iri_igrf_benchmark_revised.py` | Audit of the benchmark and exact Appleton–Hartree check | Eq. (42); SI S11 |
| `generate_profile.py` | Regenerates the reference-ray profile from PyIRI and IGRF-14 | SI S11, "Regeneration" |
| `compare_archive.py` | Quadrature checks and comparison of archived and regenerated profiles | SI S11, "Quadrature", "Regeneration" |
| `final_checks.py` | Stencil and altitude-step convergence on regenerated profiles | SI S11, "Stencil and modal scale", "Quadrature" |

The script that originally generated `iri_igrf_lofar_profile.csv` is not part of this archive.
`generate_profile.py` is a new, independent regeneration (Section 6).

## 3. Main-text Table 2 and the benchmark values

```
python channel_table.py iri_igrf_lofar_profile.csv            # 150 MHz, w = 5 km   [1 s]
python channel_table.py iri_igrf_lofar_profile.csv 5000 150e6 # same, explicit arguments
```
Arguments: profile, mode width in m (default 5000), frequency in Hz (default 150e6).
For other frequencies, the 150-MHz profile is rescaled at fixed N_e, B_0, and geometry
(X ∝ f⁻², Y ∝ f⁻¹, δn ∝ f⁻³).

Expected output at 150 MHz, w = 5 km:

| Quantity | Output | Manuscript |
|---|---|---|
| Faraday rotation χ | 3.427 rad (∫δn ds = 1.0902 m) | Section 3.1; SI S11 |
| δn gradient, same branch Δℓ = −b | bound 9.165e-20, signed 2.574e-23 | Eq. (42), Table 2 |
| vertical reconstruction / archived gradient | 0.967 | Table 2 caption (3%) |
| δn gradient, cross branch Δℓ = −3b | bound 1.375e-19, signed 3.862e-23 | Table 2 |
| uniform conversion Δℓ = −2b | W = 2.534e-18; envelope 2/(k̄w)⁴ = 3.276e-17 | Eq. (43), Table 2 |
| vector gradient | bound 1.271e-15, signed 4.842e-19; branches 1.2500e-15 / 1.2918e-15 | Table 2 |
| walk-off | 0.123 m per branch, W = 3.027e-10 | Table 2 |
| scalar baseline | tilt 1.547e-5 rad, displacement 66.72 m, W = 7.479e-3 | Eq. (44) text, Table 2 |
| scalar branch difference | 2.256e-7 rad, 1.075 m, 2.9%, W = 1.6e-6 | Table 2 |

Fixed-profile exponents (SI S9): running the script at 50e6 and 1200e6 gives
slopes −2 (scalar tilt), −4 (scalar displacement), −6 (vector gradient, walk-off),
and −8 (δn gradient).

## 4. Figures

```
python figures_1.py                                  # Figures 1 and 2   [1 s]
python figures_S1.py iri_igrf_lofar_profile.csv      # Figure S1         [1 s]
```
Outputs: `fig_W_vs_f.png` (Figure 1), `fig_phase_mismatch.png` (Figure 2),
`fig_S1_fixed_profile.png` (Figure S1), each with a JSON file of the plotted data.
`figures_S1.py` prints the fitted slopes between 50 and 350 MHz:
−2.04 (scalar tilt and displacement), −6.00 (vector gradient), −8.00 (δn gradient).

## 5. Verification of the derived operator (SI Section S7) and of the amplitude integral (SI Section S10)

| Command | Expected output | SI item |
|---|---|---|
| `python proj_check.py` [2 s] | all four differences `0` | S7 test 1 |
| `python bpm_isotropic.py` [30 s] | \|a(+,+1)\| = \|a(−,−1)\| = 3.5355e-4; other first sidebands ≈ 1.5e-11 | S7 test 2 |
| `python bpm_isotropic.py V` [30 s] | E₊ centroid x = 12.50 (= gZ²/4); power change −1.248e-3, and 9.8e-5 with E_z included | S7 test 2; "Formal adjoint and power" |
| `python mode_elements.py` [1 s] | mode elements for a density gradient and a field-strength gradient, and the projections onto ℓ = −4…3 | S7 test 3; S8 |
| `python bpm_aniso.py 1` [40 s] | same(ℓ=+1) \|a\| = 3.8226e-4, prediction 3.8225e-4 | S7 test 3 |
| `python bpm_aniso.py -1` [40 s] | same(ℓ=−1) \|a\| = 5.7353e-4, prediction 5.7338e-4 | S7 test 3 |
| `python bpm_aniso_power.py 1` [40 s] | θ = −5.244e-2; change of ∫\|E⊥\|² −1.377e-3 (θ²/2 = 1.375e-3); with E_z 1.25e-4 | S7 "Formal adjoint and power" |
| `python bpm_aniso_power.py -1` [40 s] | θ = −7.947e-2; change −3.121e-3 (θ²/2 = 3.158e-3); with E_z 4.1e-5 | S7 "Formal adjoint and power" |
| `python uniform_exact.py 0` [3 s] | \|a(−,−2)\| = 3.230e-9, prediction 3.287e-9 | S7 test 4 |
| `python uniform_exact.py 8` [4 s] | \|a(+,±1)\| = 5.476e-5, prediction 5.518e-5 | S7 test 4 |
| `python prescribed_kernel_check.py` [1 s] | exponents −4, −6, −8; asymmetry 0; W₋/W₊ = 0.25; unitarity 1.6e-14; ratio 0.78 at the strong coupling | S10 tests 1–6 |

`bpm_aniso.py` takes the input branch (1 or −1) and an optional density gradient (default 4e-4).
`uniform_exact.py` takes the field angle in degrees and the path length in m (default 5e5).
These tests use dimensionless or exaggerated parameters, as stated in SI S7.

## 6. IRI/IGRF benchmark checks (SI Section S11)

### 6.1 Benchmark audit and exact Appleton–Hartree index
```
python iri_igrf_benchmark_revised.py --input-profile iri_igrf_lofar_profile.csv --output-dir out   [1 s]
```
Prints the weight bound W0 = 9.165e-20 (Eq. (42)).
`out/iri_igrf_benchmark_revised_summary.json` contains, at 150 MHz, the median (9.8e-5) and maximum (7.0e-4)
relative difference between the quasi-longitudinal δn and the exact Appleton–Hartree half-difference
(SI S11, "Exact index").
`out/iri_igrf_benchmark_revised_sensitivity.csv` tabulates the scaling of Eq. (S84).

### 6.2 Quadrature on the archived profile
```
python compare_archive.py iri_igrf_lofar_profile.csv          [1 s]
```
Expected: W0 = 9.1654e-20; Simpson / trapezoid = 0.892; 20-km subsample / 10-km = 1.363.

### 6.3 Regeneration of the profile
```
python generate_profile.py 5                                   # h = 5 km, 10-km steps   [10 s]
STEP_KM=1 python generate_profile.py 5                         # 1-km steps
python compare_archive.py iri_igrf_lofar_profile.csv regenerated_profile_h5_step10.csv
```
`generate_profile.py` takes one or more stencils h in km and writes
`regenerated_profile_h{h}_step{step}.csv` with the columns of the archived file.
The configuration is fixed in the script: LOFAR core, 21 June 2020 12:00 UT,
solar elevation 60.13°, azimuth 191.86°, F10.7 = 73 sfu, CCIR coefficients, 150 MHz.

Expected comparison with PyIRI 0.1.6:
slant distance, |B0|, and cos θ_kB agree within 1e-5;
N_e agrees within 0.1% outside 120–220 km, where the regenerated density is up to 2.4 times larger;
|∇⊥δn| agrees within 1% outside 110–220 km;
the regenerated W0 is 7.39e-20.
The results depend on the PyIRI version: version 0.1.7 gives a median density about 25% lower.
To use a specific version, install it in a separate environment, e.g. `pip install PyIRI==0.1.6`.

### 6.4 Stencil and altitude-step convergence
```
python final_checks.py               [30 s]
```
Computes W0 for h = 1, 2.5, 5, 10, 20 km, altitude steps 10 and 1 km, and the CCIR and URSI coefficients,
and writes `final_checks_<PyIRI version>.json`.
Expected with PyIRI 0.1.6, h = 5 km: 7.39e-20 and 7.80e-20 (CCIR, 10 and 1 km);
8.43e-20 and 9.14e-20 (URSI). With PyIRI 0.1.7: 5.39e-20 and 5.71e-20 (CCIR); 6.44e-20 and 6.53e-20 (URSI).
Across the stencils, W0 changes by at most 5% relative to h = 5 km.

## 7. Citation

Moriya, N. (2026). Simulation Code for Spin–Orbit Conversion of Solar Radiation in Earth's Magnetized Plasma [Software].
Zenodo. https://doi.org/10.5281/zenodo.20282374
