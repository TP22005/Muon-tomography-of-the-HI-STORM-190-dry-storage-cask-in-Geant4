# Muon tomography of the HI-STORM 190 dry storage cask in Geant4

Practice project: simulation of cosmic-muon scattering tomography of a HI-STORM 190 (MPC-31) spent-fuel cask.
Reproduces and extends A.Sh. Georgadze, arXiv:2112.03274 (comparison also with Poulson et al., arXiv:1604.08938).

* Geant4 **11.3.2** (geant4-11-03-patch-02), multithreaded; also tested with 11.5.0
* Physics list: `FTFP_BERT` + `G4EmStandardPhysics_option4`, production cut 10 mm
* Python 3 analysis (numpy, pandas, scipy, matplotlib)

## Repository layout

| Path | Content |
|---|---|
| `config/models/full.json` | geometry and tracker parameters (single source of truth) |
| `config/generate_geometry_header.py` | validates overlaps/fit and generates `include/GeometryParameters.hh` |
| `src/`, `include/`, `main.cc` | Geant4 application (detector, generator, actions, run output) |
| `macros/` | `sample.mac.in` (run template), `overlap_check.mac`, `vis.mac`, `init_vis.mac` |
| `run_short.sh` | skip-aware plan of all runs used in the report (~1 h on 4 cores) |
| `analysis/analyze.py` | PoCA, KS test, ROC/AUC, POCA maps |
| `analysis/significance.py` | significance vs exposure, chi^2 estimator, resolution 0.15/1/3/5 mm |
| `analysis/significance2.py` | mean scattering angle in the fuel region (second estimator) |
| `analysis/significance3.py` | mean scattering angle in an ROI around the removed assembly (third estimator) |
| `analysis/make_figures.py` | angle distributions and POCA maps for all scenarios |
| `analysis/truth_check.py` | truth-trajectory check: <theta^2> of muons crossing assembly #0 (reference vs test vs empty) |
| `analysis/radiography.py` | scattering radiography: <theta^2> without threshold vs entry coordinates (y0, z0), ROI estimator, ROI scan, maps |
| `analysis/make_radiography_figures.py` | figures of the radiography (`results/fig_radiography.png`, `results/fig_roi_delta.png`) |
| `analysis/central_pair.py`, `analysis/make_report_figures.py` | PoCA difference map of the main pair; figures of the report |
| `highland/` | stand-alone Geant4 test of multiple scattering against the Highland formula |
| `docs/` | generator and Highland checks (png) |
| `results/` | tables and figures of the final run |

## Build

    mkdir -p build && cd build && cmake .. && make -j$(nproc) && cd ..
    ./build/full macros/overlap_check.mac 2>&1 | grep -c "Overlap is detected"    # must print 0

Requirements: Geant4 with MT and data sets, CMake >= 3.16, a C++17 compiler (`source geant4.sh` first).

## Model

Dimensions from Table 3 of V.V. Derenhovskyi, Ye.A. Menshenin, *Nuclear Power and the Environment* 2021, N3(22), 37-47
(doi 10.31717/2311-8253.21.3.5): HI-STORM 190 height 5097 mm; concrete R 1047-1746 mm; MPC-31 shell R 917-962 mm;
assembly length 4.57 m, 31 assemblies. Stacking of the canister is an assumption.

**Fuel assembly (v6).** Each of the 31 assemblies is a hexagonal prism (234 mm across flats, 4570 mm long) filled with a *homogenised*
mixture (`VVER1000_FA_HOMOG`) of UO2, Zr alloys and stainless steel with the real assembly mass 761.5 kg
(mean density 3.51 g/cm3; the earlier solid-UO2 model gave 2.2 t per assembly). Mass and composition: Westinghouse VVER-1000
RWFA fuel datasheet (UO2 550.9 kg, Zr alloys 145.459 kg, stainless steel 48.723 kg, Inconel 718 16.456 kg treated as steel).

Four 3.6 x 3.6 m scintillator planes (positions read from Fig. 1 of the paper, normal along x, 1 m between planes of a pair).

**Generator (v6).** The flux through a horizontal plane is I(E,theta) cos(theta), with the zenith-angle-dependent spectrum of
Guan et al., arXiv:1509.06176 (modified Gaisser formula; `include/CosmicFlux.hh`), mu+/mu- = 1.25, 0.1-100 GeV kinetic energy.
Without the spectrum dependence this is dN/dcos(theta) ~ cos^3(theta). Sampling is restricted to the region of the sky and plane that can reach
all four planes; the equivalent exposure is reconstructed in `RunAction` from the number of attempts:
T = attempts / (F_angle * F_geom * Phi * S), F_angle = fraction of the flux with cos(theta) <= 0.75 (computed numerically),
Phi = 7741 muons/m2/min the horizontal flux in 0.1-100 GeV, S = 400 m2. `docs/flux_check.png` compares the sampled and analytical distributions.

**Physics validation.** `highland/` contains a stand-alone Geant4 program that sends muons through Al, Fe and Pb plates and
compares the width of the multiple-scattering angle with the Highland formula (`docs/highland_check.png`): ratio 0.985-1.084, mean 1.029.

## Scenario commands (macro, before `/run/initialize`)

    /cask/missingAssembly <i>          remove assembly i (0..30), repeatable
    /cask/empty true                   empty cask
    /cask/dummyMaterial G4_Pb | G4_STAINLESS-STEEL
    /cask/dummyAssembly <i>            equal-mass dummy (761.5 kg) of assembly i: lead ~1415 mm, stainless steel ~2008 mm long
    /cask/gen/saveSource true|false    write muon_source.csv

## Run

    ./run_short.sh build/full samples_v6     # all scenarios of the report; skip-aware, can be stopped and restarted
    # stop: pkill -f run_short.sh; pkill -x full

Events per sample (equivalent exposure): reference (full cask) 6 x 240 000 (62.0 min each); test (assembly #0 missing) 4 x 240 000 (62.0 min);
empty cask, 2 and 4 missing, #27 (near tracker), #29 (far), steel and lead dummy: 2 x 120 000 each (31.0 min).
Total 4.08 million events, 1 316 209 of them registered in all four tracker planes (about 32 %).
Each run writes `muon_tracks.csv` (event_id, x/y/z and E at the four planes, angle, energy deposits) and `exposure.txt`
(events, attempts, exposure in minutes). Exposure = generation attempts / (angular fraction x geometric fraction x flux x 400 m^2).

## Validation (before the results)

    cd highland && ./run_highland.sh && python3 analyze_highland.py   # multiple scattering: Geant4 vs Highland formula (Al, Fe, Pb)
    g++ -O2 analysis/flux_sampler_test.cc -o flux_test && ./flux_test  # muon generator: angular and energy distribution

Result: ratio of the Geant4 width to the Highland formula 0.985-1.084 (mean 1.03) for 36 material/thickness/momentum combinations (`docs/highland_check.png`);
sampled cos(theta) agrees with the analytic distribution within 1 % for cos(theta) > 0.2 (`docs/flux_check.png`).

## Analysis

Main estimator (statistic of the report): scattering radiography. For every muon with tracks in all four planes the incoming line
(planes 4 -> 3) is extrapolated to the plane x = 0, giving the entry coordinates (y0, z0). The statistic is S = <min(theta^2, c)>
(theta = angle between the incoming and outgoing line, **no lower angle threshold**, upper 2 % of theta^2 clipped, c = 98th percentile of the reference sample).
It does not depend on the localisation of the PoCA point along the muon direction (x).
Region of interest for a removed assembly at y_i: |y0 - y_i| < 60 mm, |dy/dx| < 0.15, |z0 + 112.5| < 2000 mm (fixed from the geometry; the scan of 16 other widths is in `results/radiography_scan.csv`).

    python3 -I analysis/truth_check.py samples_v6                   # truth-trajectory check (pooled samples, bootstrap error)
    python3 -I analysis/radiography.py samples_v6 --out results     # ROI estimator for all scenarios and 4 resolutions, ROI scan, maps
    python3 -I analysis/make_radiography_figures.py results results # figures

Additional (PoCA-based) estimators used for comparison with the paper:

    python3 -I analysis/analyze.py samples_v6 --proj yz --split 1   # PoCA, KS test, ROC/AUC with bootstrap error; --proj xy|yz, --split 1|2|4, --nboot 2000
    python3 -I analysis/significance.py samples_v6 --proj yz         # chi^2 significance; 3 sigma / 5 sigma times for 0.15, 1, 3, 5 mm
    python3 -I analysis/significance3.py samples_v6 --mode strip     # mean PoCA angle (theta > 50 mrad) in the region of interest (strip|disc)
    python3 -I analysis/central_pair.py samples_v6                   # full cask vs without central assembly, y-z maps and difference in sigma
    python3 -I analysis/make_figures.py samples_v6                   # PoCA maps, angle distributions, angle vs entry coordinate
    python3 -I analysis/make_report_figures.py samples_v6            # figures of the report

CSV files in `results/` are UTF-8 with BOM; in a Ukrainian-locale Excel use Data -> From Text/CSV with the comma delimiter.

## Results (summary, new model, Geant4 11.3.2)

* Fuel: homogenised VVER-1000 assembly, 761.5 kg, 3.51 g/cm^3 (UO2 72.3 %, Zr alloys 19.1 %, steel 8.6 % by mass), source: Westinghouse datasheet.
* **Truth-trajectory check** (`results/truth_check.txt`): for muons whose incoming line passes through the centre of assembly #0 (|y0| < 40 mm, |dy/dx| < 0.1)
  <theta^2> (no threshold, upper 2 % clipped) is **-19.7 +- 6.8 %** lower in the test runs (assembly #0 removed) than in the reference runs; empty cask: -52.6 +- 8.1 %.
  For all lines touching the assembly volume (|y0| < 100 mm): -3.5 +- 2.2 % (the effect is diluted by lines crossing the edge of the assembly).
* **Scattering radiography** (ROI estimator, resolution 0.15 mm, change of <theta^2> in the ROI with respect to the reference, `results/radiography_roi.csv`):

| Scenario | Exposure, min | Change, % | Significance, sigma |
|---|---|---|---|
| empty cask | 62 | -44.7 +- 4.5 | -10.0 |
| 1 assembly (#0, centre) | 248 | -11.1 +- 3.5 | -3.2 |
| 4 assemblies | 62 | -7.4 +- 3.0 | -2.5 |
| 2 assemblies | 62 | -6.7 +- 4.2 | -1.6 |
| 1 assembly (#29, far) | 62 | -7.0 +- 5.8 | -1.2 |
| 1 assembly (#27, near) | 62 | +2.8 +- 6.5 | +0.4 |
| steel dummy, equal mass | 62 | +6.1 +- 8.4 | +0.7 |
| lead dummy, equal mass | 62 | +14.2 +- 8.4 | +1.7 |

  Time to 3 sigma for assembly #0 about 122 min (ideal reference) or 196 min (reference of 372 min); 5 sigma about 340 min (ideal reference).
  The result is stable against the ROI size (-9...-14 % for width <= 60 mm, -2...-4 % for the full assembly width) and the tracker resolution (0.15-5 mm).
* PoCA with a 50 mrad cut (the approach of the paper): the empty cask is detected in about 4 min (3 sigma), a single assembly is not detected (|z| < 2); AUC (KS test, bootstrap error), y-z: 55 +- 10 % (62 min), 65 +- 4 % (31 min); the paper reports about 80 % / 96 %.
  The threshold and the PoCA localisation along x wash out the effect of one assembly; this was the reason why the first version concluded "not detected".
* Limitations: the ROI width and the angular selection were chosen on the same data (a scan of 16 variants is given); only four test runs; the dependence of the significance on time with the
  reference fixed is noisy and needs more statistics; scenarios with 62 min (2 and 4 assemblies, #27, #29, dummies) have large errors; fuel is homogenised (no rod structure).
* Estimates of detection time for other scenarios are assumptions based on the measured effect and error, not measurements.

See the report for details and figures.
