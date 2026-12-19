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

## Build

    mkdir -p build && cd build && cmake .. && make -j$(nproc) && cd ..
    ./build/full macros/overlap_check.mac 2>&1 | grep -c "Overlap is detected"    # must print 0

Requirements: Geant4 with MT and data sets, CMake >= 3.16, a C++17 compiler (`source geant4.sh` first).

## Model

Dimensions from Table 3 of V.V. Derenhovskyi, Ye.A. Menshenin, *Nuclear Power and the Environment* 2021, N3(22), 37-46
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

    python3 -I analysis/analyze.py samples_v6 --proj yz --split 1   # PoCA, KS test, ROC/AUC with bootstrap error; --proj xy|yz, --split 1|2|4, --nboot 2000
    python3 -I analysis/significance.py samples_v6 --proj yz         # chi^2 significance; 3 sigma / 5 sigma times for 0.15, 1, 3, 5 mm
    python3 -I analysis/significance3.py samples_v6 --mode strip     # mean scattering angle in the region of interest (strip|disc), pooled samples
    python3 -I analysis/central_pair.py samples_v6                   # full cask vs without central assembly, y-z maps and difference in sigma
    python3 -I analysis/make_figures.py samples_v6                   # PoCA maps, angle distributions, angle vs entry coordinate
    python3 -I analysis/make_report_figures.py samples_v6            # figures of the report

Tables of the final run are in `results/`.

## Results (summary, new model, Geant4 11.3.2)

* Fuel: homogenised VVER-1000 assembly, 761.5 kg, 3.51 g/cm^3 (UO2 72.3 %, Zr alloys 19.1 %, steel 8.6 % by mass), source: Westinghouse datasheet.
* Empty cask: chi^2 significance z = 23.1 (y-z, 31 min, 0.15 mm); 3 sigma in 3.9 min, 5 sigma in 6.5 min; 4.3 / 7.1 min at 5 mm smearing.
  Mean scattering angle drops from 44.9 to 35.5 mrad.
* 1, 2 or 4 missing assemblies (also #27, #29) and equal-mass steel/lead dummies: |z| <= 2 for all estimators and all resolutions, i.e. not detected in 62-248 min.
  Main pair (full vs without central assembly, 248 min): change of the mean angle in the region of interest +0.50 +- 0.65 %.
* AUC (KS test, bootstrap error), y-z: 55 +- 10 % (62 min), 65 +- 4 % (31 min), 55 +- 2 % (15.5 min); x-y: 53 +- 10, 51 +- 5, 54 +- 2 %.
  The paper reports about 80 % (30 min) and 96 % (60 min): the result of the paper is not reproduced.
* Estimate (an assumption, not a measurement): with this estimator a single assembly would need tens to hundreds of hours for 3 sigma.
* Hypotheses for the difference (not tested): dilution of the effect of one assembly, concrete and steel dominating the scattering, tracker geometry taken from a figure, homogenised fuel without rod structure, different statistics.

See the report for details and figures.
