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
assembly length 4.57 m, 31 assemblies. Stacking of the canister and the assembly geometry (hexagonal UO2 core, Zr shell) are assumptions.
Material is `G4_URANIUM_OXIDE` (`G4_URANIUM_DIOXIDE` does not exist in Geant4 11.x).

Four 3.6 x 3.6 m scintillator planes (positions read from Fig. 1 of the paper, normal along x, 1 m between planes of a pair).

Generator: parametrised cosmic muons: cos^2(theta) zenith distribution, mu+/mu- = 1.25, energy 0.1-100 GeV, spectrum (E+3)^-2.7
(a simplification of CRY). Muons are sampled only in the region of the sky and plane that can reach all four tracker planes;
the equivalent exposure time is reconstructed from the number of attempts (`exposure.txt`, reference flux 10^4 muons/m^2/min over 400 m^2).

## Scenario commands (macro, before `/run/initialize`)

    /cask/missingAssembly <i>          remove assembly i (0..30), repeatable
    /cask/empty true                   empty cask
    /cask/dummyMaterial G4_Pb | G4_STAINLESS-STEEL
    /cask/dummyAssembly <i>            equal-mass dummy of assembly i (lead length 3966 mm = 2208 kg; steel capped at 4570 mm = 1793 kg)
    /cask/gen/saveSource true|false    write muon_source.csv

## Run

    ./run_short.sh build/full samples        # all scenarios of the report; skip-aware, can be stopped and restarted
    # stop: pkill -f run_short.sh; pkill -x full

Runs (events per sample, equivalent exposure): template (full cask) 6 x 240 000 (30.8 min); test (assembly #0 missing) 4 x 240 000;
empty, 2, 4 missing, #27 (near tracker), #29 (far), steel and lead dummies: 2 x 120 000 each (15.4 min). Total 4.08 million events, about 18 % give 4-plane tracks.
Each run writes `muon_tracks.csv` (event_id, x/y/z and E at the four planes, angle, energy deposits) and `exposure.txt`.

## Analysis

    python3 -I analysis/analyze.py samples --merge 1      # PoCA, KS, ROC/AUC (30.8 min); --merge 2 = 61.6 min; --thr 100 for 100 mrad cut
    python3 -I analysis/significance.py samples            # chi^2 estimator; 3 sigma / 5 sigma times for 0.15, 1, 3, 5 mm
    python3 -I analysis/significance2.py samples           # mean angle in the fuel region
    python3 -I analysis/significance3.py samples           # mean angle in ROI around the removed assembly
    python3 -I analysis/make_figures.py samples            # angles.png, poca_all.png

## Results (summary)

* Empty cask: z ~ 130 (chi^2) or ~ 19 (ROI) after 15 min; 3 sigma and 5 sigma in under 1 min for any resolution 0.15-5 mm.
  Mean POCA angle in the fuel region drops from ~131 to ~106 mrad (-19 %).
* 1, 2 or 4 missing assemblies and equal-mass steel/lead dummies: z ~ 0-2 for all estimators in 15-60 min, i.e. not detected
  within the available statistics; AUC = 47 % (30.8 min) and 67 % (61.6 min, few samples) against ~80 % / ~96 % in the paper.
* Possible reasons (hypotheses, not tested): solid UO2 instead of fuel rods, tracker geometry from a figure, parametric generator, different estimator.
* Vertical planes accept only muons moving in -x, so POCA statistics are asymmetric in x; assembly #27 (x = +660 mm) is poorly covered.

See the report for details and figures.
