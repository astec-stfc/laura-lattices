# JFEL: JANUS FEL example machine

Not a real accelerator: an S-band linac FEL used as the example case for
[JANUS](https://github.com/astec-stfc/janus), and here as a test bed for
running the same lattice through many tracking codes with
[SIMBA](https://github.com/astec-stfc/simba) and
[LAURA](https://github.com/astec-stfc/laura).

HRRG gun + L01 (injector, ~35 MeV), L02/L03, the X-band linearizer L4H, the VBC
four-dipole chicane, L04-L09 (~577 MeV), the S13 matching section and a
10-segment undulator (FEL). A TDC sits in S07.

## Layouts

| Layout | Path |
|---|---|
| `JFELFULL` (default) | gun -> linac -> VBC -> linac -> S13 -> FEL |
| `PWA` | gun -> linac -> VBC -> linac -> S13 -> plasma end-station (PWFA + spectrometer) |
| `RRX` | gun -> linac -> VBC -> linac -> S13 -> radiation-reaction end-station (laser IP + the `PWA` spectrometer) |
| `SP2` | ... -> VBC -> S06 (to the 30 deg SP2 dipole) -> SP2 spectrometer |
| `SP3` | ... -> L04 -> S07 (with the TDC) -> SP3 spectrometer |
| `LH` | `JFELFULL` with a laser heater (chicane + undulator) in S04 |
| `DLW` | `JFELFULL` with a beam-driven THz structure (dielectric-lined waveguide) in S04 |
| `THZ` | `JFELFULL` with a THz-driven 0.6 THz dielectric-lined waveguide in S04 |

A `.def` picks a layout other than the default with a top-level
`default_layout: SP2` (SIMBA >= 0.7.0).

## Lattices and scripts

| File | What |
|---|---|
| `Lattices/jfel_combined.def` | ASTRA injector -> elegant linac -> Genesis (steady-state) FEL |
| `Lattices/jfel_linac_codes.def` | Linac + VBC + main linac from the saved injector beam to the undulator entrance |
| `Lattices/jfel_linac_csrtrack.def` | As `jfel_linac_codes`, with the VBC alone in CSRTrack (dipoles and drifts only) and elegant before and after it |
| `Lattices/jfel_compression.def` | From the saved injector beam to just after the VBC (S06) |
| `Lattices/jfel_laser_heater.def` | As `jfel_compression`, in the `LH` layout: a laser heater (chicane + undulator) in S04, the VBC eased to keep the nominal compression |
| `Lattices/jfel_dlw.def` | As `jfel_compression`, in the `DLW` layout: a 0.5 m dielectric-lined waveguide (THz structure) in S04 |
| `Lattices/jfel_thz.def` | As `jfel_compression`, in the `THZ` layout: a 0.5 m, 0.6 THz dielectric-lined waveguide in S04, driven by an external THz pulse |
| `Lattices/jfel_match_undulator.def` | Linac to S13, S13 matched into the undulator, and the undulator |
| `Lattices/jfel_fel.def` | Start-to-end FEL: linac (elegant, wakes + CSR) from the saved injector beam, then Genesis 4 steady-state (`FEL_ST`) or time-dependent (`FEL_TD`) |
| `Lattices/jfel_plasma.def` | Start-to-end plasma end-station (`PWA` layout): linac (elegant), S13 final focus (Ocelot matcher), plasma (Wake-T, or FBPIC), spectrometer (elegant) |
| `Lattices/jfel_rr.def` | Start-to-end radiation reaction (`RRX` layout): linac (elegant), S13 final focus (Ocelot matcher), head-on collision with an a0 = 6.8 laser pulse (Ptarmigan), spectrometer (elegant; photons carried through) |
| `Generators/make_injector_beam.py` | Runs the ASTRA injector (32768 particles) and saves `Data_Files/jfel_injector_S02.openpmd.hdf5`, the input to the lattices above |
| `Generators/make_dlw_wake.py` | Computes the longitudinal wake of a round dielectric-lined waveguide (synchronous TM0n modes) and saves `Data_Files/S04_DLW.hdf5`, the S04 THz structure's wake (`--a 0.5e-3 --b 0.53e-3 --output Data_Files/S04_DLW600.hdf5` for the 0.6 THz one) |
| `Scripts/run_example.py` | Runs any lattice; summarises the beam after each section (charge, energy, spread, emittance, size, length, peak current) |
| `Scripts/compare_codes.py` | `jfel_linac_codes` in several codes from the same beam, compared at every common screen (SIMBA's `test_jfel_code_comparison` as a script) |
| `Scripts/scan_compression.py` | Chicane angle x L4H phase scan of the compression |
| `Scripts/optimise_compression.py` | Nelder-Mead for a target peak current with a flat profile, checked in elegant with CSR |
| `Scripts/match_to_undulator.py` | Computes the undulator's periodic Twiss and matches S13 to it |
| `Scripts/run_fel.py` | Runs `jfel_fel`; reports wavelength, gain length, saturation and pulse energy, with the Ming Xie estimate |
| `Scripts/run_plasma.py` | Runs `jfel_plasma`; reports the focus, the energy change along the bunch, and the spectrum read off the spectrometer screen |
| `Scripts/run_rr.py` | Runs `jfel_rr`; reports the electrons' energy loss, the photons emitted, and the spectrum read off the screen (`--no-rr` for the same without radiation reaction) |
| `Scripts/measure_spectrum.py` | A simulated spectrometer measurement: camera image (sensor, resolution, noise) of `run_plasma`'s beam, analysed into a spectrum and compared with the tracked one |
| `Scripts/run_laser_heater.py` | Runs `jfel_laser_heater` over a scan of laser pulse energy: slice energy spread after the heater (against LAURA's prediction) and after the VBC, peak current, and the VBC's Landau damping of microbunching |
| `Scripts/run_dlw.py` | Runs `jfel_dlw` with the THz structure's wake off and on: its energy loss (the THz pulse) and the modulation along the bunch against the analytic wake potential, and the beam after the VBC |
| `Scripts/run_thz.py` | Runs `jfel_thz` over a scan of THz pulse energy: the energy modulation (against the drive voltage expected from the pulse) and the current spikes after the VBC (`--plot` for the phase space and current of each run, `--delay` for the pulse timing) |

```bash
python JFEL/Scripts/compare_codes.py --physics none --plot none.png
python JFEL/Scripts/compare_codes.py --physics csr --codes elegant ocelot impactx bmad
python JFEL/Scripts/compare_codes.py --physics csr --codes elegant ocelot csrtrack --runtime none --simcodes ~/Documents/simcodes/SimCodes
python JFEL/Scripts/scan_compression.py --plot scan.png
python JFEL/Scripts/optimise_compression.py --target 1000
python JFEL/Scripts/match_to_undulator.py
python JFEL/Scripts/run_fel.py --mode both
python JFEL/Scripts/run_plasma.py --plot
python JFEL/Scripts/measure_spectrum.py --plot
python JFEL/Scripts/run_rr.py --ptarmigan ~/ptarmigan/target/release/ptarmigan
python JFEL/Scripts/run_laser_heater.py --code ocelot
python JFEL/Scripts/run_dlw.py --code ocelot
python JFEL/Scripts/run_thz.py --plot thz.png
python JFEL/Scripts/run_thz.py --code ocelot --energies 0 3 30 --delay 100
python JFEL/Scripts/run_example.py jfel_linac_codes --code Linac=ocelot --bc-angle 0.12
```

`--bc-angle` sets the chicane through SIMBA's `chicane.set_angle`, which also
lays out its geometry for the new angle, so every code -- including those that
follow the global geometry, such as Bmad -- sees the same chicane.

### Requirements

- ASTRA, elegant (and Genesis, OPAL, CSRTrack) through a container runtime:
  `--runtime docker` (default) or `apptainer`; or installed locally, with
  `--runtime none --simcodes <SimCodes directory>` where the script has it.
- Bmad: `export ACC_ROOT_DIR=<bmad-ecosystem>` so that
  `$ACC_ROOT_DIR/production/lib/libtao.so` is found (or `--libtao`).
  If loading it fails with `undefined symbol: gsl_...`, the GSL bundled with
  the `sdds` package was loaded first: also
  `export LD_LIBRARY_PATH=$ACC_ROOT_DIR/production/lib`.
- ImpactX CSR needs ImpactX built with FFT (`-DImpactX_FFT=ON`;
  `impactx.Config.have_fft`).
- Xsuite runs on the GPU when cupy is installed; `SIMBA_XSUITE_CONTEXT=cpu`
  keeps it on the CPU.
- The plasma end-station needs Wake-T, or FBPIC with SIMBA >= 0.7.0 and LAURA
  >= 1.1.1.
- The radiation-reaction end-station needs Ptarmigan
  (https://github.com/tgblackburn/ptarmigan, built with `--features hdf5-output`)
  and SIMBA >= 0.7.2 with LAURA >= 1.1.6. At the default 250 pC it gives a
  mean loss of 3.3 MeV per electron, all of it carried by 0.47 photons per electron
  (mean 6.9 MeV); the beam (~15 um) is wider than the laser focus (5 um rms),
  so the spread grows from 0.9 to 10 MeV. `--no-rr` gives the same photons and
  no loss.

## Code comparison

From `Data_Files/jfel_injector_S02` (250 pC, 35 MeV, eps_n 0.81 um, 3 ps
flat-top) through to the undulator entrance, 68 screens in common. Values at
`JFEL-FEL-SIM-MARK-01`; "worst" is the largest difference between two codes
anywhere along the line.

### Single-particle optics (`--physics none`)

| Code | E [MeV] | dE [%] | eps_nx [um] | eps_ny [um] | sigma_x [um] | sigma_y [um] | sigma_z [um] |
|---|---|---|---|---|---|---|---|
| elegant | 576.9 | 0.056 | 0.762 | 0.798 | 49.3 | 40.6 | 82.7 |
| Ocelot | 576.8 | 0.075 | 0.762 | 0.812 | 48.5 | 40.1 | 88.2 |
| Cheetah | 576.8 | 0.069 | 0.762 | 0.797 | 48.4 | 39.5 | 86.7 |
| MAD-X | 576.7 | 0.070 | 0.762 | 0.798 | 48.5 | 39.5 | 87.1 |
| Xsuite | 576.8 | 0.057 | 0.756 | 0.807 | 49.1 | 40.2 | 82.9 |
| ImpactX | 576.8 | 0.074 | 0.756 | 0.796 | 48.6 | 39.6 | 87.6 |
| Bmad | 576.9 | 0.076 | 0.762 | 0.812 | 48.3 | 40.1 | 88.2 |

All seven agree to 0.2% in energy and a few percent in emittance and size
along the whole line. Two systematic differences remain:

- **Bunch length**: elegant and Xsuite compress ~6% more (sigma_z ~83 um) than
  the other five (86-88 um, which agree to ~1.5%), with a 0.1% energy offset
  -- consistent with a different RF model giving a slightly different chirp
  into the chicane.
- **Vertical emittance**: Ocelot, Xsuite and Bmad grow eps_ny by ~2% at the
  chicane (dipole edge/fringe treatment in y); the others do not.

### Collective effects

What each code models through SIMBA's switches (a code that does not model an
effect gives its single-particle result unchanged):

| Effect (`--physics`) | SIMBA switch | Modelled by |
|---|---|---|
| Structure wakes (`wakes`) | `wakefield_enable` | elegant, Ocelot |
| CSR (`csr`) | `csr_enable` (+ a `csr:` block for Ocelot) | elegant, Ocelot, ImpactX, Bmad |
| Longitudinal space charge (`lsc`) | `lsc_enable` | elegant, Ocelot |
| 3D space charge (`sc3d`) | `charge: space_charge_mode: 3d` | Ocelot, ImpactX, Bmad |

Values at the undulator entrance (MAD-X, no collective effects, for reference:
sigma_z 87.1 um, eps_nx 0.762 um, sigma_x 48.5 um, sigma_y 39.5 um):

| Effect | Code | dE [%] | eps_nx [um] | eps_ny [um] | sigma_x [um] | sigma_y [um] | sigma_z [um] |
|---|---|---|---|---|---|---|---|
| wakes | elegant | 0.146 | 0.762 | 0.792 | 49.5 | 40.6 | 48.2 |
| wakes | Ocelot | 0.118 | 0.759 | 0.806 | 48.6 | 39.5 | 55.3 |
| CSR | Bmad | 0.071 | 2.20 | 0.812 | 105.7 | 40.0 | 87.0 |
| CSR | CSRTrack (VBC; elegant elsewhere) | 0.052 | 2.82 | 0.829 | 121.6 | 15.8 | 82.3 |
| CSR | elegant | 0.051 | 2.33 | 0.797 | 109.3 | 40.6 | 81.5 |
| CSR | ImpactX | 0.082 | 2.45 | 0.796 | 86.2 | 39.6 | 90.1 |
| CSR | Ocelot | 0.072 | 4.04 | 0.812 | 178.5 | 40.1 | 88.2 |
| LSC | elegant | 0.046 | 0.798 | 0.798 | 53.0 | 40.6 | 80.4 |
| LSC | Ocelot | 0.052 | 0.871 | 0.812 | 56.4 | 40.1 | 82.9 |
| 3D SC | Ocelot | 0.053 | 1.00 | 0.802 | 74.5 | 39.1 | 82.9 |
| 3D SC | ImpactX | 0.066 | 0.904 | 0.728 | 61.8 | 40.7 | 86.0 |
| 3D SC | Bmad | 0.059 | 1.06 | 0.729 | 74.6 | 33.9 | 84.8 |

- **Wakes** (S- and X-band structures) reduce the chirp and almost halve the
  bunch length; elegant and Ocelot agree to ~14%.
- **CSR** in the chicane triples the horizontal emittance. Bmad, elegant and
  ImpactX agree on eps_nx within ~10% all along the line (ImpactX:
  steady-state CSR in the bends; elegant and Bmad also downstream of them),
  though ImpactX's sigma_x is up to 40% smaller; Ocelot gives about twice the
  others' growth and is the outlier.
- **CSRTrack** as a reference for the chicane (`--codes ... csrtrack`; its 1D
  projected method, `--csrtrack-mode 1D`): eps_nx 2.80 um at the VBC exit
  against elegant's 2.31 and Ocelot's 4.07, so it sides with elegant, Bmad and
  ImpactX, ~20% above elegant; the difference is all made in the chicane.
  The CSR kick on the centroid differs (VBC exit: x 18.5 um, x' 7 urad in
  elegant; -30 um, 28 urad in CSRTrack), which reaches the undulator as -26
  against -131 um. Without CSR CSRTrack matches elegant to 0.04% in eps_nx and
  sigma_x and 1% in sigma_z. **sigma_y differs, with or without CSR**:
  CSRTrack's dipole edges are hard (it has no fringe-field integral), so they
  focus ~8% harder vertically than elegant's (fint 0.5, hgap 16 mm); sigma_y at
  the VBC exit is 287 um against 328, and the mismatch grows to 15.8 against
  40.6 um at the undulator. elegant with the gap set to zero gives 286 and
  15.5 um. Its 3D method (`--csrtrack-mode 3D`, csr_g_to_p) is much slower and
  has not been run here. CSRTrack has no screen inside the chicane, so the
  comparison has 67 screens in common.
- **3D space charge** matters for this 250 pC, 3 ps beam at 35-120 MeV: eps_nx
  grows 20-40% and the beam arrives at the undulator mismatched (sigma_x
  62-75 um against 48.5 um). The three codes agree to 10-25% along the line;
  ImpactX and Bmad both show eps_ny falling to 0.73 um (Ocelot: flat), and Bmad
  and Ocelot agree on sigma_x (ImpactX lower).

## Bunch compression

`scan_compression.py` (Ocelot, so the structure wakes are included), bunch
just after the chicane. The full-compression valley runs diagonally:

| Chicane angle [rad] | 0.105 | 0.110 | 0.115 | 0.120 | 0.125 | 0.130 | 0.135 | 0.140 |
|---|---|---|---|---|---|---|---|---|
| L4H phase at full compression [deg] | -200 | -200 | -195 | -190 | -180 | -175 | -175 | -170 |
| minimum sigma_t [fs] | 161 | 25 | 26 | 57 | 54 | 66 | 56 | 25 |

The nominal setting (0.13 rad, L4H -184 deg) is on the over-compressed side of
the valley: sigma_t ~190 fs, ~450 A after the chicane.

`optimise_compression.py --target 1000` (Ocelot) finds 0.12927 rad, L4H
-181.6 deg at 23.3 MV/m: 955 A, sigma_t 92 fs, flat profile (spikiness 1.22).
Two lessons, both visible by re-running with other codes:

- **The model must include what shapes the compression.** Cheetah and MAD-X do
  not model the structure wakes; the same optimisation in Cheetah finds 871 A,
  which is a ~13 kA spike once the wakes are included (elegant). In Ocelot the
  optimum is 2060 A in elegant with CSR -- about twice the target.
- **The optimum sits on the edge of full compression**: a 1e-4 rad change in the
  chicane angle takes the peak current from 1 kA to 8 kA, so any real
  operating point needs to be judged against that tolerance.

## Matching into the undulator

The undulator is a FODO lattice of 5 m cells (undulator segment, defocusing
quad, segment, focusing quad). Its helical segments (82 mm period, K = 8.52)
focus naturally in both planes, k_beta = K k_u / (sqrt(2) gamma) ~ 0.41 /m at
577 MeV, which the matched Twiss has to include.

`match_to_undulator.py` takes the periodic Twiss of the undulator from
Ocelot's transfer map, tracks the saved injector beam through the linac to
S13, and matches the four S13 quadrupoles to it with SIMBA's `match` block:

| | beta_x [m] | alpha_x | beta_y [m] | alpha_y |
|---|---|---|---|---|
| Undulator periodic Twiss (577.6 MeV) | 3.448 | +0.185 | 2.208 | -0.274 |
| Beam at the undulator entrance | 3.460 | +0.184 | 2.211 | -0.280 |
| Beam at the undulator exit | 3.461 | +0.181 | 2.204 | -0.283 |

S13 K1L = +1.168, -1.471, +0.732, -1.483 /m (~19 T/m), as now set in the
lattice. Every code delivers the matched beam to the undulator entrance
(`compare_codes.py --physics none`):

| Code | beta_x [m] | alpha_x | beta_y [m] | alpha_y | sigma_x [um] | sigma_y [um] |
|---|---|---|---|---|---|---|
| elegant | 3.60 | +0.182 | 2.33 | -0.270 | 49.3 | 40.6 |
| Ocelot | 3.48 | +0.180 | 2.24 | -0.297 | 48.5 | 40.1 |
| Cheetah | 3.47 | +0.184 | 2.21 | -0.238 | 48.4 | 39.5 |
| MAD-X | 3.49 | +0.179 | 2.21 | -0.234 | 48.5 | 39.5 |
| Xsuite | 3.60 | +0.168 | 2.27 | -0.339 | 49.1 | 40.4 |
| ImpactX | 3.52 | +0.181 | 2.22 | -0.250 | 48.5 | 39.6 |
| Bmad | 3.45 | +0.199 | 2.24 | -0.288 | 48.3 | 40.1 |

The match is made for the nominal compression (energy spread ~0.07% at the
undulator). A barely compressed beam (e.g. `--bc-angle 0.1`, ~0.9% spread)
grows its vertical emittance chromatically in the strong S13 focusing, to
~2.5 um, in every code alike.

## Start-to-end FEL

`run_fel.py` tracks the saved injector beam through the linac in elegant (with
the structure wakes and CSR) to the undulator entrance, then runs Genesis 4
through the ten undulator segments. The beam arrives at 575.6 MeV with ~560 A
peak current, eps_nx 3.8 um (CSR in the chicane), eps_ny 0.79 um.

| | lambda [um] | L_g [m] | saturation | power / pulse | run time |
|---|---|---|---|---|---|
| Ming Xie estimate (beam at the undulator) | 2.380 | 0.50 | | rho = 0.018 | |
| Genesis steady-state (1 kW seed) | 2.380 | 0.76 | 15.7 m | 1.3 GW (1.7 GW at the end) | seconds |
| Genesis time-dependent (SASE) | 2.380 | 0.72-0.87 | 15.5-17.0 m | 0.8-1.2 mJ (1.2-1.6 mJ at the end), 3.6-3.9 GW peak | ~4 min |

- The wavelength follows from K = 8.52 (helical), the 82 mm period and
  gamma = 1126: lambda = lambda_u (1 + K^2) / (2 gamma^2).
- Genesis' gain length is 30-50% longer than Ming Xie's, which treats the beam
  as round with averaged parameters; here the horizontal emittance is ~5x the
  vertical after CSR, and the projected horizontal optics carry the CSR
  correlations.
- The time-dependent run resolves every wavelength (`sample: 1`): the
  cooperation length, lambda / (4 pi sqrt(3) rho), is only ~8 wavelengths. The
  ranges are from three runs: SASE starts from the shot noise and changes from
  run to run. Gain length and saturation are fitted to the pulse energy.
- With `slippage_window: True` (the default) the time-dependent window is the
  bunch plus the slippage over the undulator (~0.57 mm, N_u lambda), so the
  radiation that slips ahead of the bunch stays in the window to the exit.
- Genesis settings are in the `fel:` block of each line (`steady_state`,
  `beam_type`, `npart`, `nbins`, `sample`, `slippage_window`, seed
  `field_power` and `waist_size`).

## Plasma end-station

The `PWA` layout replaces the undulator with a single-bunch, beam-driven
plasma stage and a spectrometer. `run_plasma.py` tracks the saved injector
beam through the linac (elegant), matches the S13 quadrupoles to a waist at
the plasma entrance (Ocelot's matcher), runs the plasma in Wake-T and the
spectrometer in elegant -- about 30 s in all.

| Element | |
|---|---|
| Final focus | S13 matched to beta_x 0.05 m, beta_y 0.24 m (beta_y / beta_x = eps_x / eps_y): a round 13 um rms spot for the axisymmetric plasma model |
| Plasma (`JFEL-PWA-PLASMA-01`) | 10 cm, uniform 3e22 m^-3: lambda_p = 193 um, about the length of the ~500 A flat-top the linac delivers |
| Imaging doublet | Point-to-point from the plasma exit to the screen in both planes (R12 = R34 = 0), so x on the screen depends on energy alone |
| Spectrometer | 15 deg dipole, screen 1.5 m beyond it: R16 = -0.44 m, i.e. 4.4 mm per 1% |

With lambda_p about the bunch length, the bunch head drives the wake and the
tail sits in its accelerating phase:

| | entrance | exit |
|---|---|---|
| mean energy | 575.6 MeV | 544.8 MeV |
| 1-99% energy range | 574-577 MeV | 467-665 MeV |
| slice energy, head -> tail (8 equal-charge slices) [MeV] | 577 ... 574 | 538 489 483 502 533 569 605 640 |

- The head loses up to ~90 MeV and the tail gains ~65 MeV over 10 cm (about
  -0.9 / +0.65 GV/m), with the energy lost by the bunch as a whole (31 MeV
  mean, ~8 mJ) left in the plasma wake. Particles further off axis see a
  weaker wake, which spreads each slice in energy.
- The screen spans about +-80 mm. Read as E = E_mean / (1 - x / R16) (the
  dipole deflects as 1 / (1 + delta)), it reproduces the tracked energies to
  2.4 MeV rms (0.4%); the rest is the chromatic aberration of the doublet.
- `--bc-angle` changes the compression, and so the current profile that
  drives the wake; `--plasma-code fbpic` runs the plasma in FBPIC (2
  azimuthal modes, as the bunch is round only at the focus).

### Simulated spectrometer measurement

`measure_spectrum.py` turns the tracked beam on the screen into a camera frame
and analyses it as one would real data. The camera, `JFEL-PWA-DIA-CAM-01`, is
a LAURA `Camera` element whose sensor (2560 x 2160 pixels, 0.075 mm per pixel
on the screen, 12 bit) sets the image:

- image: charge on the screen, blurred by the screen + optics resolution
  (0.1 mm rms), exposed to 80% of full scale, with photo-electron shot noise
  (2 e-/count), a 100-count dark offset and 3 counts rms read noise; a dark
  frame is taken the same way;
- analysis: dark-frame subtraction, a region of interest about the beam in y,
  projection onto x, then E = E_set / (1 - x / R16) with the dipole's set
  energy, and a calibrated charge per count.

| | measured | tracked |
|---|---|---|
| charge [pC] | 249.9 | 250.0 |
| mean energy [MeV] | 543.9 | 544.8 |
| rms spread [MeV] | 55.3 | 55.7 |
| 1% / 99% points [MeV] | 466.6 / 664.6 | 467.2 / 664.8 |
| charge accelerated above 576 MeV [pC] | 73.5 | 74.4 |

The energy per pixel is 0.06-0.15 MeV, so the resolution is set by the
imaging rather than the camera: the doublet images the plasma exit exactly
only at the set energy, and its chromatic aberration shifts features far from
it by a few MeV. The camera and noise settings are command-line options
(`--resolution`, `--exposure`, `--electrons-per-count`, `--offset`,
`--read-noise`, `--seed`).

## Laser heater

The `LH` layout is `JFELFULL` with a laser heater in the 3.3 m gap in S04
(193 MeV, after L03 and before L4H; section `S04_LH`), around the gap's existing
screens and BPMs:

| Element | z [m] | |
|---|---|---|
| `JFEL-S04-MAG-DIP-01`..`04` | 18.60, 19.10, 20.62, 21.12 | 0.1 m, +/-30 mrad (0.19 T): R56 0.84 mm, 15 mm offset |
| `JFEL-S04-DIA-SCR-03`, `-04` | 19.23, 20.49 | either side of the undulator, for laser/electron overlap |
| `JFEL-S04-MAG-WIGG-01` | 19.86 | ten 5 cm periods, K 2.675 (0.57 T): 800 nm resonant |
| its `laser` | | 800 nm (Ti:Sa, as the RRX laser), w0 0.35 mm, 10 ps FWHM, off in the YAML |

The dipoles are stored at zero angle, so the screens and BPMs inside the chicane
stay on axis for `JFELFULL`; `jfel_laser_heater.def` bends them through the
`laser_heater` chicane group, which moves everything between them. Its R56 adds
1.5% compression ahead of the VBC, which runs past full compression, so the
peak current fell from 577 to 521 A; easing the VBC from 0.13 to 0.12935 rad
restores 153 fs and ~580 A. The heater goes to elegant as `LSRMDLTR` and to
Ocelot as an `Undulator` with SIMBA's `LaserModulator`; other codes track a
plain wiggler and warn. Needs the `feature/wiggler-modulator` branches of LAURA
and SIMBA. `run_laser_heater.py` (slice spreads: median over 40 slices of the
rms about each slice's linear fit):

| pulse [uJ] | peak dE [keV] | expected [keV] | elegant: heater | elegant: VBC | Ocelot: heater | Ocelot: VBC |
|---|---|---|---|---|---|---|
| 0 | 0 | 1.54 | 1.55 | 29.9 | 1.59 | 27.7 |
| 0.05 | 5.84 | 3.39 | 2.99 | 39.2 | 3.43 | 36.4 |
| 0.1 | 8.26 | 4.53 | 3.94 | 46.5 | 4.59 | 45.4 |
| 0.2 | 11.69 | 6.16 | 5.28 | 59.8 | 6.23 | 57.6 |
| 0.5 | 18.48 | 9.50 | 8.15 | 87.8 | 9.60 | 85.9 |
| 1 | 26.13 | 13.33 | 11.40 | 119.4 | 13.54 | 118.4 |

- "Expected" is LAURA's on-axis peak modulation (Huang et al., PRST-AB 7,
  074401 (2004)) with the laser's field envelope at each electron entering the
  undulator, added to each slice's spread before the chicane:
  sqrt(s0^2 + <f^2> dE^2 / 2). Ocelot agrees to 1.5%.
- elegant's heating is ~15% low in amplitude: its end poles cost about one
  period (dE x 9/10) and its laser diffracts (Rayleigh range 0.48 m, about the
  undulator length), which Ocelot's does not. It has no pulse length
  (`LSRMDLTR` is CW at the peak power); with a 10 ps pulse on a 1.57 ps bunch
  that over-heats by ~7%, under SIMBA's 10% warning threshold. A laser time
  profile (`laser.field_definition`, a `LaserTimeProfile` field map) gives
  elegant a pulse shape and timing.
- With the laser off, the slice spread after the VBC (~30 keV) is twice the
  compression factor (~10) times the heater's: the beam picks up spread of its
  own on the way (CSR, LSC, microbunching; not separated out here). From 0.5 uJ
  it is close to 10x the heater's. The heater costs peak current at 0.5-1 uJ
  (elegant 563, 553 A).
- After the VBC Ocelot's bunch is longer than elegant's (181 vs 153 fs): the
  VBC angle was set in elegant, and the codes differ near full compression.

What the heater is for: the VBC's uncorrelated energy spread damps a density
modulation of initial wavelength l0 by exp(-(C k0 R56 sigma_delta)^2 / 2)
(Huang et al. 2004), with C ~10 the compression, R56 54.6 mm, and sigma_delta
the slice spread after the heater at the VBC's 180 MeV. This factor multiplies
the microbunching gain (the gain itself is not computed). elegant run:

| pulse [uJ] | 10 um | 20 um | 50 um | 100 um |
|---|---|---|---|---|
| 0 | 0.011 | 0.32 | 0.83 | 0.96 |
| 0.05 | 5e-8 | 0.015 | 0.51 | 0.85 |
| 0.1 | 3e-13 | 7e-4 | 0.31 | 0.75 |
| 0.2 | 2e-23 | 2e-6 | 0.12 | 0.59 |
| 0.5 | 1e-54 | 3e-14 | 0.007 | 0.29 |
| 1 | 1e-105 | 6e-27 | 6e-5 | 0.089 |

At 0.1-0.2 uJ the heater removes the gain below ~20 um (after compression
~2 um) and cuts it 3-8x at 50 um, for ~5 keV at the heater (~50-60 keV after
the VBC, far below the FEL's rho E ~ 0.6 MeV). SIMBA's Ocelot `MBI` process
(`mbi: set_mbi`) would give the gain itself, but its slice energy spread
includes the beam's chirp (38 keV at 193 MeV, against 1.55 keV), which hides
the heater, and it grows the bunching ~100x through L02, where there is no
R56; so it is not used here.

## Beam-driven THz structure

The `DLW` layout is `JFELFULL` with a passive THz structure in the S04 straight
(193 MeV; section `S04_DLW`): `JFEL-S04-WAKE-DLW-01`, a LAURA `Wakefield`
element at z = 19.86 m, between BPM-03 and BPM-04 with screens SCR-03/-04 either
side. It is a 0.5 m round dielectric-lined waveguide, 1 mm vacuum radius,
0.1 mm fused-quartz lining (eps 3.75). Its wake comes from
`Generators/make_dlw_wake.py`:

| Mode | f [THz] | lambda [mm] | v_g / c | share of W(0+) |
|---|---|---|---|---|
| TM01 | 0.227 | 1.319 | 0.72 | 78.6% |
| TM02 | 0.967 | 0.310 | 0.87 | 12.0% |
| TM03 | 1.841 | 0.163 | 0.88 | 3.6% |

- The modes solve the v_ph = c dispersion relation exactly, not in the
  thin-layer limit (k sqrt(eps - 1) (b - a) ~ 0.8 here, so that formula would
  be 9% high). Their loss factors come from each mode's stored energy and
  group velocity. Twenty modes add up to 99.2% of the exact
  W(0+) = Z0 c / (pi a^2) = 3.6e16 V/C/m, which the generator checks.
- The table runs to 4 mm, longer than the ~2 mm bunch at S04. elegant's RFCW
  stops if the bunch is longer than its wake table, and Ocelot drops the
  wake beyond the table without a warning. So the S07 dielectric structure's
  table (`DCP_200um_G1200um_new.hdf5`), which ends at 1 mm with the wake still
  at half its peak, can't be used here.
- The wake is per metre, so the element has `cell_length: 1.0` and
  `n_cells: 0.5` (the length in m). elegant writes it as a zero-voltage
  `RFCW` and Ocelot as a `Wake` process. ASTRA and GPT place `int(n_cells)`
  copies, i.e. none, so they would need a table per structure.
- Needs the `feature/wiggler-modulator` branches: SIMBA's Ocelot runner
  dropped standalone `Wakefield` elements (it read the wrong field), and
  LAURA wrote no Ocelot wake table for them.
- The table is longitudinal only, so a beam offset in the structure does nothing
  here. LAURA's transverse (`3DWake` Wx/Wy) export now gives the right kick in
  elegant and Ocelot. Before the fix on the same branch, Ocelot gave none, and
  that also hit the cavity wakes. A dipole (HEM11) table is still to do.

`run_dlw.py`, the bunch at S04 (σz 0.47 mm, a ~2 mm flat-top at ~50 A, chirp
-3.4 MeV/mm):

| Code | mean dE [keV] (analytic) | peak-to-peak dE [keV] (analytic) | rms residual [keV] | THz pulse [uJ] |
|---|---|---|---|---|
| elegant | -11.5 (-11.5) | 659.3 (659.1) | 0.42 | 2.9 |
| Ocelot | -10.2 (-11.5) | 658.3 (659.2) | 0.52 | 2.6 |

- "Analytic" is the wake potential of the beam entering the structure, at each
  particle, against its tracked energy change across it. The THz pulse energy
  is the mean loss times the 250 pC charge; it is radiated mostly in TM01 at
  0.23 THz.
- Both codes follow the shape of the wake potential to <0.1% of its swing.
  The mean loss is a small difference of large terms; Ocelot's is 11% low.

After the VBC (nominal settings, not retuned):

| Code | wake | sigma_t [fs] | I_peak [A] | spikiness | spread [%] |
|---|---|---|---|---|---|
| elegant | off | 153 | 577 | 1.22 | 0.94 |
| elegant | on | 343 | 1118 | 5.32 | 0.99 |
| Ocelot | off | 177 | 516 | 1.27 | 0.94 |
| Ocelot | on | 366 | 1121 | 5.69 | 1.00 |

The structure takes little energy from the bunch, but it leaves a 0.66 MeV
peak-to-peak modulation over about 1.5 TM01 periods. Its slope (~1.6 MeV/mm)
is half the compression chirp, so the VBC compresses parts of the bunch by
different amounts. The bunch comes out as two current horns ~0.75 ps apart:
140 pC at the head (400-750 A over ~270 fs) and 110 pC at the tail, with
~400 fs at ~90 A between them. Both codes give the same profile. Keeping the
nominal compression with the structure in place would need a weaker structure
(a larger aperture, or shorter), or the VBC/L4H retuned.

## THz-driven structure

The `THZ` layout (section `S04_THZ`) puts the same kind of structure in the same
place, now driven by an external multi-cycle THz pulse (as from a laser by
optical rectification): `JFEL-S04-RF-THZ-01`, a 0.5 m dielectric-lined
waveguide with 0.5 mm vacuum radius and a 30 um quartz lining, whose TM01 mode
is at 0.608 THz (0.49 mm) with v_g = 0.83 c. Its own wake is
`Data_Files/S04_DLW600.hdf5` (`make_dlw_wake.py --a 0.5e-3 --b 0.53e-3`).

- The drive is an `RFCavity` at the TM01 frequency, voltage = the energy gain
  from the pulse, carrying the structure's wake (elegant `RFCW`, Ocelot `Cavity`
  plus a `Wake` process). A Gaussian pulse of energy U and FWHM tau has
  P = 0.94 U / tau and E_z^2 = 4 kappa (1 - beta_g) P / (beta_g c) on axis, from
  the mode's loss factor and group velocity.
- The bunch (at c) overtakes the pulse, slipping 0.68 ps/mm, so a 20 ps pulse
  is with a particle for only ~40 mm of the 0.5 m. Each particle gets the whole
  overlap integral of the envelope, so the head and tail see the same voltage:
  an RF cavity is exact here, and a pulse envelope along the bunch is not
  needed. Neither code could model one anyway: elegant's `RAMPRF` reads its
  voltage waveform once per pass, at the bunch's arrival, not per particle.
  The approximation fails only if the pulse meets the bunch within a few cm of
  either end of the structure (`--delay` beyond ~±140 ps).
- Needs LAURA's `feature/wiggler-modulator` fix: an unpowered `RFCW` (the
  U = 0 runs) was written with `body_focus_model = SRS`, which loses every
  particle in elegant.

`run_thz.py` (20 ps, crest at the bunch centre), the modulation from the drive
against the expected voltage:

| U [uJ] | E_z [MV/m] | expected [kV] | elegant [kV] | Ocelot [kV] |
|---|---|---|---|---|
| 1 | 2.87 | 122.6 | 122.6 | 122.7 |
| 3 | 4.96 | 212.3 | 212.3 | 212.5 |
| 10 | 9.06 | 387.6 | 387.6 | 388.0 |
| 30 | 15.70 | 671.4 | 671.4 | 672.1 |

The tracked amplitude is the energy change across the structure minus that of
the U = 0 run, fitted to V cos(w t + phi); the phase is within 0.6 deg of crest
in both codes. The structure's own wake puts ~0.2 MV of TM01 modulation on the
bunch even with no pulse, as large as the drive at ~3 uJ.

After the VBC (nominal settings):

| U [uJ] | elegant sigma_t [fs] | elegant I_peak [A] | elegant spikes (spacing [fs]) | Ocelot sigma_t [fs] | Ocelot I_peak [A] | Ocelot spikes (spacing [fs]) |
|---|---|---|---|---|---|---|
| wake off | 153 | 577 | 1 | 177 | 516 | 1 |
| 0 | 271 | 584 | 5 (246) | 291 | 617 | 5 (264) |
| 1 | 328 | 460 | 5 (250) | 348 | 571 | 5 (260) |
| 3 | 377 | 405 | 6 (233) | 399 | 412 | 5 (305) |
| 10 | 488 | 343 | 7 (293) | 508 | 313 | 6 (316) |
| 30 | 680 | 241 | 6 (421) | 700 | 221 | 7 (412) |

`--plot` shows why. The wake and the drive both add a 1.65 ps ripple to the
bunch's chirp. Once the ripple's slope (2 pi f V, 2.5 MeV/ps at 30 uJ) is
comparable to the chirp, there are stretches where the energy falls along the
bunch. The over-compressing VBC then turns each turning point of the energy
into a spike and stretches the bunch between them. So more drive lengthens the
bunch and lowers its peak current, and the spikes sit 230-420 fs apart rather
than at a single bunching frequency. Spikes are counted as current peaks (5 fs
bins, smoothed over 10 fs) standing at least 30% above their surroundings and
at least a quarter of the highest; the counts are within one of each other
between the codes, while sigma_t and I_peak agree closely.

## Open items

- CSRTrack's 3D (csr_g_to_p) CSR for the chicane, against its 1D projected
  result above.
- RF-structure wakefields in ImpactX (not modelled at present).
