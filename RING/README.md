# RING: example electron booster

Not a real accelerator: a small electron booster, 68.4 m round, that injects
at 100 MeV, ramps to 2 GeV and holds there as a storage ring. It is an example
of a closed LAURA lattice, and of SIMBA's ring studies: periodic optics,
radiation, the energy ramp, dynamic aperture and frequency maps, each through
several codes.

```
   sector (17.1 m) x 4:   BPM | ARC cell | ARC cell | STRAIGHT cell

   ARC cell (5.7 m):      QF D1 SF D2 B D3 | QD D1 SD D2 B D3
   STRAIGHT cell (5.7 m): QF D45 DS CAV DS D3 | QD D45 DB D3
```

## How the machine is defined

- `elements.yaml`: every element once, with templates. The header gives the
  design numbers.
- `sections.yaml`: `RING` is `geometry: closed` with a `reference_energy` of
  2 GeV (the flat-top), and holds `SECTOR: {repeat: 4}`. `SECTOR` is a BPM, two
  `ARC` cells and a `STRAIGHT` cell, each a line of elements. Everything is
  placed sequentially, and four sectors of pi/2 close the ring exactly.
- Repeated elements become copies, `RING-SEC-MAG-QF-01.1`, `.2`, ... (LAURA
  warns, listing them all). The quadrupoles and sextupoles are therefore two
  families each, all the copies powered together.
- `Lattices/ring.def`: the ring once round with `tracking: {periodic: true}`.
  The scripts set the code and the rest of the `tracking:` block (turns,
  radiation, ramp, dynamic aperture).

| | |
|---|---|
| Circumference | 68.4 m, 4-fold symmetric |
| Dipoles | 16 x 22.5 deg sector bends, 1.9 m (rho 4.84 m, 1.38 T at 2 GeV), 30 mm gap, FINT 0.5 |
| Tunes | 3.18 / 2.27 |
| Chromaticity | +1.0 / +0.9 (two sextupole families in the arc cells) |
| Momentum compaction | 0.0806 |
| beta_x,y max, D_x | 8.8 / 9.8 m, 0.14 to 2.70 m |
| RF | 4 x 0.3 MV, 499.65 MHz (h = 114), at the zero crossing (`phase: -90`) |
| At 2 GeV | U0 292.5 keV; J 0.82 / 1 / 2.18; damping 16.7k / 13.7k / 6.3k turns; emittance 777 nm; sigma_delta 7.5e-4; Q_s 0.029; sigma_z 22 mm |

The 2 GeV numbers are from the radiation integrals of the 4D optics
(`Scripts/ring.py: radiation_integrals`, the bends cut into 50 slices), and
agree with elegant's own `twiss_output` (I1 to I5 to 4 digits).

The cavity phase is off crest, so -90 is the zero crossing on the stable side
above transition: a stationary bucket, and the beam moves to the synchronous
phase by itself once it radiates or the ring ramps. On crest (0) the codes'
closed-orbit searches split between the stable and unstable crossings and
disagree on the 6D optics.

## Scripts

All take `--codes`, `--dir`, `--runtime` (default `none`, the codes run
locally), `--simcodes` and, for Bmad, `--libtao`. `Scripts/ring.py` holds what they share: the
Framework on `ring.def` in one code, a beam matched to the periodic optics,
the radiation integrals and the beam moments.

### Cross-code ring parameters: `compare_ring.py`

```
python RING/Scripts/compare_ring.py [--no-rf] [--no-fringe]
```

Each code's own periodic solution at the start, radiation off:

| code | Qx | Qy | xi_x | xi_y | alpha_c | beta_x | beta_y | alpha_x | alpha_y |
|---|---|---|---|---|---|---|---|---|---|
| xsuite | 3.1793 | 2.2700 | 1.000 | 0.915 | 0.08014 | 8.541 | 2.647 | -2.043 | 0.644 |
| elegant | 3.1800 | 2.2700 | 1.001 | 0.913 | 0.08058 | 8.541 | 2.647 | -2.043 | 0.644 |
| madx | 3.1793 | 2.2700 | 1.000 | 0.902 | 0.08014 | 8.541 | 2.647 | -2.043 | 0.644 |
| ocelot | 3.1791 | 2.2700 | 0.994 | 0.902 | 0.08014 | 8.541 | 2.647 | -2.043 | 0.644 |
| bmad | 3.1800 | 2.2700 | 1.001 | 0.913 | 0.08014 | 8.541 | 2.647 | -2.043 | 0.644 |
| impactx | 3.1791 | 2.2700 | 1.001 | 1.000 | 0.08014 | 8.541 | 2.647 | -2.043 | 0.644 |

- The Twiss agree to the last digit printed. With the cavities on in
  dispersion (D_x 1.7 m), the 6D optics differ from the 4D: beta_x 8.54 m
  against 8.60 m, alpha_c 0.0801 against 0.0806.
- elegant and Bmad report the tune and alpha_c of the 4D optics, without
  the RF.
- xi_y: the dipole fringe. ImpactX ignores FINT/HGAP, so its vertical
  chromaticity is the hard-edge one. With `--no-fringe --no-rf`, all six
  agree to about five digits (Qx 3.1800, beta_x 8.6025, alpha_c 0.08058).

### Radiation damping: `damping.py`

```
python RING/Scripts/damping.py [--radiation mean|quantum]
```

A bunch away from equilibrium in every plane (2 um, 100 nm, twice the
natural energy spread) is tracked at 2 GeV in chunks, each starting from the
last one's end, and its emittances are sampled at the end of each chunk. The
cavities sit at the synchronous phase (-90 + 14.1 deg), so the bunch does not
oscillate about it. `mean` fits the damping times, and `quantum` also fits
the equilibrium.

The fits are to the bunch's 6D eigen-emittances, not the projected ones. The
cavities sit in dispersion, so once the bunch is short, the projected z
emittance carries some of the horizontal mode and stops falling: at 50000
turns, 4.5e-11 m against the eigen-emittance's 7.8e-12 m. With `quantum`
each chunk has its own seed
(`Framework.setSeedValue`). With one seed, elegant and Bmad repeated the same
photon kicks every chunk, and 5000 Q_x is a half-integer, so the kicks of
consecutive chunks largely cancelled: elegant settled at 330 nm.

`mean`, 200 particles, chunks of 5000 turns [turns]:

| | tau_x | tau_y | tau_z |
|---|---|---|---|
| radiation integrals | 16702 | 13674 | 6269 |
| xsuite (50000 turns) | 16757 | 13395 | 6324 |
| elegant (50000 turns) | 16747 | 13418 | 6330 |
| bmad (30000 turns) | 17150 | 13653 | 6220 |
| ocelot (6000 turns, 100 particles, chunks of 1000) | 18121 | 12952 | 6233 |

Xsuite, elegant and Bmad are within 3%. Chunk by chunk, those three codes' emittances agree to about
1%; the spread in tau comes from the eigen-emittance of 200 particles.
Ocelot is the slowest of the four (14 min per 1000 turns), so it ran less than half a tau_x
with half the particles: tau_z to 1%, tau_x and tau_y to 8% and 5%.

`quantum`, the same bunch and chunks, 50000 turns: the equilibrium fitted
along with tau, and sigma_delta, sigma_z of the final bunch:

| | e_x [nm] | tau_x | e_z [m] | sigma_delta | sigma_z [mm] |
|---|---|---|---|---|---|
| radiation integrals | 777 | 16702 | 1.67e-5 | 7.46e-4 | 22.4 |
| xsuite | 790 | 16452 | 1.78e-5 | 8.1e-4 | 22.0 |
| elegant | 729 | 15791 | 1.64e-5 | 7.1e-4 | 22.0 |
| bmad | 728 | 17325 | 1.68e-5 | 7.7e-4 | 23.8 |

With 200 particles one bunch's rms is good to about 5%, and each emittance
sample to about 10%, so these agree with the radiation integrals. The z plane
starts at four times its equilibrium and is there by the first sample, so the
fit pins e_z but not tau_z (800 to 5600 turns); `mean` is the one for tau.

### Energy ramp: `ramp.py`

```
python RING/Scripts/ramp.py [--radiation mean] [--ramp-turns 5000] [--voltage 1.2e6]
```

100 MeV to 2 GeV in 5000 turns, then 1000 at the flat-top, with `rf: follow`.
The ramp is 1 - cos in time, so the energy gain per turn starts and ends at
zero (at most 597 keV/turn). The cavities stay at the zero crossing and the
bunch moves to the synchronous phase and back by itself. The RF frequency is
set to the harmonic at injection: `rf: follow` scales the frequency it is
given, from turn 1, and at 100 MeV 1 - beta is 1.3e-5. A bucket on the 2 GeV
harmonic would slip half a degree a turn. The injected bunch is 1 um
normalised, sigma_delta 1e-3, matched to the bucket (Q_s 0.13 at injection).

Xsuite, 50 particles, radiation off, at the end of the ring:

| turn | E [MeV] | trans | en_x [um] | en_y [um] | sigma_delta | sigma_z [mm] | phi [deg] | phi_s [deg] |
|---|---|---|---|---|---|---|---|---|
| 1 | 100 | 100% | 0.74 | 0.95 | 8.6e-4 | 6.15 | 0.6 | 0 |
| 1000 | 281 | 100% | 1.02 | 0.95 | 3.8e-4 | 5.06 | 15.0 | 17.0 |
| 2500 | 1050 | 100% | 1.62 | 0.94 | 1.6e-4 | 3.32 | 27.3 | 29.8 |
| 4000 | 1819 | 100% | 2.11 | 0.94 | 1.1e-4 | 2.93 | 19.2 | 17.0 |
| 5000 | 2000 | 100% | 2.28 | 0.94 | 1.0e-4 | 2.88 | 0.0 | 0 |
| 6000 | 2000 | 100% | 2.37 | 0.94 | 1.1e-4 | 2.71 | -1.9 | 0 |

elegant, Bmad, MAD-X, Ocelot and ImpactX give the same trace: at every turn
above, the energy, sigma_delta, sigma_z and phase agree with Xsuite to 1 to 3%
(MAD-X's sigma_z to 6%, elegant's phase to within a degree), and en_y to 1%.

- The whole bunch is captured and ramped. Its phase follows phi_s up and
  back, a few degrees behind it (the synchrotron period is 8 turns at
  injection, 35 at the top).
- en_x starts at 0.74 um, not the 1 um asked for: 50 particles, and what
  of x correlates with (z, delta) by chance is taken out with the
  dispersion.
- sigma_delta falls as E^-3/4 would have it (8.6e-4 to 1.0e-4) and en_y
  stays at 0.94 um: adiabatic damping, with the normalised emittance kept.
- en_x is not kept: it grows from 0.74 to 2.3 to 2.7 um in every code,
  slowly still at the flat-top. The bunch's 6D eigen-emittances grow with it,
  so this is not a projection of the linear x-z coupling (the cavities sit in
  1.7 m of dispersion) but a nonlinear growth. A likely cause, not yet
  checked, is the synchro-betatron sidebands Q_x - k Q_s: Q_s falls from 0.13
  to 0.029 over the ramp, through k = 2 to 6 against Q_x's 0.179, and ends by
  the sixth.

### Dynamic aperture and frequency map: `da_fma.py`

```
python RING/Scripts/da_fma.py [--turns 512] [--no-sextupoles] [--plot da_fma.png]
```

At 2 GeV from the ring's start (beta_x 8.5 m, beta_y 2.6 m), RF on,
radiation off, 11 rays and a 30 x 15 grid. There are no apertures, so a
particle is lost only when its motion is unstable. Largest surviving
amplitude after 512 turns [mm]:

| code | x | diagonal | y |
|---|---|---|---|
| xsuite | 86 | 27 | 28 |
| elegant | 90 | 30 | 32 |
| madx | 97 | 30 | 32 |
| ocelot | 97 | 30 | 32 |
| bmad | 86 | 30 | 32 |
| impactx | 86 | 30 | 32 |

The rays are 9 deg apart, so the diagonal and y values match to the grid
step. Xsuite's 27 mm is one step in. Horizontally, the tunes run into
4 Qx = 13 (Qx 0.25) at about 80 mm.

The frequency maps differ more. The diffusion index in the core is about -8
in Xsuite, MAD-X and ImpactX, but -4 to -5 in elegant and Ocelot, whose tune
estimates are coarser. Ocelot's map also stops at x = 50 mm, though its DA
ray along x survives to 97 mm.

## Known issues (SIMBA / LAURA)

Found building this example (2026-11-17). Those marked fixed are fixed on
SIMBA `feature/bmad-long-term-tracking` (2026-11-18), which the scripts now
need.

- **Bmad** needs the SIMBA and LAURA `feature/bmad-long-term-tracking`
  branches: many-turn tracking through `long_term_tracking`, and the ring
  cavity phase convention (LAURA 2046a6a3). Give `--libtao`, with
  `LD_LIBRARY_PATH` on the Bmad `lib/`, and `long_term_tracking` in the
  Bmad `bin/` beside it. Fixed on that branch:
  - `define_tao_command(location=...)` gave `long_term_tracking` the same
    location as `libtao.so`. It now takes `bin/` beside `lib/`.
  - `run_dynamic_aperture()` and `run_frequency_map()` warned and returned
    nothing until the line had run once. They now start Tao themselves.
  - Once the beam's clock reached a few ms (some 20000 turns), Tao's
    closed-orbit search, run on every command under
    `absolute_time_tracking = T`, missed its 1e-12 tolerance in rounding.
    That orbit is not used for the last turn, so SIMBA now ignores its
    errors there; a 1 s clock tracks as a zero one does, to rounding.
- **Seeds** (fixed): elegant never got `Framework.setSeedValue`'s seed (its
  keyword is `random_number_seed`), and Bmad's `long_term_tracking` had
  `ltt%random_seed = 1` written in. Both now take it; unset, each keeps its
  fixed default.
- **Xsuite** `quantum` (fixed): after tracking, SIMBA's twiss of the
  stochastic line raised. It now twisses with the mean model.
- **Xsuite** radiation (fixed): no prebuilt kernel matches, and new Xsuite
  will not compile one unless asked. SIMBA's CPU context now allows it.
  Each new tracker compiles again, about a minute.
- **Xsuite** `twiss(eneloss_and_damping=True)` gives an equilibrium emittance
  of 905 nm against 777 nm with the bends unsliced (778 nm in 10 slices).
  Its tracking is right either way: a beam started on the closed orbit
  grows by 1.87 nm in 20 turns, sliced or not, as 777 nm predicts. SIMBA
  does not use that twiss number.
- **Ocelot** radiation (fixed) did nothing: SIMBA attached each dipole's
  `SpontanRadEffects` to the same dipole, so it acted over `dz = 0`. And
  that process, Ocelot's undulator model at large K, loses half a dipole's
  energy, has 0.42 of its quantum diffusion, and takes every particle at the
  bunch's mean energy, which damps nothing in z. SIMBA now has its own
  dipole process: each particle's energy, path length (1 + h x) and
  curvature in the field. U0 is 292.45 keV a turn (292.5 predicted), and
  tau_z 6233 turns (6269 predicted; 3273 before the curvature followed the energy).
- **elegant** (fixed) with a ramp and `rf: follow` stopped with "no match
  given modulation": `&modulate_elements` named the cavity with its hyphens
  turned into underscores, the `.lte` did not.
- `rf: follow` scales the frequency it is given from turn 1, so a ramp from
  low energy needs the cavity frequency at the injection harmonic
  (`ramp.py` sets it). SIMBA now warns, with the slip per turn, when a
  cavity is off a whole harmonic at injection.
- **ImpactX** ignores dipole fringe fields (FINT/HGAP), so its xi_y is the
  hard-edge 1.00.
- LAURA's "repeated element names" warning lists every copy, about 150 here,
  even for an authored `repeat:`.
