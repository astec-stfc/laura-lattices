# PLASMA: example plasma-wakefield lattices

Not a real machine. Example plasma-acceleration stages that run through
[SIMBA](https://github.com/astec-stfc/simba) in
[Wake-T](https://github.com/Wake-T/Wake-T) (quasi-static, 2D, fast),
[HiPACE++](https://github.com/Hi-PACE/hipace) (quasi-static, 3D),
[FBPIC](https://github.com/fbpic/fbpic) and
[WarpX](https://github.com/BLAST-WarpX/warpx) (full PIC), from one LAURA
element definition.

| Lattice | Stage | Based on |
|---|---|---|
| `Lattices/pwfa_single.def` | Beam-driven: 500 pC / 1 GeV driver, 50 pC / 100 MeV witness, 1 cm at 1e23 m⁻³, then 0.5 m drift to a screen (Ocelot) | Wake-T `tests/test_multibunch.py` |
| `Lattices/plasma_photocathode.def` | Plasma photocathode: 800 pC / 30 fs / 1 GeV driver in a 2.5e22 m⁻³ H plasma doped with He; a collinear a0 = 0.025 laser ionizes He inside the wake (1 mm, FBPIC or WarpX), the witness is accelerated over 2 cm (Wake-T), then a 0.5 m drift to a screen (Ocelot) | Collinear Trojan-horse injection |
| `Lattices/pwfa_ramps.def` | `pwfa_single`'s stage between 2 mm inverse-square matching ramps (n0/25 at the ends), beams matched at the ramp entrance; then 0.5 m drift to a screen (Ocelot) | Adiabatic matching (β ∝ n^-1/2) |
| `Lattices/lwfa_single.def` | Laser-driven, external injection: a0 = 3, w0 = 40 µm, 30 fs laser guided in a matched parabolic channel, 1 mm ramps + 1 cm plateau at 1e23 m⁻³, 30 pC / 100 MeV witness; then 0.5 m drift to a screen (Ocelot) | Wake-T tutorial 01, part 3 |
| `Lattices/lwfa_staging.def` | Two laser-driven stages (a0 = 3, w0 = 40 µm, 2 cm each at 1e23 m⁻³, each with its own laser) coupled by 0.1 m drift + 2 cm, 950 T/m active plasma lens + 0.1 m drift that images stage 1 into stage 2; then 0.5 m drift to a screen (Ocelot) | Wake-T tutorial 02, extended to a second stage |
| `Lattices/lwfa_ionization.def` | Laser-driven ionization injection: a0 = 4, w0 = 5 µm laser in He/N (N⁵⁺ → N⁷⁺ inside the wake), 0.5 mm (FBPIC or WarpX), no incoming beam; then 0.5 m drift to a screen (Ocelot). Small enough for a laptop GPU (~45 min on an RTX A400) | FBPIC `ionization_script.py` |

## Running

`Scripts/run_example.py` runs any of the lattices and summarises the beam at
the end of each section (charge, energy, spread, εn,x, σx; split into driver
and witness where there are two bunches):

```bash
python PLASMA/Scripts/run_example.py pwfa_single
python PLASMA/Scripts/run_example.py pwfa_single --code PWFA=fbpic
python PLASMA/Scripts/run_example.py lwfa_single --code LWFA=hipace
python PLASMA/Scripts/run_example.py lwfa_single --code LWFA=fbpic \
    --set PLA-LWFA-PLASMA-01.n_longitudinal=3250 --set PLA-LWFA-PLASMA-01.n_radial=200
python PLASMA/Scripts/run_example.py plasma_photocathode \
    --set PLA-PPC-PLASMA-01.n_longitudinal=3200 --set PLA-PPC-PLASMA-01.n_radial=100
python PLASMA/Scripts/run_example.py pwfa_single --dir pwfa_single --summary-only
```

`--code SECTION=CODE` switches a section's code, `--set ELEMENT.PARAM=VALUE`
overrides an element parameter, `--dir` sets the output directory (default
`./<lattice>`), `--split MEV` separates two bunches by energy in the summary.
The scripts are run from a checkout; they are not installed with the package.

Or directly from Python:

```python
import simba.Framework as fw
from laura_lattices import PLASMA

f = fw.Framework(master_lattice=PLASMA.dirname, directory="pwfa")
f.loadSettings("Lattices/pwfa_single.def")
# f.change_Lattice_Code("PWFA", "hipace")  # or "fbpic", "warpx", instead of Wake-T
f.track()
```

### Reference results

`pwfa_ramps`, witness (reference: the same profile written by hand in Wake-T,
which SIMBA + Wake-T matches to every printed digit):

| | ⟨γ⟩ | spread | εn,x at exit | β at exit | εn,x at screen |
|---|---|---|---|---|---|
| `pwfa_single` (no ramps) | 636.7 | 0.71% | 0.987 µm | 0.59 mm | 2.000 µm |
| `pwfa_ramps` | 648.4 | 0.79% | 0.991 µm | 3.01 mm | 1.829 µm |
| `pwfa_single`, HiPACE++ | 662.5 | 0.79% | 0.987 µm | 0.61 mm | 2.202 µm |
| `pwfa_ramps`, HiPACE++ | 680.2 | 0.89% | 0.986 µm | 2.15 mm | 1.599 µm |

The down-ramp grows β 5x as designed (3.5x in HiPACE++), cutting the exit
divergence and the emittance growth in the following drift. HiPACE++ (3D, same
cell size) gives the witness 4-5% more energy than Wake-T; the witness sits
just ahead of the field spike at the back of the bubble, where the codes
differ most (see the FBPIC note below).

`lwfa_single`, witness at `PLA-LWFA-SIM-END-01` (reference: the tutorial's
guided stage run directly in Wake-T with the same witness):

| | ⟨γ⟩ | energy spread | εn,x |
|---|---|---|---|
| Wake-T reference | 520.5 | 1.02% | 1.021 µm |
| SIMBA + Wake-T | 520.4 | 1.02% | 1.019 µm |
| SIMBA + HiPACE++ | 520.9 | 1.02% | 1.012 µm |

`lwfa_staging`, witness (reference: the same line run directly in Wake-T):

| | after stage 1 | at stage 2 entry | after stage 2 |
|---|---|---|---|
| Wake-T reference ⟨γ⟩ | 577.1 | 577.1 | 957.9* |
| SIMBA + Wake-T ⟨γ⟩ | 577.0 | 577.0 | 957.8 |
| SIMBA + HiPACE++ ⟨γ⟩ | 577.4 | 577.4 | 958.3 |
| Wake-T reference εn,x | 1.139 µm | 2.076 µm (β 2.75 mm) | 2.115 µm |
| SIMBA + Wake-T εn,x | 1.141 µm | 2.075 µm (β 2.74 mm) | 2.097 µm |
| SIMBA + HiPACE++ εn,x | 1.149 µm | 2.013 µm (β 2.62 mm) | 1.996 µm |

\* With the witness re-centred at stage 2 entry, as SIMBA does: each stage's
laser is timed to the arriving witness. Keeping the 0.5 µm the witness slips
in stage 1 and the transport instead gives 966.8. The lens doubles the
emittance through chromatic aberration (1.24% energy spread), the usual
staging problem.

`pwfa_single`, γ of driver / witness at `PLA-PWFA-SIM-END-01`:

| | driver | witness |
|---|---|---|
| Wake-T reference (test_multibunch) | 1702.1 | 636.8 |
| SIMBA + Wake-T | 1702.3 | 636.7 |
| SIMBA + HiPACE++ | 1708.3 | 662.5 |
| SIMBA + FBPIC (lab frame, at 1 cm) | 1707.5 | 570.8 |

The FBPIC wake matches Wake-T's to ~1 GV/m from the driver to 75 µm behind
it; the witness, just ahead of the field spike at the back of the bubble, sees
~15% less field there, which needs a resolution scan to settle.

## LWFA in FBPIC and WarpX

The `lwfa_single` element's grid is Wake-T's, where the laser is an envelope.
FBPIC and WarpX resolve the laser itself, so refine the grid (to λ/20 here) when
switching; the `.def` already selects a boosted frame for each (FBPIC γ = 6,
Galilean, antenna injection, with ions; WarpX γ = 3, which adds the ions itself):

```python
f.loadSettings("Lattices/lwfa_single.def")
f.change_Lattice_Code("LWFA", "fbpic")  # or "warpx"
f.apply_changes({"PLA-LWFA-PLASMA-01": {"n_longitudinal": 3250, "n_radial": 200}})
f.track()
```

Witness at `PLA-LWFA-SIM-END-01` (24 GB GPU) against the Wake-T reference above:

| | ⟨γ⟩ | energy spread | εn,x |
|---|---|---|---|
| FBPIC, γ = 6 (30 min) | 517.4 | 0.67% | 1.06 µm |
| WarpX, γ = 3 (2.5 h) | 517.7 | 0.86% | 1.15 µm |
| Wake-T reference | 520.5 | 1.02% | 1.021 µm |

At γ = 6 WarpX's wake is the same but the witness is not (εn,x 4.5 µm, and the
bunch lengthens): keep the boost at 3 for a beam in WarpX.

## HiPACE++

HiPACE++ is quasi-static like Wake-T, but 3D, and its laser is an envelope too,
so it takes the elements as they are: the box becomes ±`r_max` in x and y at
the same cell size. Set `HIPACE_EXE` to the binary (or put `hipace` on the
`PATH`); OpenMP threads come from `OMP_NUM_THREADS`.

```bash
python PLASMA/Scripts/run_example.py pwfa_single --code PWFA=hipace     # 3 min
python PLASMA/Scripts/run_example.py pwfa_ramps --code PWFAR=hipace     # 13 min
python PLASMA/Scripts/run_example.py lwfa_single --code LWFA=hipace     # 27 min
python PLASMA/Scripts/run_example.py lwfa_staging --code STG1=hipace --code STG2=hipace  # 30 min, GPU
```

(Times on 8 CPU threads unless marked; results in the tables above.
`lwfa_staging` is ~5 h on 8 threads, 18 + 11 min per stage on a GPU (CUDA,
double precision).
Its box can't be narrowed to save time: the unguided laser is ~75 µm wide at
the stage entrance, and a ±100 µm box clips it.)

- **Time step.** `dt_bunch: auto` is HiPACE++'s adaptive step (20 per betatron
  period of the slowest beam particles). HiPACE++ refuses it with a laser, so
  there LAURA applies the same rule once, to the incoming beam: a fixed step,
  finer than needed as the beam gains energy. A laser stage without an incoming
  beam needs `dt_bunch` set in seconds.
- **Dumps.** With the adaptive step HiPACE++ writes only the first and last
  dump, whatever `n_out` says.
- **Not for injection.** HiPACE++ cannot trap plasma electrons, so it cannot run
  `lwfa_ionization` or `PPC_INJ` (it warns); `PPC_ACC` it takes, but at that
  element's grid (0.25 µm cells over ±150 µm) it wants a GPU.
- **Plasma lens.** `lwfa_staging`'s lens stays in Wake-T: HiPACE++ models a lens
  as a field on the beam over a box, and the lens element has no grid.

## Plasma photocathode

`PPC_INJ` needs a full PIC code (FBPIC or WarpX): Wake-T models neither
ionization nor an injection laser, and leaves both out (with a warning) if the
section is switched to it; HiPACE++ ionizes but cannot trap (it warns).

The plasma is 2.5e22 m⁻³ so that the driver can be narrow enough to drive a
strong wake while its field, and the wake's, stay below what ionizes helium: at
1e23 m⁻³ a driver wide enough to spare the helium (εn 120 µm) drove too weak a
wake to accelerate the witness in `PPC_ACC`.

At the element's resolution (dz = λ/16, dr = 0.4 µm, ~1.6M grid cells with two
modes) the injection stage wants a large GPU. For a quick check on a small
one, coarsen the grid before tracking -- the laser is then under-resolved, so
treat the injected charge and emittance as indicative only:

```python
f.loadSettings("Lattices/plasma_photocathode.def")
f.apply_changes({"PLA-PPC-PLASMA-01": {"n_longitudinal": 3200, "n_radial": 100}})
f.track()
```

Electrons freed from the helium are kept in their own species and written out
with the drive bunch if their γβ exceeds `injected_uz_min` (5 here), i.e. if
they were trapped: at 2, slower ones slipped out of the back of Wake-T's box in
`PPC_ACC`. FBPIC warns if the drive bunch's own field could ionize the helium.

## Stages without an incoming beam

`input: {particle_definition: null}` in a `files:` entry means the stage has
no incoming beam (FBPIC or WarpX): the laser drives the wake, the box is measured
from the stage entrance, and the output beam is the electrons the stage
injects. `lwfa_ionization.def` works this way.

## Conventions

- **Beam-driven vs laser-driven.** A `Plasma` element whose `laser` has
  `role: driver` (the default) is laser-driven. Without a laser, or with
  `role: injector`, the wake is driven by the incoming beam.
- **Box coordinates.** `simulation.min/max_longitudinal_position` and
  `laser.initial_position` are relative to the incoming beam's reference
  particle if it has one, otherwise to its charge-weighted centroid (in every
  code; shift with the lattice setting `bunch_z_position`).
  `pwfa_driver_witness` has no reference particle; its centroid is 7.3 µm
  behind the driver, so the driver sits at +7.3 µm and the witness at −72.7 µm.
- **Density profile.** `z` is the distance from the element entrance. The
  element `length` must cover `density_profile_start + ramp_up + plateau +
  ramp_down`; LAURA warns if it does not.
- **One plasma per section.** FBPIC, WarpX and HiPACE++ simulate a single
  plasma stage per lattice section, so each stage gets its own section and its
  own `files:` entry.
- **FBPIC frame.** Beam-driven stages run in the lab frame (`boost: False`);
  the boosted-frame set-up is derived from the laser.

## Data files

`Data_Files/*.openpmd.hdf5` are written by `Generators/make_beams.py`
(needs SIMBA and Wake-T). Each beam starts at its stage's entrance, so a
full-PIC code does not carry it through the vacuum before the stage.
