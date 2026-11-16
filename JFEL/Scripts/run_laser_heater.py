"""
Run JFEL with the laser heater (Lattices/jfel_laser_heater.def, LH layout) over
a scan of the laser pulse energy: the slice energy spread it adds, against
LAURA's prediction, and what it becomes after the VBC.

    python JFEL/Scripts/run_laser_heater.py
    python JFEL/Scripts/run_laser_heater.py --energies 0 0.1 0.5 --code ocelot

The heater sits in the S04 gap at 193 MeV: a four-dipole chicane (R56 0.84 mm,
15 mm offset) with a ten-period, 5 cm undulator (K 2.675) in its middle,
resonant with an 800 nm laser (0.35 mm waist, 10 ps FWHM). elegant writes it as
LSRMDLTR, Ocelot as an Undulator with SIMBA's LaserModulator.

"expected" is sqrt(s0**2 + <f**2> dE**2 / 2) per slice of the beam before the
chicane (screen SCR-02; inside it the path-length terms smear slices in t), where
s0 is the slice's spread, dE the on-axis peak modulation
(``Wiggler.laser_energy_modulation``), and f**2 = exp(-2 r**2 / w0**2 - t**2 / s_l**2)
the laser's field envelope squared at each electron as it enters the undulator
(screen SCR-03; s_l the field rms length). Slice spreads are the median over 40
equal-charge slices of the rms about each slice's linear fit. elegant heats ~15%
less: its undulator's end poles cost about one period, dE x (N - 1) / N, and its
laser diffracts (Rayleigh range 0.48 m).

The second table is what the heater is for: the factor by which the VBC's
uncorrelated energy spread damps a density modulation of initial wavelength l0,
exp(-(C k0 R56 sigma_delta)**2 / 2) (Huang et al., PRST-AB 7, 074401 (2004)),
with C the VBC's compression (rms lengths), R56 its R56, and sigma_delta the
slice spread after the heater over the energy at the VBC. It multiplies the
microbunching gain; the gain itself (LSC, CSR) is not computed here.
"""

import argparse
import os
import sys

import numpy as np

JFEL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(JFEL, "Scripts"))
from compression import figures_of_merit  # noqa: E402

UNDULATOR = "JFEL-S04-MAG-WIGG-01"
UPSTREAM, ENTRANCE = "JFEL-S04-DIA-SCR-02", "JFEL-S04-DIA-SCR-03"  # before the chicane; at the undulator
AFTER, END = "JFEL-S04-DIA-SCR-05", "JFEL-S06-SIM-MARK-01"  # after the chicane; after the VBC
MC2 = 0.51099895e6  # eV


def slices(beam, n=40):
    """Particle indices of ``n`` equal-charge slices in t."""
    return np.array_split(np.argsort(beam.t.val), n)


def slice_spread(beam):
    """Median over slices of the rms energy spread [eV] about each slice's linear fit."""
    t, e = beam.t.val, beam.cp.val
    return np.median([np.std(e[i] - np.polyval(np.polyfit(t[i], e[i], 1), t[i])) for i in slices(beam)])


def expected_spread(upstream, entrance, wiggler):
    """Peak modulation dE and the median slice spread [eV] once the laser has heated the beam:
    slices and their spread from ``upstream`` (before the chicane, where slicing in t is clean),
    the laser at each electron from ``entrance`` (the same particles, at the undulator)."""
    assert len(upstream.t.val) == len(entrance.t.val), "particles lost between the screens"
    laser = wiggler.laser
    t, e = upstream.t.val, upstream.cp.val
    dE = wiggler.laser_energy_modulation(np.hypot(e.mean(), MC2) / MC2)
    sigma_l = laser.pulse_duration_fwhm / (2 * np.sqrt(np.log(2)))
    x, y, te = entrance.x.val, entrance.y.val, entrance.t.val
    r2 = (x - x.mean()) ** 2 + (y - y.mean()) ** 2
    f2 = np.exp(-2 * r2 / laser.waist**2 - (te - te.mean()) ** 2 / sigma_l**2)
    spread = [
        np.sqrt(np.var(e[i] - np.polyval(np.polyfit(t[i], e[i], 1), t[i])) + f2[i].mean() * dE**2 / 2)
        for i in slices(upstream)
    ]
    return dE, np.median(spread)


def main():
    import simba.Framework as fw
    import simba.Modules.Beams as rbf

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--energies", type=float, nargs="+", default=[0, 0.05, 0.1, 0.2, 0.5, 1],
                        help="laser pulse energies [uJ] (default: 0 0.05 0.1 0.2 0.5 1)")
    parser.add_argument("--code", default="elegant", choices=["elegant", "ocelot"])
    parser.add_argument("--dir", default="laser_heater", help="output directory (default: ./laser_heater)")
    args = parser.parse_args()

    directory = os.path.abspath(args.dir)
    framework = fw.Framework(master_lattice=JFEL + "/", directory=directory, clean=True,
                             verbose=False, container_runtime=None)
    framework.loadSettings("Lattices/jfel_laser_heater.def")
    framework.change_Lattice_Code("Heater", args.code)
    wiggler = framework.getElement(UNDULATOR)

    print(f"\nJFEL laser heater ({args.code}): heater chicane R56 "
          f"{framework['laser_heater'].r56 * 1e3:.2f} mm, K {wiggler.magnetic.strength}, "
          f"{wiggler.laser.wavelength * 1e9:g} nm, w0 {wiggler.laser.waist * 1e3:g} mm, "
          f"{wiggler.laser.pulse_duration_fwhm * 1e12:g} ps FWHM")
    print("slice energy spreads [keV]; after the VBC: peak current, rms length\n")
    print(f"{'pulse [uJ]':>10} {'peak dE':>8} {'expected':>9} {'heater':>8} {'VBC':>8} {'I [A]':>7} {'st [fs]':>8}")
    damping = []
    for energy in args.energies:
        wiggler.laser.pulse_energy = energy * 1e-6
        framework.track(check_lattice=False)
        upstream, entrance, after = (rbf.load_file(os.path.join(directory, f"{n}.openpmd.hdf5"))
                                     for n in (UPSTREAM, ENTRANCE, AFTER))
        end = os.path.join(directory, f"{END}.openpmd.hdf5")
        dE, expected = expected_spread(upstream, entrance, wiggler)
        merit = figures_of_merit(end)
        print(f"{energy:10g} {dE / 1e3:8.2f} {expected / 1e3:9.2f} {slice_spread(after) / 1e3:8.2f} "
              f"{slice_spread(rbf.load_file(end)) / 1e3:8.2f} {merit['peak_current_A']:7.0f} {merit['sigma_t_fs']:8.1f}")
        # C k0 R56 sigma_delta per unit k0: the heater's spread at the VBC's energy (L4H decelerates)
        compression = np.std(after.t.val) / (merit["sigma_t_fs"] * 1e-15)
        damping.append(compression * framework["bunch_compressor"].r56 * slice_spread(after)
                       / (merit["energy_MeV"] * 1e6))

    print("\nVBC Landau damping of a microbunching modulation at wavelength l0 at the heater,"
          "\nexp(-(C k0 R56 sigma_delta)**2 / 2):\n")
    wavelengths = [10e-6, 20e-6, 50e-6, 100e-6]
    print(f"{'pulse [uJ]':>10}" + "".join(f" {f'{l * 1e6:g} um':>9}" for l in wavelengths))
    for energy, a in zip(args.energies, damping):
        print(f"{energy:10g}" + "".join(f" {np.exp(-0.5 * (2 * np.pi / l * a) ** 2):9.2g}" for l in wavelengths))


if __name__ == "__main__":
    main()
