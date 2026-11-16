"""
Run JFEL with a THz-driven structure (Lattices/jfel_thz.def, THZ layout), scanning
the energy of a laser-generated, multi-cycle THz pulse fed into it: the energy
modulation it puts on the bunch, against the drive voltage expected from the pulse,
and the train of current spikes the VBC makes of it.

    python JFEL/Scripts/run_thz.py --plot thz.png
    python JFEL/Scripts/run_thz.py --code ocelot --energies 0 3 30 --tau 20

The structure (JFEL-S04-RF-THZ-01) is a 0.5 m round dielectric-lined waveguide in
the S04 straight at 193 MeV: 0.5 mm vacuum radius, 30 um fused-quartz lining,
TM01 at 0.608 THz (0.49 mm), group velocity 0.83 c. It is an RF cavity at the TM01
frequency (the THz drive) carrying the structure's own per-metre wake
(Data_Files/S04_DLW600.hdf5, from Generators/make_dlw_wake.py --a 0.5e-3 --b 0.53e-3).

Drive voltage. A Gaussian pulse of energy U and intensity FWHM tau has peak power
P = 0.94 U / tau, and on axis E_z^2 = 4 kappa (1 - beta_g) P / (beta_g c), with
kappa and beta_g the TM01 loss factor and group velocity. The bunch (at c)
overtakes the pulse (at v_g), falling (1 - beta_g) / (beta_g c) = 0.68 ps/mm behind
it; each particle sees V = E_z int env(z (1 - beta_g) / (beta_g c) - delay) dz over
the structure, env the field envelope, delay the pulse timing (0: meets the bunch
mid-structure). The slippage takes ~40 mm, well inside the structure, so every
particle sees the same V and the drive is an RF cavity of that voltage (no pulse
shape along the bunch). That fails if the pulse is timed to meet the bunch within a
few cm of either end (|delay| > ~140 ps): the head and tail then see different
voltages, which neither code can do in an RF cavity.

"tracked" modulation: the energy change between the screens either side of the
structure (SCR-03, SCR-04), minus that with no THz (the structure's own wake),
fitted to V cos(w t + phi) particle by particle. Where the drive's slope 2 pi f V
beats the bunch's chirp, the VBC folds the bunch into a train of current spikes:
counted on the current after the VBC (5 fs bins, smoothed over 10 fs), as peaks
standing at least 30% above their surroundings and at least a quarter of the
highest, with their mean spacing. The spacing is irregular (the compression is
nonlinear), so a single bunching frequency says little.

--plot draws, per run, the energy-time phase space after the structure and the
current after the VBC with the counted spikes marked.
"""

import argparse
import os
import sys

import numpy as np
from scipy.constants import c
from scipy.integrate import quad
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

JFEL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(JFEL, "Scripts"))
sys.path.insert(0, os.path.join(JFEL, "Generators"))
from compression import figures_of_merit  # noqa: E402
from make_dlw_wake import loss_factor, synchronous_modes  # noqa: E402

STRUCTURE = "JFEL-S04-RF-THZ-01"
A, B, EPS = 0.5e-3, 0.53e-3, 3.75  # as Data_Files/S04_DLW600.hdf5
ENTRANCE, EXIT = "JFEL-S04-DIA-SCR-03", "JFEL-S04-DIA-SCR-04"
END = "JFEL-S06-SIM-MARK-01"  # after the VBC
BIN = 5e-15  # current bins after the VBC [s]


def drive_field(energy, tau, kappa, beta_g):
    """Peak on-axis E_z [V/m] of a Gaussian pulse of energy [J] and intensity FWHM tau [s]."""
    return np.sqrt(4 * kappa * (1 - beta_g) * 0.94 * energy / tau / (beta_g * c))


def drive_voltage(energy, tau, length, kappa, beta_g, delay=0.0):
    """Peak energy gain [V] from a Gaussian THz pulse, timed delay [s] after meeting the bunch mid-structure."""
    field = drive_field(energy, tau, kappa, beta_g)
    slip = (1 - beta_g) / (beta_g * c)  # pulse delay behind a particle, per metre
    envelope = lambda z: np.exp(-2 * np.log(2) * ((z * slip - delay) / tau) ** 2)  # noqa: E731
    return field * quad(envelope, -length / 2, length / 2, points=[delay / slip])[0]


def modulation(t, de, frequency):
    """Amplitude [eV] and phase [deg] of de = V cos(w t + phi) + const."""
    w = 2 * np.pi * frequency
    fit = np.linalg.lstsq(np.c_[np.cos(w * t), np.sin(w * t), np.ones_like(t)], de, rcond=None)[0]
    return np.hypot(fit[0], fit[1]), np.degrees(np.arctan2(-fit[1], fit[0]))


def current(t, q):
    """Current [A], smoothed over 2 bins, and bin centres [s] relative to the mean."""
    counts, edges = np.histogram(t, np.arange(t.min(), t.max() + BIN, BIN), weights=q)
    return gaussian_filter1d(counts / BIN, 2), edges[:-1] + BIN / 2 - t.mean()


def spikes(i):
    """Indices of the current spikes: peaks standing 30% above their surroundings and >= 1/4 of the highest."""
    peaks, props = find_peaks(i, prominence=0)
    return peaks[(props["prominences"] / i[peaks] > 0.3) & (i[peaks] > 0.25 * i.max())]


def label(wake, energy):
    return f"own wake + {energy:g} uJ THz" if wake and energy else "own wake, no THz" if wake else "wake off, no THz"


def plot(results, path, title):
    """Per run: energy-time phase space after the structure, current after the VBC with the spikes."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, surface, blue = "#0b0b0b", "#fcfcfb", "#2a78d6"
    plt.rcParams.update({"axes.edgecolor": "#c3c2b7", "axes.labelcolor": "#52514e", "xtick.color": "#898781",
                         "ytick.color": "#898781", "axes.grid": True, "grid.color": "#e1e0d9", "grid.linewidth": 0.6,
                         "axes.spines.top": False, "axes.spines.right": False, "font.size": 9,
                         "figure.facecolor": surface, "axes.facecolor": surface})
    fig, ax = plt.subplots(len(results), 2, figsize=(9, 1.8 * len(results) + 0.5), sharex="col", sharey="col",
                           squeeze=False)
    for row, ((wake, energy), r) in enumerate(results.items()):
        ax[row, 0].plot(r["t_exit"] * 1e12, r["cp_exit"] / 1e6, ",", color=blue, alpha=0.5, rasterized=True)
        i, t = current(r["t_end"], r["q_end"])
        peaks = spikes(i)
        ax[row, 1].plot(t * 1e15, i, color=blue, lw=1.5)
        ax[row, 1].plot(t[peaks] * 1e15, i[peaks], "o", ms=5, color=blue, mec=surface, mew=1.5)
        ax[row, 0].set_title(label(wake, energy), loc="left", color=ink, fontsize=9)
        ax[row, 1].set_title(f"{len(peaks)} spike{'s' * (len(peaks) != 1)}, peak {i.max():.0f} A", loc="left",
                             color=ink, fontsize=9)
        ax[row, 0].set_ylabel("E [MeV]")
        ax[row, 1].set_ylabel("I [A]")
    ax[-1, 0].set_xlabel("t after the structure [ps] (head left)")
    ax[-1, 1].set_xlabel("t after the VBC [fs]")
    fig.suptitle(title, x=0.02, ha="left", color=ink)
    fig.tight_layout()
    fig.savefig(path, dpi=90)


def main():
    import simba.Framework as fw
    import simba.Modules.Beams as rbf

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--code", default="elegant", choices=["elegant", "ocelot"])
    parser.add_argument("--energies", type=float, nargs="+", default=[0, 1, 3, 10, 30], help="THz pulse energies [uJ]")
    parser.add_argument("--tau", type=float, default=20, help="THz pulse intensity FWHM [ps]")
    parser.add_argument("--delay", type=float, default=0,
                        help="THz pulse timing [ps]: 0 meets the bunch mid-structure, + later (nearer the exit)")
    parser.add_argument("--phase", type=float, default=0, help="drive phase [deg] (0 = crest at the bunch centre)")
    parser.add_argument("--dir", default="thz", help="output directory (default: ./thz)")
    parser.add_argument("--plot", help="save the phase space / current figure here (e.g. thz.png)")
    args = parser.parse_args()

    directory = os.path.abspath(args.dir)
    framework = fw.Framework(master_lattice=JFEL + "/", directory=directory, clean=True,
                             verbose=False, container_runtime=None)
    framework.loadSettings("Lattices/jfel_thz.def")
    framework.change_Lattice_Code("THZ", args.code)
    structure = framework.getElement(STRUCTURE)
    length = structure.cavity.n_cells * structure.cavity.cell_length
    k = synchronous_modes(A, B, EPS, 1)[0]
    kappa, beta_g = loss_factor(k, A, B, EPS)
    frequency = k * c / (2 * np.pi)
    assert abs(structure.cavity.frequency / frequency - 1) < 1e-3, "cavity is not at the TM01 frequency"
    tau, delay = args.tau * 1e-12, args.delay * 1e-12
    meet = delay * beta_g * c / (1 - beta_g)  # where the bunch overtakes the pulse peak, from the middle
    print(f"\nJFEL THz-driven structure ({args.code}): {STRUCTURE}, {length:g} m, TM01 {frequency / 1e12:.4f} THz, "
          f"v_g {beta_g:.3f} c; {args.tau:g} ps pulse meeting the bunch {meet * 1e3:+.0f} mm from the middle, "
          f"phase {args.phase:g} deg")

    structure.cavity.phase = args.phase
    runs = [(False, 0.0)] + [(True, u) for u in args.energies]  # (wake, pulse energy)
    results = {}
    for wake, energy in runs:
        voltage = drive_voltage(energy * 1e-6, tau, length, kappa, beta_g, delay)
        structure.simulation.field_amplitude = voltage
        structure.simulation.wakefield_enable = wake
        framework.track(check_lattice=False)
        entrance, exit_, end = (rbf.load_file(os.path.join(directory, f"{n}.openpmd.hdf5"))
                                for n in (ENTRANCE, EXIT, END))
        assert len(entrance.t.val) == len(exit_.t.val), "particles lost in the structure"
        t_end = np.asarray(end.t.val)
        results[wake, energy] = {
            "voltage": voltage,
            "t": entrance.t.val - entrance.t.val.mean(),
            "de": exit_.cp.val - entrance.cp.val,
            "t_exit": exit_.t.val - exit_.t.val.mean(),
            "cp_exit": np.asarray(exit_.cp.val),
            "t_end": t_end,
            "q_end": np.abs(np.asarray(end.Particles.charge.val)),
            "merit": figures_of_merit(os.path.join(directory, f"{END}.openpmd.hdf5")),
        }

    print("\nenergy modulation from the THz drive [kV] (tracked / expected), against no THz with the wake on\n")
    reference = results.get((True, 0.0))
    print(f"{'U [uJ]':>7} {'E_z [MV/m]':>10} {'tracked':>8} {'expected':>9} {'phase':>6}")
    for (wake, energy), r in results.items():
        if not wake or reference is None:
            continue
        amplitude, phase = modulation(r["t"], r["de"] - reference["de"], frequency)
        field = drive_field(energy * 1e-6, tau, kappa, beta_g)
        print(f"{energy:7g} {field / 1e6:10.2f} {amplitude / 1e3:8.1f} {r['voltage'] / 1e3:9.1f} {phase:6.1f}")

    print("\nafter the VBC\n")
    print(f"{'wake':>5} {'U [uJ]':>7} {'E [MeV]':>8} {'spread [%]':>10} {'st [fs]':>8} {'I [A]':>7} "
          f"{'spikes':>6} {'spacing [fs]':>12}")
    for (wake, energy), r in results.items():
        m = r["merit"]
        peaks = spikes(current(r["t_end"], r["q_end"])[0])
        spacing = np.diff(peaks).mean() * BIN if len(peaks) > 1 else np.nan
        print(f"{'on' if wake else 'off':>5} {energy:7g} {m['energy_MeV']:8.2f} {m['spread_pct']:10.3f} "
              f"{m['sigma_t_fs']:8.1f} {m['peak_current_A']:7.0f} {len(peaks):6d} {spacing * 1e15:12.0f}")

    if args.plot:
        plot(results, args.plot, f"JFEL S04, {frequency / 1e12:.1f} THz dielectric-lined waveguide driven by a "
                                 f"{args.tau:g} ps THz pulse ({args.code})")
        print(f"\nfigure: {args.plot}")


if __name__ == "__main__":
    main()
