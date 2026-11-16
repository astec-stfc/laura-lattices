"""
Run JFEL with the beam-driven THz structure (Lattices/jfel_dlw.def, DLW layout)
with its wake off and on: the energy it takes from the bunch (radiated as THz),
the modulation it leaves along the bunch against the analytic wake potential,
and what the VBC makes of that modulation.

    python JFEL/Scripts/run_dlw.py
    python JFEL/Scripts/run_dlw.py --code ocelot

The structure (JFEL-S04-WAKE-DLW-01) is a 0.5 m round dielectric-lined waveguide
in the S04 straight at 193 MeV: 1 mm vacuum radius, 0.1 mm fused-quartz lining,
TM01 at 0.227 THz (1.32 mm). Its per-metre wake (Data_Files/S04_DLW.hdf5) is from
Generators/make_dlw_wake.py. elegant writes it as a zero-voltage RFCW, Ocelot as a
Wake process; both read the same table.

"analytic" is the wake potential of the beam at the structure entrance (screen
SCR-03): dE(z) = -L sum_{z' > z} q(z') W(z' - z), on 2 um bins, at each particle,
against its tracked energy change between SCR-03 and SCR-04 (nothing else
between them changes the energy). The THz pulse energy is the bunch's mean loss
times its charge.
"""

import argparse
import os
import sys

import h5py
import numpy as np
from scipy.constants import c

JFEL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(JFEL, "Scripts"))
from compression import figures_of_merit  # noqa: E402

STRUCTURE = "JFEL-S04-WAKE-DLW-01"
ENTRANCE, EXIT = "JFEL-S04-DIA-SCR-03", "JFEL-S04-DIA-SCR-04"  # either side of the structure
END = "JFEL-S06-SIM-MARK-01"  # after the VBC


def wake_potential(beam, z_wake, w_wake, length, dz=2e-6):
    """Energy change [eV] of each particle from the wake of those ahead of it."""
    q = np.abs(np.asarray(beam.Particles.charge.val))
    z = -(beam.t.val - beam.t.val.mean()) * c  # head at +z
    edges = np.arange(z.min() - dz, z.max() + 2 * dz, dz)
    charge = np.histogram(z, edges, weights=q)[0]
    kernel = np.interp(np.arange(len(charge)) * dz, z_wake, w_wake, right=0.0)
    voltage = length * np.array([charge[i:] @ kernel[: len(charge) - i] for i in range(len(charge))])
    return -np.interp(z, 0.5 * (edges[1:] + edges[:-1]), voltage)


def main():
    import simba.Framework as fw
    import simba.Modules.Beams as rbf

    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--code", default="elegant", choices=["elegant", "ocelot"])
    parser.add_argument("--dir", default="dlw", help="output directory (default: ./dlw)")
    args = parser.parse_args()

    directory = os.path.abspath(args.dir)
    framework = fw.Framework(master_lattice=JFEL + "/", directory=directory, clean=True,
                             verbose=False, container_runtime=None)
    framework.loadSettings("Lattices/jfel_dlw.def")
    framework.change_Lattice_Code("DLW", args.code)
    structure = framework.getElement(STRUCTURE)
    length = structure.cavity.n_cells * structure.cavity.cell_length
    with h5py.File(os.path.join(JFEL, "Data_Files", "S04_DLW.hdf5")) as table:
        z_wake, w_wake = table["z"][()], table["Wz"][()]

    print(f"\nJFEL THz structure ({args.code}): {STRUCTURE}, {length:g} m, W(0+) {w_wake[1]:.3g} V/C/m")
    results = {}
    for enabled in (False, True):
        structure.simulation.wakefield_enable = enabled
        framework.track(check_lattice=False)
        entrance, exit_ = (rbf.load_file(os.path.join(directory, f"{n}.openpmd.hdf5")) for n in (ENTRANCE, EXIT))
        assert len(entrance.t.val) == len(exit_.t.val), "particles lost in the structure"
        q = np.abs(np.asarray(entrance.Particles.charge.val))
        tracked = exit_.cp.val - entrance.cp.val
        results[enabled] = {
            "tracked": tracked,
            "analytic": wake_potential(entrance, z_wake, w_wake, length) if enabled else np.zeros_like(tracked),
            "weights": q,
            "merit": figures_of_merit(os.path.join(directory, f"{END}.openpmd.hdf5")),
        }

    print("\nenergy change across the structure [keV] (tracked / analytic); THz pulse = charge x mean loss\n")
    print(f"{'wake':>5} {'mean':>15} {'peak-to-peak':>15} {'rms residual':>13} {'THz [uJ]':>9}")
    for enabled, r in results.items():
        mean = [np.average(r[k], weights=r["weights"]) for k in ("tracked", "analytic")]
        p2p = [np.ptp(r[k]) for k in ("tracked", "analytic")]
        print(f"{'on' if enabled else 'off':>5} {mean[0] / 1e3:7.1f} /{mean[1] / 1e3:6.1f} "
              f"{p2p[0] / 1e3:7.1f} /{p2p[1] / 1e3:6.1f} {np.std(r['tracked'] - r['analytic']) / 1e3:13.2f} "
              f"{-mean[0] * r['weights'].sum() * 1e6:9.2f}")

    print("\nafter the VBC\n")
    print(f"{'wake':>5} {'E [MeV]':>8} {'spread [%]':>10} {'st [fs]':>8} {'I [A]':>7} {'spikiness':>9}")
    for enabled, r in results.items():
        m = r["merit"]
        print(f"{'on' if enabled else 'off':>5} {m['energy_MeV']:8.2f} {m['spread_pct']:10.3f} "
              f"{m['sigma_t_fs']:8.1f} {m['peak_current_A']:7.0f} {m['spikiness']:9.2f}")


if __name__ == "__main__":
    main()
