"""
Dynamic aperture and frequency map of the RING at 2 GeV, with its chromaticity
sextupoles, in several codes (SIMBA's run_dynamic_aperture/run_frequency_map).

    python RING/Scripts/da_fma.py
    python RING/Scripts/da_fma.py --codes xsuite elegant --turns 1024 --plot da_fma.png
    python RING/Scripts/da_fma.py --no-sextupoles      # the linear lattice's

The scan starts at the ring's start (beta_x 8.5 m, beta_y 2.6 m), with the
RF on and radiation off. The DA is along --rays rays out to (--x-max,
--y-max); the frequency map is an --nx by --ny grid, its diffusion
D = log10|dQ| from the tune change between the two halves of the run (nafflib
if installed). The ring has no apertures, so a particle is lost only when its
motion is unstable. Prints the largest surviving amplitude on the x and y axes
and on the diagonal, per code.
"""

import argparse
import os

import numpy as np

import ring

CODES = ["xsuite", "elegant", "madx", "ocelot", "bmad", "impactx"]


def scan(code, directory, tracking, sextupoles=True, **kwargs):
    f = ring.framework(code, directory, tracking=tracking, **kwargs)
    if not sextupoles:
        for magnet in ring.elements(f, "Sextupole"):
            magnet.magnetic.k2l = 0.0
    ring.write_beam(f, ring.FLAT_TOP)  # the scan tracks its own grid, but setting up reads a beam
    line = f["RING"]
    line.preProcess()
    line.write()
    aperture = line.run_dynamic_aperture()  # a scan that fails warns and returns []
    footprint = line.run_frequency_map()
    return aperture, footprint, line.dynamic_aperture_boundary(aperture)


def reach(boundary):
    """Largest surviving amplitude [mm] near the x axis, the diagonal and the y axis."""
    if not boundary:
        return [np.nan] * 3
    b = np.array(boundary)
    angle = np.arctan2(b[:, 1], b[:, 0])
    radius = np.hypot(b[:, 0], b[:, 1])
    return [1e3 * radius[np.argmin(abs(angle - a))] for a in (0, np.pi / 4, np.pi / 2)]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--codes", nargs="+", default=["xsuite", "elegant", "madx", "ocelot"], choices=CODES)
    parser.add_argument("--turns", type=int, default=512)
    parser.add_argument("--rays", type=int, default=11)
    parser.add_argument("--nx", type=int, default=30)
    parser.add_argument("--ny", type=int, default=15)
    parser.add_argument("--x-max", type=float, default=0.10, help="m; beyond the aperture")
    parser.add_argument("--y-max", type=float, default=0.04, help="m")
    parser.add_argument("--no-sextupoles", action="store_true")
    parser.add_argument("--plot", help="save the DA, frequency and amplitude maps here")
    parser.add_argument("--dir", default="da_fma", help="output directory")
    parser.add_argument("--runtime", default="none", help="container runtime: docker, apptainer or none")
    parser.add_argument("--simcodes", help="local SimCodes directory")
    parser.add_argument("--libtao", default=ring.default_libtao(), help="libtao.so for Bmad")
    args = parser.parse_args()

    tracking = {"turns": args.turns, "radiation": "off", "context": "cpu",
                "dynamic_aperture": {"nx": args.nx, "ny": args.ny, "n_lines": args.rays,
                                     "x_max": args.x_max, "y_max": args.y_max}}
    results = {}
    for code in args.codes:
        try:
            results[code] = scan(code, os.path.join(args.dir, code), tracking, not args.no_sextupoles,
                                 runtime=args.runtime, simcodes=args.simcodes, libtao=args.libtao)
        except Exception as error:  # one code failing should not lose the others
            print(f"{code}: failed ({type(error).__name__}: {error})")

    print(f"\nlargest surviving amplitude after {args.turns} turns [mm]:")
    print(f"{'code':8s} {'x':>6s} {'diag':>6s} {'y':>6s} {'tuned':>6s}")
    for code, (aperture, footprint, boundary) in results.items():
        print(f"{code:8s} " + " ".join(f"{r:6.1f}" for r in reach(boundary)) + f" {len(footprint):6d}")

    if args.plot and results:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from simba.Modules.plotting.ring import plot_amplitude_map, plot_dynamic_aperture, plot_frequency_map

        fig, axes = plt.subplots(len(results), 3, figsize=(17, 4.6 * len(results)), squeeze=False)
        for row, (code, (aperture, footprint, _)) in zip(axes, results.items()):
            plot_dynamic_aperture(aperture, args.turns, axes=row[0], title=f"{code}: dynamic aperture, {args.turns} turns")
            plot_frequency_map(footprint, axes=row[1], title=f"{code}: frequency map")
            plot_amplitude_map(footprint, axes=row[2], title=f"{code}: diffusion by amplitude")
        fig.tight_layout()
        fig.savefig(args.plot, dpi=120)
        print("wrote", args.plot)


if __name__ == "__main__":
    main()
