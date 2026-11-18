"""
The RING's linear ring parameters in several codes: tunes, chromaticity,
momentum compaction and the periodic Twiss at the start, from each code's own
closed-orbit and periodic-optics search (SIMBA's ring_parameters()).

    python RING/Scripts/compare_ring.py
    python RING/Scripts/compare_ring.py --codes xsuite elegant madx --no-rf --no-fringe
    python RING/Scripts/compare_ring.py --codes bmad --libtao ~/Documents/bmad-ecosystem/production/lib/libtao.so

Radiation is off everywhere (elegant and Bmad radiate by default). --no-rf
turns the cavities off, so the codes find the 4D optics; --no-fringe drops the
dipole fringe fields (ImpactX ignores them, so its vertical plane differs
otherwise). The last line is the largest spread between codes, per quantity.
"""

import argparse
import os

import numpy as np

import ring

CODES = ["xsuite", "elegant", "madx", "ocelot", "bmad", "impactx"]
# label: (ring_parameters key, format)
COLUMNS = {
    "Qx": ("tune_x_total", "{:8.4f}"),
    "Qy": ("tune_y_total", "{:8.4f}"),
    "xi_x": ("chromaticity_x", "{:7.3f}"),
    "xi_y": ("chromaticity_y", "{:7.3f}"),
    "alpha_c": ("momentum_compaction", "{:8.5f}"),
    "beta_x": ("beta_x", "{:7.3f}"),
    "beta_y": ("beta_y", "{:7.3f}"),
    "alpha_x": ("alpha_x", "{:7.3f}"),
    "alpha_y": ("alpha_y", "{:7.3f}"),
}


def parameters(code, directory, rf=True, fringe=True, **kwargs):
    f = ring.framework(code, directory, tracking={"radiation": "off"}, **kwargs)
    if not rf:
        for cavity in ring.elements(f, "RFCavity"):
            cavity.simulation.field_amplitude = 0.0
    if not fringe:
        for dipole in ring.elements(f, "Dipole"):
            dipole.magnetic.gap = 0.0
            dipole.magnetic.edge_field_integral = 0.0
    ring.write_beam(f, ring.FLAT_TOP)
    line = f["RING"]
    line.preProcess()
    line.write()
    line.run()
    line.postProcess()
    return line.ring_parameters()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--codes", nargs="+", default=CODES, choices=CODES)
    parser.add_argument("--no-rf", action="store_true", help="cavities off (4D optics)")
    parser.add_argument("--no-fringe", action="store_true", help="no dipole fringe fields")
    parser.add_argument("--dir", default="compare_ring", help="output directory")
    parser.add_argument("--runtime", default="none", help="container runtime: docker, apptainer or none")
    parser.add_argument("--simcodes", help="local SimCodes directory")
    parser.add_argument("--libtao", default=ring.default_libtao(), help="libtao.so for Bmad")
    args = parser.parse_args()

    results = {}
    for code in args.codes:
        try:
            results[code] = parameters(code, os.path.join(args.dir, code), rf=not args.no_rf,
                                       fringe=not args.no_fringe, runtime=args.runtime,
                                       simcodes=args.simcodes, libtao=args.libtao)
        except Exception as error:  # one code failing should not lose the others
            print(f"{code}: failed ({type(error).__name__}: {error})")

    print("\n" + f"{'code':8s} " + " ".join(f"{c:>8s}" for c in COLUMNS))
    for code, p in results.items():
        cells = [fmt.format(p[key]) if p.get(key) is not None else "     -" for key, fmt in COLUMNS.values()]
        print(f"{code:8s} " + " ".join(f"{c:>8s}" for c in cells))
    if len(results) > 1:
        spread = []
        for key, fmt in COLUMNS.values():
            values = [p[key] for p in results.values() if p.get(key) is not None]
            spread.append(fmt.format(np.ptp(values)) if values else "     -")
        print(f"{'spread':8s} " + " ".join(f"{c:>8s}" for c in spread))


if __name__ == "__main__":
    main()
