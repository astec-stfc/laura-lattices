"""
Radiation damping at the RING's 2 GeV flat-top, tracked, against the
radiation-integral predictions.

    python RING/Scripts/damping.py                       # mean: damping times
    python RING/Scripts/damping.py --radiation quantum   # and the equilibrium
    python RING/Scripts/damping.py --codes elegant --turns 20000 --particles 100

The bunch starts away from equilibrium in every plane (2 um, 100 nm, twice the
natural energy spread, matched to the bucket) and is tracked in chunks of
--chunk turns, each starting from the last one's end, so that its 6D
eigen-emittances can be sampled as they go (the projected ones would not do:
the cavities sit in dispersion, so once the bunch is short the horizontal
mode shows in the projected z emittance and slows its decay); the fits start at the first chunk's end, after the
start has filamented. The cavities sit at the synchronous phase, so the
bunch does not oscillate about it. With ``mean`` radiation every emittance
decays as exp(-2 n / tau); with ``quantum`` towards the equilibrium, which is
fitted along with tau.

The predictions are from the radiation integrals of the ring's 4D optics
(ring.radiation_integrals). Codes that can radiate: elegant, Xsuite, Ocelot,
Bmad (ImpactX only quantum, and MAD-X not at all).
"""

import argparse
import os
import shutil

import numpy as np
from scipy.optimize import curve_fit

import ring

PLANES = "xyz"


def track(code, directory, model, turns, chunk, beam, phase, **kwargs):
    """The beam's moments at the start and after every chunk."""
    f = ring.framework(code, directory, tracking={"turns": chunk, "radiation": model, "context": "cpu"}, **kwargs)
    for cavity in ring.elements(f, "RFCavity"):
        cavity.cavity.phase = phase
    ring.write_beam(f, ring.FLAT_TOP, **beam)
    start, end = (os.path.join(f.subdirectory, name + ".openpmd.hdf5") for name in (ring.START, ring.END))
    samples = [ring.moments(start)]
    line = f["RING"]
    for k in range(turns // chunk):
        # a seed per chunk: with one seed, each chunk repeats the last one's quantum kicks
        # (elegant and Bmad; Xsuite seeds itself afresh every run)
        f.setSeedValue(k + 1)
        try:
            line.preProcess()
            line.write()
            line.run()
            line.postProcess()
        except Exception as error:  # keep the chunks done for the fit
            if len(samples) < 4:
                raise
            print(f"  {code}: stopped at turn {k * chunk} ({type(error).__name__}: {str(error).splitlines()[0]})")
            break
        samples.append(ring.moments(end))
        print(f"  {code}: turn {(k + 1) * chunk}, " + ", ".join(
            f"e{p} {samples[-1]['eigen_' + p]:.3e}" for p in PLANES), flush=True)
        shutil.copyfile(end, start)  # the next chunk starts where this one ended
    return samples


def fit(turns, emittance, quantum):
    """tau [turns] and the equilibrium (0 for ``mean``)."""
    if not quantum:
        slope = np.polyfit(turns, np.log(emittance), 1)[0]
        return -2 / slope, 0.0
    model = lambda n, eq, e0, tau: eq + (e0 - eq) * np.exp(-2 * n / tau)  # noqa: E731
    try:
        (eq, _, tau), _ = curve_fit(model, turns, emittance, p0=(emittance[-1], emittance[0], turns[0]), maxfev=10000)
    except RuntimeError:  # a plane at equilibrium by the first sample (z) has no tau to fit
        return np.nan, np.mean(emittance[-max(1, len(emittance) // 2):])
    return tau, eq


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--codes", nargs="+", default=["xsuite", "elegant"],
                        choices=["xsuite", "elegant", "ocelot", "bmad", "impactx"])
    parser.add_argument("--radiation", default="mean", choices=["mean", "quantum"])
    parser.add_argument("--turns", type=int, default=50000, help="about 3 horizontal damping times")
    # Xsuite compiles its tracker again for every chunk (about a minute)
    parser.add_argument("--chunk", type=int, default=5000, help="turns between samples")
    parser.add_argument("--particles", type=int, default=200)
    parser.add_argument("--dir", default="damping", help="output directory")
    parser.add_argument("--runtime", default="none", help="container runtime: docker, apptainer or none")
    parser.add_argument("--simcodes", help="local SimCodes directory")
    parser.add_argument("--libtao", default=ring.default_libtao(), help="libtao.so for Bmad")
    args = parser.parse_args()

    integrals = ring.radiation_integrals(os.path.join(args.dir, "integrals"))
    voltage = integrals["voltage"]
    pred = ring.equilibrium(integrals, ring.FLAT_TOP, voltage)
    print(f"Predicted at {ring.FLAT_TOP / 1e9:g} GeV, {voltage / 1e6:g} MV: U0 {pred['U0'] / 1e3:.1f} keV, "
          f"J {pred['J'].round(3)}, tau {pred['tau'].round(0)} turns, emittance {pred['emittance'] * 1e9:.0f} nm, "
          f"sigma_delta {pred['sigma_delta']:.3e}, sigma_z {pred['sigma_z'] * 1e3:.1f} mm, "
          f"phi_s {pred['phi_s']:.2f} deg, Qs {pred['Qs']:.4f}")

    sigma_delta = 2 * pred["sigma_delta"]
    beam = {"twiss": integrals["twiss"], "emittance": (2e-6, 100e-9), "sigma_delta": sigma_delta,
            "sigma_z": pred["sigma_z"] * sigma_delta / pred["sigma_delta"], "n": args.particles}
    quantum = args.radiation == "quantum"
    results = {}
    for code in args.codes:
        try:
            samples = track(code, os.path.join(args.dir, code), args.radiation, args.turns, args.chunk, beam,
                            -90 + pred["phi_s"], runtime=args.runtime, simcodes=args.simcodes, libtao=args.libtao)
        except Exception as error:  # one code failing should not lose the others
            print(f"{code}: failed ({type(error).__name__}: {error})")
            continue
        # from the first chunk's end: the start filaments in its first turns (chromaticity, bucket shape)
        n = args.chunk * np.arange(1, len(samples))
        results[code] = {p: fit(n, np.array([s["eigen_" + p] for s in samples[1:]]), quantum) for p in PLANES}
        tail = samples[-max(1, len(samples) // 5):]
        results[code]["sigma_delta"] = np.mean([s["sigma_delta"] for s in tail])
        results[code]["sigma_z"] = np.mean([s["sigma_z"] for s in tail])

    print(f"\n{'':10s} {'tau_x':>8s} {'tau_y':>8s} {'tau_z':>8s}  [turns]" +
          (f" {'e_x':>8s} [nm] {'sig_d':>9s} {'sig_z':>6s} [mm]  (last fifth)" if quantum else ""))
    rows = {"predicted": ([*pred["tau"]], pred["emittance"], pred["sigma_delta"], pred["sigma_z"])}
    rows.update({code: ([r[p][0] for p in PLANES], r["x"][1], r["sigma_delta"], r["sigma_z"])
                 for code, r in results.items()})
    for name, (tau, ex, sd, sz) in rows.items():
        line = f"{name:10s} " + " ".join(f"{t:8.0f}" for t in tau)
        if quantum:
            line += f"  {ex * 1e9:8.0f}      {sd:9.3e} {sz * 1e3:6.1f}"
        print(line)


if __name__ == "__main__":
    main()
