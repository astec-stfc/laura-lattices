"""
The RING's energy ramp: inject at 100 MeV, ramp to 2 GeV and hold, with the RF
following the beam (SIMBA's ``tracking: ramp`` and ``rf: follow``).

    python RING/Scripts/ramp.py
    python RING/Scripts/ramp.py --codes xsuite elegant --radiation mean
    python RING/Scripts/ramp.py --ramp-turns 10000 --hold 2000 --voltage 2.0e6

The ramp is 1 - cos in time, so the energy gain per turn rises from zero and
falls back to zero at the flat-top: the cavities stay at the zero crossing,
as the lattice has them, and the bunch moves to the synchronous phase and back
by itself, slowly against its synchrotron period. The RF frequency is set to
the harmonic at injection (``rf: follow`` takes the frequency given as turn
1's): at 100 MeV, 1 - beta is 1.3e-5, and a bucket on the 2 GeV harmonic would
slip by half a degree a turn.

The injected bunch is 1 um normalised in both planes, sigma_delta 1e-3,
matched to the ring's optics and to the bucket at injection. Every --every
turns the script reports, at the end of the ring:

    trans         the share of particles still in the beam (capture)
    en_x, en_y    normalised emittances, constant under adiabatic damping
                  until the radiation takes over near the top (``mean``)
    phi, phi_s    the bunch's mean phase off the zero crossing, and the
                  synchronous phase asin((dE/turn + U0) / V) it oscillates about

Ramps in elegant, Xsuite, Ocelot, MAD-X, ImpactX and Bmad (through
long_term_tracking; give --libtao). Radiation: elegant and Xsuite.
"""

import argparse
import os

import numpy as np

import ring

C = 299792458.0
HARMONIC = 114


def schedule(ramp_turns, hold, knots=100):
    """The ``tracking: ramp`` block: 1 - cos in momentum, then flat."""
    u = np.linspace(0, 1, knots + 1)
    p = [ring.momentum(e) for e in (ring.INJECTION, ring.FLAT_TOP)]
    turns = 1 + np.round(u * (ramp_turns - 1)).astype(int)
    momentum = p[0] + (p[1] - p[0]) * (1 - np.cos(np.pi * u)) / 2
    return {"turns": [*turns.tolist(), ramp_turns + hold], "momentum": [*momentum.tolist(), p[1]]}


def gain(turn, ramp_turns):
    """Energy gain per turn [eV] the ramp asks for at ``turn``."""
    if turn >= ramp_turns:
        return 0.0
    u = (turn - 1) / (ramp_turns - 1)
    return (ring.FLAT_TOP - ring.INJECTION) * np.pi / (2 * (ramp_turns - 1)) * np.sin(np.pi * u)


def track(code, directory, tracking, beam, voltage, **kwargs):
    """The framework line after the run, and its bundled end-of-ring file."""
    f = ring.framework(code, directory, tracking=tracking, **kwargs)
    beta = ring.momentum(ring.INJECTION) / ring.INJECTION
    for cavity in ring.elements(f, "RFCavity"):
        cavity.simulation.field_amplitude = voltage / 4
        cavity.cavity.frequency = HARMONIC * beta * C / ring.CIRCUMFERENCE
    ring.write_beam(f, ring.INJECTION, **beam)
    line = f["RING"]
    line.preProcess()
    line.write()
    line.run()
    line.postProcess()
    return line, os.path.join(f.subdirectory, ring.END + ".openpmd.hdf5")


def sample(line, path, turn):
    """:func:`ring.moments` at the end of ``turn``, and the bunch's phase [deg]."""
    import simba.Modules.Beams as rbf

    b = rbf.beam()
    b.read_beam_file(path, turn=turn)
    _, _, beta0, _ = line.reference_clock
    late = np.mean(b.Particles.t.val) - line.reference_time(ring.CIRCUMFERENCE, turn - 1)
    frequency = HARMONIC * beta0[turn - 1] * C / ring.CIRCUMFERENCE  # follows the reference
    return {**ring.moments(b), "phase": -360 * frequency * late}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--codes", nargs="+", default=["elegant", "xsuite", "ocelot", "madx"],
                        choices=["elegant", "xsuite", "ocelot", "madx", "impactx", "bmad"])
    parser.add_argument("--radiation", default="off", choices=["off", "mean", "quantum"])
    parser.add_argument("--ramp-turns", type=int, default=5000)
    parser.add_argument("--hold", type=int, default=1000, help="turns at the flat-top")
    parser.add_argument("--voltage", type=float, default=1.2e6, help="total RF voltage [V]")
    parser.add_argument("--particles", type=int, default=100)
    parser.add_argument("--every", type=int, default=500, help="turns between reports")
    parser.add_argument("--dir", default="ramp", help="output directory")
    parser.add_argument("--runtime", default="none", help="container runtime: docker, apptainer or none")
    parser.add_argument("--simcodes", help="local SimCodes directory")
    parser.add_argument("--libtao", default=ring.default_libtao(), help="libtao.so for Bmad")
    args = parser.parse_args()

    integrals = ring.radiation_integrals(os.path.join(args.dir, "integrals"))
    turns = args.ramp_turns + args.hold
    tracking = {"turns": turns, "rf": "follow", "write_turns": True, "radiation": args.radiation,
                "context": "cpu", "ramp": schedule(args.ramp_turns, args.hold)}
    injection = ring.equilibrium(integrals, ring.INJECTION, args.voltage)
    sigma_delta, emittance_n = 1e-3, 1e-6
    beam = {"twiss": integrals["twiss"], "emittance": (emittance_n * ring.MC2 / ring.INJECTION,) * 2,
            "sigma_delta": sigma_delta, "sigma_z": injection["sigma_z"] * sigma_delta / injection["sigma_delta"],
            "n": args.particles}
    print(f"{ring.INJECTION / 1e6:g} MeV to {ring.FLAT_TOP / 1e9:g} GeV in {args.ramp_turns} turns "
          f"(at most {gain(1 + (args.ramp_turns - 1) / 2, args.ramp_turns) / 1e3:.0f} keV/turn), "
          f"{args.hold} turns' hold; {args.voltage / 1e6:g} MV; Qs at injection {injection['Qs']:.3f}; "
          f"U0 at the top {ring.equilibrium(integrals, ring.FLAT_TOP, args.voltage)['U0'] / 1e3:.0f} keV")

    for code in args.codes:
        try:
            line, path = track(code, os.path.join(args.dir, code), tracking, beam, args.voltage,
                               runtime=args.runtime, simcodes=args.simcodes, libtao=args.libtao)
        except Exception as error:  # one code failing should not lose the others
            print(f"{code}: failed ({type(error).__name__}: {error})")
            continue
        print(f"\n{code}\n{'turn':>6s} {'E [MeV]':>8s} {'trans':>6s} {'en_x':>6s} {'en_y':>6s} [um] "
              f"{'sig_d':>9s} {'sig_z':>6s} [mm] {'phi':>6s} {'phi_s':>6s} [deg]")
        for turn in [1, *range(args.every, turns + 1, args.every)]:
            s = sample(line, path, turn)
            energy = s["energy"]
            u0 = ring.equilibrium(integrals, energy, args.voltage)["U0"] if args.radiation != "off" else 0.0
            phi_s = np.degrees(np.arcsin(min(1.0, (gain(turn, args.ramp_turns) + u0) / args.voltage)))
            bg = np.sqrt((energy / ring.MC2) ** 2 - 1)
            print(f"{turn:6d} {energy / 1e6:8.1f} {s['n'] / args.particles:6.1%} "
                  f"{s['emittance_x'] * bg * 1e6:6.3f} {s['emittance_y'] * bg * 1e6:6.3f}      "
                  f"{s['sigma_delta']:9.2e} {s['sigma_z'] * 1e3:6.2f}      {s['phase']:6.1f} {phi_s:6.1f}")


if __name__ == "__main__":
    main()
