"""
Shared set-up for the RING scripts: a SIMBA Framework on Lattices/ring.def in
one code, and a Gaussian beam matched to the ring's periodic optics.
"""

import itertools
import os

import numpy as np

RING = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
START = "RING-SIM-START-01"
END = "RING-SIM-END-01"
CIRCUMFERENCE = 68.4      # m
FLAT_TOP = 2.0e9          # eV
INJECTION = 100e6         # eV
MC2 = 0.51099895e6        # eV


def momentum(energy):
    """p c [eV] for an electron of total energy ``energy`` [eV]."""
    return float(np.sqrt(energy**2 - MC2**2))


def default_libtao():
    root = os.environ.get("ACC_ROOT_DIR")
    return os.path.join(root, "production", "lib", "libtao.so") if root else None


def framework(code, directory, tracking=None, runtime=None, simcodes=None, libtao=None):
    """A Framework on the whole ring in ``code``, with ``tracking`` merged into the
    line's ``tracking:`` block. ``runtime`` "none" (or None) runs the codes locally."""
    import simba.Framework as fw

    runtime = None if str(runtime).lower() == "none" else runtime
    f = fw.Framework(master_lattice=RING + "/", directory=os.path.abspath(directory),
                     clean=True, verbose=False, container_runtime=runtime, simcodes=simcodes)
    if libtao:
        f.executables.define_tao_command(location=[libtao])  # long_term_tracking from bin/ beside lib/
    f.loadSettings("Lattices/ring.def")
    f.change_Lattice_Code("RING", code)
    f["RING"].file_block.setdefault("tracking", {}).update(tracking or {})
    return f


def elements(f, hardware_type):
    """Every copy of the ring's elements of ``hardware_type``."""
    return [e for e in f["RING"].elements.values() if e.hardware_type == hardware_type]


def radiation_integrals(directory, slices=50):
    """
    I1 ... I5 [m, 1/m, 1/m^2, 1/m, 1/m] from the 4D optics of the ring as SIMBA
    writes it for Xsuite, the bends cut into ``slices``. The bends are identical
    sector bends with no gradient, so I4 has no edge terms. Also the periodic
    Twiss at the start (``twiss``), for :func:`write_beam`, and the cavities'
    total ``voltage`` [V].
    """
    import xtrack as xt

    f = framework("xsuite", directory)
    write_beam(f, FLAT_TOP)
    f["RING"].preProcess()
    f["RING"].write()
    line = f["RING"].line.copy()
    line.slice_thick_elements(slicing_strategies=[
        xt.Strategy(slicing=None), xt.Strategy(slicing=xt.Uniform(slices, mode="thick"), element_type=xt.Bend)])
    line.build_tracker()
    tw = line.twiss(method="4d")
    table = line.get_table()
    kind = dict(zip(table.name, table.element_type))
    bend = np.array([kind[name] == "ThickSliceBend" for name in tw.name[:-1]])
    dipole = elements(f, "Dipole")[0].magnetic
    h = dipole.angle / dipole.length
    ds = np.diff(tw.s)[bend]
    mid = lambda v: 0.5 * (v[:-1] + v[1:])[bend]  # noqa: E731
    curly_h = tw.gamx * tw.dx**2 + 2 * tw.alfx * tw.dx * tw.dpx + tw.betx * tw.dpx**2
    length = ds.sum()
    return {"I1": h * np.sum(mid(tw.dx) * ds), "I2": h**2 * length, "I3": h**3 * length,
            "I4": h**3 * np.sum(mid(tw.dx) * ds), "I5": h**3 * np.sum(mid(curly_h) * ds),
            "circumference": tw.s[-1],
            "voltage": sum(c.simulation.field_amplitude for c in elements(f, "RFCavity")),
            "twiss": {"beta_x": tw.betx[0], "alpha_x": tw.alfx[0], "beta_y": tw.bety[0],
                      "alpha_y": tw.alfy[0], "eta_x": tw.dx[0], "etap_x": tw.dpx[0]}}


def equilibrium(integrals, energy, voltage, harmonic=114):
    """
    Radiation-integral predictions at ``energy`` [eV] with ``voltage`` [V] in all:
    U0 [eV/turn], partition numbers J, damping times [turns], natural emittance
    [m rad], energy spread, synchronous phase off the zero crossing [deg],
    synchrotron tune and bunch length [m] (electrons, beta = 1).
    """
    gamma = energy / MC2
    i = integrals
    u0 = 8.846e-5 * (energy / 1e9) ** 4 * i["I2"] / (2 * np.pi) * 1e9   # C_gamma E^4 I2 / 2 pi
    j = np.array([1 - i["I4"] / i["I2"], 1.0, 2 + i["I4"] / i["I2"]])
    cq = 3.8319e-13
    sigma_delta = np.sqrt(cq * gamma**2 * i["I3"] / (j[2] * i["I2"]))
    alpha_c = i["I1"] / i["circumference"]
    phi_s = np.arcsin(u0 / voltage) if u0 < voltage else np.nan
    qs = np.sqrt(harmonic * alpha_c * voltage * np.cos(phi_s) / (2 * np.pi * energy))
    return {"U0": u0, "J": j, "tau": 2 * energy / (j * u0), "emittance": cq * gamma**2 * i["I5"] / (j[0] * i["I2"]),
            "sigma_delta": sigma_delta, "alpha_c": alpha_c, "phi_s": np.degrees(phi_s), "Qs": qs,
            "sigma_z": alpha_c * i["circumference"] * sigma_delta / (2 * np.pi * qs)}


def moments(beam):
    """
    A beam's (or beam file's) mean energy [eV], energy spread, bunch length [m] and rms
    emittances [m rad]: x and y with what is linear in (z, delta) taken out, and
    z as sqrt(det) of the (z, delta) covariance.
    """
    import scipy.constants as constants
    import simba.Modules.Beams as rbf

    b = rbf.load_file(beam) if isinstance(beam, str) else beam
    p = np.asarray(b.Particles.cp, dtype=float)
    delta = p / p.mean() - 1
    z = -(np.asarray(b.Particles.t.val) - np.mean(b.Particles.t.val)) * constants.speed_of_light
    out = {"energy": float(np.mean(np.sqrt(p**2 + MC2**2))), "sigma_delta": delta.std(), "sigma_z": z.std(),
           "n": len(p)}
    # what is linear in (z, delta) is the longitudinal plane's: the dispersion, and
    # where the RF sits in dispersion, its z-dependence too
    longitudinal = np.column_stack([delta, z, np.ones_like(z)])
    for plane in "xy":
        u, up = (np.asarray(getattr(b.Particles, k).val) for k in (plane, plane + "p"))
        u, up = (v - longitudinal @ np.linalg.lstsq(longitudinal, v, rcond=None)[0] for v in (u, up))
        out["emittance_" + plane] = float(np.sqrt(np.linalg.det(np.cov(u, up))))
    out["emittance_z"] = float(np.sqrt(np.linalg.det(np.cov(z, delta))))
    # the 6D eigen-emittances, which coupling does not mix (the projections above it does)
    X = np.vstack([*(np.asarray(getattr(b.Particles, k).val) for k in ("x", "xp", "y", "yp")), z, delta])
    J = np.kron(np.eye(3), [[0, 1], [-1, 0]])
    eigen = np.sort(np.abs(np.linalg.eigvals(np.cov(X) @ J).imag))[::2]
    # ponytail: each mode named after the projection nearest it (in log); ambiguous only if two planes are near-equal and strongly coupled
    projected = np.log([out["emittance_" + p] for p in "xyz"])
    order = min(itertools.permutations(range(3)), key=lambda o: sum(abs(np.log(eigen[list(o)]) - projected)))
    out.update({"eigen_" + p: float(eigen[i]) for p, i in zip("xyz", order)})
    return out


def write_beam(f, energy, twiss=None, emittance=(0.0, 0.0), sigma_delta=0.0, sigma_z=0.0,
               n=16, charge=1e-15, seed=1):
    """
    Write a Gaussian beam at the ring's start, matched to ``twiss``.

    ``twiss``: {beta_x, alpha_x, beta_y, alpha_y, eta_x, etap_x} at the start
    (the periodic solution); ``emittance``: geometric (x, y) [m rad];
    ``sigma_delta``: rms relative momentum spread; ``sigma_z`` [m]. With the
    defaults the beam is a near-pencil, enough for a line that only needs one to
    be set up.
    """
    import scipy.constants as constants
    import simba.Modules.Beams as rbf
    from simba.Modules.units import UnitValue

    tw = {"beta_x": 1.0, "alpha_x": 0.0, "beta_y": 1.0, "alpha_y": 0.0, "eta_x": 0.0, "etap_x": 0.0}
    tw.update(twiss or {})
    rng = np.random.default_rng(seed)
    u = rng.standard_normal((6, n))
    delta = sigma_delta * u[4]
    planes = {}
    for i, plane in enumerate("xy"):
        beta, alpha, eps = tw[f"beta_{plane}"], tw[f"alpha_{plane}"], emittance[i]
        pos = np.sqrt(eps * beta) * u[2 * i]
        ang = np.sqrt(eps / beta) * (u[2 * i + 1] - alpha * u[2 * i])
        planes[plane] = (pos, ang)
    x = planes["x"][0] + tw["eta_x"] * delta
    xp = planes["x"][1] + tw["etap_x"] * delta
    y, yp = planes["y"]
    z = sigma_z * u[5]
    p = momentum(energy) * (1 + delta)                       # eV/c
    q_over_c = constants.elementary_charge / constants.speed_of_light
    pz = p / np.sqrt(1 + xp**2 + yp**2)

    beam = rbf.beam()
    beam.Particles.x = UnitValue(x, units="m")
    beam.Particles.y = UnitValue(y, units="m")
    beam.Particles.z = UnitValue(z, units="m")
    beam.Particles.px = UnitValue(xp * pz * q_over_c, units="kg*m/s")
    beam.Particles.py = UnitValue(yp * pz * q_over_c, units="kg*m/s")
    beam.Particles.pz = UnitValue(pz * q_over_c, units="kg*m/s")
    beam.Particles.status = UnitValue(np.full(n, 5), units="")
    beam.Particles.set_total_charge(charge)
    beam.Particles.nmacro = UnitValue(np.full(n, abs(charge) / constants.elementary_charge / n), units="")
    beam.set_species("electron")
    beam.Particles.t = UnitValue(-z / (beam.Particles.Bz.val * constants.speed_of_light), units="s")
    rbf.openpmd.write_openpmd_beam_file(beam, os.path.join(f.subdirectory, START + ".openpmd.hdf5"))
