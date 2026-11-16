"""
Longitudinal wake of a round dielectric-lined waveguide (vacuum r < a, dielectric
a < r < b, metal at b), per metre, written as Data_Files/S04_DLW.hdf5 for the S04
THz structure (JFEL-S04-WAKE-DLW-01, DLW layout).

The wake is a sum of the synchronous TM0n modes, W(s) = sum 2 kappa_n cos(k_n s)
for s > 0 (positive = energy loss, LAURA's convention), W(0) = W(0+) / 2:

- k_n solve the v_ph = c dispersion relation eps F0'(x) + (x/2) F0(x) = 0, with
  x = k sqrt(eps - 1) a and F0(u) = J0(u) Y0(x_b) - Y0(u) J0(x_b), x_b = x b / a;
- kappa_n = E_z^2 / (4 u (1 - v_g/c)), u the stored energy per metre and v_g the
  group velocity, from the full dispersion relation (Ng, PRD 42, 1819 (1990)).

Checks (asserted): the first mode against the thin-layer formula
k^2 = 2 eps / ((eps - 1) a (b - a)), and sum 2 kappa_n against the exact
W(0+) = Z0 c / (pi a^2) for any lining.

    python JFEL/Generators/make_dlw_wake.py [--a 1e-3] [--b 1.1e-3] [--eps 3.75] [--length 4e-3]
"""

import argparse
import os

import numpy as np
from scipy.constants import c, epsilon_0, physical_constants
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0, i1, j0, j1, y0, y1

from laura.translator.utils.fields import FieldMap
from laura.translator.utils.fields.field_parameter import FieldParameter
from laura.translator.utils.units import UnitValue

Z0 = physical_constants["characteristic impedance of vacuum"][0]
JFEL = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUTPUT = os.path.join(JFEL, "Data_Files", "S04_DLW.hdf5")


def f0(u, ub):
    """E_z in the lining, zero at the wall; and its derivative."""
    return j0(u) * y0(ub) - y0(u) * j0(ub), -j1(u) * y0(ub) + y1(u) * j0(ub)


def dispersion(omega, k, a, b, eps):
    """Zero on a TM0n mode; written to stay smooth through v_ph = c."""
    p = np.sqrt(eps * omega**2 / c**2 - k**2)
    t = (k**2 - omega**2 / c**2) * a**2  # (q a)^2: > 0 slow wave, < 0 fast
    q = np.sqrt(abs(t))
    vacuum = a / 2 if t == 0 else (i1(q) / (q * i0(q)) if t > 0 else j1(q) / (q * j0(q))) * a
    F, dF = f0(p * a, p * b)
    return eps * dF / p + F * vacuum


def synchronous_modes(a, b, eps, n_modes):
    """Wavenumbers [1/m] of the first ``n_modes`` modes with v_ph = c."""
    kd = np.sqrt(eps - 1)
    sync = lambda k: (lambda F, dF: eps * dF + kd * k * a / 2 * F)(*f0(kd * k * a, kd * k * b))
    # zeros of F0 are spaced ~pi / (kd (b - a)); sample well inside that
    grid = np.linspace(1.0, (n_modes + 1) * np.pi / (kd * (b - a)) * 4, 200000)
    values = sync(grid)
    roots = [brentq(sync, k1, k2) for k1, k2, v1, v2 in zip(grid, grid[1:], values, values[1:]) if v1 * v2 < 0]
    return np.array(roots[:n_modes])


def loss_factor(k, a, b, eps):
    """kappa [V/C/m] of the mode at wavenumber ``k``."""
    kd = k * np.sqrt(eps - 1)
    amplitude = 1 / f0(kd * a, kd * b)[0]  # E_z = 1 V/m on axis
    vacuum = np.pi / 2 * (a**2 / 2 + k**2 * a**4 / 8)
    lining = np.pi / 2 * amplitude**2 * quad(
        lambda r: (eps * f0(kd * r, kd * b)[0] ** 2
                   + (eps + eps**2) * k**2 / kd**2 * f0(kd * r, kd * b)[1] ** 2) * r,
        a, b, limit=200)[0]
    u = epsilon_0 * (vacuum + lining)
    # both centred on the synchronous point (dispersion is smooth through it)
    h = 1e-7 * k * c
    dG_dw = (dispersion(k * c + h, k, a, b, eps) - dispersion(k * c - h, k, a, b, eps)) / (2 * h)
    h_k = 1e-7 * k
    dG_dk = (dispersion(k * c, k + h_k, a, b, eps) - dispersion(k * c, k - h_k, a, b, eps)) / (2 * h_k)
    beta_g = -dG_dk / dG_dw / c
    assert 0 < beta_g < 1, beta_g
    return 1 / (4 * u * (1 - beta_g)), beta_g


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--a", type=float, default=1.0e-3, help="vacuum radius [m]")
    parser.add_argument("--b", type=float, default=1.1e-3, help="outer (metal) radius [m]")
    parser.add_argument("--eps", type=float, default=3.75, help="relative permittivity (3.75: fused quartz)")
    parser.add_argument("--modes", type=int, default=20)
    parser.add_argument("--length", type=float, default=4e-3, help="wake table length [m]; longer than the bunch")
    parser.add_argument("--points", type=int, default=4001)
    parser.add_argument("--output", default=OUTPUT)
    args = parser.parse_args()
    a, b, eps = args.a, args.b, args.eps

    k = synchronous_modes(a, b, eps, args.modes)
    kappa, beta_g = np.array([loss_factor(kn, a, b, eps) for kn in k]).T
    w0_exact = Z0 * c / (np.pi * a**2)
    for n in range(min(5, len(k))):
        print(f"TM0{n + 1}: f {k[n] * c / 2 / np.pi / 1e12:7.4f} THz  lambda {2 * np.pi / k[n] * 1e3:7.4f} mm  "
              f"v_g {beta_g[n]:.3f} c  2 kappa {2 * kappa[n]:.4g} V/C/m ({2 * kappa[n] / w0_exact:.1%} of W(0+))")
    print(f"{len(k)} modes give {2 * kappa.sum() / w0_exact:.1%} of W(0+) = Z0 c / (pi a^2) = {w0_exact:.4g} V/C/m")
    assert 0.9 < 2 * kappa.sum() / w0_exact <= 1.0 + 1e-3, "modes do not add up to W(0+)"
    # the thin-layer formula needs k sqrt(eps - 1) (b - a) << 1: check it on a lining 100x thinner
    thin_b = a + (b - a) / 100
    thin = np.sqrt(2 * eps / ((eps - 1) * a * (thin_b - a)))
    assert abs(synchronous_modes(a, thin_b, eps, 1)[0] / thin - 1) < 0.01, "thin-layer limit not reproduced"

    s = np.linspace(0, args.length, args.points)
    wz = (2 * kappa[:, None] * np.cos(k[:, None] * s)).sum(axis=0)
    wz[0] /= 2  # beam loading: a particle sees half its own wake
    wake = FieldMap()
    wake.length = 1.0  # per metre
    wake.z = FieldParameter(name="z", value=UnitValue(s, "m"))
    wake.Wz = FieldParameter(name="Wz", value=UnitValue(wz, "V/C/m"))
    wake.field_type = "LongitudinalWake"
    wake.filename = os.path.abspath(args.output)
    wake.read = True
    wake.write_field_file(code="hdf5")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
