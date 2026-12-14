"""
Write the incoming beams for the PLASMA examples, as SIMBA openPMD files in
Data_Files/ (needs SIMBA and Wake-T). Each starts at its stage's entrance: a
full-PIC code (FBPIC, WarpX) would otherwise carry it, and any laser, through
the vacuum before the stage.

pwfa_driver_witness
    The drive and witness bunches of Wake-T's tests/test_multibunch.py, each
    matched to n_p = 1e23 m^-3 and generated in the same order with the same
    seed, so pwfa_single.def should reproduce that test (driver gamma
    2000 -> 1702.1, witness 200 -> 636.8).
ppc_driver
    The drive bunch for plasma_photocathode.def: 800 pC, 30 fs, 1 GeV, 60 um
    emittance, matched to its 2.5e22 m^-3 plasma. 11.3 kA (2I/I_A = 1.33) blows
    out a bubble deep enough to trap the electrons the laser frees (200 pC at
    33 fs trapped none), and its peak field, 40 GV/m, stays below half the
    ~105 GV/m that ionizes helium while k_p sigma_r ~ 0.24 drives a strong wake.
pwfa_ramps_driver_witness
    As pwfa_driver_witness, but each bunch matched to the density at the
    entrance of pwfa_ramps.def's up-ramp (1e23/25 m^-3) instead of the plateau.
lwfa_witness
    The externally injected witness of Wake-T's tutorial 01 (30 pC, 100 MeV,
    sigma_x = 3 um, 3 fs), with the seed used for the lwfa_single reference.
lwfa_staging_witness
    The same witness at the start of lwfa_staging.def.
"""

import os

import numpy as np
from simba.Modules import Beams as rbf
from simba.Modules.Beams.wake_t import particle_bunch_to_beam
from wake_t import ParticleBunch
from wake_t.utilities.bunch_generation import get_gaussian_bunch_from_size, get_matched_bunch

N_P = 1e23
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Data_Files")


def write(name, bunches, total_charge, zpos=0.0):
    combined = ParticleBunch(
        *(np.concatenate([getattr(b, k) for b in bunches])
          for k in ("w", "x", "y", "xi", "px", "py", "pz")),
    )
    beam = rbf.beam()
    particle_bunch_to_beam(beam, combined, zpos=zpos)
    path = os.path.normpath(os.path.join(DATA, f"{name}.openpmd.hdf5"))
    rbf.openpmd.write_openpmd_beam_file(beam, path)
    check = rbf.beam()
    rbf.openpmd.read_openpmd_beam_file(check, path)
    assert np.isclose(check.Particles.total_charge.val, total_charge)
    print(f"wrote {path}: {len(check.x.val)} macroparticles, "
          f"{check.Particles.total_charge.val * 1e12:.1f} pC")


np.random.seed(1)
driver = get_matched_bunch(en_x=10e-6, en_y=10e-6, ene=2000, ene_sp=1, s_t=10,
                           xi_c=0, q_tot=500, n_part=1e4, n_p=N_P)
witness = get_matched_bunch(en_x=1e-6, en_y=1e-6, ene=200, ene_sp=0.1, s_t=3,
                            xi_c=-80e-6, q_tot=50, n_part=1e4, n_p=N_P)
write("pwfa_driver_witness", [driver, witness], -550e-12)

np.random.seed(2)
ppc = get_matched_bunch(en_x=60e-6, en_y=60e-6, ene=2000, ene_sp=1, s_t=30,
                        xi_c=0, q_tot=800, n_part=2e4, n_p=N_P / 4)  # the photocathode's plasma
write("ppc_driver", [ppc], -800e-12, zpos=1.0)  # PLA-PPC-SIM-START-01

np.random.seed(1)
lwfa = get_gaussian_bunch_from_size(1e-6, 1e-6, 3e-6, 3e-6, 100 / 0.511, 1.0, 3.0,
                                    0.0, 30, 1e4)
write("lwfa_witness", [lwfa], -30e-12, zpos=3.0)  # PLA-LWFA-SIM-START-01
write("lwfa_staging_witness", [lwfa], -30e-12, zpos=4.0)  # PLA-STG-SIM-START-01

np.random.seed(1)
N_ENTRY = N_P / 25  # decaying ramp: n0 / (1 + ramp_up/decay_length)^2
driver = get_matched_bunch(en_x=10e-6, en_y=10e-6, ene=2000, ene_sp=1, s_t=10,
                           xi_c=0, q_tot=500, n_part=1e4, n_p=N_ENTRY)
witness = get_matched_bunch(en_x=1e-6, en_y=1e-6, ene=200, ene_sp=0.1, s_t=3,
                            xi_c=-80e-6, q_tot=50, n_part=1e4, n_p=N_ENTRY)
write("pwfa_ramps_driver_witness", [driver, witness], -550e-12, zpos=5.0)  # PLA-PWFAR-SIM-START-01
