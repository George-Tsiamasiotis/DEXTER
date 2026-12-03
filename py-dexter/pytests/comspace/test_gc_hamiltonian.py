from math import isclose, isfinite

import pytest
import dexter as dex
import numpy as np


def test_gc_hamiltonian_eval(lar_machine: dex.Machine):
    h = dex.GCHamiltonian

    h1 = h.eval(lar_machine, np.pi, dex.MagneticFlux.Toroidal(0.01), -0.01, 1e-4)
    h2 = h.eval(lar_machine, np.pi, dex.MagneticFlux.Poloidal(0.01), -0.01, 1e-4)
    assert isfinite(h1)
    assert isfinite(h2)
    assert not isclose(h1, h2)


def test_gc_hamiltonian_eval_array(nc_machine: dex.Machine):
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 10)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 10))

    psip_array = dex.MagneticFluxArray.Poloidal(
        [nc_machine.qfactor.eval_other(psit.value) for psit in psit_array]
    )

    h_psit = h.eval_array(nc_machine, theta_array, psit_array, -0.01, 1e-4)
    h_psip = h.eval_array(nc_machine, theta_array, psip_array, -0.01, 1e-4)
    assert np.all(np.isfinite(h_psit))
    assert np.all(np.isfinite(h_psip))
    assert np.all(np.isclose(h_psit, h_psip))


def test_gc_hamiltonian_eval_grid(nc_machine: dex.Machine):
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 4)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 5))

    psip_array = dex.MagneticFluxArray.Poloidal(
        [nc_machine.qfactor.eval_other(psit.value) for psit in psit_array]
    )

    h_psit = h.eval_grid(nc_machine, theta_array, psit_array, -0.01, 1e-4)
    h_psip = h.eval_grid(nc_machine, theta_array, psip_array, -0.01, 1e-4)
    assert np.all(np.isfinite(h_psit))
    assert np.all(np.isfinite(h_psip))
    assert np.all(np.isclose(h_psit, h_psip))


def test_gc_hamiltonian_eval_theta_rho_array(nc_machine: dex.Machine):
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 10)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 10))

    psip_array = dex.MagneticFluxArray.Poloidal(
        [nc_machine.qfactor.eval_other(psit.value) for psit in psit_array]
    )

    rho_psit = h.eval_rho_array(
        nc_machine, theta_array, psit_array, energy=1e-5, mu=1e-6
    )
    rho_psip = h.eval_rho_array(
        nc_machine, theta_array, psip_array, energy=1e-5, mu=1e-6
    )
    assert np.all(np.isfinite(rho_psit))
    assert np.all(np.isfinite(rho_psip))
    assert np.all(np.isclose(rho_psit, rho_psip))


def test_gc_hamiltonian_eval_theta_rho_array_perturbed(
    nc_machine_perturbed: dex.Machine,
):
    machine = nc_machine_perturbed
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 10)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 10))
    zeta_array = np.linspace(0, np.pi, 10)
    t_array = np.linspace(0, 1000, 10)

    psip_array = dex.MagneticFluxArray.Poloidal(
        [machine.qfactor.eval_other(psit.value) for psit in psit_array]
    )

    rho_psit = h.eval_rho_array_perturbed(
        machine,
        theta_array,
        psit_array,
        energy=1e-5,
        mu=1e-6,
        zeta=zeta_array,
        t=t_array,
    )
    rho_psip = h.eval_rho_array_perturbed(
        machine,
        theta_array,
        psip_array,
        energy=1e-5,
        mu=1e-6,
        zeta=zeta_array,
        t=t_array,
    )
    assert np.all(np.isfinite(rho_psit))
    assert np.all(np.isfinite(rho_psip))
    assert np.all(np.isclose(rho_psit, rho_psip))

    h.eval_rho_array_perturbed(
        machine,
        theta_array,
        psip_array,
        energy=1e-5,
        mu=1e-6,
        zeta=1,
        t=2,
    )


def test_gc_hamiltonian_eval_theta_rho_array_line(
    machine_with_singe_array_flute_mode: dex.Machine,
):
    machine = machine_with_singe_array_flute_mode
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 10)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 10))
    zeta_array = np.linspace(0, np.pi, 10)
    t_array = np.linspace(0, 1000, 10)

    def try_call():
        h.eval_rho_array_line(
            machine,
            theta_array,
            psit_array,
            eprime=1e-6,
            mu=1e-5,
            zeta=zeta_array,
            t=t_array,
        )

    lcfs = machine.psit_last
    machine.perturbation = dex.Perturbation(
        [
            dex.StaticFluteMode(7e-5, lcfs, m=1, n=4),
            dex.StaticFluteMode(7e-5, lcfs, m=5, n=4),
        ]
    )
    with pytest.raises(Exception):
        try_call()

    machine.perturbation = dex.Perturbation()
    with pytest.raises(Exception):
        try_call()


def test_gc_hamiltonian_eval_theta_dot_array(nc_machine: dex.Machine):
    h = dex.GCHamiltonian()

    theta_array = np.linspace(0, np.pi, 10)
    psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, 0.01, 10))

    psip_array = dex.MagneticFluxArray.Poloidal(
        [nc_machine.qfactor.eval_other(psit.value) for psit in psit_array]
    )

    h_psit = h.eval_theta_dot_array(nc_machine, theta_array, psit_array, -0.01, 1e-4)
    h_psip = h.eval_theta_dot_array(nc_machine, theta_array, psip_array, -0.01, 1e-4)
    assert np.all(np.isfinite(h_psit))
    assert np.all(np.isfinite(h_psip))
    assert np.all(np.isclose(h_psit, h_psip))
