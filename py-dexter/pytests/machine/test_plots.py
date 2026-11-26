import dexter as dex
import numpy as np

from copy import copy


def test_plot_machine_analytical(lar_machine_perturbed: dex.Machine):
    machine = lar_machine_perturbed
    dex.plot_qfactor(machine, points=50, data=True, show=False)
    dex.plot_current(machine, points=50, data=True, show=False)
    dex.plot_bfield(machine, levels=30, show=False)


def test_plot_machine_numerical(nc_machine_perturbed: dex.Machine):
    machine = nc_machine_perturbed
    dex.plot_qfactor(machine, points=50, data=True, show=False)
    dex.plot_current(machine, points=50, data=True, show=False)
    dex.plot_bfield(machine, levels=30, contour_points=True, show=False)


def test_plot_efield_both_fluxes(lar_machine: dex.Machine):
    machine = copy(lar_machine)
    machine.geometry = dex.LarGeometry(1, 2.5, 0.5)

    strength = machine.quantity(75, "kiloVolt / meter").to(
        "NormPotential / NormDistance"
    )
    rmean = 0.96 * machine.geometry.rlast
    width = machine.geometry.psit_last.value * 0.02

    mean = dex.MagneticFlux.Toroidal(float(machine.geometry.eval_psit_of_r(rmean)))
    efield = dex.GaussianEfield(strength, mean, width)
    machine.efield = efield

    dex.plot_efield(machine, flux="Toroidal", points=10)

    mean = dex.MagneticFlux.Poloidal(float(machine.geometry.eval_psit_of_r(rmean)))
    efield = dex.GaussianEfield(strength, mean, width)
    machine.efield = efield

    dex.plot_efield(machine, flux="Poloidal", points=10)


def test_plot_mode_analytical():
    lcfs = dex.MagneticFlux.Toroidal(0.03)
    flute_mode = dex.StaticFluteMode(1e-5, lcfs, m=5, n=2)
    dex.plot_mode(flute_mode, points=50, show=False)

    lcfs = dex.MagneticFlux.Poloidal(0.03)
    flute_mode = dex.StaticFluteMode(1e-5, lcfs, m=5, n=2)
    dex.plot_mode(flute_mode, points=50, data=True, show=False)


def test_plot_mode_nc(nc_flute_mode: dex.NcFluteMode):
    dex.plot_mode(nc_flute_mode, points=50, show=False)
    dex.plot_mode(nc_flute_mode, points=50, data=True, show=False)


def test_plot_particle_analytical(lar_machine: dex.Machine):
    psit_last = lar_machine.psit_last.value
    flux0 = dex.MagneticFlux.Toroidal(psit_last * 0.5)
    initial = dex.InitialConditions.Boozer(0, flux0, 1, 2, 1e-6, 1e-7)
    particle = dex.Particle(initial)
    particle.close(lar_machine)
    assert particle.integration_status == "ClosedPeriods(1)"
    assert 100 < particle.steps_taken < 10_000
    dex.plot_evolution(lar_machine, particle, show=False)
    particle.plot_evolution(lar_machine, downsample=True, show=False)
    dex.plot_poloidal_drift(lar_machine, particle, array_shape=(10, 10), show=False)
    particle.plot_poloidal_drift(lar_machine, array_shape=(10, 10), show=False)


def test_plot_particle_numerical(nc_machine: dex.Machine):
    psit_last = nc_machine.psit_last.value
    flux0 = dex.MagneticFlux.Toroidal(psit_last * 0.5)
    initial = dex.InitialConditions.Boozer(0, flux0, 1, 2, 1e-6, 1e-7)
    particle = dex.Particle(initial)
    particle.close(nc_machine)
    assert particle.integration_status == "ClosedPeriods(1)"
    assert 100 < particle.steps_taken < 10_000
    dex.plot_evolution(nc_machine, particle, show=False)
    particle.plot_evolution(nc_machine, downsample=True, show=False)
    dex.plot_poloidal_drift(nc_machine, particle, array_shape=(10, 10), show=False)
    particle.plot_poloidal_drift(nc_machine, array_shape=(10, 10), show=False)


def test_plot_queue_analytical(lar_machine: dex.Machine):
    num = 4
    psit0s = dex.MagneticFluxArray.Toroidal(
        np.linspace(1e-6, lar_machine.psit_last.value, num)
    )
    initial = dex.QueueInitialConditions.Boozer(
        t0=np.zeros(num),
        flux0=psit0s,
        theta0=np.zeros(num),
        zeta0=np.zeros(num),
        rho0=np.full(num, 1e-5),
        mu0=np.full(num, 1e-6),
    )
    queue = dex.Queue(initial)
    intersect_params = dex.IntersectParams(
        intersection="ConstZeta",
        angle=0,
        turns=10,
        directionality="Both",
    )
    queue.intersect(lar_machine, intersect_params)

    queue.plot_pzeta_poincare(lar_machine, intersect_params, initial=True)
    queue.plot_rz_poincare(lar_machine, intersect_params, initial=True)
    dex.plot_poloidal_drift(lar_machine, queue, array_shape=(10, 10), show=False)
    dex.plot_poloidal_drift(
        lar_machine, queue, array_shape=(10, 10), colors="Orbit", show=False
    )

    queue.close(lar_machine)
    queue.plot_qkinetic_energy(lar_machine)
    queue.plot_qkinetic_pzeta(lar_machine)


def test_plot_queue_numerical(nc_machine: dex.Machine):
    num = 4
    psit0s = dex.MagneticFluxArray.Toroidal(
        np.linspace(1e-6, nc_machine.psit_last.value, num)
    )
    initial = dex.QueueInitialConditions.Boozer(
        t0=np.zeros(num),
        flux0=psit0s,
        theta0=np.zeros(num),
        zeta0=np.zeros(num),
        rho0=np.full(num, 1e-5),
        mu0=np.full(num, 1e-6),
    )
    queue = dex.Queue(initial)
    intersect_params = dex.IntersectParams(
        intersection="ConstZeta",
        angle=0,
        turns=10,
        directionality="Both",
    )
    queue.intersect(nc_machine, intersect_params)

    queue.plot_pzeta_poincare(nc_machine, intersect_params, initial=True)
    queue.plot_rz_poincare(nc_machine, intersect_params, initial=True)
    dex.plot_poloidal_drift(nc_machine, queue, array_shape=(10, 10), show=False)
    dex.plot_poloidal_drift(
        nc_machine, queue, array_shape=(10, 10), colors="Orbit", show=False
    )

    queue.close(nc_machine)
    queue.plot_qkinetic_energy(nc_machine)
    queue.plot_qkinetic_pzeta(nc_machine)
