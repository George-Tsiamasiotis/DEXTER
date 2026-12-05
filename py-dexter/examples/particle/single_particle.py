import dexter as dex

geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.6 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.4 * machine.psip_last.value,
    mu0=8e-5,
)

particle = dex.Particle(initial)
particle.classify(machine)
particle.close(machine, 4)
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
assert particle.orbit_type == "TrappedConfined"
assert particle.integration_status == "ClosedPeriods(4)"

# =================================

machine.perturbation = dex.Perturbation(
    [
        dex.StaticFluteMode(1e-4, LCFS, m=1, n=3),
        dex.StaticFluteMode(1e-4, LCFS, m=3, n=2),
        dex.StaticFluteMode(1e-4, LCFS, m=5, n=2),
        dex.StaticFluteMode(1e-4, LCFS, m=7, n=3),
    ]
)

# =================================

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.15 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.5 * machine.psip_last.value,
    mu0=8e-5,
)

particle = dex.Particle(initial)
particle.integrate(machine, (0, 2e4))
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
assert particle.integration_status == "Integrated"


# =================================

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.5 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=0.1 * machine.psip_last.value,
    mu0=4e-5,
)

machine.perturbation = dex.Perturbation(
    [
        dex.StaticFluteMode(6e-5, LCFS, m=4, n=3),
    ]
)

particle = dex.Particle(initial)
intersect_params = dex.IntersectParams(intersection="ConstZeta", angle=0, turns=1000)
solver_params = dex.SolverParams(
    method=dex.SteppingMethod.EnergyAdaptiveStep(1e-7, 1e-8),
    max_steps=10_000_000,
)
particle.intersect(machine, intersect_params, solver_params)
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
assert particle.integration_status == "Intersected"
