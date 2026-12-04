import dexter as dex

geometry = dex.LarGeometry(baxis=2, raxis=1.75, rlast=0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
    perturbation=dex.Perturbation(
        [
            dex.StaticFluteMode(2e-4, LCFS, m=4, n=3),
        ]
    ),
)

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.58 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.3 * machine.psip_last.value,
    mu0=4e-5,
)

particle = dex.Particle(initial)

intersect_params = dex.IntersectParams(
    intersection="ConstZeta",
    angle=3.1415 / 3,
    turns=1000,
)
solver_params = dex.SolverParams(
    method=dex.SteppingMethod.EnergyAdaptiveStep(1e-6, 1e-8),
    max_steps=10_000_000,
)
particle.intersect(machine, intersect_params, solver_params)
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
