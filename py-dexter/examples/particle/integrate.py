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
            dex.StaticFluteMode(5e-4, LCFS, m=3, n=2),
            dex.StaticFluteMode(5e-4, LCFS, m=5, n=2),
        ]
    ),
)

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.47 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.24 * machine.psip_last,
    mu0=8e-5,
)

particle = dex.Particle(initial)

tf = machine.quantity(90, "microsecond").to("NormTime").m
particle.integrate(machine, teval=(0, tf))
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
