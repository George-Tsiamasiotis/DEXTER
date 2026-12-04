import dexter as dex

geometry = dex.LarGeometry(baxis=2, raxis=1.75, rlast=0.4)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=2.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
    perturbation=dex.Perturbation(),  # we need the unperturbed system
)

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.8 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.55 * machine.psip_last,
    mu0=4e-5,
)

particle = dex.Particle(initial)

particle.close(machine, periods=4)
print(particle)

dex.plot_evolution(machine, particle)
dex.plot_poloidal_drift(machine, particle)
