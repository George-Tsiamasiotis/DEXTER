import numpy as np
import dexter as dex

geometry = dex.LarGeometry(1, 1.75, 0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=6.5, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
    perturbation=dex.Perturbation(
        [
            dex.StaticFluteMode(2e-4, LCFS, m=4, n=3, phase=np.pi),
            dex.StaticFluteMode(4e-4, LCFS, m=3, n=1, phase=np.pi),
        ]
    ),
)

num = 42
rs = np.linspace(0.01, geometry.rlast * 0.99, num)
num = len(rs)
psits = (rs / geometry.raxis) ** 2 / 2

initial_conditions = dex.QueueInitialConditions.Boozer(
    t0=np.zeros(num),
    flux0=dex.MagneticFluxArray.Toroidal(psits),
    theta0=np.zeros(num),
    zeta0=np.zeros(num),
    rho0=np.full(num, 1e-8),
    mu0=np.zeros(num),
)
queue = dex.Queue(initial_conditions)

intersect_params = dex.IntersectParams(intersection="ConstZeta", angle=0, turns=2000)
solver_params = dex.SolverParams(
    method=dex.SteppingMethod.ErrorAdaptiveStep(1e-19, 1e-22),
    max_steps=10_000_000,
)
queue.intersect(
    machine,
    intersect_params,
    solver_params,
)
print(f"Min energy variance: {np.nanmin(queue.energy_rsd_array)}")
print(f"Max energy variance: {np.nanmax(queue.energy_rsd_array)}")

dex.plot_rz_poincare(machine, queue, intersect_params)
