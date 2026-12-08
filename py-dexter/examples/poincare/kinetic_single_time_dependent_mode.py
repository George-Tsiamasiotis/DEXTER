import numpy as np
import dexter as dex
import matplotlib.pyplot as plt
from dexter.utils import pi_mod
from dexter.colors import particle_color

geometry = dex.LarGeometry(1, 1.75, 0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=4.3, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

psit_values = np.linspace(0, 1, 50) * LCFS.value
psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
phi_array = 2.5e-7 * psit_values / machine.psit_last.value

mode = dex.ArrayFluteMode.FromPhiValues(
    flux_array=psit_array,
    phi_array=phi_array,
    interp_type="Cubic",
    m=4,
    n=2,
    omega=1e-3,
    analytical_threshold_index=3,
    machine=machine,
)
machine.perturbation = dex.Perturbation(mode)

# ==============================

num = 20
mu = 7e-6
eprime = 2.9 * mu

# Take initial conditions as a linspace in ψp to approximate a linspace in Pζ
psip_values = np.linspace(0.58, 0.98, num) * machine.psip_last.value
psit_values = machine.qfactor.eval_other(psip=psip_values)
psit0s = dex.MagneticFluxArray.Toroidal(psit_values)
theta0s = np.zeros(num)

rho0s = dex.GCHamiltonian.eval_rho_array_line(
    machine, theta0s, psit0s, eprime=eprime, mu=mu
)[1]

initial_conditions = dex.QueueInitialConditions.Boozer(
    t0=np.zeros(num),
    flux0=psit0s,
    theta0=theta0s,
    zeta0=np.zeros(num),
    rho0=rho0s,
    mu0=np.full(num, mu),
)
queue = dex.Queue(initial_conditions)
queue.finalize_initial_conditions(machine)


plane = dex.EnergyPzetaPlane(machine, mu)
energy = np.linspace(-1.3, 0.2, 2000) * machine.psip_last.value
plane.bifurcation_analysis(energy)
plane.add_particles(queue)
fig, ax = plane.show(xlim=(-1.3, 0.2), ylim=(0.6, 2.4), colors="ThetaDot", show=False)
ax.legend().remove()
plt.show()

# =============================

intersect_params = dex.IntersectParams(
    intersection="ConstEta",
    angle=2,
    turns=1000,
    directionality="Initial",
)
solver_params = dex.SolverParams(
    method=dex.SteppingMethod.EprimeAdaptiveStep(5e-8, 1e-10),
    max_steps=10_000_000,
)
queue.intersect(
    machine,
    intersect_params,
    solver_params,
)

fig = plt.figure(layout="constrained", figsize=(5, 3))
ax = fig.add_subplot()

for i, p in enumerate(queue.particles()):
    if p.steps_stored == 0:
        continue
    theta = pi_mod(p.theta_array)
    energy = machine.quantity(p.energy_array, "NormEnergy").to("kev").m
    ax.plot(
        theta,
        energy,
        c=particle_color(i),
        linewidth=0,
        marker=".",
        markersize=1.5,
        markeredgewidth=0,
    )

ax.margins(x=0, y=0.01)
ax.set_xlabel(r"$\theta$")
ax.set_ylabel(r"$E\ [keV]$")
ax.set_xticks(
    np.linspace(-np.pi, np.pi, 5),
    [r"$-\pi$", r"$-\pi/2$", r"$0$", r"$\pi/2$", r"$\pi$"],
)

plt.show()
