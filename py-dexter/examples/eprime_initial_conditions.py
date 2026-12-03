import numpy as np
import dexter as dex
import matplotlib.pyplot as plt

# pyright: basic

geometry = dex.LarGeometry(1, 1.75, 0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=4.0, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)


strength = machine.quantity(35, "kiloVolt / meter").to("NormPotential / NormDistance").m
rmean = 0.3 * geometry.rlast
mean = dex.MagneticFlux.Toroidal(float(geometry.eval_psit_of_r(rmean)))
waist = LCFS.value * 0.2
efield = dex.GaussianEfield(strength, mean, waist)
machine.efield = efield


mu = 7e-6

num = 100
psit0_values = np.linspace(1e-6, LCFS.value * 0.999, num)

m = 4
n = 3
omega = 6e-4
slope = omega / n
eprime = 2.1 * mu

psit_values = np.linspace(0, 1, 50) * LCFS.value
psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
phi_array = 8e-7 * np.sqrt(psit_values)

mode = dex.ArrayFluteMode.FromPhiValues(
    flux_array=psit_array,
    phi_array=phi_array,
    interp_type="Cubic",
    m=m,
    n=n,
    omega=omega,
    analytical_threshold_index=2,
    machine=machine,
)
machine.perturbation = dex.Perturbation(mode)
dex.plot_mode(mode, data=True)

# =========================

psit0s = dex.MagneticFluxArray.Toroidal(psit0_values)
theta0s = np.linspace(0, np.pi / 2, num)
zeta0s = np.linspace(0, 2 * np.pi, num)

rho0s = dex.GCHamiltonian.eval_rho_array_line(
    machine,
    theta0s,
    psit0s,
    eprime=eprime,
    mu=mu,
    zeta=zeta0s,
)
rho0s1, rho0s2 = rho0s

common_initials = {
    "flux0": psit0s,
    "theta0": theta0s,
    "zeta0": zeta0s,
    "t0": np.zeros(num),
    "mu0": np.full(num, mu),
}

initials1 = dex.QueueInitialConditions.Boozer(rho0=rho0s1, **common_initials)
initials2 = dex.QueueInitialConditions.Boozer(rho0=rho0s2, **common_initials)

queue1 = dex.Queue(initials1)
queue2 = dex.Queue(initials2)

queue1.finalize_initial_conditions(machine)
queue2.finalize_initial_conditions(machine)

# =========================

plane = dex.EnergyPzetaPlane(machine, mu)
pzeta_array = np.linspace(-1.3, 0.3, 2000) * machine.psip_last.value
plane.bifurcation_analysis(pzeta_array)


def plot_particles(queue: dex.Queue):
    plane.clear_particles()
    plane.add_particles(queue)
    fig, ax = plane.show(
        xlim=(-1.3, 0.31), ylim=(0.5, 2.6), curves=False, colors="ThetaDot", show=False
    )
    norm_slope = slope * machine.psip_last.value / mu
    norm_intercept = (0, eprime / mu)
    ax.axline(
        slope=norm_slope,
        xy1=norm_intercept,
        lw=0.8,
        c="k",
        alpha=0.5,
        label=r"$E(P_\zeta) = \omega P_\zeta/n + E'$",
    )
    ax.scatter(
        [0], [eprime / mu], marker="+", s=80, c="r", label=r"$(0, E')$", zorder=10
    )
    ax.legend(loc="lower right", fontsize=8).set_zorder(1e10)
    plt.show()


plot_particles(queue1)
plot_particles(queue2)
