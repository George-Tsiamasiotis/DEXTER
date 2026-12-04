"""This case is also a test on the Rust side."""

import dexter as dex
import numpy as np
import matplotlib.pyplot as plt

LCFS = dex.MagneticFlux.Toroidal(0.05)
raxis = 1.75
rlast = raxis * np.sqrt(2 * LCFS.value)
geometry = dex.LarGeometry(baxis=3, raxis=raxis, rlast=rlast)
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

# =================================

psit_values = np.linspace(0, 1, 50) * LCFS.value
psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
phi_array = 3e-5 * np.sqrt(psit_values)

mode = dex.ArrayFluteMode.FromPhiValues(
    flux_array=psit_array,
    phi_array=phi_array,
    interp_type="Cubic",
    m=2,
    n=1,
    omega=1e-3,
    analytical_threshold_index=3,
    machine=machine,
)
machine.perturbation = dex.Perturbation(mode)
dex.plot_mode(mode, data=True)

# =================================

initial = dex.InitialConditions.Mixed(
    t0=0,
    flux0=0.21 * machine.psit_last,
    theta0=0,
    zeta0=0,
    pzeta0=-0.2 * machine.psip_last.value,
    mu0=3e-5,
)
particle = dex.Particle(initial)

solver_params = dex.SolverParams(
    method=dex.SteppingMethod.EprimeAdaptiveStep(),
)
particle.integrate(machine, (0, 1e20), solver_params=solver_params)
print(particle)

dex.plot_evolution(machine, particle, show=False)
dex.plot_poloidal_drift(machine, particle, show=False)

# =================================

t = particle.t_array
pzeta = particle.pzeta_array
energy = particle.energy_array

fig = plt.figure(figsize=(4, 3))
ax = fig.add_subplot()

eprime = mode.n * energy - mode.omega * pzeta
eprime_rsd = eprime.std() / eprime.mean()
print(f"{eprime_rsd=}")

label = r"$E' = n E - \omega P_\zeta \approx const$"
ax.plot(t, eprime, color="b", label=label)

ax.grid()
ax.legend()
ax.margins(0.01)

plt.show()
