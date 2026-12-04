import numpy as np
import dexter as dex

geometry = dex.LarGeometry(1, 1.65, 0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.5, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

strength = machine.quantity(750, "kiloVolt/meter").to("NormPotential/NormDistance").m
rmean = 0.7 * geometry.rlast
mean = dex.MagneticFlux.Toroidal(float(geometry.eval_psit_of_r(rmean)))
waist = LCFS.value * 0.1
efield = dex.GaussianEfield(strength, mean, waist)
machine.efield = efield

# ==========================

mu = 2e-4

xlim = (-1.6, 0.5)
plane = dex.EnergyPzetaPlane(machine, mu)
pzeta = np.linspace(*xlim, 1000) * machine.psip_last.value
plane.bifurcation_analysis(pzeta)
plane.print_durations()
fig, ax = plane.show(xlim=xlim, ylim=(0.8, 1.9), curves=True)
