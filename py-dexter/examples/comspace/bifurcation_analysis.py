import numpy as np
import dexter as dex

geometry = dex.LarGeometry(baxis=1, raxis=1.75, rlast=0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

mu = 8e-5

plane = dex.EnergyPzetaPlane(machine, mu)

xlim = (-1.9, 0.6)
pzeta = np.linspace(*xlim, 1000) * machine.psip_last.value
plane.bifurcation_analysis(pzeta)
plane.print_durations()
plane.show(xlim=xlim, ylim=(0.6, 1.8), curves=True)
