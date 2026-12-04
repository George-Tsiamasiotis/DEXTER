import numpy as np
import dexter as dex

geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
LCFS = geometry.psit_last
machine = dex.Machine(
    geometry=geometry,
    qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
    current=dex.LarCurrent(),
    bfield=dex.LarBfield(),
)

psit = np.linspace(0, 1, 50) * LCFS.value
flux_array = dex.MagneticFluxArray.Toroidal(psit)

# ================= Static Flute Mode

mode = dex.StaticFluteMode(1e-3, LCFS, m=3, n=2, phase=np.pi)
dex.plot_mode(mode)

# ================= Array - from φ values

phi_array = 3e-6 * np.sqrt(psit)

mode = dex.ArrayFluteMode.FromPhiValues(
    flux_array=flux_array,
    phi_array=phi_array,
    interp_type="Cubic",
    m=4,
    n=2,
    omega=1e-3,
    analytical_threshold_index=3,
    machine=machine,
)
dex.plot_mode(mode, data=True)

# ================= Array - from α values

alpha_array = 1e-3 * np.sin(100 * psit)
phase_array = np.cos(200 * psit)

# problematic for q(ψ) = m/n
mode = dex.ArrayFluteMode.FromAlphaValues(
    flux_array=flux_array,
    alpha_array=alpha_array,
    phase=phase_array,
    interp_type="Cubic",
    m=7,
    n=3,
    omega=2e-3,
    analytical_threshold_index=3,
    machine=machine,
)
dex.plot_mode(mode)

# ================= Array - custom α and φ values

alpha_array = 2e-3 * np.sin(100 * psit)
phi_array = -1e-7 * np.sqrt(psit / LCFS.value)

# problematic for q(ψ) = m/n
mode = dex.ArrayFluteMode.FromCustomValues(
    flux_array=flux_array,
    alpha=alpha_array,
    phi=phi_array,
    phase=np.pi / 3,
    interp_type="Cubic",
    m=7,
    n=3,
    omega=2e-3,
    analytical_threshold_index=3,
    machine=machine,
)
dex.plot_mode(mode, data=True)
