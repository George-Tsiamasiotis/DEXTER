from typing import TypeAlias
import warnings
import matplotlib
import matplotlib.pyplot as plt

try:
    matplotlib.use("gtk3agg")
except:
    pass

plt.rcParams["figure.dpi"] = 180
plt.rcParams["savefig.dpi"] = 300
plt.rcParams["figure.autolayout"] = False
plt.rcParams["figure.constrained_layout.use"] = True

from dexter.types import (
    Array,
    Array1,
    Array2,
    ArrayLike,
    ArrayShape,
    MachineType,
    NetCDFVersion,
    MagneticFluxKind,
    FluxCoordinateState,
    Interpolation1dType,
    Interpolation2dType,
    PhaseMethod,
    CoordinateSet,
    ParticleSpecies,
    IntegrationStatus,
    EnergyPzetaPosition,
    OrbitType,
    CriticalPointKind,
    BoundaryExtremumKind,
)

from dexter.machine.flux import MagneticFlux, MagneticFluxArray
from dexter.machine.geometries import GeometryObject, LarGeometry, NcGeometry
from dexter.machine.qfactors import (
    QfactorObject,
    UnityQfactor,
    ArrayQfactor,
    ParabolicQfactor,
    NcQfactor,
)
from dexter.machine.bfields import BfieldObject, LarBfield, NcBfield
from dexter.machine.efields import EfieldObject, NoEfield, GaussianEfield
from dexter.machine.modes import (
    ModeObject,
    StaticFluteMode,
    ArrayFluteMode,
    NcFluteMode,
)
from dexter.machine.perturbation import Perturbation
from dexter.machine.machine import Machine

from dexter.machine.plot import (
    plot_current,
    plot_qfactor,
    plot_bfield,
    plot_efield,
    plot_mode,
)

from dexter.simulate.plot import (
    plot_evolution,
    plot_poloidal_drift,
    plot_qkinetic_pzeta,
    plot_qkinetic_energy,
    plot_pzeta_poincare,
    plot_rz_poincare,
)

from dexter.simulate.initial import (
    InitialConditions,
    QueueInitialConditions,
)
from dexter.simulate.params import SteppingMethod, SolverParams, IntersectParams
from dexter.simulate.particle import Particle
from dexter.simulate.queue import Queue

from dexter.comspace.energy_pzeta_plane import EnergyPzetaPlane
from dexter.comspace.gc_hamiltonian import (
    GCHamiltonian,
    CriticalPoint,
    BoundaryExtremum,
)
from dexter.comspace.curve import StationaryCurve, StationaryCurveSegment

import os

if "DEXTER_USE_LATEX" in os.environ:
    from dexter.utils import _try_use_latex

    _try_use_latex()

CURRENT_DEPRECATION_MSG = (
    "'Current' objects are deprecated and will be removed in the future. "
    "All functionality is transferred to the 'Bfield' objects."
)


@warnings.deprecated(CURRENT_DEPRECATION_MSG)
class LarCurrent:
    pass


@warnings.deprecated(CURRENT_DEPRECATION_MSG)
class NcCurrent:
    pass


CurrentObject: TypeAlias = LarCurrent | NcCurrent  # pyright: ignore[reportDeprecated]


__all__ = [
    # Type Aliases
    "Array",
    "Array1",
    "Array2",
    "ArrayLike",
    "ArrayShape",
    "MachineType",
    "NetCDFVersion",
    "MagneticFluxKind",
    "FluxCoordinateState",
    "Interpolation1dType",
    "Interpolation2dType",
    "PhaseMethod",
    "CoordinateSet",
    "ParticleSpecies",
    "IntegrationStatus",
    "EnergyPzetaPosition",
    "OrbitType",
    "CriticalPointKind",
    "BoundaryExtremumKind",
    # Machine
    "GeometryObject",
    "QfactorObject",
    "CurrentObject",
    "BfieldObject",
    "EfieldObject",
    "ModeObject",
    "MagneticFlux",
    "LarGeometry",
    "NcGeometry",
    "UnityQfactor",
    "ArrayQfactor",
    "ParabolicQfactor",
    "NcQfactor",
    "LarCurrent",
    "NcCurrent",
    "LarBfield",
    "NcBfield",
    "NoEfield",
    "GaussianEfield",
    "StaticFluteMode",
    "ArrayFluteMode",
    "NcFluteMode",
    "Perturbation",
    "Machine",
    # Machine (plot)
    "plot_current",
    "plot_qfactor",
    "plot_bfield",
    "plot_efield",
    "plot_mode",
    # Simulate
    "InitialConditions",
    "MagneticFluxArray",
    "QueueInitialConditions",
    "SteppingMethod",
    "SolverParams",
    "IntersectParams",
    "Particle",
    "Queue",
    # Simulate (plot)
    "plot_evolution",
    "plot_poloidal_drift",
    "plot_qkinetic_pzeta",
    "plot_qkinetic_energy",
    "plot_pzeta_poincare",
    "plot_rz_poincare",
    # Comspace
    "GCHamiltonian",
    "StationaryCurve",
    "StationaryCurveSegment",
    "CriticalPoint",
    "BoundaryExtremum",
    "EnergyPzetaPlane",
]
