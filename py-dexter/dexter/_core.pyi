"""This file mirrors all the definitions made in the `py-dexter` Rust API.

Each class representing a dexter-machine trait also provides all possible getters of all
implementors. The higher level wrappers are responsible for re-exporting the correct ones. An
`InvalidVariant` Exception is raised when python accesses a field that the wrapped type does not
have. It should not be visible to the user unless they access `._r` explicitly.
"""

from typing import Literal, override

from dexter.types import (
    Array1,
    Array2,
    ArrayShape,
    BoundaryExtremumKind,
    CriticalPointKind,
    Directionality,
    EnergyPzetaPosition,
    InitialConditionsStatus,
    MagneticFluxKind,
    FluxCoordinateState,
    IntegrationStatus,
    Interpolation1dType,
    Interpolation2dType,
    OrbitType,
    PerturbationKind,
    PhaseMethod,
    MachineType,
    CoordinateSet,
    Intersection,
    Routine,
)

# ================================================================================================

def _py_get_max_threads() -> int: ...
def _py_set_num_threads(num: int) -> None: ...

# ================================================================================================

class _PyMagneticFlux:

    value: float
    kind: MagneticFluxKind

    @classmethod
    def toroidal(cls, value: float) -> _PyMagneticFlux: ...
    @classmethod
    def poloidal(cls, value: float) -> _PyMagneticFlux: ...
    def __add__(self, scalar: float) -> _PyMagneticFlux: ...
    def __sub__(self, scalar: float) -> _PyMagneticFlux: ...
    def __neg__(self) -> _PyMagneticFlux: ...
    def __mul__(self, scalar: float) -> _PyMagneticFlux: ...
    def __truediv__(self, scalar: float) -> _PyMagneticFlux: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyMagneticFluxArray:

    values: Array1
    kind: MagneticFluxKind

    @classmethod
    def toroidal(cls, values: Array1) -> _PyMagneticFluxArray: ...
    @classmethod
    def poloidal(cls, values: Array1) -> _PyMagneticFluxArray: ...
    def __len__(self) -> int: ...
    def __getitem__(self, index: int) -> _PyMagneticFlux | None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

# ================================================================================================

class _PyGeometry:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    baxis: float
    raxis: float
    zaxis: float
    rgeo: float
    rlast: float
    path: str
    netcdf_version: str
    interp1d_type: Interpolation1dType
    interp2d_type: Interpolation2dType
    rlab_last: Array1
    zlab_last: Array1
    shape: ArrayShape
    psit_last: _PyMagneticFlux | None
    psip_last: _PyMagneticFlux | None

    @classmethod
    def build_lar(cls, baxis: float, raxis: float, rlast: float) -> _PyGeometry: ...
    @classmethod
    def build_nc(
        cls,
        path: str,
        interp1d_type: Interpolation1dType,
        interp2d_type: Interpolation2dType,
    ) -> _PyGeometry: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    def eval_r(self, psit: float, psip: float) -> float: ...
    def eval_psit_of_r(self, r: float) -> float: ...
    def eval_psip_of_r(self, r: float) -> float: ...
    def eval_rlab(self, theta: float, psit: float, psip: float) -> float: ...
    def eval_zlab(self, theta: float, psit: float, psip: float) -> float: ...
    def eval_jacobian(self, theta: float, psit: float, psip: float) -> float: ...
    def get_array(
        self,
        name: Literal["theta_array", "r_array", "psit_array", "psip_array"],
    ) -> Array1 | None: ...
    def get_array2d(
        self,
        name: Literal["rlab_array", "zlab_array", "jacobian_array"],
    ) -> Array2 | None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyQfactor:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    psit_last: _PyMagneticFlux
    psip_last: _PyMagneticFlux
    qlast: float
    qaxis: float
    path: str
    netcdf_version: str
    interp_type: Interpolation1dType
    defining_flux: MagneticFluxKind

    @classmethod
    def build_unity(cls, lcfs: _PyMagneticFlux) -> _PyQfactor: ...
    @classmethod
    def build_parabolic(
        cls,
        qaxis: float,
        qlast: float,
        lcfs: _PyMagneticFlux,
    ) -> _PyQfactor: ...
    @classmethod
    def build_array(
        cls,
        flux_array: _PyMagneticFluxArray,
        q_array: Array1,
        interp_type: Interpolation1dType,
    ) -> _PyQfactor: ...
    @classmethod
    def build_nc(cls, path: str, interp_type: Interpolation1dType) -> _PyQfactor: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    def eval_q(self, psit: float, psip: float) -> float: ...
    def eval_q_deriv(self, psit: float, psip: float) -> float: ...
    def eval_other(self, psit: float, psip: float) -> float: ...
    def eval_psit_of_q(self, q: float) -> float: ...
    def eval_psip_of_q(self, q: float) -> float: ...
    def eval_deriv_of_other(self, psit: float, psip: float) -> float: ...
    def eval_deriv_wrt_other(self, psit: float, psip: float) -> float: ...
    def eval_iota(self, psit: float, psip: float) -> float: ...
    def eval_iota_deriv(self, psit: float, psip: float) -> float: ...
    def get_array(
        self,
        name: Literal["q_array", "psit_array", "psip_array"],
    ) -> Array1: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyCurrent:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    path: str
    netcdf_version: str
    interp_type: Interpolation1dType

    @classmethod
    def build_lar(cls) -> _PyCurrent: ...
    @classmethod
    def build_nc(cls, path: str, interp_type: Interpolation1dType) -> _PyCurrent: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    def eval_g(self, psit: float, psip: float) -> float: ...
    def eval_i(self, psit: float, psip: float) -> float: ...
    def eval_g_deriv(self, psit: float, psip: float) -> float: ...
    def eval_i_deriv(self, psit: float, psip: float) -> float: ...
    def eval_g_deriv2(self, psit: float, psip: float) -> float: ...
    def eval_i_deriv2(self, psit: float, psip: float) -> float: ...
    def get_array(
        self,
        name: Literal["g_array", "i_array", "psit_array", "psip_array"],
    ) -> Array1 | None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyBfield:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    path: str
    netcdf_version: str
    interp_type: Interpolation2dType
    baxis: float
    padding: int
    padding_theta: float
    shape: ArrayShape
    shape_padded: ArrayShape

    @classmethod
    def build_lar(cls) -> _PyBfield: ...
    @classmethod
    def build_nc(
        cls,
        path: str,
        interp_type: Interpolation2dType,
        padding: int,
    ) -> _PyBfield: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    def eval_b(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_deriv_flux(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_deriv_theta(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_deriv_flux2(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_deriv_theta2(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_deriv_mixed(
        self,
        theta: float,
        psit: float,
        psip: float,
    ) -> float: ...
    def get_array(
        self,
        name: Literal["theta_array", "theta_array_padded", "psit_array", "psip_array"],
    ) -> Array1 | None: ...
    def get_array2d(self, name: Literal["b_array", "b_array_padded"]) -> Array2: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyEfield:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    strength: float
    mean: _PyMagneticFlux
    width: float

    @classmethod
    def build_no_efield(cls) -> _PyEfield: ...
    @classmethod
    def build_gaussian_efield(
        cls,
        strength: float,
        mean: _PyMagneticFlux,
        width: float,
    ) -> _PyEfield: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    def eval_e(
        self,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_phi(
        self,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_phi_deriv(
        self,
        psit: float,
        psip: float,
    ) -> float: ...
    def eval_phi_deriv2(
        self,
        psit: float,
        psip: float,
    ) -> float: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyMode:  # Trait and all possible getters
    machine_type: MachineType
    psit_state: FluxCoordinateState
    psip_state: FluxCoordinateState
    m: int
    n: int
    omega: float
    lcfs: _PyMagneticFlux
    epsilon: float
    phase: float
    path: str
    netcdf_version: str
    interp_type: Interpolation1dType
    phase_method: PhaseMethod
    analytical_threshold_index: int
    phase_average: float | None
    flux_kind: MagneticFluxKind
    constant_alpha: float | None
    constant_phi: float | None
    constant_phase: float | None

    @classmethod
    def build_flute(
        cls,
        epsilon: float,
        lcfs: _PyMagneticFlux,
        m: int,
        n: int,
        phase: float,
    ) -> _PyMode: ...
    @classmethod
    def build_array_from_phi_values(
        cls,
        flux_array: _PyMagneticFluxArray,
        phi_array: Array1,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        ati: int,
        phase: None | float | Array1,
        qfactor: _PyQfactor,
        current: _PyCurrent,
    ) -> _PyMode: ...
    @classmethod
    def build_array_from_alpha_values(
        cls,
        flux_array: _PyMagneticFluxArray,
        alpha_array: Array1,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        ati: int,
        phase: None | float | Array1,
        qfactor: _PyQfactor,
        current: _PyCurrent,
    ) -> _PyMode: ...
    @classmethod
    def build_array_from_custom_values(
        cls,
        flux_array: _PyMagneticFluxArray,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        ati: int,
        alpha: None | float | Array1,
        phi: None | float | Array1,
        phase: None | float | Array1,
        qfactor: _PyQfactor,
        current: _PyCurrent,
    ) -> _PyMode: ...
    @classmethod
    def build_nc(
        cls,
        path: str,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        phase_method: PhaseMethod,
        analytical_threshold_index: int,
    ) -> _PyMode: ...
    def is_good_flux(self, kind: MagneticFluxKind) -> bool: ...
    # fmt: off
    def eval_amplitude      (self, psit: float, psip: float) -> float: ...
    def eval_phi_amplitude  (self, psit: float, psip: float) -> float: ...
    def eval_phase          (self, psit: float, psip: float) -> float: ...
    def eval_a              (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_da_dflux       (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_da_dtheta      (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_da_dzeta       (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_da_dt          (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_phi            (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphi_dflux     (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphi_dtheta    (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphi_dzeta     (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphi_dt        (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    # fmt: off
    def get_array(
        self,
        name: Literal["flux_array", "alpha_array", "phi_array", "phase_array"],
    ) -> Array1 | None: ...
    def get_nc_array(
        self,
        name: Literal["psit_array", "psip_array"],
    ) -> Array1 | None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyPerturbation:
    kind: PerturbationKind

    def __init__(self, modes: list[_PyMode]) -> None: ...
    # fmt: off
    def eval_as          (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_das_dflux   (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_das_dtheta  (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_das_dzeta   (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_das_dt      (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_phis        (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphis_dflux (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphis_dtheta(self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphis_dzeta (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    def eval_dphis_dt    (self, theta: float, zeta: float, t: float, psit: float, psip: float) -> float: ...
    # fmt: on
    def __len__(self) -> int: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

# ================================================================================================

class _PyInitialConditions:
    status: InitialConditionsStatus
    coordinate_set: CoordinateSet
    t0: float
    flux0: _PyMagneticFlux
    theta0: float
    zeta0: float
    rho0: float | None
    pzeta0: float | None
    mu0: float
    theta_dot0: float | None
    energy: float | None

    @classmethod
    def boozer(
        cls,
        t0: float,
        flux0: _PyMagneticFlux,
        theta0: float,
        zeta0: float,
        rho0: float,
        mu0: float,
    ) -> _PyInitialConditions: ...
    @classmethod
    def mixed(
        cls,
        t0: float,
        flux0: _PyMagneticFlux,
        theta0: float,
        zeta0: float,
        pzeta0: float,
        mu0: float,
    ) -> _PyInitialConditions: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PySteppingMethod:
    @classmethod
    def energy_adaptive_step(
        cls,
        rel_tol: float,
        abs_tol: float,
    ) -> _PySteppingMethod: ...
    @classmethod
    def pzeta_adaptive_step(
        cls,
        rel_tol: float,
        abs_tol: float,
    ) -> _PySteppingMethod: ...
    @classmethod
    def eprime_adaptive_step(
        cls,
        rel_tol: float,
        abs_tol: float,
    ) -> _PySteppingMethod: ...
    @classmethod
    def error_adaptive_step(
        cls,
        rel_tol: float,
        abs_tol: float,
    ) -> _PySteppingMethod: ...
    @classmethod
    def fixed_step(
        cls,
        step: float,
    ) -> _PySteppingMethod: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PySolverParams:
    def __init__(
        self,
        method: _PySteppingMethod | None,
        max_steps: int | None,
        first_step: float | None,
        safety_factor: float | None,
        store: bool | None,
    ) -> None: ...
    def _overwrite_store(self, store: bool) -> None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyIntersectParams:
    intersection: Intersection
    angle: float
    turns: int
    directionality: Directionality
    def __init__(
        self,
        intersection: Intersection,
        angle: float,
        turns: int,
        directionality: Directionality,
    ) -> None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyParticle:
    initial_conditions: _PyInitialConditions
    integration_status: IntegrationStatus
    steps_taken: int
    steps_stored: int
    duration: str
    initial_energy: float | None
    final_energy: float | None
    energy_rsd: float | None
    pzeta_rsd: float | None
    energy_pzeta_position: EnergyPzetaPosition
    orbit_type: OrbitType
    omega_theta: float | None
    omega_zeta: float | None
    qkinetic: float | None
    flux_cache_hits: int
    flux_cache_misses: int
    theta_cache_hits: int
    theta_cache_misses: int
    mode_cache_hits: int
    mode_cache_misses: int

    def __init__(self, initial: _PyInitialConditions) -> None: ...
    @classmethod
    def from_critical_point(cls, point: _PyCriticalPoint) -> _PyParticle: ...
    def finalize_initial_conditions(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
    ) -> None: ...
    def integrate(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        teval: tuple[float, float],
        solver_params: _PySolverParams,
    ) -> None: ...
    def intersect(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        intersect_params: _PyIntersectParams,
        solver_params: _PySolverParams,
    ) -> None: ...
    def close(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        periods: int,
        solver_params: _PySolverParams,
    ) -> None: ...
    def classify(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
    ) -> None: ...
    def print_caches(self) -> None: ...
    def discard_arrays(self) -> None: ...
    def eprime_array(self, n: float, omega: float) -> Array1: ...
    def get_array(
        self,
        name: Literal[
            "t_array",
            "psit_array",
            "psip_array",
            "theta_array",
            "zeta_array",
            "rho_array",
            "mu_array",
            "eta_array",
            "ptheta_array",
            "pzeta_array",
            "energy_array",
        ],
    ) -> Array1: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyQueueInitialConditions:
    mu_array: Array1

    @classmethod
    def boozer(
        cls,
        t0: Array1,
        flux0: _PyMagneticFluxArray,
        theta0: Array1,
        zeta0: Array1,
        rho0: Array1,
        mu0: Array1,
    ) -> _PyQueueInitialConditions: ...
    @classmethod
    def mixed(
        cls,
        t0: Array1,
        flux0: _PyMagneticFluxArray,
        theta0: Array1,
        zeta0: Array1,
        pzeta0: Array1,
        mu0: Array1,
    ) -> _PyQueueInitialConditions: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyQueue:
    initial_conditions: _PyQueueInitialConditions
    routines: list[Routine]

    def __init__(self, initial: _PyQueueInitialConditions) -> None: ...
    @classmethod
    def from_particles(cls, particles: list[_PyParticle]) -> _PyQueue: ...
    def finalize_initial_conditions(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
    ) -> None: ...
    def integrate(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        teval: tuple[float, float],
        solver_params: _PySolverParams,
    ) -> None: ...
    def intersect(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        intersect_params: _PyIntersectParams,
        solver_params: _PySolverParams,
    ) -> None: ...
    def close(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        periods: int,
        solver_params: _PySolverParams,
    ) -> None: ...
    def classify(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
    ) -> None: ...
    def particles(self) -> list[_PyParticle]: ...
    def retain_pzeta(self, start: float, end: float) -> None: ...
    def retain_energy(self, start: float, end: float) -> None: ...
    def retain_closed(self) -> None: ...
    def retain_energy_pzeta_positions(
        self,
        positions: list[EnergyPzetaPosition],
    ) -> None: ...
    def retain_orbit_types(
        self,
        orbit_types: list[OrbitType],
    ) -> None: ...
    def discard_energy_pzeta_positions(
        self,
        positions: list[EnergyPzetaPosition],
    ) -> None: ...
    def discard_orbit_types(
        self,
        orbit_types: list[OrbitType],
    ) -> None: ...
    def discard_lost(self) -> None: ...
    def get_array(
        self,
        name: Literal[
            "theta_dot_array",
            "pzeta_array",
            "energy_array",
            "energy_rsd_array",
            "omega_theta_array",
            "omega_zeta_array",
            "qkinetic_array",
        ],
    ) -> Array1: ...
    def _initial_pzetas(self) -> Array1: ...
    def _initial_energies(self) -> Array1: ...
    def _orbit_types(self) -> list[OrbitType]: ...
    def __getitem__(self, index: int) -> _PyParticle | None: ...
    def __len__(self) -> int: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

# ================================================================================================

class _PyGCHamiltonian:
    def __init__(self) -> None: ...
    @classmethod
    def eval(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        theta: float,
        flux: _PyMagneticFlux,
        pzeta: float,
        mu: float,
    ) -> Array1: ...
    @classmethod
    def eval_array(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        pzeta: float,
        mu: float,
    ) -> Array1: ...
    @classmethod
    def eval_grid(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        pzeta: float,
        mu: float,
    ) -> Array2: ...
    @classmethod
    def eval_rho_array(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        energy: float,
        mu: float,
    ) -> Array1: ...
    @classmethod
    def eval_rho_array_perturbed(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        zeta_array: Array1,
        t_array: Array1,
        energy: float,
        mu: float,
    ) -> Array1: ...
    @classmethod
    def eval_rho_array_line(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        perturbation: _PyPerturbation,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        zeta_array: Array1,
        t_array: Array1,
        eprime: float,
        mu: float,
    ) -> tuple[Array1, Array1]: ...
    @classmethod
    def eval_theta_dot_array(
        cls,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        theta_array: Array1,
        flux_array: _PyMagneticFluxArray,
        pzeta: float,
        mu: float,
    ) -> Array1: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyStationaryCurve:
    segments: list[_PyStationaryCurveSegment]

    def __init__(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
    ) -> None: ...
    def __len__(self) -> int: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyStationaryCurveSegment:
    flux_kind: MagneticFluxKind

    def flux_array(self) -> _PyMagneticFluxArray: ...
    def theta_array(self) -> Array1: ...
    def __len__(self) -> int: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyCriticalPoint:
    theta: float
    flux: _PyMagneticFlux
    energy: float
    pzeta: float
    mu: float
    kind: CriticalPointKind

    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyBoundaryExtremum:
    theta: float
    flux: _PyMagneticFlux
    energy: float
    pzeta: float
    mu: float
    kind: BoundaryExtremumKind

    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

# ================================================================================================

class _PyParabola:
    def eval_array(self, x: Array1) -> Array1: ...
    def horizontal_intercepts(
        self,
        y: float,
    ) -> tuple[float, float]: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...

class _PyEnergyPzetaPlane:
    mu: float
    axis_parabola: _PyParabola
    left_wall_parabola: _PyParabola
    right_wall_parabola: _PyParabola
    tp_pzeta_values: Array1
    tp_upper_values: Array1
    tp_lower_values: Array1
    critical_points: list[_PyCriticalPoint]
    boundary_extrema: list[_PyBoundaryExtremum]

    def __init__(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        mu: float,
    ) -> None: ...
    def bifurcation_analysis(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        pzeta_array: Array1,
    ) -> None: ...
    def calculate_critical_points(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        pzeta_array: Array1,
    ) -> None: ...
    def calculate_boundary_extrema(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
        pzeta_array: Array1,
    ) -> None: ...
    def classify_critical_points(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
    ) -> None: ...
    def classify_boundary_extrema(
        self,
        qfactor: _PyQfactor,
        current: _PyCurrent,
        bfield: _PyBfield,
        efield: _PyEfield,
    ) -> None: ...
    def critical_points_pzetas(self) -> Array1: ...
    def critical_points_energies(self) -> Array1: ...
    def boundary_extrema_pzetas(self) -> Array1: ...
    def boundary_extrema_energies(self) -> Array1: ...
    def print_durations(self) -> None: ...
    @override
    def __repr__(self) -> str: ...
    @override
    def __str__(self) -> str: ...
