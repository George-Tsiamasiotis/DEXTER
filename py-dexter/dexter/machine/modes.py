"""Defines the different Mode objects as wrappers over `_PyMode`."""

from semver import Version
from typing import Any, TypeAlias
from functools import cached_property

from dexter._core import _PyMode

from dexter.machine.flux import MagneticFlux, MagneticFluxArray
from dexter.machine.base import MachineObject, Mode
from dexter.types import (
    Array1,
    Interpolation1dType,
    NetCDFVersion,
    PhaseMethod,
)

Machine: TypeAlias = Any  # circular import :(


class StaticFluteMode(MachineObject, Mode):
    r"""A simple, time-independent, analytical flute mode of the form:

    $$
    \alpha(\psi, \theta, \zeta) = \epsilon\sqrt{\dfrac{\psi}{\psi_{LCFS}}}\cos(n\zeta-m\theta+\beta),
    $$

    where $\epsilon$ and $\beta$ are constants and $\psi_{LCFS}$ the last closed flux surface.

    The square root is necessary since the modes must behave like the square root of the magnetic flux close to the axis.

    Since the mode is time-independent, the induced electric potential $\phi$ is zero.

    Parameters
    ----------
    epsilon
        The modes's "amplitude" $\epsilon$. Corresponds the value of the amplitude at the last
        closed flux surface.
    lcfs
        The Last Closed Flux Surface, with respect to which the mode is defined.
    phase
        The mode's constant phase $\beta$.

    Attributes
    ----------
    epsilon
        The modes's "amplitude" $\epsilon$. Corresponds the value of the amplitude at the last
        closed flux surface.
    lcfs
        The Last Closed Flux Surface, with respect to which the mode is defined.
    phase
        The mode's constant phase $\beta$.

    Example
    -------
    ``` py
    >>> lcfs = dex.MagneticFlux.Toroidal(0.05)
    >>> mode = dex.StaticFluteMode(1e-4, lcfs, m=3, n=4, phase=np.pi/2)

    ```
    """

    _r: _PyMode
    lcfs: MagneticFlux
    epsilon: float
    phase: float

    def __init__(
        self,
        epsilon: float,
        lcfs: MagneticFlux,
        *,
        m: int,
        n: int,
        phase: float = 0,
    ) -> None:
        self._r = _PyMode.build_flute(epsilon, lcfs._r, m, n, phase)
        MachineObject.__init__(self)
        Mode.__init__(self)

        self.lcfs = MagneticFlux._wrap(self._r.lcfs)
        self.epsilon = self._r.epsilon
        self.phase = self._r.phase


class ArrayFluteMode(MachineObject, Mode):
    r"""A Flute mode of the form:

    $$
    \alpha(\psi, \theta, \zeta, t) = \alpha(\psi)\cos(n\zeta-m\theta-\omega t + \beta(\psi))
    $$

    where $\alpha(\psi)$ the mode’s amplitude and $\beta(\psi)$ the phase.

    In the case where $\omega\ne 0$ an induced electric potential of the form:

    $$
    \phi(\psi, \theta, \zeta, t) = \phi(\psi)\cos(n\zeta-m\theta-\omega t + \beta(\psi))
    $$

    is created. The quantities $\alpha(\psi)$ and $\phi(\psi)$ are related through the formula:

    $$
    \phi(\psi) = \dfrac{\big[ g(\psi)q(\psi) + I(\psi) \big]\omega\alpha(\psi)}{nq(\psi) - m}
    $$

    This type is constructed through the class methods:

    + [`FromPhiValues`][dexter.ArrayFluteMode.FromPhiValues]: Define $\alpha(\psi)$ from a given electric
      potential $\phi(\psi)$.
    + [`FromAlphaValues`][dexter.ArrayFluteMode.FromAlphaValues]: Define $\phi(\psi)$ from a given mode
      amplitude $\alpha(\psi)$.
    + [`FromCustomValues`][dexter.ArrayFluteMode.FromCustomValues]: Define custom values for $\alpha$,
      $\phi$ and $\beta$.

    !!! note "Analytical threshold index"

        All constructors accept the `analytical_threshold_index` as an optional parameter. This defines the
        values of the flux $\psi$ under which the computation switches to an analytical formula instead of
        interpolation.

        By definition, flute modes must behave like $\approx\sqrt\psi$ close to the axis, and
        therefore their derivative with respect to the flux must go to infinity. This is a
        behavior that splines cannot replicate, resulting to unnatural orbits close to the
        magnetic axis. To solve this, the mode switches to an analytical formula for the values
        of $\psi_t/\psi_p$ under a certain threshold. The threshold is defined by the flux value
        at the position `analytical_threshold_index` of the data array.

        ## Formula

        The patch has the form $\beta\sqrt\psi + \gamma$, where $\beta$ and $\gamma$ are
        adjusted in order to ensure continuity of both $\alpha(\psi)$ and its first derivative.
        $\beta$ is calculated first by $\beta = 2\alpha' \sqrt\psi$ to ensure the correct
        value of the derivative $d\alpha/d\psi$ at the patch’s edge. Finally,
        $\gamma = \alpha - \beta\sqrt\psi$ ensures the continuity of $\alpha$ itself.

        Note that sometimes $\gamma$ may become slightly negative, resulting to $\alpha$
        becoming slightly negative extremely close to the axis. However this error should be
        negligible compared to the possible non-continuity of $\alpha$’s higher derivatives
        and/or its deviation from the actual data.

        !!! note

            This patch is applied to both $\alpha(\psi)$ and $\phi(\psi)$. This means that the
            equality

            $$
            \big[ g(\psi)q(\psi) + I(\psi) \big]\omega\alpha(\psi) = (nq(\psi) - m)\phi(\psi)
            $$

            might not hold exactly close to the axis, which translates to a negligibly (even
            in the perturbation context) small left-over electric potential.

    Attributes
    ----------
    flux_array
        The $\psi$ values the mode was constructed with.
    alpha_array
        The $\alpha(\psi)$ values the mode was constructed with.
    phi_array
        The $\phi(\psi)$ values the mode was constructed with.
    phase_array
        The phase $\beta(\psi)$ values the mode was constructed with.
    constant_alpha
        The constant $\alpha$ (mode amplitude) value the mode was constructed with.
    constant_phi
        The constant $\phi$ (induced electric potential amplitude) value the mode was constructed with.
    constant_phase
        The constant $\beta$ (phase) value the mode was constructed with.
    analytical_threshold_index
        The mode's analytical threshold index.

    """

    _r: _PyMode

    def __init__(self) -> None:
        raise RuntimeError("Class cannot be instantiated directly")

    @classmethod
    def FromPhiValues(
        cls,
        *,
        flux_array: MagneticFluxArray,
        phi_array: Array1,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        machine: Machine,
        #
        phase: None | float | Array1 = None,
        analytical_threshold_index: int = 3,
    ) -> ArrayFluteMode:
        r"""Constructs the mode’s and potential’s amplitudes from an array of $\phi(\psi)$ values.

        The $\alpha(\psi)$ values are calculated from the defining formula.

        Parameters
        ----------
        flux_array
            The $\psi$ values.
        phi_array
            The $\phi(\psi)$ values. Must have the same length as `flux_array`.
        interp_type
            The $\psi\rightarrow\phi$ interpolation type.
        m
            The poloidal mode number $m$.
        n
            The toroidal mode number $n$.
        omega
            The mode frequency $\omega$, in Normalized Units.
        machine
            The machine. This is needed to calculate the $\alpha(\psi)$ values.

        Other Parameters
        ----------------
        phase
            The mode's phase $\beta(\psi)$. If `None`, then $\beta=0$. If `float` then
            $\beta=const=phase$. If `Array1` then it is interpreted as the $\beta(\psi)$ values.
        analytical_threshold_index
            See [`class docstring`][dexter.ArrayFluteMode].

        Example
        -------
        ``` py title="From $\phi(\psi)$ values"
        >>> geometry=dex.LarGeometry(baxis=2, raxis=2.75, rlast=0.5)
        >>> lcfs = geometry.psit_last
        >>> machine = dex.Machine(
        ...     geometry=geometry,
        ...     qfactor=dex.UnityQfactor(lcfs),
        ...     current=dex.LarCurrent(),
        ...     bfield=dex.LarBfield(),
        ... )
        >>>
        >>> psit_values = np.linspace(0, 1, 50) * lcfs.value
        >>> psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
        >>> phi_array = 5e-6 * np.sqrt(psit_values)
        >>>
        >>> mode = dex.ArrayFluteMode.FromPhiValues(
        ...     flux_array=psit_array,
        ...     phi_array=phi_array,
        ...     interp_type="Cubic",
        ...     m=1,
        ...     n=5,
        ...     omega=1e-3,
        ...     machine=machine,
        ... )

        ```
        """
        obj = ArrayFluteMode.__new__(ArrayFluteMode)
        obj._r = _PyMode.build_array_from_phi_values(
            flux_array=flux_array._r,
            phi_array=phi_array,
            interp_type=interp_type,
            m=m,
            n=n,
            omega=omega,
            ati=analytical_threshold_index,
            phase=phase,
            qfactor=machine.qfactor._r,
            current=machine.current._r,
        )
        MachineObject.__init__(obj)
        Mode.__init__(obj)
        return obj

    @classmethod
    def FromAlphaValues(
        cls,
        *,
        flux_array: MagneticFluxArray,
        alpha_array: Array1,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        machine: Machine,
        #
        phase: None | float | Array1 = None,
        analytical_threshold_index: int = 3,
    ) -> ArrayFluteMode:
        r"""Constructs the mode’s and potential’s amplitudes from an array of $\alpha(\psi)$ values.

        The $\phi(\psi)$ values are calculated from the defining formula.

        !!! important

            The $nq-m$ term appearing in the computation of $\phi(\psi)$ from $\alpha(\psi)$ essentially
            restricts $\alpha$ to be zero at the flux surface where $q(\psi) = m/n$. Even if you set
            `alpha_array` to behave accordingly,
            [`numerical instabilities are bound to appear`](https://en.wikipedia.org/wiki/Catastrophic_cancellation)
            and this method should be avoided.

        Parameters
        ----------
        flux_array
            The $\psi$ values.
        alpha_array
            The $\alpha(\psi)$ values. Must have the same length as `flux_array`.
        interp_type
            The $\psi\rightarrow\alpha$ interpolation type.
        m
            The poloidal mode number $m$.
        n
            The toroidal mode number $n$.
        omega
            The mode frequency $\omega$, in Normalized Units.
        machine
            The machine. This is needed to calculate the $\phi(\psi)$ values.

        Other Parameters
        ----------------
        phase
            The mode's phase $\beta(\psi)$. If `None`, then $\beta=0$. If `float` then
            $\beta=const=phase$. If `Array1` then it is interpreted as the $\beta(\psi)$ values.
        analytical_threshold_index
            See [`class docstring`][dexter.ArrayFluteMode].

        Example
        -------
        ``` py title="From $\alpha(\psi)$ values"
        >>> geometry=dex.LarGeometry(baxis=2, raxis=2.75, rlast=0.5)
        >>> lcfs = geometry.psit_last
        >>> machine = dex.Machine(
        ...     geometry=geometry,
        ...     qfactor=dex.UnityQfactor(lcfs),
        ...     current=dex.LarCurrent(),
        ...     bfield=dex.LarBfield(),
        ... )
        >>>
        >>> psit_values = np.linspace(0, 1, 50) * lcfs.value
        >>> psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
        >>> alpha_array = 2e-4 * np.sqrt(psit_values)
        >>>
        >>> mode = dex.ArrayFluteMode.FromAlphaValues(
        ...     flux_array=psit_array,
        ...     alpha_array=alpha_array,
        ...     interp_type="Cubic",
        ...     m=1,
        ...     n=5,
        ...     omega=1e-3,
        ...     machine=machine,
        ...     phase=np.pi/2,
        ... )

        ```
        """
        obj = ArrayFluteMode.__new__(ArrayFluteMode)
        obj._r = _PyMode.build_array_from_alpha_values(
            flux_array=flux_array._r,
            alpha_array=alpha_array,
            interp_type=interp_type,
            m=m,
            n=n,
            omega=omega,
            ati=analytical_threshold_index,
            phase=phase,
            qfactor=machine.qfactor._r,
            current=machine.current._r,
        )
        MachineObject.__init__(obj)
        Mode.__init__(obj)
        return obj

    @classmethod
    def FromCustomValues(
        cls,
        *,
        flux_array: MagneticFluxArray,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        omega: float,
        machine: Machine,
        #
        alpha: None | float | Array1 = None,
        phi: None | float | Array1 = None,
        phase: None | float | Array1 = None,
        analytical_threshold_index: int = 3,
    ) -> ArrayFluteMode:
        r"""Constructs the mode with custom $\alpha(\psi)$, $\phi(\psi)$ and $\beta(\psi)$ values.

        If none of `alpha`, `phi` or `phase` arguments are passed, the mode will have
        $\alpha=\phi=\beta=0$.

        Parameters
        ----------
        flux_array
            The $\psi$ values.
        interp_type
            The $\psi\rightarrow\alpha$ interpolation type.
        m
            The poloidal mode number $m$.
        n
            The toroidal mode number $n$.
        omega
            The mode frequency $\omega$, in Normalized Units.
        machine
            The machine. This is needed to calculate the $\phi(\psi)$ values.

        Other Parameters
        ----------------
        alpha
            The mode's amplitude $\alpha(\psi)$. If `None`, then $\alpha=0$. If `float` then
            $\alpha=const=alpha$. If `Array1` then it is interpreted as the $\alpha(\psi)$ values.
        phi
            The mode's amplitude $\phi(\psi)$. If `None`, then $\phi=0$. If `float` then
            $\phi=const=phi$. If `Array1` then it is interpreted as the $\phi(\psi)$ values.
        phase
            The mode's phase $\beta(\psi)$. If `None`, then $\beta=0$. If `float` then
            $\beta=const=phase$. If `Array1` then it is interpreted as the $\beta(\psi)$ values.
        analytical_threshold_index
            See [`class docstring`][dexter.ArrayFluteMode].

        Example
        -------
        ``` py
        >>> geometry=dex.LarGeometry(baxis=2, raxis=2.75, rlast=0.5)
        >>> lcfs = geometry.psit_last
        >>> machine = dex.Machine(
        ...     geometry=geometry,
        ...     qfactor=dex.UnityQfactor(lcfs),
        ...     current=dex.LarCurrent(),
        ...     bfield=dex.LarBfield(),
        ... )
        >>>
        >>> psit_values = np.linspace(0, 1, 50) * lcfs.value
        >>> psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
        >>> alpha = 2e-4 * np.sqrt(psit_values)
        >>> phi = 0
        >>>
        >>> mode = dex.ArrayFluteMode.FromCustomValues(
        ...     flux_array=psit_array,
        ...     alpha=alpha,
        ...     phi=phi,
        ...     phase=np.pi/2,
        ...     interp_type="Cubic",
        ...     m=1,
        ...     n=5,
        ...     omega=1e-3,
        ...     machine=machine,
        ... )

        ```
        """
        obj = ArrayFluteMode.__new__(ArrayFluteMode)
        obj._r = _PyMode.build_array_from_custom_values(
            flux_array=flux_array._r,
            interp_type=interp_type,
            m=m,
            n=n,
            omega=omega,
            ati=analytical_threshold_index,
            alpha=alpha,
            phi=phi,
            phase=phase,
            qfactor=machine.qfactor._r,
            current=machine.current._r,
        )
        MachineObject.__init__(obj)
        Mode.__init__(obj)
        return obj

    @cached_property  # immutable type
    def flux_array(self) -> Array1:
        array = self._r.get_array("flux_array")
        assert array is not None, "always exists"
        return array

    @cached_property  # immutable type
    def alpha_array(self) -> Array1 | None:
        return self._r.get_array("alpha_array")

    @cached_property  # immutable type
    def phi_array(self) -> Array1 | None:
        return self._r.get_array("phi_array")

    @cached_property  # immutable type
    def phase_array(self) -> Array1 | None:
        return self._r.get_array("phase_array")

    @cached_property  # immutable type
    def constant_alpha(self) -> float | None:
        return self._r.constant_alpha

    @cached_property  # immutable type
    def constant_phi(self) -> float | None:
        return self._r.constant_phi

    @cached_property  # immutable type
    def constant_phase(self) -> float | None:
        return self._r.constant_phase

    @cached_property  # immutable type
    def analytical_threshold_index(self) -> int:
        return self._r.analytical_threshold_index


class NcFluteMode(MachineObject, Mode):
    r"""Single, time-independent flute mode from a netCDF file.

    The mode has the form:

    $$
    \alpha(\psi, \theta, \zeta) = \alpha(\psi)\cos(n\zeta-m\theta+\phi(\psi))
    $$

    where $\alpha$ and $\beta$ can be expressed as functions of either $\psi_t$ or $\psi_p$
    and are calculated by interpolation over the numerical data.

    Since the mode is time-independent, the induced electric potential is zero.

    !!! note

        This type is a thin wrapper around [`ArrayFluteMode`][dexter.ArrayFluteMode]

    Parameters
    ----------
    path
        The path to the NetCDF file.
    interp_type
        The 1D interpolation type.
    m
        The poloidal mode number.
    n
        The toroidal mode number.
    phase_method
        The phase $\phi(\psi)$ calculation method.
    analytical_threshold_index
        See [`ArrayFluteMode`][dexter.ArrayFluteMode].

    Attributes
    ----------
    path
        The path to the netCDF file.
    netcdf_version
        The netCDF file's version (SemVer).
    interp_type
        The 1D interpolation type.
    phase_method
        The phase $\phi$ calculation method.
    analytical_threshold_index
        The analytical threshold index.
    phase_average
        The average value of the phase array, if `PhaseMethod == 'Average'`.
    psit_array
        The toroidal flux' values.
    psip_array
        The poloidal flux' values.
    alpha_array
        The amplitude $\alpha$ values.
    phase_array
        The phase $\phi$ values.

    Example
    -------
    ``` py
    >>> mode = dex.NcFluteMode(path, "Cubic", 3, 2, phase_method="Zero")
    >>> mode = dex.NcFluteMode(
    ...     path=path,
    ...     interp_type="Cubic",
    ...     m=3,
    ...     n=2,
    ...     phase_method=("Custom", 1.57),
    ...     analytical_threshold_index=0,
    ... )

    ```
    """

    _r: _PyMode
    path: str
    netcdf_version: NetCDFVersion
    interp_type: Interpolation1dType
    phase_method: PhaseMethod
    analytical_threshold_index: int
    phase_average: float | None

    def __init__(
        self,
        path: str,
        interp_type: Interpolation1dType,
        m: int,
        n: int,
        phase_method: PhaseMethod = "Interpolation",
        analytical_threshold_index: int = 3,
    ) -> None:
        self._r = _PyMode.build_nc(
            path, interp_type, m, n, phase_method, analytical_threshold_index
        )
        MachineObject.__init__(self)
        Mode.__init__(self)

        self.path = self._r.path
        self.netcdf_version = Version.parse(self._r.netcdf_version)
        self.interp_type = self._r.interp_type
        self.phase_method = self._r.phase_method
        self.analytical_threshold_index = self._r.analytical_threshold_index
        self.phase_average = (
            self._r.phase_average if self._r.phase_method == "Average" else None
        )

    @cached_property  # immutable type
    def psit_array(self) -> Array1 | None:
        return self._r.get_nc_array("psit_array")

    @cached_property  # immutable type
    def psip_array(self) -> Array1 | None:
        return self._r.get_nc_array("psip_array")

    @cached_property  # immutable type
    def alpha_array(self) -> Array1:
        array = self._r.get_array("alpha_array")
        assert array is not None, "alpha_array always exists"
        return array

    @cached_property  # immutable type
    def phase_array(self) -> Array1 | None:
        return self._r.get_array("phase_array")


ModeObject: TypeAlias = StaticFluteMode | ArrayFluteMode | NcFluteMode
r"""Available [`Mode`][dexter.machine.base.Mode] objects.

+ [`StaticFluteMode`][dexter.StaticFluteMode]: A simple, time-independent, analytical flute mode.
+ [`ArrayFluteMode`][dexter.ArrayFluteMode]: Numeric, time-dependent flute mode with custom
  $\alpha$, $\phi$ and $\beta$ values.
+ [`NcFluteMode`][dexter.NcFluteMode]: Single, time-independent perturbation flute mode from a netCDF file.
"""
