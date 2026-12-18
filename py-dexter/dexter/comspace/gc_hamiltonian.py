r"""Defines the `GCHamiltonian` unit type."""

import numpy as np
from warnings import warn

from dexter.machine.machine import Machine
from dexter.machine.flux import MagneticFlux, MagneticFluxArray
from dexter.types import Array1, Array2, CriticalPointKind, BoundaryExtremumKind

from dexter._core import _PyGCHamiltonian, _PyCriticalPoint, _PyBoundaryExtremum
from dexter._utils import _ReprStrImpl, _RustTypeWrapper, _into_pyarray1f64


class GCHamiltonian(_ReprStrImpl):
    r"""Guiding center Hamiltonian.

    The guiding center Hamiltonian is defined as:

    $$
    \mathcal{H}(\theta, \psi; P_\zeta, \mu)
    = \dfrac{(P_\zeta+\psi_p)^2B^2}{2g^2} + \mu B.
    $$

    This object has no internal state, it only provides evaluation methods of the Hamiltonian and
    its derived quantities.
    """

    _r: type[_PyGCHamiltonian]

    def __init__(self) -> None:
        self._r = _PyGCHamiltonian

    @classmethod
    def eval(
        cls,
        machine: Machine,
        theta: float,
        flux: MagneticFlux,
        pzeta: float | MagneticFlux,
        mu: float,
    ) -> Array1:
        r"""Evaluates the **unperturbed** Hamiltonian $\mathcal{H}(\theta, \psi; P_\zeta, \mu)$.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta
            The $\theta$ value.
        flux
            The magnetic flux $\psi$.
        pzeta
            The $P_\zeta$ constant of motion.
        mu
            The $\mu$ constant of motion.

        Note
        ----

        This method can evaluate the Hamiltonian in both flux coordinates (e.g. for both kinds of `flux`),
        as long as the needed conversion is defined by the `machine.qfactor` object.

        Example
        -------

        ``` py
        >>> geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
        >>> LCFS = geometry.psit_last
        >>> machine = dex.Machine(
        ...     geometry=geometry,
        ...     qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.9, lcfs=LCFS),
        ...     bfield=dex.LarBfield(),
        ... )
        >>>
        >>> psit = dex.MagneticFlux.Toroidal(0.01)
        >>> pzeta = -0.1 * machine.psip_last
        >>> h = dex.GCHamiltonian.eval(machine, 3.14, psit, pzeta, 1e-4)

        ```

        """
        if isinstance(pzeta, MagneticFlux):
            if pzeta.kind == "Toroidal":
                warn("'MagneticFlux.Toroidal' value encountered for 'pzeta0'")
            pzeta = pzeta.value

        return _PyGCHamiltonian.eval(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            theta=theta,
            flux=flux._r,
            pzeta=pzeta,
            mu=mu,
        )

    @classmethod
    def eval_array(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        pzeta: float | MagneticFlux,
        mu: float,
    ) -> Array1:
        r"""Evaluates the **unperturbed** Hamiltonian $\mathcal{H}(\theta, \psi; P_\zeta, \mu)$ over a 1D array.

        !!! note

            The produced array has the form:

            $$| \mathcal{H}(\theta_0, \psi_0),\
                \mathcal{H}(\theta_1, \psi_1),\
                \dotsc,\
                \mathcal{H}(\theta_N, \psi_N)\ |$$

        This method uses the [`#!python flux_array.kind`][dexter.MagneticFluxKind] flux coordinate
        to perform all evaluations. Since only $\psi_p$ appears explicitly in the Hamiltonian, if
        `#!python flux_array.kind == "Toroidal"` then an extra evaluation is needed to calculate $\psi_p$.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        pzeta
            The $P_\zeta$ constant of motion.
        mu
            The $\mu$ constant of motion.

        Example
        -------

        ``` py
        >>> geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
        >>> LCFS = geometry.psit_last
        >>> machine = dex.Machine.FromNetcdf(path, "Akima", "Bicubic")
        >>>
        >>> pzeta, mu = -0.1 * machine.psip_last, 1e-4
        >>> theta_array = np.linspace(0, 6.28, 10)
        >>>
        >>> # H(ψt, θ)
        >>> psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, machine.psit_last.value, 10))
        >>> h = dex.GCHamiltonian.eval_array(machine, theta_array, psit_array, pzeta, mu)
        >>>
        >>> # H(ψp, θ)
        >>> psip_array = dex.MagneticFluxArray.Poloidal(np.linspace(0, machine.psip_last.value, 10))
        >>> h = dex.GCHamiltonian.eval_array(machine, theta_array, psip_array, pzeta, mu)

        ```

        """
        if isinstance(pzeta, MagneticFlux):
            if pzeta.kind == "Toroidal":
                warn("'MagneticFlux.Toroidal' value encountered for 'pzeta0'")
            pzeta = pzeta.value

        return _PyGCHamiltonian.eval_array(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            pzeta=pzeta,
            mu=mu,
        )

    @classmethod
    def eval_grid(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        pzeta: float | MagneticFlux,
        mu: float,
    ) -> Array2:
        r"""Evaluates the **unperturbed** Hamiltonian $\mathcal{H}(\theta, \psi; P_\zeta, \mu)$ over a 2D grid.

        !!! note

            The $\theta$ and $\psi$ arrays do not need to have the same length. The produced
            grid has the form:

            $$|\ \mathcal{H}(\theta_0, \psi_0),
               \ \mathcal{H}(\theta_1, \psi_0),
               \ \dotsc,
               \ \mathcal{H}(\theta_M, \psi_0)\ | \\\
              |\ \mathcal{H}(\theta_0, \psi_1),
               \ \mathcal{H}(\theta_1, \psi_1),
               \ \dotsc,
               \ \mathcal{H}(\theta_M, \psi_1)\ | \\\
              ... \\\
              |\mathcal{H}(\theta_0, \psi_N),
               \mathcal{H}(\theta_1, \psi_N),
               \dotsc,
               \mathcal{H}(\theta_M, \psi_N) | $$

        This method uses the [`#!python flux_array.kind`][dexter.MagneticFluxKind] flux coordinate
        to perform all evaluations. Since only $\psi_p$ appears explicitly in the Hamiltonian, if
        `#!python flux_array.kind == "Toroidal"` then an extra evaluation is needed to calculate $\psi_p$.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        pzeta
            The $P_\zeta$ constant of motion.
        mu
            The $\mu$ constant of motion.

        Example
        -------

        ``` py
        >>> geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
        >>> LCFS = geometry.psit_last
        >>> machine = dex.Machine.FromNetcdf(path, "Akima", "Bicubic")
        >>>
        >>> pzeta, mu = -0.1 * machine.psip_last, 1e-4
        >>> theta_array = np.linspace(0, 6.28, 4)
        >>>
        >>> # H(ψt, θ)
        >>> psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, machine.psit_last.value, 5))
        >>> h = dex.GCHamiltonian.eval_grid(machine, theta_array, psit_array, pzeta, mu)
        >>>
        >>> # H(ψp, θ)
        >>> psip_array = dex.MagneticFluxArray.Poloidal(np.linspace(0, machine.psip_last.value, 5))
        >>> h = dex.GCHamiltonian.eval_grid(machine, theta_array, psip_array, pzeta, mu)

        ```

        """
        if isinstance(pzeta, MagneticFlux):
            if pzeta.kind == "Toroidal":
                warn("'MagneticFlux.Toroidal' value encountered for 'pzeta0'")
            pzeta = pzeta.value

        return _PyGCHamiltonian.eval_grid(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            pzeta=pzeta,
            mu=mu,
        )

    @classmethod
    def eval_rho_array(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        *,
        energy: float,
        mu: float,
    ) -> Array1:
        r"""Calculates $\rho_{||}$ from a given energy and $\mu$ value by solving the **unperturbed** Hamiltonian w.r.t. $\rho_{||}$.

        This method is useful for instantiating particles in Boozer coordinates with equal energy.

        To calculate $\rho$ on a line of the form $E=\omega P_\zeta/n + E'$ in the presence of a single mode,
        see [`eval_rho_array_line`][dexter.GCHamiltonian.eval_rho_array_line].

        !!! note

            + The computed $\rho_{||}$ values are always non-negative, as they are the result of a square root.
            To instantiate Counter-Passing particles, the values must be negated manually.

            + If no energetically allowed orbits exist for the given $\psi$, $\theta$ and $E$, the corresponding
            array element is set to `nan`.

            + Perturbations are ignored.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        energy
            The target energy value.
        mu
            The $\mu$ constant of motion.

        Example
        -------

        ``` py
        >>> geometry = dex.LarGeometry(1, 1.75, 0.5)
        >>> LCFS = geometry.psit_last
        >>> machine = dex.Machine(
        ...     geometry=geometry,
        ...     qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.5, lcfs=LCFS),
        ...     bfield=dex.LarBfield(),
        ... )
        >>>
        >>> num = 10
        >>> psit0_values = np.linspace(1e-6, LCFS.value, num)
        >>> psit0s = dex.MagneticFluxArray.Toroidal(psit0_values)
        >>> theta0s = np.zeros(num)
        >>>
        >>> # ======================
        >>>
        >>> mu = 5e-5
        >>> energy = machine.quantity(21, "keV").to("NormEnergy").m
        >>> rho0s = dex.GCHamiltonian.eval_rho_array(
        ...     machine,
        ...     theta0s,
        ...     psit0s,
        ...     energy=energy,
        ...     mu=mu,
        ... )
        >>>
        >>> initial_conditions = dex.QueueInitialConditions.Boozer(
        ... t0=np.zeros(num),
        ... flux0=psit0s,
        ... theta0=theta0s,
        ... zeta0=np.zeros(num),
        ... rho0=rho0s,
        ... mu0=np.full(num, mu),
        ... )
        >>>
        >>> queue = dex.Queue(initial_conditions)
        >>> queue.classify(machine)
        >>>
        >>> from math import isclose
        >>> for particle in queue:
        ...     energy = machine.quantity(particle.initial_energy, "NormEnergy").to("keV")
        ...     assert isclose(energy.magnitude, 21) # keV

        ```

        """
        return _PyGCHamiltonian.eval_rho_array(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            energy=energy,
            mu=mu,
        )

    @classmethod
    def eval_rho_array_perturbed(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        *,
        energy: float,
        mu: float,
        zeta: Array1 | float = 0.0,
        t: Array1 | float = 0.0,
    ) -> Array1:
        r"""Like [`eval_rho_array`][dexter.GCHamiltonian.eval_rho_array], but takes the perturbation into account.

        Note that only the induced electric potential enters the calculations.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        energy
            The target energy value.
        mu
            The $\mu$ constant of motion.

        Other Parameters
        ----------------
        zeta
            The $\zeta$ values. If `float`, then the value is used for all $\psi, \theta$ pairs.
        t
            The $t$ values. If `float`, then the value is used for all $\psi, \theta$ pairs.

        """

        zeta_array = _make_arg_array(zeta, len(theta_array))
        t_array = _make_arg_array(t, len(theta_array))

        return _PyGCHamiltonian.eval_rho_array_perturbed(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            perturbation=machine.perturbation._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            zeta_array=_into_pyarray1f64(zeta_array),
            t_array=_into_pyarray1f64(t_array),
            energy=energy,
            mu=mu,
        )

    @classmethod
    def eval_rho_array_line(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        *,
        eprime: float,
        mu: float,
        zeta: Array1 | float = 0.0,
        t: Array1 | float = 0.0,
    ) -> tuple[Array1, Array1]:
        r"""Solves the **perturbed** Hamiltonian for $\rho_{||}$ on a straight line of the form
        $E(P_\zeta) = \omega P_\zeta/n + E'$.

        This method only works when the perturbation is comprised of a **single** mode. The line's slope
        is defined through the mode's $\omega$ and $n$ parameters while $E'$ is defined through the
        `efield` argument, which must be in *Normalized Units*.

        The line equation is inserted on the expression of the Hamiltonian $\mathcal{H}(\psi,\theta,P_\zeta,\zeta,t)$,
        where the dependence on $\zeta$ and $t$ arises due to the induced perturbative electric potential and the
        definition of $P_\zeta$. This results in a quadratic equation on the energy $E$, which in general yields two,
        non-negative solutions. The line equation is then used to obtain the corresponding $P_\zeta$, which are finally
        used to obtain the $\rho_{||}$ values. The two returned arrays correspond to the smaller and larger roots of
        the quadratic equation.

        !!! note

            + If the mode is time-independent then [`eval_rho_array`][dexter.GCHamiltonian.eval_rho_array]
              is called. The returned arrays contain the resulting $\rho_{||}$ values with opposite signs
              (negative first).
            + Due to the way that the term $\omega/n$ enters the computation, extremely small values of
              $\omega$ cause significant numeric instabilities, so consider using
              [`eval_rho_array`][dexter.GCHamiltonian.eval_rho_array] instead.

        Parameters
        ----------

        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        eprime
            The target energy value of the perturbed system, $E'$. This value corresponds to the intersection
            of the $E(P_\zeta)$ line with the $x=0$ vertical.
        mu
            The $\mu$ constant of motion.

        Other Parameters
        ----------------
        zeta
            The $\zeta$ values. If `float`, then the value is used for all $\psi, \theta$ pairs.
        t
            The $t$ values. If `float`, then the value is used for all $\psi, \theta$ pairs.

        Raises
        ------
        Exception
            This method raises an exception if the perturbation is not comprised of a single mode.
        """

        zeta_array = _make_arg_array(zeta, len(theta_array))
        t_array = _make_arg_array(t, len(theta_array))

        return _PyGCHamiltonian.eval_rho_array_line(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            perturbation=machine.perturbation._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            zeta_array=_into_pyarray1f64(zeta_array),
            t_array=_into_pyarray1f64(t_array),
            eprime=eprime,
            mu=mu,
        )

    @classmethod
    def eval_theta_dot_array(
        cls,
        machine: Machine,
        theta_array: Array1,
        flux_array: MagneticFluxArray,
        pzeta: float | MagneticFlux,
        mu: float,
    ) -> Array1:
        r"""Evaluates $\dot\theta = \partial\mathcal{H}(\theta, \psi; P_\zeta, \mu)/\partial P_\theta$
        over a 1D array in the **axisymmetrix** system (i.e. **unperturbed** Hamiltonian).

        This method uses the [`#!python flux_array.kind`][dexter.MagneticFluxKind] flux coordinate
        to perform all evaluations. Since only $\psi_p$ appears explicitly in the equation (inside the
        $\rho_{||}$ term), if `#!python flux_array.kind == "Toroidal"` then an extra evaluation is
        needed to calculate $\psi_p$.

        Parameters
        ----------
        machine
            The machine on which the Hamiltonian is defined.
        theta_array
            The $\theta$ values.
        flux_array
            The flux $\psi$ values.
        pzeta
            The $P_\zeta$ constant of motion.
        mu
            The $\mu$ constant of motion.

        Example
        -------

        ``` py
        >>> geometry = dex.LarGeometry(baxis=3, raxis=1.75, rlast=0.5)
        >>> LCFS = geometry.psit_last
        >>> machine = dex.Machine.FromNetcdf(path, "Akima", "Bicubic")
        >>>
        >>> pzeta, mu = -0.1 * machine.psip_last, 1e-4
        >>> theta_array = np.linspace(0, 6.28, 10)
        >>>
        >>> # dot(θ(ψt, θ))
        >>> psit_array = dex.MagneticFluxArray.Toroidal(np.linspace(0, machine.psit_last.value, 10))
        >>> theta_dot = dex.GCHamiltonian.eval_theta_dot_array(
        ...     machine,
        ...     theta_array,
        ...     psit_array,
        ...     pzeta,
        ...     mu
        ... )
        >>>
        >>> # dot(θ(ψp, θ))
        >>> psip_array = dex.MagneticFluxArray.Poloidal(np.linspace(0, machine.psip_last.value, 10))
        >>> theta_dot = dex.GCHamiltonian.eval_theta_dot_array(
        ...     machine,
        ...     theta_array,
        ...     psip_array,
        ...     pzeta,
        ...     mu
        ... )

        ```

        """
        if isinstance(pzeta, MagneticFlux):
            if pzeta.kind == "Toroidal":
                warn("'MagneticFlux.Toroidal' value encountered for 'pzeta0'")
            pzeta = pzeta.value

        return _PyGCHamiltonian.eval_theta_dot_array(
            qfactor=machine.qfactor._r,
            bfield=machine.bfield._r,
            efield=machine.efield._r,
            theta_array=_into_pyarray1f64(theta_array),
            flux_array=flux_array._r,
            pzeta=pzeta,
            mu=mu,
        )


class CriticalPoint(_ReprStrImpl, _RustTypeWrapper):
    r"""A critical point of the Hamiltonian.

    A simple container type that is created through
    [`EnergyPzetaPlane.calculate_critical_points`][dexter.EnergyPzetaPlane.calculate_critical_points].

    Attributes
    ----------
    theta
        The point's $\theta$ position.
    flux
        The point's $\psi$ position.
    energy
        The point's energy.
    pzeta
        The point's $P_\zeta$.
    mu
        The point's $\mu$.
    kind
        The point's kind.
    """

    _r: _PyCriticalPoint

    @property
    def theta(self) -> float:
        return self._r.theta

    @property
    def flux(self) -> MagneticFlux:
        return MagneticFlux._wrap(self._r.flux)

    @property
    def pzeta(self) -> float:
        return self._r.pzeta

    @property
    def energy(self) -> float:
        return self._r.energy

    @property
    def mu(self) -> float:
        return self._r.mu

    @property
    def kind(self) -> CriticalPointKind:
        return self._r.kind


class BoundaryExtremum(_ReprStrImpl, _RustTypeWrapper):
    r"""A boundary extremum of the Hamiltonian.

    A simple container type that is created through
    [`EnergyPzetaPlane.calculate_boundary_extrema`][dexter.EnergyPzetaPlane.calculate_boundary_extrema].

    Attributes
    ----------
    theta
        The point's $\theta$ position.
    flux
        The point's $\psip$ position.
    energy
        The point's energy.
    pzeta
        The point's $P_\zeta$.
    mu
        The point's $\mu$.
    kind
        The point's kind.
    """

    _r: _PyBoundaryExtremum

    @property
    def theta(self) -> float:
        return self._r.theta

    @property
    def flux(self) -> MagneticFlux:
        return MagneticFlux._wrap(self._r.flux)

    @property
    def pzeta(self) -> float:
        return self._r.pzeta

    @property
    def energy(self) -> float:
        return self._r.energy

    @property
    def mu(self) -> float:
        return self._r.mu

    @property
    def kind(self) -> BoundaryExtremumKind:
        return self._r.kind


def _make_arg_array(
    arg: Array1 | float | int,
    length: int,
) -> Array1:
    r"""Converts the optional `Array1 | float` arguments into the appropriate 1D array."""

    if isinstance(arg, float | int):
        return np.full(length, arg)
    else:
        return _into_pyarray1f64(arg)
