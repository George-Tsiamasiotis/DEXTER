"""Definition of the `EnergyPzetaPlane` object and its plotting methods."""

from typing import Literal

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.axes import Axes

from dexter.colors import (
    boundary_extremum_color,
    critical_point_color,
    orbit_color,
    particle_color,
    confinement_color,
    theta_dot_sign_color,
)
from dexter.machine.machine import Machine
from dexter.comspace.gc_hamiltonian import CriticalPoint, BoundaryExtremum
from dexter.simulate.particle import Particle
from dexter.simulate.queue import Queue
from dexter.types import Array1, ArrayLike, OrbitType

from dexter._core import _PyEnergyPzetaPlane
from dexter._utils import _ReprStrImpl, _into_pyarray1f64


class _ParticlePoints:
    r"""Helper container type to store the particle's E-Pζ points and their orbit color.

    Parameters
    ----------
    obj
        The particle/queue to export the data from.
    """

    pzetas: Array1
    energies: Array1
    obj: Particle | Queue | None

    def __init__(self, obj: Particle | Queue | None = None) -> None:
        self.obj = obj
        if obj is None:  # Empty initialization
            self.pzetas = np.asarray([])
            self.energies = np.asarray([])
        elif isinstance(obj, Particle):  # Single point
            self.pzetas = np.atleast_1d(obj.initial_conditions.pzeta0)
            self.energies = np.atleast_1d(obj.initial_energy)
        else:
            self.pzetas = obj._r._initial_pzetas()
            self.energies = obj._r._initial_energies()

    def orbit_types(self) -> list[OrbitType]:
        if self.obj is None:
            return []
        elif isinstance(self.obj, Particle):
            return [self.obj.orbit_type]
        else:
            return self.obj._r._orbit_types()

    def orbit_colors(self) -> list[str]:
        if self.obj is None:
            return []
        elif isinstance(self.obj, Particle):
            return [orbit_color(self.obj.orbit_type)]
        else:
            return [
                orbit_color(orbit_type) for orbit_type in self.obj._r._orbit_types()
            ]

    def theta_dots(self) -> Array1:
        if self.obj is None:
            return np.asarray([])
        elif isinstance(self.obj, Particle):
            return np.asarray([self.obj.initial_conditions.theta_dot0])
        else:
            return self.obj.theta_dot_array

    def __len__(self) -> int:
        return len(self.pzetas)


class EnergyPzetaPlane(_ReprStrImpl):
    r"""Representation of the 2D $(E, P_\zeta, \mu=const)$ plane.

    Parameters
    ----------
    machine
        The machine under study.
    mu
        The magnetic moment $\mu$.

    Attributes
    ----------
    mu
        The magnetic moment $\mu$.
    critical_points
        The calculated critical points, calculated through the
        [`calculate_critical_points`][dexter.EnergyPzetaPlane.calculate_critical_points] method.
    boundary_extrema
        The calculated boundary extrema, calculated through the
        [`calculate_boundary_extrema`][dexter.EnergyPzetaPlane.calculate_boundary_extrema] method.

    Example
    -------

    ``` py title="$E-P_\zeta$ plane construction"
    >>> geometry = dex.LarGeometry(2, 1.75, 0.5)
    >>> LCFS = geometry.psit_last
    >>> machine = dex.Machine(
    ...     geometry=geometry,
    ...     qfactor=dex.ParabolicQfactor(qaxis=1.1, qlast=3.5, lcfs=LCFS),
    ...     current=dex.LarCurrent(),
    ...     bfield=dex.LarBfield(),
    ... )
    >>>
    >>> plane = dex.EnergyPzetaPlane(machine, mu=2e-5)
    >>> fig, ax = plane.show(curves=True)
    >>>
    >>> # Critical points and Boundary extrema
    >>> pzeta_array = np.linspace(-1.2, 0.3, 100) * machine.psip_last.value
    >>> plane.calculate_critical_points(pzeta_array)
    >>> plane.calculate_boundary_extrema(pzeta_array)
    >>> fig, ax = plane.show()

    ```

    """

    _r: _PyEnergyPzetaPlane
    machine: Machine
    _particle_points: _ParticlePoints

    def __init__(self, machine: Machine, mu: float) -> None:
        self._r = _PyEnergyPzetaPlane(
            machine.qfactor._r,
            machine.current._r,
            machine.bfield._r,
            machine.efield._r,
            mu,
        )
        assert mu == self._r.mu
        self.machine = machine  # handy reference
        self._particle_points = _ParticlePoints()

    def bifurcation_analysis(self, pzeta_array: ArrayLike):
        r"""Performs a full Bifurcation Analysis on the $E-P_\zeta$ plane.

        This is a convenivenve method that simply calls the following methods:

        + [calculate_critical_points][dexter.EnergyPzetaPlane.calculate_critical_points]
        + [calculate_boundary_extrema][dexter.EnergyPzetaPlane.calculate_boundary_extrema]
        + [classify_critical_points][dexter.EnergyPzetaPlane.classify_critical_points]
        + [classify_boundary_extrema][dexter.EnergyPzetaPlane.classify_boundary_extrema]

        Parameters
        ----------
        pzeta_array
            The $P_\zeta$ values, *in Normalized Units* in which to search for critical points and
            boundary extrema. It usually makes more sense to normalize `pzeta_array` with respect
            to $\psi_{p, LCFS}$.
        """
        self._r.bifurcation_analysis(
            qfactor=self.machine.qfactor._r,
            current=self.machine.current._r,
            bfield=self.machine.bfield._r,
            efield=self.machine.efield._r,
            pzeta_array=_into_pyarray1f64(pzeta_array),
        )

    def calculate_critical_points(self, pzeta_array: ArrayLike):
        r"""Calculates the Hamiltonian's critical points over the `pzeta_array`.

        The critical points are stored in `#!python self` and can be accessed through
        `#!python self.critical_points`.

        Parameters
        ----------
        pzeta_array
            The $P_\zeta$ values, *in Normalized Units*. It usually makes more sense to normalize
            `pzeta_array` with respect to $\psi_{p, LCFS}$.
        """
        self._r.calculate_critical_points(
            qfactor=self.machine.qfactor._r,
            current=self.machine.current._r,
            bfield=self.machine.bfield._r,
            efield=self.machine.efield._r,
            pzeta_array=_into_pyarray1f64(pzeta_array),
        )

    def calculate_boundary_extrema(self, pzeta_array: ArrayLike):
        r"""Calculates the Hamiltonian's boundary extrema over the `pzeta_array`.

        The critical points are stored in `#!python self` and can be accessed through
        `#!python self.boundary_extrema`.

        Parameters
        ----------
        pzeta_array
            The $P_\zeta$ values, *in Normalized Units*. It usually makes more sense to normalize
            `pzeta_array` with respect to $\psi_{p, LCFS}$.
        """
        self._r.calculate_boundary_extrema(
            qfactor=self.machine.qfactor._r,
            current=self.machine.current._r,
            bfield=self.machine.bfield._r,
            efield=self.machine.efield._r,
            pzeta_array=_into_pyarray1f64(pzeta_array),
        )

    def classify_critical_points(self):
        r"""Classifies the already calculated critical points into one of
        [`CriticalPointKind`][dexter.CriticalPointKind]."""
        self._r.classify_critical_points(
            qfactor=self.machine.qfactor._r,
            current=self.machine.current._r,
            bfield=self.machine.bfield._r,
            efield=self.machine.efield._r,
        )

    def classify_boundary_extrema(self):
        r"""Classifies the already calculated boundary extrema into one of
        [`BoundaryExtremumKind`][dexter.BoundaryExtremumKind]."""
        self._r.classify_critical_points(
            qfactor=self.machine.qfactor._r,
            current=self.machine.current._r,
            bfield=self.machine.bfield._r,
            efield=self.machine.efield._r,
        )

    @property
    def mu(self) -> float:
        return self._r.mu

    @property
    def critical_points(self) -> list[CriticalPoint]:
        return [CriticalPoint._wrap(_point) for _point in self._r.critical_points]

    @property
    def boundary_extrema(self) -> list[BoundaryExtremum]:
        return [BoundaryExtremum._wrap(_point) for _point in self._r.boundary_extrema]

    def _critical_points_pzetas(self) -> Array1:
        r"""Returns an array with the calculated critical points’ `Pζ`.

        The points are visited in order of creation, as in `self.critical_points`.
        """
        return self._r.critical_points_pzetas()

    def _critical_points_energies(self) -> Array1:
        r"""Returns an array with the calculated critical points’ energies.

        The points are visited in order of creation, as in `self.critical_points`.
        """
        return self._r.critical_points_energies()

    def _boundary_extrema_pzetas(self) -> Array1:
        r"""Returns an array with the calculated boundary extrema’s `Pζ`.

        The points are visited in order of creation, as in `self.boundary_extrema`.
        """
        return self._r.boundary_extrema_pzetas()

    def _boundary_extrema_energies(self) -> Array1:
        r"""Returns an array with the calculated boundary extrema’s energies.

        The points are visited in order of creation, as in `self.boundary_extrema`.
        """
        return self._r.boundary_extrema_energies()

    def add_particles(self, obj: Particle | Queue):
        r"""Adds particles to the plane, discarding any previously stored ones.

        At the time only certain particle attributes are stored.

        Parameters
        ----------
        obj
            The particle/queue to extract the data from.
        """
        self._particle_points = _ParticlePoints(obj)

    def clear_particles(self):
        r"""Clears all stored particles."""
        self._particle_points = _ParticlePoints()

    def print_durations(self):
        r"""Prints the durations of the Bifurcation analysis' subroutines."""
        self._r.print_durations()

    def show(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: float | tuple[float, float] = 3,
        particles: bool = True,
        critical_points: bool = True,
        boundary_extrema: bool = True,
        colors: Literal["Orbit", "Cycle", "Confinement", "ThetaDot"] = "Orbit",
        curves: bool = False,
        show: bool = True,
    ) -> tuple[Figure, Axes]:
        r"""Plots the plane with the orbit classification curves.

        Parameters
        ----------
        xlim
            The xaxis limits, normalized to $\psi_{p,wall}$.
        ylim
            The yaxis limits, in $E/\mu$ units. If a float, it sets the yaxis upper limit while
            the lower limit is set to `0`.
        particles
            Whether or not to plot the stored particles' $(E, P_\zeta)$ points.
        critical_points
            Whether or not to plot the stored critical points.
        boundary_extrema
            Whether or not to plot the stored boundary extrema.
        colors
            The coloring method for each particle's $E-P_\zeta$ point:

            + `'Orbit'`: each point is colored according to its orbit type, as calculated from the
               [`classify`][dexter.Particle.classify] routine.
            + `'Cycle'`: cycles through the colors `cbrmk`.
            + `'Confinement'`: colors the orbits depending on whether they are confined or lost.
            + `'ThetaDot'`: colors the orbits depending on the sign of their initial $\dot\theta_0$.
        curves
            Whether or not to plot the analytical curves (parabolas and approximate
            trapped-passing boundary).
        show
            Whether or not to call `plt.show()`.
        """

        fig = plt.figure(layout="constrained", figsize=(6, 4), dpi=150)
        ax = fig.add_subplot()

        match ylim:
            case _ if isinstance(ylim, float | int):
                ymin, ymax = 0, ylim
            case [ymin, ymax]:
                pass
            case _:
                raise RuntimeError("'ylim' must be a float or a 2-tuple of floats")

        psip_last = self.machine.psip_last.value
        mu = self._r.mu

        if self.machine._reg is not None:
            si_ax = ax.twinx()
            min_energy_nu = ymin * mu
            max_energy_nu = ymax * mu
            min_energy_si = (
                self.machine.quantity(min_energy_nu, "NormEnergy").to("keV").m
            )
            max_energy_si = (
                self.machine.quantity(max_energy_nu, "NormEnergy").to("keV").m
            )
            si_ax.set_ybound(min_energy_si, max_energy_si)
            si_ax.set_ylabel(r"$E\ [keV]$")

        PARTICLE_ZORDER = 10
        CURVES_ZORDER = 15
        BOUNDARY_EXTREMA_ZORDER = 20
        CRITICAL_POINTS_ZORDER = 30

        ax.autoscale(False)
        if particles:
            zorder = PARTICLE_ZORDER
            num = len(self._particle_points)
            if num < 100:
                point_size = 10
                zorder = 1000
            elif 100 <= num <= 1000:
                point_size = 5
            else:
                point_size = 1

            match colors:
                case "Orbit":
                    c = self._particle_points.orbit_colors()
                case "Cycle":
                    c = [particle_color(i) for i in range(len(self._particle_points))]
                case "Confinement":
                    orbit_types = self._particle_points.orbit_types()
                    c = [
                        confinement_color(orbit_types[i])
                        for i in range(len(self._particle_points))
                    ]
                case "ThetaDot":
                    theta_dots = self._particle_points.theta_dots()
                    c = [theta_dot_sign_color(theta_dot) for theta_dot in theta_dots]

            ax.scatter(
                self._particle_points.pzetas / psip_last,
                self._particle_points.energies / mu,
                c=c,
                s=point_size,
                zorder=zorder,
            )

        _had_points = False

        if critical_points:
            pzetas = self._critical_points_pzetas() / psip_last
            energies = self._critical_points_energies() / mu
            c = [critical_point_color(p.kind) for p in self.critical_points]
            if len(pzetas) > 0:
                _had_points = True
                # fmt: off
                ax.scatter(pzetas, energies, c=c, s=3, zorder=CRITICAL_POINTS_ZORDER)
                ax.scatter([], [], c=critical_point_color("OpointMin"), s=4, label=r"$\mathcal{O}-point\ (min)$")
                ax.scatter([], [], c=critical_point_color("OpointMax"), s=4, label=r"$\mathcal{O}-point\ (max)$")
                ax.scatter([], [], c=critical_point_color("Xpoint"), s=4, label=r"$\mathcal{X}-point$")
                # fmt: on

        if boundary_extrema:
            pzetas = self._boundary_extrema_pzetas() / psip_last
            energies = self._boundary_extrema_energies() / mu
            c = [boundary_extremum_color(p.kind) for p in self.boundary_extrema]
            if len(pzetas) > 0:
                _had_points = True
                # fmt: off
                ax.scatter(pzetas, energies, c=c, s=2, zorder=BOUNDARY_EXTREMA_ZORDER)
                ax.scatter([], [], c=boundary_extremum_color("Minimum"), s=3, label=r"$Boundary\ (min)$")
                ax.scatter([], [], c=boundary_extremum_color("Maximum"), s=3, label=r"$Boundary\ (max)$")
                # fmt: on

        if curves:
            PARABOLA_XAXIS_DENSITY = 1000

            intercept = ymax * mu
            axis_intercepts = self._r.axis_parabola.horizontal_intercepts(intercept)
            lw_intercepts = self._r.left_wall_parabola.horizontal_intercepts(intercept)
            rw_intercepts = self._r.right_wall_parabola.horizontal_intercepts(intercept)

            axis_span = np.linspace(*axis_intercepts, PARABOLA_XAXIS_DENSITY)
            lw_span = np.linspace(*lw_intercepts, PARABOLA_XAXIS_DENSITY)
            rw_span = np.linspace(*rw_intercepts, PARABOLA_XAXIS_DENSITY)

            axis = self._r.axis_parabola.eval_array(axis_span) / mu
            lw = self._r.left_wall_parabola.eval_array(lw_span) / mu
            rw = self._r.right_wall_parabola.eval_array(rw_span) / mu

            tp_pzeta = self._r.tp_pzeta_values / psip_last  # not always a linspace
            tp_lower = self._r.tp_lower_values / mu
            tp_upper = self._r.tp_upper_values / mu

            CURVES_LINEWIDTH = 3
            MA_COLOR = "xkcd:aqua"
            LW_COLOR = "xkcd:gold"
            RW_COLOR = "xkcd:jade green"
            TP_COLOR = "xkcd:pinkish purple"
            CURVES_ALPHA = 0.5 if curves and _had_points else 1

            ax.plot(
                lw_span / psip_last,
                lw,
                c=LW_COLOR,
                linewidth=CURVES_LINEWIDTH,
                zorder=CURVES_ZORDER,
                label=r"$Left\ Wall$",
                alpha=CURVES_ALPHA,
            )
            ax.plot(
                rw_span / psip_last,
                rw,
                c=RW_COLOR,
                linewidth=CURVES_LINEWIDTH,
                zorder=CURVES_ZORDER,
                label=r"$Right\ Wall$",
                alpha=CURVES_ALPHA,
            )
            ax.plot(
                axis_span / psip_last,
                axis,
                c=MA_COLOR,
                linewidth=CURVES_LINEWIDTH,
                zorder=CURVES_ZORDER,
                label=r"$Magnetic\ Axis$",
                alpha=CURVES_ALPHA,
            )
            ax.plot(
                np.concat((tp_pzeta, tp_pzeta[::-1], [-1])),
                np.concat((tp_lower, tp_upper[::-1], [tp_lower[0]])),
                c=TP_COLOR,
                linewidth=CURVES_LINEWIDTH,
                zorder=CURVES_ZORDER,
                label=r"$Trapped-Passing\ Boundary$",
                alpha=CURVES_ALPHA,
            )

        ax.autoscale(True)
        ax.grid(True)
        ax.set_ylim(ymin, ymax)
        if xlim is None:
            ax.margins(x=0.05)
        else:
            ax.set_xlim(*xlim)
        ax.set_xlabel(r"$P_\zeta/\psi_{p, LCFS}$")
        ax.set_ylabel(r"$E/\mu$")
        ax.legend(loc="upper right", fontsize=8).set_zorder(1e10)

        if show:
            plt.show()

        return fig, ax
