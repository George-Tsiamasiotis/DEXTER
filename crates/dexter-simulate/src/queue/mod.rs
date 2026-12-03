//! Container type for batch handling Particles.

mod initials;
mod pbars;

pub use initials::QueueInitialConditions;

use ndarray::Array1;
use pbars::{ClassifyPbar, ClosePbar, IntegratePbar, IntersectPbar};

use rayon::iter::{IntoParallelRefMutIterator, ParallelIterator};
use std::ops::{Index, Range};
use std::time::Duration;

use dexter_comspace::{EnergyPzetaPlane, EnergyPzetaPosition, OrbitType};
use dexter_machine::Machine;

use crate::{IntegrationStatus, IntersectParams, Particle, SolverParams};

/// Available [`Queue`] routines.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Routine {
    /// [`Queue`] has run the [`Particle::integrate`] routine.
    Integrate,
    /// [`Queue`] has run the [`Particle::intersect`] routine.
    Intersect,
    /// [`Queue`] has run the [`Particle::close`] routine.
    Close,
    /// [`Queue`] has run the [`Particle::classify`] routine.
    Classify,
}

/// A collection of multiple [`Particles`](Particle), constructed from a
/// [`QueueInitialConditions`].
///
/// Offers the ability to batch integrate all the contained particles, using multiple threads.
///
/// + [`Particle::integrate`]
/// + [`Particle::intersect`],
/// + [`Particle::close`]
/// + [`Particle::classify`]
///
/// The number of threads can be set through [`set_num_threads`][`dexter_common::set_num_threads`].
pub struct Queue {
    /// The sets of initial conditions.
    initial_conditions: QueueInitialConditions,
    /// The contained particles.
    particles: Vec<Particle>,
    /// The routines Queue's particles have executed.
    routines: Vec<Routine>,
}

impl Queue {
    /// Creates a [`Queue`] from a [`QueueInitialConditions`].
    ///
    /// # Example
    ///
    /// Initial conditions in Boozer coordinates.
    /// ```
    /// # use dexter_simulate::*;
    /// use ndarray::*;
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &MagneticFluxArray::Toroidal(array![0.15, 0.3]),
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-3, 2e-3],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let queue = Queue::new(&initial_conditions);
    /// # Ok::<_, SimulationError>(())
    /// ```
    ///
    /// # Example
    ///
    /// Initial conditions in Mixed coordinates.
    /// ```
    /// # use dexter_simulate::*;
    /// # use ndarray::*;
    /// let initial_conditions = QueueInitialConditions::mixed(
    ///     &[0.0, 0.1],
    ///     &MagneticFluxArray::Poloidal(array![0.15, 0.3]),
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[-0.025, -0.027],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let queue = Queue::new(&initial_conditions);
    /// # Ok::<_, SimulationError>(())
    /// ```
    #[must_use]
    pub fn new(initial_conditions: &QueueInitialConditions) -> Self {
        Self {
            initial_conditions: initial_conditions.clone(),
            particles: initial_conditions.to_particles(),
            routines: Vec::new(),
        }
    }

    /// Creates a [`Queue`] from cloning a slice of [`Particles`](Particle).
    ///
    /// The particles do not have to be initialized, but they must be defined on the same coordinate
    /// set (boozer/mixed).
    ///
    /// # Panics
    ///
    /// Panics if the slice is empty.
    ///
    /// # Example
    ///
    /// Initial conditions in Mixed coordinates.
    /// ```
    /// # use dexter_simulate::*;
    /// let psit0 = MagneticFlux::Toroidal(0.02);
    /// let initial1 = InitialConditions::mixed(0.0, psit0, 1.0, 0.0, 0.0, 0.0);
    /// let initial2 = InitialConditions::mixed(0.0, psit0, 2.0, 0.0, 0.1, 0.0);
    /// let particle1 = Particle::new(&initial1);
    /// let particle2 = Particle::new(&initial2);
    ///
    /// let queue = Queue::from_particles(&[particle1, particle2]);
    ///
    /// assert_eq!(initial1.theta0(), queue[0].initial_conditions().theta0());
    /// assert_eq!(initial2.theta0(), queue[1].initial_conditions().theta0());
    /// # Ok::<_, SimulationError>(())
    /// ```
    #[must_use]
    pub fn from_particles(particles: &[Particle]) -> Self {
        assert!(!particles.is_empty(), "Particle slice cannot be empty");
        Self {
            initial_conditions: QueueInitialConditions::from_particles(particles),
            particles: particles.to_vec(),
            routines: Vec::new(),
        }
    }
}

impl Queue {
    /// Pushes a `Routine` unless it is already contained in `self.routines`.
    ///
    /// Often more than one routine is run, e.g. `classify` and `close`.
    fn push_routine(&mut self, routine: Routine) {
        if !self.routines.contains(&routine) {
            self.routines.push(routine);
        }
    }

    /// Finalizes the initial conditions of all contained particles (See
    /// [`Particle::finalize_initial_conditions`]).
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.6);
    /// # let qfactor = ParabolicQfactor::new(1.1, 4.2, lcfs);
    /// # let current = LarCurrent;
    /// # let bfield = LarBfield;
    /// # let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();
    /// let particle_count = 1_000;
    /// let psit0s_values =
    ///     machine.qfactor().psit_last().value() * Array1::linspace(0.001, 0.5, particle_count);
    ///
    /// let initial_conditions = QueueInitialConditions::mixed(
    ///     &Array1::zeros(particle_count).to_vec(),
    ///     &MagneticFluxArray::Toroidal(psit0s_values),
    ///     &Array1::ones(particle_count).to_vec(),
    ///     &Array1::zeros(particle_count).to_vec(),
    ///     &Array1::from_elem(particle_count, 0.5*machine.psip_last().value()).to_vec(),
    ///     &Array1::from_elem(particle_count, 7e-6).to_vec(),
    /// )?;
    ///
    /// let mut queue = Queue::new(&initial_conditions);
    /// queue.finalize_initial_conditions(machine);
    ///
    /// // TODO: filter example
    ///
    /// # Ok::<_, SimulationError>(())
    /// ```
    pub fn finalize_initial_conditions(&mut self, machine: Machine) {
        self.particles.iter_mut().for_each(|particle| {
            particle.finalize_initial_conditions(machine);
        });
    }

    /// Integrates all the contained particles for a specific time interval.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_machine::{Interpolation1dType::Akima, Interpolation2dType::Bicubic};
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// let path = PathBuf::from("./netcdf.nc");
    /// let qfactor = NcQfactorBuilder::new(&path, Akima).build()?;
    /// let lcfs = qfactor.psit_last();
    /// let current = NcCurrentBuilder::new(&path, Akima).build()?;
    /// let bfield = NcBfieldBuilder::new(&path, Bicubic).build()?;
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 1, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_perturbation(&perturbation)
    ///     .build();
    ///
    /// let psit0s = MagneticFluxArray::Toroidal(array![0.15, 0.3]);
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &psit0s,
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-4, 2e-4],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    /// queue.integrate(machine, (0.0, 1e3), &SolverParams::default());
    /// # Ok::<_, SimulationError>(())
    /// ```
    pub fn integrate(&mut self, machine: Machine, teval: (f64, f64), solver_params: &SolverParams) {
        let pbar = IntegratePbar::new(self);
        pbar.print_prelude();
        pbar.print_stats();

        self.particles.par_iter_mut().for_each(|particle| {
            particle.integrate(machine, teval, solver_params);
            pbar.inc(particle.integration_status());
            pbar.print_stats();
        });
        pbar.finish();

        self.push_routine(Routine::Integrate);
    }

    /// Integrates all the contained particles, calculating their intersections with a constant θ or ζ surface.
    ///
    /// Otherwise known as a `Poincare map`.
    ///
    /// The intersection surface, angle, and number of turns are configured with the helper struct [`IntersectParams`].
    ///
    /// # Note
    ///
    /// The [`SolverParams`]'s `store` field is ignored.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// let lcfs = MagneticFlux::Toroidal(0.6);
    /// let qfactor = ParabolicQfactor::new(1.1, 4.2, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 1, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_perturbation(&perturbation)
    ///     .build();
    ///
    /// let psit0s = MagneticFluxArray::Toroidal(array![0.15, 0.3]);
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &psit0s,
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-4, 2e-4],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    /// let intersect_params = IntersectParams::new(
    ///     Intersection::ConstTheta,
    ///     0.0,
    ///     10,
    ///     Directionality::Initial,
    /// );
    /// queue.intersect(machine, &intersect_params, &SolverParams::default());
    /// # Ok::<_, SimulationError>(())
    /// ```
    #[doc(alias = "poincare_map")]
    pub fn intersect(
        &mut self,
        machine: Machine,
        intersect_params: &IntersectParams,
        solver_params: &SolverParams,
    ) {
        let pbar = IntersectPbar::new(self, intersect_params);
        pbar.print_prelude();
        pbar.print_stats();

        self.particles.par_iter_mut().for_each(|particle| {
            particle.intersect(machine, intersect_params, solver_params);
            pbar.inc(particle.integration_status());
            pbar.print_stats();
        });
        pbar.finish();

        self.push_routine(Routine::Intersect);
    }

    /// Integrates all the contained particles for a specific number of periods and calculates
    /// their frequencies.
    ///
    /// # Note
    ///
    /// + This routine only uses the axisymmetric system, ignoring the Perturbation.
    /// + If `solver_params.store == false`, only the initial state and the last step are stored.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// let lcfs = MagneticFlux::Toroidal(0.06);
    /// let qfactor = ParabolicQfactor::new(1.1, 4.2, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();
    ///
    /// let psip0s = MagneticFluxArray::Poloidal(array![0.15, 0.3]);
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &psip0s,
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-5, 1e-5],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    /// dbg!(&queue);
    /// queue.close(machine, 1, &SolverParams::default());
    /// # Ok::<_, SimulationError>(())
    /// ```
    pub fn close(&mut self, machine: Machine, periods: usize, solver_params: &SolverParams) {
        let pbar = ClosePbar::new(self);
        pbar.print_prelude();
        pbar.print_stats();

        self.particles.par_iter_mut().for_each(|particle| {
            particle.close(machine, periods, solver_params);
            pbar.inc(particle.integration_status());
            pbar.print_stats();
        });
        pbar.finish();

        self.push_routine(Routine::Close);
    }

    /// Classifies all the contained particles' orbits. using their position on the (E, Pζ, μ=const)
    /// plane without integrating.
    ///
    /// # Note
    ///
    /// This method follows [`R. B. White`]'s rules for classifying orbits. it only works for
    /// up-down symmetric equilibria with a radial electric field.
    ///
    /// See [`EnergyPzetaPlane`] diagram for the different orbit types.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// let lcfs = MagneticFlux::Toroidal(0.6);
    /// let qfactor = ParabolicQfactor::new(1.1, 4.2, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();
    ///
    /// let psip0s = MagneticFluxArray::Poloidal(array![0.15, 0.3]);
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &psip0s,
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-4, 2e-4],
    ///     &[7e-6, 7e-6],
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    /// queue.classify(machine);
    /// # Ok::<_, SimulationError>(())
    /// ```
    pub fn classify(&mut self, machine: Machine) {
        let pbar = ClassifyPbar::new(self);
        pbar.print_prelude();

        self.particles.par_iter_mut().for_each(|particle| {
            particle.classify(machine);
            pbar.inc(&particle.orbit_type());
            pbar.print_stats();
        });
        pbar.finish();

        self.push_routine(Routine::Classify);
    }

    /// Classifies all the contained particles' orbits. using their position on the (E, Pζ, μ=const)
    /// plane without integrating.
    ///
    /// This method is an optimization to [`Self::classify`]. Since the most common scenario is to
    /// classify particles with the same `μ`, we can generate the `EnergyPzetaPlane` only once
    /// and use it for all particles. This improves performance by 5-8 times.
    ///
    /// # Note
    ///
    /// This method is experimental. It is exact for LAR equilibria and approximately correct for
    /// tokamak equilibria, depending on how shaped they are.
    ///
    /// # Panics
    ///
    /// Panics if not every initial `μ` is equal with the others.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// let lcfs = MagneticFlux::Toroidal(0.6);
    /// let qfactor = ParabolicQfactor::new(1.1, 4.2, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();
    ///
    /// let psip0s = MagneticFluxArray::Poloidal(array![0.15, 0.3]);
    /// let initial_conditions = QueueInitialConditions::boozer(
    ///     &[0.0, 0.1],
    ///     &psip0s,
    ///     &[0.0, 0.1],
    ///     &[0.0, 0.0],
    ///     &[1e-4, 2e-4],
    ///     &[7e-6, 7e-6], // must all be equal
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    /// queue.classify_common_mu(machine);
    /// # Ok::<_, SimulationError>(())
    /// ```
    #[expect(clippy::float_cmp, reason = "we need bit-to-bit equivalence")]
    pub fn classify_common_mu(&mut self, machine: Machine) {
        let mus = self.initial_conditions.mu_array();
        let mu = mus
            .first()
            .expect("Queue cannot be instantiated with empty arrays");
        assert!(
            mus.iter().all(|_mu| _mu == mu),
            "All initial `mu0` must be equal"
        );

        let plane = EnergyPzetaPlane::from_mu(machine, *mu);

        let pbar = ClassifyPbar::new(self);
        pbar.print_prelude();

        self.particles.par_iter_mut().for_each(|particle| {
            particle._classify(machine, Some(&plane));
            pbar.inc(&particle.orbit_type());
            pbar.print_stats();
        });
        pbar.finish();

        self.push_routine(Routine::Classify);
    }
}

/// Slicing.
impl Queue {
    /// Iterates through `self`'s particles, keeping only the ones with an initial `Pζ` within the
    /// given `span`, discarding the rest.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_simulate::*;
    /// # use std::path::PathBuf;
    /// # use ndarray::*;
    /// #
    /// let num = 11;
    /// let psip0s = MagneticFluxArray::Poloidal(Array1::linspace(0.0, 0.5, num));
    /// let initial_conditions = QueueInitialConditions::mixed(
    ///     &Array1::zeros(num).to_vec(),
    ///     &psip0s,
    ///     &Array1::zeros(num).to_vec(),
    ///     &Array1::zeros(num).to_vec(),
    ///     &Array1::linspace(0.0, 1.0, num).to_vec(), // Pζ = 0.0, 0.1, ..., 0.9, 1.0
    ///     &Array1::zeros(num).to_vec(),
    /// )?;
    /// let mut queue = Queue::new(&initial_conditions);
    ///
    /// queue.retain_pzeta(0.45..0.64); // Only Pζ = 0.5 and Pζ = 0.6 remain
    /// assert_eq!(queue.particle_count(), 2);
    ///
    /// # Ok::<_, SimulationError>(())
    /// ```
    pub fn retain_pzeta(&mut self, span: Range<f64>) {
        self.particles.retain(|particle| {
            particle
                .initial_conditions()
                .pzeta0()
                .is_some_and(|pzeta| span.contains(&pzeta))
        });
    }

    /// Iterates through `self`'s particles, keeping only the ones with an initial energy within the
    /// given `span`, discarding the rest.
    pub fn retain_energy(&mut self, span: Range<f64>) {
        self.particles.retain(|particle| {
            particle
                .initial_energy()
                .is_some_and(|energy| span.contains(&energy))
        });
    }

    /// Iterates through `self`'s particles, keeping only the ones that have successfully completed
    /// the [`close`][Particle::close] routine (particles with
    /// [`IntegrationStatus::ClosedPeriods`]). The *number* of the closed periods is ignored.
    pub fn retain_closed(&mut self) {
        self.particles.retain(|particle| {
            matches!(
                particle.integration_status(),
                IntegrationStatus::ClosedPeriods(..)
            )
        });
    }

    /// Iterates through `self`'s particles, keeping only the ones with an [`EnergyPzetaPosition`]
    /// that matches an element of `positions`.
    pub fn retain_energy_pzeta_positions(&mut self, positions: &[EnergyPzetaPosition]) {
        self.particles.retain(|particle| {
            let mut keep = false;
            for pos in positions {
                if particle.energy_pzeta_position() == *pos {
                    keep = true;
                    break;
                }
            }
            keep
        });
    }

    /// Iterates through `self`'s particles, keeping only the ones with an [`OrbitType`]
    /// that matches an element of `orbit_types`.
    pub fn retain_orbit_types(&mut self, orbit_types: &[OrbitType]) {
        self.particles.retain(|particle| {
            let mut keep = false;
            for typ in orbit_types {
                if particle.orbit_type() == *typ {
                    keep = true;
                    break;
                }
            }
            keep
        });
    }

    /// Iterates through `self`'s particles, discarding the ones with an [`EnergyPzetaPosition`]
    /// that matches an element of `positions`.
    pub fn discard_energy_pzeta_positions(&mut self, positions: &[EnergyPzetaPosition]) {
        self.particles.retain(|particle| {
            let mut keep = true;
            for pos in positions {
                if particle.energy_pzeta_position() == *pos {
                    keep = false;
                    break;
                }
            }
            keep
        });
    }

    /// Iterates through `self`'s particles, discarding the ones with an [`OrbitType`]
    /// that matches an element of `orbit_types`.
    pub fn discard_orbit_types(&mut self, orbit_types: &[OrbitType]) {
        self.particles.retain(|particle| {
            let mut keep = true;
            for typ in orbit_types {
                if particle.orbit_type() == *typ {
                    keep = false;
                    break;
                }
            }
            keep
        });
    }

    /// Iterates through `self`'s' particles, discarding the ones [`classified`][Self::classify] as
    /// [`CoPassingLost`][OrbitType::CoPassingLost],
    /// [`CuPassingLost`][OrbitType::CuPassingLost], or
    /// [`TrappedLost`][OrbitType::TrappedLost].
    pub fn discard_lost(&mut self) {
        use OrbitType::*;
        self.discard_orbit_types(&[CoPassingLost, CuPassingLost, TrappedLost]);
    }
}

/// Getters.
impl Queue {
    /// Returns a reference to the [`Queue`]'s [`QueueInitialConditions`].
    #[must_use]
    pub fn initial_conditions(&self) -> &QueueInitialConditions {
        &self.initial_conditions
    }

    /// Returns the [`Routine`]s the `Queue` has executed.
    #[must_use]
    pub fn routines(&self) -> &[Routine] {
        &self.routines
    }

    /// Returns the [`Queue`]'s number of contained [`Particle`]s.
    #[must_use]
    pub fn particle_count(&self) -> usize {
        self.particles.len()
    }

    /// Returns a reference to the stored [`Vec<Particle>`].
    #[must_use]
    pub fn particles(&self) -> &[Particle] {
        &self.particles
    }

    /// Returns an [`Array1`] with all the particles' calculated **initial** `dot(θ)`.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles whose `dot(θ)` has not been calculated, the corresponding element is
    /// replaced with NaN.
    #[must_use]
    pub fn theta_dot_array(&self) -> Array1<f64> {
        Array1::from_iter(self.particles.iter().map(|particle| {
            particle
                .initial_conditions()
                .theta_dot0()
                .unwrap_or(f64::NAN)
        }))
    }

    /// Returns an [`Array1`] with all the particles' calculated **initial** `Pζ`.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles whose energies have not been calculated, the corresponding element is
    /// replaced with NaN.
    #[must_use]
    pub fn pzeta_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.initial_conditions().pzeta0().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with all the particles' calculated **initial** energies.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles whose energies have not been calculated, the corresponding element is
    /// replaced with NaN.
    #[must_use]
    pub fn energy_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.initial_energy().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with all the particles' calculated relative standard deviations.
    ///
    /// The relative variance is defined as `σ/μ`, where `σ` the standard deviation and `μ` the mean
    /// energy value.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles whose energies have not been calculated, the corresponding element is
    /// replaced with NaN.
    #[must_use]
    pub fn energy_rsd_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.energy_rsd().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with the number of steps each particle has taken.
    ///
    /// Particles are visited in order of instantiation.
    #[must_use]
    pub fn steps_taken_array(&self) -> Array1<usize> {
        Array1::from_iter(self.particles.iter().map(Particle::steps_taken))
    }

    /// Returns an [`Array1`] with the number of steps each particle has stored.
    ///
    /// Particles are visited in order of instantiation.
    #[must_use]
    pub fn steps_stored_array(&self) -> Array1<usize> {
        Array1::from_iter(self.particles.iter().map(Particle::steps_stored))
    }

    /// Returns an [`Array1`] with all the particles' calculated `ωθ`.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles where the [`Particle::close()`] failed, the corresponding element is
    /// replaced with `NaN`.
    #[must_use]
    pub fn omega_theta_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.omega_theta().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with all the particles' calculated `ωζ`.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles where the [`Particle::close()`] failed, the corresponding element is
    /// replaced with `NaN`.
    #[must_use]
    pub fn omega_zeta_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.omega_zeta().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with all the particles' calculated `qkinetic`.
    ///
    /// Particles are visited in order of instantiation.
    ///
    /// For particles where the [`Particle::close()`] failed, the corresponding element is
    /// replaced with `NaN`.
    #[must_use]
    pub fn qkinetic_array(&self) -> Array1<f64> {
        Array1::from_iter(
            self.particles
                .iter()
                .map(|particle| particle.qkinetic().unwrap_or(f64::NAN)),
        )
    }

    /// Returns an [`Array1`] with all the particles' routine durations.
    ///
    /// Particles are visited in order of instantiation.
    #[must_use]
    pub fn durations(&self) -> Array1<Duration> {
        Array1::from_iter(self.particles.iter().map(Particle::duration))
    }
}

impl Index<usize> for Queue {
    type Output = Particle;

    fn index(&self, index: usize) -> &Self::Output {
        self.particles.index(index)
    }
}

impl std::fmt::Debug for Queue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Queue")
            .field("Number of particles", &self.particles.len())
            .field("Routines executed", &self.routines)
            .finish()
    }
}
