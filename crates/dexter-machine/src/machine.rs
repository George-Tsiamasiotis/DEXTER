//! Definitions of `Machine` and `MachineBuilder`.

use std::ops::Deref;

use crate::{Bfield, Efield, Geometry, Perturbation, Qfactor};
use crate::{FluxCoordinateState, MagneticFlux, MagneticFluxKind, NoEfield};

/// To be used when no perturbation is passed, to avoid calling `unwrap()` every time.
const ZERO_PERTURBATION: &Perturbation = &Perturbation::zero();

/// To be used when no electric field is passed, to avoid calling `unwrap()` every time.
const NO_EFIELD: NoEfield = NoEfield;

/// Used to create a [`Machine`].
///
/// This object only holds **references** to the machine objects.
#[derive(Debug, Clone, Copy)]
#[expect(clippy::missing_docs_in_private_items, reason = "self-explanatory")]
pub struct MachineBuilder<'obj> {
    geometry: Option<&'obj dyn Geometry>,
    qfactor: &'obj dyn Qfactor,
    bfield: &'obj dyn Bfield,
    efield: Option<&'obj dyn Efield>,
    perturbation: Option<&'obj Perturbation>,
}

impl<'obj> MachineBuilder<'obj> {
    /// Creates a new `MachineBuilder` from the machine's q-factor, and magnetic field.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
    /// let bfield = LarBfield;
    ///
    /// let builder = MachineBuilder::new(&qfactor, &bfield);
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn new(qfactor: &'obj dyn Qfactor, bfield: &'obj dyn Bfield) -> Self {
        Self {
            geometry: None,
            qfactor,
            bfield,
            efield: None,
            perturbation: None,
        }
    }

    /// Sets the machine's [`Geometry`] object.
    ///
    /// The [`Geometry`] object is only needed for conversions to and from laboratory coordinates
    /// and is not used in any routines.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let geometry = LarGeometry::new(2.5, 1.75, 0.5);
    /// let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
    /// let bfield = LarBfield;
    ///
    /// let builder = MachineBuilder::new(&qfactor, &bfield)
    ///     .with_geometry(&geometry);
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn with_geometry(mut self, geometry: &'obj dyn Geometry) -> Self {
        self.geometry = Some(geometry);
        self
    }

    /// Sets the machine's [`Efield`] object.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.1);
    /// let qfactor = UnityQfactor::new(lcfs);
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let builder = MachineBuilder::new(&qfactor, &bfield).with_efield(&efield);
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn with_efield(mut self, efield: &'obj dyn Efield) -> Self {
        self.efield = Some(efield);
        self
    }

    /// Sets the machine's [`Perturbation`] object.
    ///
    /// If no perturbation is added, then it is set to [`Perturbation::zero()`].
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let qfactor = UnityQfactor::new(lcfs);
    /// let bfield = LarBfield;
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    ///
    /// let builder = MachineBuilder::new(&qfactor, &bfield).with_perturbation(&perturbation);
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn with_perturbation(mut self, perturbation: &'obj Perturbation) -> Self {
        self.perturbation = Some(perturbation);
        self
    }

    /// Creates a new [`Machine`] with the Builder's configuration.
    ///
    /// # Panics
    ///
    /// This constructor panics of the `qfactor`, `bfield`, `efield` and `perturbation` objects do not
    /// have a common `good` flux coordinate.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let geometry = LarGeometry::new(2.5, 1.75, 0.5);
    /// let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    ///
    /// let machine = MachineBuilder::new(&qfactor, &bfield)
    ///     .with_geometry(&geometry)
    ///     .with_efield(&efield)
    ///     .with_perturbation(&perturbation)
    ///     .build();
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn build(self) -> Machine<'obj> {
        Machine::build(self)
    }
}

/// Container for all information about the magnetic field, geometry and perturbations of a device.
///
/// This object only holds references to the machine objects.
///
/// Should be created with a [`MachineBuilder`].
///
/// # See also
///
/// + [`OwnedMachine`]: Utility type like `Machine`, but **owns** the objects.
#[derive(Debug, Clone, Copy)]
#[expect(clippy::missing_docs_in_private_items, reason = "self-explanatory")]
pub struct Machine<'obj> {
    geometry: Option<&'obj dyn Geometry>,
    qfactor: &'obj dyn Qfactor,
    bfield: &'obj dyn Bfield,
    efield: &'obj dyn Efield,
    perturbation: &'obj Perturbation,
}

impl<'obj> Machine<'obj> {
    /// Constructs a `Machine` from a [`MachineBuilder`].
    ///
    /// # Panics
    ///
    /// This constructor panics of the `qfactor`, `bfield`, `efield` and `perturbation` objects do not
    /// have a common `good` flux coordinate.
    #[must_use]
    pub(crate) fn build(builder: MachineBuilder<'obj>) -> Self {
        let geometry = builder.geometry;
        let qfactor = builder.qfactor;
        let bfield = builder.bfield;
        let efield = builder.efield.unwrap_or(&NO_EFIELD);
        let perturbation = builder.perturbation.unwrap_or(ZERO_PERTURBATION);

        use FluxCoordinateState::*;
        match (
            qfactor.psit_state(),
            bfield.psit_state(),
            efield.psit_state(),
            qfactor.psip_state(),
            bfield.psip_state(),
            efield.psip_state(),
        ) {
            (Good, Good, Good, _, _, _) | (_, _, _, Good, Good, Good) => (),
            _ => {
                panic!("'qfactor', 'bfield' and 'efield' must have a common 'good' flux coordinate")
            }
        };

        Machine {
            geometry,
            qfactor,
            bfield,
            efield,
            perturbation,
        }
    }

    /// Adds a [`Perturbation`] object in the already built `machine`.
    pub fn add_perturbation(&mut self, perturbation: &'obj Perturbation) {
        self.perturbation = perturbation
    }

    /// Sets self's `perturbation` to zero.
    pub fn remove_perturbation(&mut self) {
        self.perturbation = ZERO_PERTURBATION;
    }

    /// Returns the toroidal Last Closed Flux Surface.
    #[must_use]
    pub fn psit_last(&self) -> MagneticFlux {
        self.qfactor.psit_last()
    }

    /// Returns the poloidal Last Closed Flux Surface.
    #[must_use]
    pub fn psip_last(&self) -> MagneticFlux {
        self.qfactor.psip_last()
    }

    /// Returns the [`Good`] if `ψt` is a good coordinate for `self.qfactor()`, `self.bfield()`
    /// `self.efield()` and `self.perturbation()`, else [`Bad`].
    ///
    /// [`Good`]: FluxCoordinateState::Good
    /// [`Bad`]: FluxCoordinateState::Bad
    #[must_use]
    pub fn psit_state(&self) -> FluxCoordinateState {
        use FluxCoordinateState::*;

        // `false` if even one harmonic state is `Bad`
        let mut pertubration_ok = true;
        for index in 0..self.perturbation.len() {
            if self.perturbation[index].psit_state() != Good {
                pertubration_ok = false;
                break;
            }
        }

        if (self.qfactor.psit_state() == Good)
            && (self.bfield.psit_state() == Good)
            && (self.efield.psit_state() == Good)
            && pertubration_ok
        {
            Good
        } else {
            Bad
        }
    }

    /// Returns the [`Good`] if `ψp` is a good coordinate for `self.qfactor()`, `self.bfield()`
    /// `self.efield()` and `self.perturbation()`, else [`Bad`].
    ///
    /// [`Good`]: FluxCoordinateState::Good
    /// [`Bad`]: FluxCoordinateState::Bad
    #[must_use]
    pub fn psip_state(&self) -> FluxCoordinateState {
        use FluxCoordinateState::*;

        // `false` if even one harmonic state is `Bad`
        let mut pertubration_ok = true;
        for index in 0..self.perturbation.len() {
            if self.perturbation[index].psip_state() != Good {
                pertubration_ok = false;
                break;
            }
        }

        if (self.qfactor.psip_state() == Good)
            && (self.bfield.psip_state() == Good)
            && (self.efield.psip_state() == Good)
            && pertubration_ok
        {
            Good
        } else {
            Bad
        }
    }

    /// Returns [`Toroidal`] if `self.psip_state()` is [`Good`], else [`Poloidal`].
    ///
    /// Note that `ψt` is checked first, so if `ψt` is [`Good`], [`Toroidal`] is returned even
    /// if `ψp` is [`Good`] as well.
    ///
    /// By construction of the `Machine` object, it is guaranteed that at least one of the flux
    /// will be [`Good`].
    ///
    /// [`Toroidal`]: MagneticFluxKind::Toroidal
    /// [`Poloidal`]: MagneticFluxKind::Poloidal
    /// [`Good`]: FluxCoordinateState::Good
    #[must_use]
    pub fn good_flux(&self) -> MagneticFluxKind {
        use FluxCoordinateState::*;
        match (self.psit_state(), self.psip_state()) {
            (Good, _) => MagneticFluxKind::Toroidal,
            (_, Good) => MagneticFluxKind::Poloidal,
            _ => unreachable!("states are checked at `Machine::build`"),
        }
    }

    /// Returns the the last closed flux surface of kind `kind`.
    ///
    /// Useful in routines that have already decided which flux they are going to use and need its
    /// value at the last closed flux surface.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
    /// # let bfield = LarBfield;
    /// # let machine = MachineBuilder::new(&qfactor, &bfield).build();
    /// let flux_kind = machine.good_flux();
    /// let last = machine.last(flux_kind);
    ///
    /// assert_eq!(machine.last(MagneticFluxKind::Toroidal), machine.psit_last());
    /// assert_eq!(machine.last(MagneticFluxKind::Poloidal), machine.psip_last());
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn last(&self, kind: MagneticFluxKind) -> MagneticFlux {
        match kind {
            MagneticFluxKind::Toroidal => self.psit_last(),
            MagneticFluxKind::Poloidal => self.psip_last(),
        }
    }

    /// Returns `true` if `kind` is a [`Good`][`FluxCoordinateState::Good`] magnetic flux coordinate.
    #[must_use]
    pub fn is_good_flux(&self, kind: MagneticFluxKind) -> bool {
        match kind {
            MagneticFluxKind::Toroidal => self.psit_state() == FluxCoordinateState::Good,
            MagneticFluxKind::Poloidal => self.psip_state() == FluxCoordinateState::Good,
        }
    }

    /// Returns a reference to the [`Geometry`] object.
    #[must_use]
    pub fn geometry(&self) -> Option<&dyn Geometry> {
        self.geometry
    }

    /// Returns a reference to the [`Qfactor`] object.
    #[must_use]
    pub fn qfactor(&self) -> &dyn Qfactor {
        self.qfactor
    }

    /// Returns a reference to the [`Bfield`] object.
    #[must_use]
    pub fn bfield(&self) -> &dyn Bfield {
        self.bfield
    }

    /// Returns a reference to the [`Efield`] object.
    #[must_use]
    pub fn efield(&self) -> &dyn Efield {
        self.efield
    }

    /// Returns a reference to the [`Perturbation`] object.
    #[must_use]
    pub fn perturbation(&self) -> &Perturbation {
        self.perturbation
    }
}

/// Like [`Machine`], but owns the machine objects.
///
/// This type is mostly intended to be used as a 'fixture' for tests to avoid boilerplate.
#[derive(Debug)]
#[expect(missing_docs, reason = "self-explanatory utility type")]
pub struct OwnedMachine {
    pub geometry: Option<Box<dyn Geometry>>,
    pub qfactor: Box<dyn Qfactor>,
    pub bfield: Box<dyn Bfield>,
    pub efield: Box<dyn Efield>,
    pub perturbation: Box<Perturbation>,
}

impl OwnedMachine {
    /// Creates a new `OwnedMachine` by consuming a [`Qfactor`] and a [`Bfield`].
    #[must_use]
    pub fn new(qfactor: Box<dyn Qfactor>, bfield: Box<dyn Bfield>) -> Self {
        Self {
            geometry: None,
            qfactor,
            bfield,
            efield: Box::new(NoEfield),
            perturbation: Box::new(Perturbation::zero()),
        }
    }

    /// Adds a [`Geometry`] to `self`.
    #[must_use]
    pub fn with_geometry(mut self, geometry: Box<dyn Geometry>) -> Self {
        self.geometry = Some(geometry);
        self
    }

    /// Adds an [`Efield`] to `self`.
    #[must_use]
    pub fn with_efield(mut self, efield: Box<dyn Efield>) -> Self {
        self.efield = efield;
        self
    }

    /// Adds a [`Perturbation`] to `self`.
    #[must_use]
    pub fn with_perturbation(mut self, perturbation: Perturbation) -> Self {
        self.perturbation = Box::new(perturbation);
        self
    }

    /// Creates a [`Machine`] by creating references to self's fields.
    #[must_use]
    pub fn as_ref(&self) -> Machine<'_> {
        Machine {
            geometry: self.geometry(),
            qfactor: self.qfactor(),
            bfield: self.bfield(),
            efield: self.efield(),
            perturbation: self.perturbation(),
        }
    }

    /// Returns a reference to the owned [`Geometry`] object.
    #[must_use]
    pub fn geometry(&self) -> Option<&dyn Geometry> {
        self.geometry.as_deref()
    }

    /// Returns a reference to the owned [`Qfactor`] object.
    #[must_use]
    pub fn qfactor(&self) -> &dyn Qfactor {
        self.qfactor.deref()
    }

    /// Returns a reference to the owned [`Bfield`] object.
    #[must_use]
    pub fn bfield(&self) -> &dyn Bfield {
        self.bfield.deref()
    }

    /// Returns a reference to the owned [`Efield`] object.
    #[must_use]
    pub fn efield(&self) -> &dyn Efield {
        self.efield.deref()
    }

    /// Returns a reference to the owned [`Perturbation`] object.
    #[must_use]
    pub fn perturbation(&self) -> &Perturbation {
        self.perturbation.deref()
    }
}

#[cfg(test)]
mod test {
    use crate::*;

    #[test]
    fn machine_init() {
        let geometry = LarGeometry::new(2.5, 1.75, 0.5);
        let lcfs = geometry.psit_last();
        let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
        let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
        let perturbation = Perturbation::zero();

        let machine = MachineBuilder::new(&qfactor, &LarBfield)
            .with_geometry(&geometry)
            .with_efield(&efield)
            .with_perturbation(&perturbation)
            .build();

        let _: Option<&dyn Geometry> = machine.geometry();
        let _: &dyn Qfactor = machine.qfactor();
        let _: &dyn Bfield = machine.bfield();
        let _: &dyn Efield = machine.efield();
        let _: &Perturbation = machine.perturbation();
    }

    #[test]
    fn owned_machine_init() {
        let geometry = LarGeometry::new(2.5, 1.75, 0.5);
        let lcfs = geometry.psit_last();
        let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
        let bfield = LarBfield;
        let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
        let perturbation = Perturbation::zero();

        let owned_machine = OwnedMachine {
            geometry: Some(Box::new(geometry)),
            qfactor: Box::new(qfactor),
            bfield: Box::new(bfield),
            efield: Box::new(efield),
            perturbation: Box::new(perturbation),
        };

        let _: Option<&dyn Geometry> = owned_machine.geometry();
        let _: &dyn Qfactor = owned_machine.qfactor();
        let _: &dyn Bfield = owned_machine.bfield();
        let _: &dyn Efield = owned_machine.efield();
        let _: &Perturbation = owned_machine.perturbation();

        let machine = owned_machine.as_ref();

        let _: Option<&dyn Geometry> = machine.geometry();
        let _: &dyn Qfactor = machine.qfactor();
        let _: &dyn Bfield = machine.bfield();
        let _: &dyn Efield = machine.efield();
        let _: &Perturbation = machine.perturbation();
    }

    #[test]
    fn owned_machine_new() {
        let geometry = LarGeometry::new(2.5, 1.75, 0.5);
        let lcfs = geometry.psit_last();
        let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.1));
        let bfield = LarBfield;
        let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
        let perturbation = Perturbation::zero();

        let owned_machine = OwnedMachine::new(qfactor.into(), bfield.into())
            .with_geometry(geometry.into())
            .with_efield(efield.into())
            .with_perturbation(perturbation);

        let _: Option<&dyn Geometry> = owned_machine.geometry();
        let _: &dyn Qfactor = owned_machine.qfactor();
        let _: &dyn Bfield = owned_machine.bfield();
        let _: &dyn Efield = owned_machine.efield();
        let _: &Perturbation = owned_machine.perturbation();

        let machine = owned_machine.as_ref();

        let _: Option<&dyn Geometry> = machine.geometry();
        let _: &dyn Qfactor = machine.qfactor();
        let _: &dyn Bfield = machine.bfield();
        let _: &dyn Efield = machine.efield();
        let _: &Perturbation = machine.perturbation();
    }
}
