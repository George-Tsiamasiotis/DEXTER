//! Representation of a total perturbation, a sum of multiple modes.

use crate::{DynMode, EvalError, MagneticFlux, ModeCache};

/// Reference to a vector of [`DynMode`] objects.
pub type DynModes = Vec<DynMode>;

/// The kind of the perturbation, depending on the number and kind of the comprising modes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PerturbationKind {
    /// Zero perturbation.
    Zero,
    /// Single, time-independent mode (ω=0).
    SingleTimeIndependent,
    /// Single, time-dependent mode.
    SingleTimeDependent,
    /// More than one modes.
    Many,
}

/// A sum of an arbitrary number of [`Modes`](crate::Mode).
///
/// It has the general form `Σ{α(n,m)(ψ, θ, ζ, t)}`, where `α(n,m)` the different modes.
///
/// The time-dependent modes are accompanied by an induced electric potential `Σ{φ(n,m)(ψ, θ, ζ, t)}`.
///
/// Evaluation methods return the sum of the every corresponding evaluation method in each mode.
///
/// The modes are stored in the same order as passed on [`Perturbation::new`].
#[non_exhaustive]
pub struct Perturbation {
    /// Vector containing the [`Mode`] objects.
    modes: DynModes,
    /// The kind of perturbation.
    kind: PerturbationKind,
}

impl Perturbation {
    /// Returns a Perturbation without any modes, corresponding to an unperturbed state.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let perturbation = Perturbation::zero();
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub const fn zero() -> Self {
        Self {
            modes: vec![],
            kind: PerturbationKind::Zero,
        }
    }
}

impl Perturbation {
    /// Creates a new Perturbation from an arbitrary number of modes of any type.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// // from analytical flute modes
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    ///
    /// // from numerical flute modes
    /// let path = PathBuf::from("./netcdf.nc");
    /// let typ = Interpolation1dType::Cubic;
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(NcFluteModeBuilder::new(&path, typ, 2, 1).build()?),
    ///     Box::new(NcFluteModeBuilder::new(&path, typ, 2, 2).build()?),
    ///     Box::new(NcFluteModeBuilder::new(&path, typ, 3, 1).build()?),
    ///     Box::new(NcFluteModeBuilder::new(&path, typ, 3, 2).build()?),
    /// ]);
    ///
    /// // Or any combination of the two
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(NcFluteModeBuilder::new(&path, typ, 2, 1).build()?),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 19, 30, 0.0)),
    /// ]);
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn new(modes: Vec<DynMode>) -> Self {
        use PerturbationKind::*;
        let kind = match modes.len() {
            0 => Zero,
            1 if modes[0].omega() == 0.0 => SingleTimeIndependent,
            1 => SingleTimeDependent,
            _ => Many,
        };
        Self { modes, kind }
    }

    /// Returns the number of the contained modes.
    #[must_use]
    pub fn len(&self) -> usize {
        self.modes.len()
    }

    #[must_use]
    /// Returns true if the perturbation is zero.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// If the perturbation is comprised of a single mode, it is returned wrapped in [`Some`].
    #[must_use]
    pub fn single(&self) -> Option<&DynMode> {
        use PerturbationKind::*;
        match self.kind {
            SingleTimeIndependent | SingleTimeDependent => self.modes.first(), // is some
            _ => None,
        }
    }

    /// Returns a reference to the contained modes.
    ///
    /// The modes are stored in the same order as passed on [`Perturbation::new`].
    #[must_use]
    pub fn modes(&self) -> &[DynMode] {
        &self.modes
    }

    /// Returns the `kind` of the perturbation.
    #[must_use]
    pub fn kind(&self) -> PerturbationKind {
        self.kind
    }

    /// Generates a [`Vec`] of the corresponding caching objects.
    ///
    /// The vec has the same length as the `modes` vec, and should be used for evaluations.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches: Box<[ModeCache]> = perturbation.generate_caches();
    /// assert_eq!(perturbation.len(), caches.len());
    ///
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let p_of_psit = perturbation.eval_as(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    #[must_use]
    pub fn generate_caches(&self) -> Box<[ModeCache]> {
        vec![ModeCache::default(); self.len()].into_boxed_slice()
    }
}

/// Evaluations.
impl Perturbation {
    /// Calculates the Perturbation's value as a function of `(ψ, θ, ζ, t)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let ms_of_psit = perturbation.eval_as(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_as(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, mode) = tuple;
                mode.eval_a(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the Perturbation's derivative with respect to `ψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dms_dpsip = perturbation.eval_das_dflux(psip, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_das_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, mode) = tuple;
                mode.eval_da_dflux(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the Perturbation's derivative with respect to `θ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dms_theta = perturbation.eval_das_dtheta(psip, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_das_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, mode) = tuple;
                mode.eval_da_dtheta(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the Perturbation's derivative with respect to `ζ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let dms_dzeta = perturbation.eval_das_dzeta(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_das_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, mode) = tuple;
                mode.eval_da_dzeta(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the Perturbation's derivative with respect to `t`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dms_dt = perturbation.eval_das_dt(psip, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_das_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_da_dt(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the value of the Perturbation's induced electric potential.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let phis_of_psit = perturbation.eval_phis(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_phis(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_phi(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the derivative of the Perturbation's induced electric potential with respect to `ψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dphis_dflux = perturbation.eval_dphis_dflux(psip, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_dphis_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_dphi_dflux(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the derivative of the Perturbation's induced electric potential with respect to `θ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let dphis_dtheta = perturbation.eval_dphis_dtheta(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_dphis_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_dphi_dtheta(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the derivative of the Perturbation's induced electric potential with respect to `ζ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dphis_dzeta = perturbation.eval_dphis_dzeta(psip, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_dphis_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_dphi_dzeta(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }

    /// Calculates the derivative of the Perturbation's induced electric potential with respect to `t`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if any of the evaluations fail for any reason.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let perturbation = Perturbation::new(vec![
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
    ///     Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    /// ]);
    /// let mut caches = perturbation.generate_caches();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let dphis_dt = perturbation.eval_dphis_dt(psit, 3.14, 3.14, 0.0, &mut caches)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn eval_dphis_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        caches: &mut [ModeCache],
    ) -> Result<f64, EvalError> {
        self.modes
            .iter()
            .enumerate()
            .try_fold(0.0, |accumulator, tuple| {
                let (index, modes) = tuple;
                modes
                    .eval_dphi_dt(flux, theta, zeta, t, &mut caches[index])
                    .map(|val| accumulator + val)
            })
    }
}

impl<Idx> std::ops::Index<Idx> for Perturbation
where
    Idx: std::slice::SliceIndex<[DynMode], Output = DynMode>,
{
    type Output = DynMode;

    fn index(&self, index: Idx) -> &Self::Output {
        &self.modes[index]
    }
}

impl std::fmt::Debug for Perturbation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Perturbation")
            .field("type", &self.kind)
            .field("number of modes", &self.len())
            .finish()
    }
}

#[cfg(test)]
mod perturbation_evals {
    use approx::assert_relative_eq;
    use dexter_common::Interpolation1dType::Cubic;
    use ndarray::Array1;
    use std::path::PathBuf;

    use crate::MagneticFlux::Toroidal;
    use crate::extract::TEST_NETCDF_PATH;
    use crate::*;

    use super::*;

    const LCFS: MagneticFlux = Toroidal(0.45);
    const QFACTOR: UnityQfactor = UnityQfactor::new(LCFS);
    const CURRENT: LarCurrent = LarCurrent;
    const BFIELD: LarBfield = LarBfield;

    #[rustfmt::skip]
    fn _test_time_independent_terms(per: &Perturbation, flux: MagneticFlux) {
        let mut c = per.generate_caches();
        let (theta, zeta, t) = (1.0, 2.0, 3.0);
        assert_eq!(per.eval_phis(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dflux(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dtheta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dzeta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dt(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    }

    fn create_flute_mode_perturbation() -> Perturbation {
        let lcfs = Toroidal(0.45);
        let per = Perturbation::new(vec![
            Box::new(StaticFluteMode::new(1.0, lcfs, 2, 3, 4.0)),
            Box::new(StaticFluteMode::new(5.0, lcfs, 6, 7, 8.0)),
            Box::new(StaticFluteMode::new(9.0, lcfs, 1, 2, 3.0)),
        ]);
        assert_eq!(per.kind, PerturbationKind::Many);
        per
    }

    #[rustfmt::skip]
    fn create_nc_flute_mode_perturbation() -> Perturbation {
        let path = PathBuf::from(TEST_NETCDF_PATH);
        let per = Perturbation::new(vec![
            Box::new(NcFluteModeBuilder::new(&path, Cubic, 2, 1).build().unwrap()),
            Box::new(NcFluteModeBuilder::new(&path, Cubic, 2, 1).build().unwrap()),
            Box::new(NcFluteModeBuilder::new(&path, Cubic, 2, 1).build().unwrap()),
        ]);
        assert_eq!(per.kind(), PerturbationKind::Many);
        per
    }

    #[test]
    fn empty_perturbation() {
        let per = Perturbation::zero();
        let c = &mut per.generate_caches();
        assert_eq!(per.kind(), PerturbationKind::Zero);
        assert_eq!(per.len(), 0);
        assert!(per.is_empty());
        let (p, t) = (Toroidal(0.01), 0.0); // Not used
        assert_eq!(per.eval_as(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_das_dflux(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_das_dtheta(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_das_dzeta(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_das_dt(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        _test_time_independent_terms(&per, p);
    }

    #[test]
    fn single_time_independent_mode() {
        let lcfs = Toroidal(0.45);
        let per = Perturbation::new(vec![Box::new(StaticFluteMode::new(1.0, lcfs, 2, 3, 4.0))]);
        assert_eq!(per.kind, PerturbationKind::SingleTimeIndependent);
    }

    #[test]
    fn single_time_dependent_mode() {
        let machine = MachineBuilder::new(&QFACTOR, &CURRENT, &BFIELD).build();
        let num = 10;
        let psits = Array1::linspace(0.0, LCFS.value(), num);
        let flux_array = MagneticFluxArray::Toroidal(psits.clone());
        let (m, n, omega) = (3, 2, 1e-3);
        let mode = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega)
            .build(machine)
            .unwrap();
        let per = Perturbation::new(vec![Box::new(mode)]);
        assert_eq!(per.kind, PerturbationKind::SingleTimeDependent);
    }

    #[test]
    #[rustfmt::skip]
    fn cos_perturbation_evals() {
        let per = create_flute_mode_perturbation();
        let c = &mut per.generate_caches();
        let (p, theta, zeta, t) = (Toroidal(0.2), 3.0, 5.0, 7.0); // Not used
        let eps = 1e-10;
        assert_relative_eq!(per.eval_as(p, theta, zeta, t, c).unwrap(), -1.12545528061367, epsilon = eps);
        assert_relative_eq!(per.eval_das_dflux(p, theta, zeta, t, c).unwrap(), -2.81363820153418, epsilon = eps);
        assert_relative_eq!(per.eval_das_dtheta(p, theta, zeta, t, c).unwrap(), -5.35093895152283, epsilon = eps);
        assert_relative_eq!(per.eval_das_dzeta(p, theta, zeta, t, c).unwrap(), 8.77612675930053, epsilon = eps);
        _test_time_independent_terms(&per, p);
    }

    #[test]
    #[rustfmt::skip]
    fn nc_perturbation_evals() {
        let per = create_nc_flute_mode_perturbation();
        let c = &mut per.generate_caches();
        let (p, t) = (Toroidal(0.01), 0.0); // Not used
        assert!(per.eval_as(p, 10.0, 20.0, t, c).unwrap().is_finite());
        assert!(per.eval_das_dflux(p, 10.0, 20.0, t, c).unwrap().is_finite());
        assert!(per.eval_das_dtheta(p, 10.0, 20.0, t, c).unwrap().is_finite());
        assert!(per.eval_das_dzeta(p, 10.0, 20.0, t, c).unwrap().is_finite());
        assert!(per.eval_das_dt(p, 10.0, 20.0, t, c).unwrap().is_finite());
        assert_eq!(per.eval_phis(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dflux(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dtheta(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dzeta(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        assert_eq!(per.eval_dphis_dt(p, 10.0, 20.0, t, c).unwrap(), 0.0);
        _test_time_independent_terms(&per, p);
    }

    #[test]
    #[allow(unused_results)]
    fn perturbation_cache() {
        let per = create_flute_mode_perturbation();
        let mut c = per.generate_caches();
        let (p, t) = (Toroidal(0.01), 0.0); // Not used

        c.iter().for_each(|cache| {
            assert_eq!(cache.hits(), 0);
            assert_eq!(cache.misses(), 0);
        });

        per.eval_as(p, 10.0, 20.0, t, &mut c).unwrap();

        c.iter().for_each(|cache| {
            assert_eq!(cache.hits(), 0);
            assert_eq!(cache.misses(), 1);
        });

        per.eval_as(p, 10.0, 20.0, t, &mut c).unwrap();

        c.iter().for_each(|cache| {
            assert_eq!(cache.hits(), 1);
            assert_eq!(cache.misses(), 1);
        });

        per.eval_das_dtheta(p, 10.0, 20.0, t, &mut c).unwrap();
        per.eval_das_dtheta(p, 10.0, 20.0, t, &mut c).unwrap();
        per.eval_das_dzeta(p, 10.0, 20.0, t, &mut c).unwrap();
        per.eval_das_dzeta(p, 10.0, 20.0, t, &mut c).unwrap();

        c.iter().for_each(|cache| {
            assert_eq!(cache.hits(), 5);
            assert_eq!(cache.misses(), 1);
        });
    }
}
