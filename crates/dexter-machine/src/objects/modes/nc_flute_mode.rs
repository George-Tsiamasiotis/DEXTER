//! Representation of a numerical flute mode.

use std::path::{Path, PathBuf};

use crate::debug_assert_non_negative_flux;
use crate::objects::{FluxCoordinateArray, FluxCoordinateState, extrap_fluxes_and_arrays_to_axis};
use crate::{
    ArrayFluteMode, ArrayFluteModeBuilder, EvalError, Interpolation1dType, LarBfield,
    MachineBuilder, MachineError, MachineObject, MachineType, MagneticFlux, MagneticFluxArray,
    MagneticFluxKind, Mode, ModeCache, UnityQfactor,
};
use crate::{netcdf_path_getter_impl, netcdf_version_getter_impl};

// ===============================================================================================

/// Helper struct to contain static intermediate values used in evaluations.
#[derive(Clone)]
struct IntermediateValues {
    /// The poloidal number `m`, to avoid casting it at every evaluation.
    m: f64,
    /// The toroidal number `n`, to avoid casting it at every evaluation.
    n: f64,
}

/// Defines the calculation method of the phase `φ` in an [`NcFluteMode`].
#[derive(Default, Debug, Clone)]
pub enum PhaseMethod {
    /// Corresponds to `φ = 0`.
    #[default]
    Zero,
    /// Corresponds to `φ = const = the average of all the values of the phase array`.
    Average,
    /// Interpolation over the phase array.
    Interpolation,
    /// Use a custom value for `φ = const`.
    Custom(f64),
}

/// Used to create an [`NcFluteMode`].
#[non_exhaustive]
#[derive(Debug, Clone)]
pub struct NcFluteModeBuilder {
    /// Path to the netCDF file.
    path: PathBuf,
    /// The interpolation type.
    interp_type: Interpolation1dType,
    /// The `θ` frequency number.
    m: i64,
    /// The `θ` frequency number.
    n: i64,
    /// The calculation method of the phase `φ`.
    phase_method: PhaseMethod,
    /// The index of the data point under witch to use the analytical form.
    analytical_threshold_index: usize,
}

impl NcFluteModeBuilder {
    /// Creates a new [`NcFluteModeBuilder`] from a netCDF file at `path`, with spline of
    /// `interp1d_type` interpolation type.
    #[must_use]
    pub fn new(path: &Path, interp_type: Interpolation1dType, m: i64, n: i64) -> Self {
        Self {
            path: path.to_path_buf(),
            interp_type,
            m,
            n,
            phase_method: PhaseMethod::default(),
            analytical_threshold_index: 3,
        }
    }

    /// Sets the phase `φ` calculation method.
    #[must_use]
    pub fn with_phase_method(mut self, method: PhaseMethod) -> Self {
        self.phase_method = method;
        self
    }

    /// Sets the modes's analytical threshold point.
    ///
    /// See [`ArrayFluteModeBuilder::with_analytical_threshold_index`].
    #[must_use]
    pub fn with_analytical_threshold_index(mut self, index: usize) -> Self {
        self.analytical_threshold_index = index;
        self
    }

    /// Creates a new [`NcFluteMode`] with the Builder's configuration.
    ///
    /// # Errors
    ///
    /// Returns an [`MachineError`] if it fails to build the [`NcFluteMode`].
    ///
    /// # Example
    /// ```
    /// # use std::path::PathBuf;
    /// # use dexter_machine::*;
    /// # let path = PathBuf::from("./netcdf.nc");
    /// let typ = Interpolation1dType::Akima;
    /// let mode = NcFluteModeBuilder::new(&path, typ, 3, 2)
    ///     .with_phase_method(PhaseMethod::Interpolation)
    ///     .with_analytical_threshold_index(4)
    ///     .build()?;
    /// # Ok::<_, MachineError>(())
    /// ```
    pub fn build(self) -> Result<NcFluteMode, MachineError> {
        NcFluteMode::build(self)
    }
}

/// Single, time-independent flute mode from a netCDF file.
///
/// The mode has the form of `α(ψ) * cos(nζ-ωθ+β(ψ))`, where `α` and `β` can be expressed as
/// functions of either `ψt` or `ψp`, and are calculated by interpolation over the numerical data.
///
/// The phase `b` calculation can be further configured with the [`PhaseMethod`] helper struct.
///
/// Since the mode is time-independent, the induced electric potential is zero.
///
/// Should be created with an [`NcFluteModeBuilder`].
///
/// # Note
///
/// This type is a wrapper around [`ArrayFluteMode`].
#[non_exhaustive]
#[derive(Clone)]
pub struct NcFluteMode {
    /// Path to the netCDF file.
    path: PathBuf,
    /// netCDF's [`semver::Version`].
    netcdf_version: semver::Version,
    /// The phase calculation method.
    phase_method: PhaseMethod,

    /// The modes's poloidal mode number `m`.
    m: i64,
    /// The modes's toroidal mode number `n`.
    n: i64,

    /// The mode as a function of `ψt`.
    psit_single: Option<ArrayFluteMode>,
    /// The mode as a function of `ψp`.
    psip_single: Option<ArrayFluteMode>,

    /// Static intermediate values.
    intermediate_values: IntermediateValues,
}

impl NcFluteMode {
    /// Constructs an `NcFluteMode` from an [`NcFluteModeBuilder`].
    pub(crate) fn build(builder: NcFluteModeBuilder) -> Result<Self, MachineError> {
        use crate::extract;

        // Make path absolute for display purposes.
        let path = std::path::absolute(builder.path)?;
        let file = extract::open(&path)?;
        let netcdf_version = extract::version(&file)?;

        let mut psit = FluxCoordinateArray::toroidal(&file);
        let mut psip = FluxCoordinateArray::poloidal(&file);
        let (mut alpha_values, mut phase_values) =
            extract::mode_arrays::<f64>(&file, builder.m, builder.n)?;

        if (psit.state() == NoValues) && (psip.state() == NoValues) {
            return Err(MachineError::DataError(
                "netCDF contains no flux coordinate".into(),
            ));
        }

        let needs_patch = psit
            .first()
            .or_else(|| psip.first())
            .is_some_and(|first| first != 0.0);

        if needs_patch {
            extrap_fluxes_and_arrays_to_axis(
                &mut psit,
                &mut psip,
                &mut [&mut alpha_values, &mut phase_values],
                builder.interp_type,
            )?;
        }

        // Phony unused machine, since we set the potential `φ` to `0.0`
        let qfactor = &UnityQfactor::new(MagneticFlux::Toroidal(f64::NAN));
        let phony_machine = MachineBuilder::new(qfactor, &LarBfield).build();

        let build_single = |flux: &MagneticFluxArray| {
            let Some(alpha_values) = alpha_values.as_slice() else {
                unreachable!("array length is checked at extraction")
            };
            let mut _builder =
                ArrayFluteModeBuilder::new(flux, builder.interp_type, builder.m, builder.n, 0.0)
                    .from_alpha_values(alpha_values)
                    .with_constant_phi(0.0)
                    .with_analytical_threshold_index(builder.analytical_threshold_index);

            use PhaseMethod::*;
            _builder = match builder.phase_method {
                Zero => _builder.with_constant_phase(0.0),
                Average => _builder.with_constant_phase(phase_values.mean().unwrap_or(0.0)),
                Interpolation => match phase_values.as_slice() {
                    Some(values) => _builder.with_phase_values(values),
                    None => _builder.with_constant_phase(0.0),
                },
                Custom(value) => _builder.with_constant_phase(value),
            };

            _builder.build(phony_machine)
        };

        /// If `state() == Good` but an error occurs, we must return it
        /// TODO: If `state() == Bad`, the flux array ends up being `None`. The `MachineObject`
        /// implementation should be updated accordingly.
        /// TODO: There might be a better way to do this to avoid cloning.
        use FluxCoordinateState::*;

        let psit_single = match psit.state() {
            Good => Some(build_single(
                &psit.to_magnetic_flux_array().expect("exist"),
            )?),
            _ => None,
        };
        let psip_single = match psip.state() {
            Good => Some(build_single(
                &psip.to_magnetic_flux_array().expect("exist"),
            )?),
            _ => None,
        };

        let intermediate_values = IntermediateValues {
            m: builder.m as f64,
            n: builder.n as f64,
        };

        Ok(Self {
            netcdf_version,
            path,
            phase_method: builder.phase_method,
            m: builder.m,
            n: builder.n,
            psit_single,
            psip_single,
            intermediate_values,
        })
    }

    /// Returns a reference to the inner [`ArrayFluteMode`] of kind `kind`.
    ///
    /// This method is public to be used by the python API.
    ///
    /// # Errors
    ///
    /// This method returns an error if the required single mode could not be created.
    pub fn __get_single__(&self, kind: MagneticFluxKind) -> Result<&ArrayFluteMode, EvalError> {
        match kind {
            MagneticFluxKind::Toroidal => self.psit_single.as_ref().ok_or_else(|| {
                EvalError::UndefinedEvaluation(
                    "NcFluteMode cannot be expressed as a function of 'ψt'".into(),
                )
            }),
            MagneticFluxKind::Poloidal => self.psip_single.as_ref().ok_or_else(|| {
                EvalError::UndefinedEvaluation(
                    "NcFluteMode cannot be expressed as a function of 'ψp'".into(),
                )
            }),
        }
    }

    /// Returns a reference to *one* of the single flute modes.
    ///
    /// This method is public to be used by the python API.
    ///
    /// # Note
    ///
    /// Use this method only when you require a field/method that is the same in both single modes
    /// (e.g. the `α(ψ)` values).
    #[must_use]
    pub fn __get_one_single__(&self) -> &ArrayFluteMode {
        use MagneticFluxKind::*;
        match self
            .__get_single__(Toroidal)
            .or_else(|_| self.__get_single__(Poloidal))
        {
            Ok(single) => single,
            Err(err) => unreachable!("one single flute mode always exists ({err})"),
        }
    }
}

impl MachineObject for NcFluteMode {
    fn machine_type(&self) -> MachineType {
        MachineType::Numerical
    }

    fn psit_state(&self) -> FluxCoordinateState {
        match self.psit_single {
            Some(ref array_flute_mode) => array_flute_mode.psit_state(),
            None => FluxCoordinateState::NoValues,
        }
    }

    fn psip_state(&self) -> FluxCoordinateState {
        match self.psip_single {
            Some(ref array_flute_mode) => array_flute_mode.psip_state(),
            None => FluxCoordinateState::NoValues,
        }
    }
}

impl Mode for NcFluteMode {
    fn m(&self) -> i64 {
        self.m
    }

    fn n(&self) -> i64 {
        self.n
    }

    fn mf64(&self) -> f64 {
        self.intermediate_values.m
    }

    fn nf64(&self) -> f64 {
        self.intermediate_values.n
    }

    fn omega(&self) -> f64 {
        0.0
    }

    fn update_cache(
        &self,
        _: &mut ModeCache,
        _: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
    ) -> Result<(), EvalError> {
        // Handled by the single array flute modes
        Ok(())
    }

    fn eval_amplitude(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?
            .eval_amplitude(flux, cache)
    }

    fn eval_phi_amplitude(&self, flux: MagneticFlux, _: &mut ModeCache) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_phase(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?.eval_phase(flux, cache)
    }

    fn eval_a(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?
            .eval_a(flux, theta, zeta, t, cache)
    }

    fn eval_da_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?
            .eval_da_dflux(flux, theta, zeta, t, cache)
    }

    fn eval_da_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?
            .eval_da_dtheta(flux, theta, zeta, t, cache)
    }

    fn eval_da_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        self.__get_single__(flux.kind())?
            .eval_da_dzeta(flux, theta, zeta, t, cache)
    }

    fn eval_da_dt(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_phi(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_dphi_dflux(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_dphi_dtheta(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_dphi_dzeta(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_dphi_dt(
        &self,
        flux: MagneticFlux,
        _: f64,
        _: f64,
        _: f64,
        _: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }
}

/// Getters.
impl NcFluteMode {
    netcdf_path_getter_impl!();
    netcdf_version_getter_impl!();

    /// Returns the kind of the 1D interpolators.
    #[must_use]
    pub fn interp_type(&self) -> Interpolation1dType {
        self.__get_one_single__().interp_type()
    }

    /// Returns the mode's [`PhaseMethod`].
    ///
    /// Both flux coordinates have the same [`PhaseMethod`].
    #[must_use]
    pub fn phase_method(&self) -> PhaseMethod {
        self.phase_method.clone()
    }

    /// Returns a reference to the toroidal flux' values, if they exist.
    #[must_use]
    pub fn psit_values(&self) -> Option<&[f64]> {
        self.__get_single__(MagneticFluxKind::Toroidal)
            .map(ArrayFluteMode::flux_values)
            .ok()
    }

    /// Returns a reference to the poloidal flux's values, if they exist.
    #[must_use]
    pub fn psip_values(&self) -> Option<&[f64]> {
        self.__get_single__(MagneticFluxKind::Poloidal)
            .map(ArrayFluteMode::flux_values)
            .ok()
    }

    /// Returns a reference to the the `α` values.
    #[must_use]
    pub fn alpha_values(&self) -> &[f64] {
        let Some(values) = self.__get_one_single__().alpha_values() else {
            unreachable!("NcFluteMode always defines the alpha values")
        };
        values
    }

    /// Returns a reference to the the `φ` values, if they exist (depends on the [`PhaseMethod`]).
    #[must_use]
    pub fn phase_values(&self) -> Option<&[f64]> {
        self.__get_one_single__().phase_values()
    }

    /// Returns the *constant* `φ` value, if it exists (depends on the [`PhaseMethod`]).
    #[must_use]
    pub fn constant_phase(&self) -> Option<f64> {
        self.__get_one_single__().constant_phase()
    }

    /// Returns the index of the analytical threshold.
    #[must_use]
    pub fn analytical_threshold_index(&self) -> usize {
        self.__get_one_single__().analytical_threshold_index()
    }
}

impl std::fmt::Debug for NcFluteMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("NcFluteMode")
            .field("netCDF path", &self.path)
            .field("netCDF version", &self.netcdf_version.to_string())
            .field("ψt single", &self.psit_single)
            .field("ψp single", &self.psip_single)
            .field("phase method", &self.phase_method)
            .finish()
    }
}

// ===============================================================================================

#[cfg(test)]
mod test_utils {
    use super::*;

    pub(super) fn create_nc_flute_mode_builder(path: &str) -> NcFluteModeBuilder {
        let path = PathBuf::from(path);
        NcFluteModeBuilder::new(&path, Interpolation1dType::Cubic, 3, 2)
    }

    pub(super) fn create_nc_flute_mode(path: &str) -> NcFluteMode {
        create_nc_flute_mode_builder(path)
            .with_phase_method(PhaseMethod::Interpolation)
            .build()
            .unwrap()
    }
}

#[cfg(test)]
mod phase_methods {
    use crate::MagneticFlux::*;
    use crate::extract::{POLOIDAL_TEST_NETCDF_PATH, TEST_NETCDF_PATH};
    use approx::assert_relative_eq;

    use super::test_utils::*;
    use super::*;

    #[test]
    fn zero_phase_method() {
        use PhaseMethod::Zero;
        let mode = create_nc_flute_mode_builder(TEST_NETCDF_PATH)
            .with_phase_method(Zero)
            .build()
            .unwrap();
        let c = &mut ModeCache::default();

        assert!(matches!(mode.phase_method(), Zero));
        assert!(mode.constant_phase().is_some_and(|phase| phase == 0.0));

        assert_eq!(mode.eval_phase(Toroidal(0.01), c).unwrap(), 0.0);
        assert_eq!(mode.eval_phase(Poloidal(0.01), c).unwrap(), 0.0);
    }

    #[test]
    fn average_phase_method() {
        use PhaseMethod::Average;
        let mode = create_nc_flute_mode_builder(TEST_NETCDF_PATH)
            .with_phase_method(Average)
            .build()
            .unwrap();
        let c = &mut ModeCache::default();

        assert!(matches!(mode.phase_method(), Average));
        assert!(mode.constant_phase().is_some_and(f64::is_finite));

        assert!(mode.eval_phase(Toroidal(0.01), c).unwrap().is_finite());
        assert!(mode.eval_phase(Poloidal(0.01), c).unwrap().is_finite());
    }

    #[test]
    fn interpolation_phase_method() {
        use PhaseMethod::Interpolation;
        let mode = create_nc_flute_mode_builder(POLOIDAL_TEST_NETCDF_PATH)
            .with_phase_method(Interpolation)
            .build()
            .unwrap();
        let c = &mut ModeCache::default();

        // Calculated with a stable version, on the same dataset
        let expected = 0.8414720460746888;

        assert!(matches!(mode.phase_method(), Interpolation));

        assert_relative_eq!(
            mode.eval_phase(Poloidal(0.1), c).unwrap(),
            expected,
            epsilon = 1e-5 // unsure why there is this small difference here.
        );
    }

    #[test]
    fn custom_phase_method() {
        use PhaseMethod::Custom;
        let mode = create_nc_flute_mode_builder(TEST_NETCDF_PATH)
            .with_phase_method(Custom(10.0))
            .build()
            .unwrap();
        let c = &mut ModeCache::default();

        assert!(matches!(mode.phase_method(), Custom(10.0)));
        assert!(matches!(mode.constant_phase(), Some(10.0)));

        assert_eq!(mode.eval_phase(Toroidal(0.01), c).unwrap(), 10.0);
        assert_eq!(mode.eval_phase(Poloidal(0.01), c).unwrap(), 10.0);
    }
}

#[cfg(test)]
mod test_toroidal_nc_evals {
    use crate::MagneticFlux::*;
    use crate::extract::TOROIDAL_TEST_NETCDF_PATH;

    use super::test_utils::*;
    use super::*;

    #[test]
    fn flux_and_interp_states() {
        let mode = create_nc_flute_mode(TOROIDAL_TEST_NETCDF_PATH);
        assert_eq!(mode.interp_type(), Interpolation1dType::Cubic);
        assert_eq!(mode.psit_state(), FluxCoordinateState::Good);
        assert_eq!(mode.psip_state(), FluxCoordinateState::NoValues);
        assert!(mode.phase_values().is_some());
        assert!(mode.constant_phase().is_none());

        assert!(mode.psit_values().is_some());
        assert!(mode.psip_values().is_none());
    }

    #[test]
    #[rustfmt::skip]
    fn good_psit_evals() {
        let mode = create_nc_flute_mode(TOROIDAL_TEST_NETCDF_PATH);
        let c = &mut ModeCache::default();
        let flux = Toroidal(0.1);
        assert!(mode.eval_amplitude(flux, c).unwrap().is_finite());
        assert!(mode.eval_phi_amplitude(flux, c).unwrap().is_finite());
        assert!(mode.eval_phase(flux, c).unwrap().is_finite());
        assert!(mode.eval_a(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dflux(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dtheta(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dzeta(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dt(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
    }

    #[test]
    #[rustfmt::skip]
    fn bad_psip_evals() {
        let mode = create_nc_flute_mode(TOROIDAL_TEST_NETCDF_PATH);
        let c = &mut ModeCache::default();

        let flux = Poloidal(0.1);
        use EvalError::UndefinedEvaluation as err;
        assert!(matches!(mode.eval_amplitude(flux, c), Err(err(..))));
        assert!(matches!(mode.eval_phase(flux, c), Err(err(..))));
        assert!(matches!(mode.eval_a(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dflux(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dtheta(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dzeta(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dt(flux, 0.1, 0.1, 0.1, c), Ok(0.0)));
        assert!(matches!(mode.eval_phi_amplitude(flux, c), Ok(0.0)));
    }
}

#[cfg(test)]
mod test_poloidal_nc_evals {
    use crate::MagneticFlux::*;
    use crate::extract::POLOIDAL_TEST_NETCDF_PATH;

    use super::test_utils::*;
    use super::*;

    #[test]
    fn flux_and_interp_states() {
        let mode = create_nc_flute_mode(POLOIDAL_TEST_NETCDF_PATH);
        assert_eq!(mode.interp_type(), Interpolation1dType::Cubic);
        assert_eq!(mode.psit_state(), FluxCoordinateState::NoValues);
        assert_eq!(mode.psip_state(), FluxCoordinateState::Good);
        assert!(mode.phase_values().is_some());
        assert!(mode.constant_phase().is_none());

        assert!(mode.psit_values().is_none());
        assert!(mode.psip_values().is_some());
    }

    #[test]
    #[rustfmt::skip]
    fn good_psip_evals() {
        let mode = create_nc_flute_mode(POLOIDAL_TEST_NETCDF_PATH);
        let c = &mut ModeCache::default();
        let flux = Poloidal(0.1);
        assert!(mode.eval_amplitude(flux, c).unwrap().is_finite());
        assert!(mode.eval_phi_amplitude(flux, c).unwrap().is_finite());
        assert!(mode.eval_phase(flux, c).unwrap().is_finite());
        assert!(mode.eval_a(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dflux(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dtheta(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dzeta(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
        assert!(mode.eval_da_dt(flux, 0.1, 0.1, 0.1, c).unwrap().is_finite());
    }

    #[test]
    #[rustfmt::skip]
    fn bad_psit_evals() {
        let mode = create_nc_flute_mode(POLOIDAL_TEST_NETCDF_PATH);
        let c = &mut ModeCache::default();

        let flux = Toroidal(0.1);
        use EvalError::UndefinedEvaluation as err;
        assert!(matches!(mode.eval_amplitude(flux, c), Err(err(..))));
        assert!(matches!(mode.eval_phase(flux, c), Err(err(..))));
        assert!(matches!(mode.eval_a(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dflux(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dtheta(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dzeta(flux, 0.1, 0.1, 0.1, c), Err(err(..))));
        assert!(matches!(mode.eval_da_dt(flux, 0.1, 0.1, 0.1, c), Ok(0.0)));
        assert!(matches!(mode.eval_phi_amplitude(flux, c), Ok(0.0)));
    }
}

#[cfg(test)]
mod nc_flute_mode_cache {
    use crate::MagneticFlux::*;
    use crate::extract::TEST_NETCDF_PATH;

    use super::test_utils::*;
    use super::*;

    #[test]
    #[allow(unused_results)]
    fn counts() {
        let mode = create_nc_flute_mode_builder(TEST_NETCDF_PATH)
            // other methods don't touch the cache at all
            .with_phase_method(PhaseMethod::Interpolation)
            .build()
            .unwrap();
        let c = &mut ModeCache::default();
        let t = 0.0; // not checked

        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 0);

        let psit = Toroidal(0.01);
        mode.eval_phase(psit, c).unwrap();
        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 1);

        // first time passing `theta`, `zeta` and `t` is a miss
        mode.eval_da_dtheta(psit, 0.1, 0.1, t, c).unwrap();
        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 2);
        mode.eval_da_dzeta(psit, 0.1, 0.1, t, c).unwrap();
        assert_eq!(c.hits(), 1);
        assert_eq!(c.misses(), 2);

        let theta = 3.14;
        let zeta = 1.0;
        mode.eval_amplitude(psit, c).unwrap();
        mode.eval_phase(psit, c).unwrap();
        mode.eval_a(psit, theta, zeta, t, c).unwrap();
        mode.eval_da_dflux(psit, theta, zeta, t, c).unwrap();
        mode.eval_da_dzeta(psit, theta, zeta, t, c).unwrap();

        assert_eq!(c.hits(), 5);
        assert_eq!(c.misses(), 3);

        mode.eval_da_dflux(psit / 2.0, theta, zeta, t, c).unwrap();

        assert_eq!(c.hits(), 5);
        assert_eq!(c.misses(), 4);
    }
}

#[cfg(test)]
mod nc_flute_mode_analytical_threshold {
    use crate::MagneticFlux::*;
    use crate::extract::TEST_NETCDF_PATH;

    use super::*;

    #[test]
    fn normal_construction() {
        let path = PathBuf::from(TEST_NETCDF_PATH);
        let mode = NcFluteModeBuilder::new(&path, Interpolation1dType::Cubic, 3, 2)
            .with_phase_method(PhaseMethod::Zero)
            .with_analytical_threshold_index(5)
            .build()
            .unwrap();

        let mut cache = ModeCache::default();
        assert_eq!(mode.analytical_threshold_index(), 5);
        // set cos=1 and make sure it does go to infinity
        assert!(
            dbg!(mode.eval_da_dflux(Toroidal(1e-20), 0.0, 0.0, 0.0, &mut cache))
                .is_ok_and(|value| value.abs() > 1000.0)
        )
    }

    #[test]
    fn construction_with_zero_index() {
        let path = PathBuf::from(TEST_NETCDF_PATH);
        let mode_attempt = NcFluteModeBuilder::new(&path, Interpolation1dType::Cubic, 3, 2)
            .with_phase_method(PhaseMethod::Zero)
            .with_analytical_threshold_index(0)
            .build();
        assert!(mode_attempt.is_ok());

        let mode = mode_attempt.unwrap();

        let mut cache = ModeCache::default();
        assert!(
            mode.eval_a(Toroidal(1e-5), 0.0, 0.0, 0.0, &mut cache)
                .unwrap()
                .is_finite()
        );
    }

    #[test]
    fn out_of_bounds_index() {
        let path = PathBuf::from(TEST_NETCDF_PATH);
        let mode_attempt = NcFluteModeBuilder::new(&path, Interpolation1dType::Cubic, 3, 2)
            .with_phase_method(PhaseMethod::Zero)
            .with_analytical_threshold_index(5000000000)
            .build();

        assert!(mode_attempt.is_err_and(|err| matches!(
            err,
            MachineError::InvalidFluteModeAnalyticalThresholdIndex
        )))
    }
}
