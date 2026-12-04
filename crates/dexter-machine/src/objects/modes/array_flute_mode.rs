//! Representation of Flute modes constructed by an `α(ψ)` or a `φ(ψ)` array.

#![expect(clippy::min_ident_chars, reason = "Hamiltonian terms")]
#![expect(clippy::shadow_unrelated, reason = "let flux = flux.value()")]

use core::hint::cold_path;
use dexter_common::{DynInterpolator, Interpolation1dType, make_interp};
use ndarray::Array1;
use rsl_interpolation::Accelerator;
use std::f64::consts::TAU;
use std::mem::MaybeUninit;

use crate::objects::FluxCoordinateArray;
use crate::{
    EvalError, Machine, MachineError, MachineObject, MachineType, MagneticFluxArray,
    MagneticFluxKind, Mode, ModeCache,
};
use crate::{FluxCoordinateState, MagneticFlux};
use crate::{debug_assert_is_finite, debug_assert_non_negative_flux};

// ===============================================================================================

/// Helper struct to manage the storage/computation of the α(ψ), φ(ψ) and β(ψ) arrays/constants.
#[derive(Clone)]
enum FluxFunction {
    /// Passed in the builder as a constant value.
    Constant(f64),
    /// Passed in the builder as an array.
    Values(Box<[f64]>),
    /// Not passed to the builder; must be computed.
    ToBeComputed,
}

impl FluxFunction {
    /// Returns a reference to the contained values if [`Self::Values`].
    fn values(&self) -> Option<&[f64]> {
        match *self {
            Self::Values(ref values) => Some(values),
            _ => None,
        }
    }

    /// Returns a reference to contained values, panicking if not [`Self::Values`].
    ///
    /// This method exists to avoid calling `unwrap` every time and must be guarded behind an
    /// appropriate check.
    fn uvalues(&self) -> &[f64] {
        match self.values() {
            Some(values) => values,
            None => unreachable!("values must exist"),
        }
    }

    /// Builds an interpolator from `xa` to `self.values()` if [`Self::Values`], returning the
    /// result of the interpolator's construction.
    fn build_interp(
        &self,
        typ: Interpolation1dType,
        xa: &[f64],
    ) -> Result<Option<DynInterpolator>, MachineError> {
        match self {
            Self::Values(values) => Ok(Some(make_interp(typ, xa, values)?)),
            _ => Ok(None),
        }
    }
}

/// Used to create an [`ArrayFluteMode`].
#[derive(Debug, Clone)]
pub struct ArrayFluteModeBuilder {
    /// The interpolation type.
    interp_type: Interpolation1dType,
    /// The modes's poloidal mode number `m`.
    m: i64,
    /// The modes's toroidal mode number `n`.
    n: i64,
    /// The mode's frequency `ω`.
    omega: f64,
    /// The index of the data point under witch to use the analytical form.
    analytical_threshold_index: usize,
    /// The `ψ` values.
    flux_array: MagneticFluxArray,
    /// The amplitude function.
    alpha: FluxFunction,
    /// The potential function.
    phi: FluxFunction,
    /// The phase function.
    phase: FluxFunction,
}

impl ArrayFluteModeBuilder {
    /// Creates a new `ArrayFluteModeBuilder`.
    ///
    /// # Note
    ///
    /// + `flux_array`'s first value **must** be `0.0`.
    /// + If no other methods are called, the resulting [`ArrayFluteMode`] has `α=φ=β=0`.
    /// + If `omega==0` then `φ(ψ)` is set to `0.0`.
    #[must_use]
    pub fn new(
        flux_array: &MagneticFluxArray,
        interp_type: Interpolation1dType,
        m: i64,
        n: i64,
        omega: f64,
    ) -> Self {
        Self {
            flux_array: flux_array.clone(),
            interp_type,
            m,
            n,
            omega,
            analytical_threshold_index: 0,
            alpha: FluxFunction::Constant(0.0),
            phi: FluxFunction::Constant(0.0),
            phase: FluxFunction::Constant(0.0),
        }
    }

    /// Constructs the mode's and potential's amplitudes from an array of `φ(ψ)` values.
    ///
    /// The `α(ψ)` values are calculated upon calling [`Self::build`].
    #[must_use]
    pub fn from_phi_values(mut self, phi_values: &[f64]) -> Self {
        self.phi = FluxFunction::Values(phi_values.into());
        self.alpha = FluxFunction::ToBeComputed;
        self
    }

    /// Constructs the mode's and potential's amplitudes from an array of `α(ψ)` values.
    ///
    /// The `φ(ψ)` values are calculated upon calling [`Self::build`].
    ///
    /// # Note
    ///
    /// The `nq-m` term appearing in the computation of `φ(ψ)` from `α(ψ)` essentially restricts `α`
    /// to be zero at the flux surface where `q(ψ) = m/n`. Even if you set `alpha_values` to behave
    /// accordingly, [`numerical instabilities are bound to appear`] and this method should be avoided.
    ///
    /// [`numerical instabilities are bound to appear`]: https://en.wikipedia.org/wiki/Catastrophic_cancellation
    #[must_use]
    pub fn from_alpha_values(mut self, alpha_values: &[f64]) -> Self {
        self.alpha = FluxFunction::Values(alpha_values.into());
        self.phi = FluxFunction::ToBeComputed;
        self
    }

    /// Sets the mode's `α(ψ)` values, leaving the `φ(ψ)` values untouched.
    #[must_use]
    pub fn with_alpha_values(mut self, alpha_values: &[f64]) -> Self {
        self.alpha = FluxFunction::Values(alpha_values.into());
        self
    }

    /// Sets the mode's `φ(ψ)` values, leaving the `α(ψ)` values untouched.
    #[must_use]
    pub fn with_phi_values(mut self, phi_values: &[f64]) -> Self {
        self.phi = FluxFunction::Values(phi_values.into());
        self
    }

    /// Sets the mode's amplitude `α` to a constant `value`.
    #[must_use]
    pub fn with_constant_alpha(mut self, value: f64) -> Self {
        self.alpha = FluxFunction::Constant(value);
        self
    }

    /// Sets the mode's potential's amplitude `φ` to a constant `value`.
    #[must_use]
    pub fn with_constant_phi(mut self, value: f64) -> Self {
        self.phi = FluxFunction::Constant(value);
        self
    }

    /// Sets the mode's phase `β(ψ)` values.
    #[must_use]
    pub fn with_phase_values(mut self, phase_values: &[f64]) -> Self {
        self.phase = FluxFunction::Values(phase_values.into());
        self
    }

    /// Sets the mode's phase `β` to a constant `value`.
    #[must_use]
    pub fn with_constant_phase(mut self, phase: f64) -> Self {
        self.phase = FluxFunction::Constant(phase);
        self
    }

    /// Sets the mode's analytical threshold point.
    ///
    /// By definition, flute modes must behave like `sqrt(ψ)` close to the axis, and therefore their
    /// derivative with respect to the flux must go to infinity. This is a behavior that splines
    /// cannot replicate, resulting to unnatural orbits close to the magnetic axis.
    ///
    /// To solve this, the mode switches to an analytical formula for the values of `ψ` under a
    /// certain threshold. The threshold is defined by the flux value at the position `index` of
    /// the data array.
    ///
    /// # Formula
    ///
    /// The patch has the form `β*sqrt(ψ) + γ`, where `β` and `γ` are adjusted in order to ensure
    /// continuity of both `α(ψ)` and its first derivative. `β` is calculated first by
    /// `β = 2a' * sqrt(ψ)` to ensure the correct value of the derivative `α'` at the patch's
    /// edge. Finally, `γ = α - β * sqrt(ψ)` ensures the continuity of `α` itself.
    ///
    /// Note that sometimes `γ` may become slightly negative, resulting to `α` becoming slightly
    /// negative extremely close to the axis. However this error should be negligible compared to
    /// the possible non-continuity of `α`'s higher derivatives and/or its deviation from the
    /// actual data.
    ///
    /// # Note
    ///
    /// The patch is applied to both `α(ψ)` and `φ(ψ)`, separately. This means that the equality
    /// `α(ψ) = (nq-m)φ / ((gq+I)ω)` might not hold exactly close to the axis, which translates to a
    /// negligibly (even in the perturbation context) small left-over electric potential.
    #[must_use]
    pub fn with_analytical_threshold_index(mut self, index: usize) -> Self {
        self.analytical_threshold_index = index;
        self
    }

    /// Builds the `ArrayFluteMode`.
    ///
    /// # Errors
    ///
    /// This method returns a [`MachineError`] if:
    /// + the first value of `flux_array` is **not** `0.0`,
    /// + any of the evaluations during the `α(ψ)` or `φ(ψ)` computation fails,
    /// + the interpolators fail to build.
    pub fn build(self, machine: Machine) -> Result<ArrayFluteMode, MachineError> {
        ArrayFluteMode::build(self, machine)
    }
}

/// Helper struct to contain static intermediate values used in evaluations.
#[derive(Clone)]
struct IntermediateValues {
    /// The poloidal number `m`, to avoid casting it at every evaluation.
    m: f64,
    /// The toroidal number `n`, to avoid casting it at every evaluation.
    n: f64,
}

/// A Flute mode of the form `α(ψ)*cos(nζ-mθ-ωt+β(ψ))`, where `α(ψ)` the mode's amplitude and `β(ψ)` the phase.
///
/// In the case where `ω=/=0` an induced electric potential of the form `φ(ψ)*cos(nζ-mθ-ωt+β(ψ))` is created.
/// The quantities `α(ψ)` and `φ(ψ)` are related through the formula `φ = (gq+I)ωα/(nq-m)`.
///
/// Must be constructed through an [`ArrayFluteModeBuilder`].
#[derive(Clone)]
pub struct ArrayFluteMode {
    /// The flux coordinate.
    pub(crate) flux: FluxCoordinateArray,
    /// The interpolation type.
    interp_type: Interpolation1dType,
    /// The index of the data point under witch to use the analytical formula.
    analytical_threshold_index: usize,
    /// The flux's value at the `analytical_threshold_index`.
    analytical_threshold_flux: Option<f64>,
    /// The `α(ψ)` patch's `β` coefficient.
    alpha_patch_beta: Option<f64>,
    /// The `α(ψ)` patch's `γ` coefficient.
    alpha_patch_gamma: Option<f64>,
    /// The `φ(ψ)` patch's `β` coefficient.
    phi_patch_beta: Option<f64>,
    /// The `φ(ψ)` patch's `γ` coefficient.
    phi_patch_gamma: Option<f64>,

    /// The modes's poloidal mode number `m`.
    m: i64,
    /// The modes's toroidal mode number `n`.
    n: i64,
    /// The mode's frequency `ω`.
    omega: f64,

    /// The amplitude value(s).
    alpha: FluxFunction,
    /// The potential value(s).
    phi: FluxFunction,
    /// The phase value(s).
    phase: FluxFunction,

    /// The `α(ψ)` interpolator.
    alpha_interp: Option<DynInterpolator>,
    /// The `φ(ψ)` interpolator.
    phi_interp: Option<DynInterpolator>,
    /// The `β(ψ)` interpolator.
    phase_interp: Option<DynInterpolator>,

    /// Static intermediate values.
    intermediate_values: IntermediateValues,
}

impl ArrayFluteMode {
    /// Builds the `ArrayFluteMode` from an `ArrayFluteModeBuilder`.
    fn build(builder: ArrayFluteModeBuilder, machine: Machine) -> Result<Self, MachineError> {
        let flux = FluxCoordinateArray::from_raw_values(
            &builder.flux_array.values().to_vec(),
            builder.flux_array.kind(),
        );

        let flux_array = &builder.flux_array;
        if flux_array.values().first().is_some_and(|v| *v != 0.0) {
            return Err(MachineError::DataError(
                "'flux_array' must start at '0.0'".into(),
            ));
        }

        use FluxFunction::*;
        let alpha = match builder.alpha.clone() {
            Constant(value) => Constant(value),
            Values(values) => Values(values),
            ToBeComputed => Self::calculate_alpha_values(&builder, machine)?,
        };

        let phi = match builder.phi {
            Constant(value) => Constant(value),
            Values(values) => Values(values),
            ToBeComputed if builder.omega == 0.0 => Constant(0.0), // by definition
            ToBeComputed => Self::calculate_phi_values(&builder, machine)?,
        };

        let phase = match builder.phase {
            Constant(value) => Constant(value),
            Values(values) => Values(values),
            ToBeComputed => unreachable!(),
        };

        // Return the error here, as it indicates that something is wrong with the passed values.
        let xa = flux.uvalues();
        let typ = builder.interp_type;
        let alpha_interp = alpha.build_interp(typ, xa)?;
        let phi_interp = phi.build_interp(typ, xa)?;
        let phase_interp = phase.build_interp(typ, xa)?;

        let intermediate_values = IntermediateValues {
            m: builder.m as f64,
            n: builder.n as f64,
        };

        let uninit_self = Self {
            flux,
            interp_type: builder.interp_type,
            analytical_threshold_index: builder.analytical_threshold_index,
            analytical_threshold_flux: None,
            alpha_patch_beta: None,
            alpha_patch_gamma: None,
            phi_patch_beta: None,
            phi_patch_gamma: None,
            m: builder.m,
            n: builder.n,
            omega: builder.omega,
            alpha,
            phi,
            phase,
            alpha_interp,
            phi_interp,
            phase_interp,
            intermediate_values,
        };
        let init_self = uninit_self.patch_axis_alpha()?.patch_axis_phi()?;
        Ok(init_self)
    }

    /// Calculates the `α(ψ)` values from the `φ(ψ)` values.
    ///
    /// The values are calculated through the formula: `α(ψ) = (nq-m)φ / ((gq+I)ω)`.
    ///
    /// # Errors
    ///
    /// This method returns an [`MachineError`] if any of the evaluations fails or if `flux_array`
    /// and `phi_values` have different lengths.
    fn calculate_alpha_values(
        builder: &ArrayFluteModeBuilder,
        machine: Machine,
    ) -> Result<FluxFunction, MachineError> {
        let flux_array = &builder.flux_array;
        let FluxFunction::Values(ref phi_values) = builder.phi else {
            unreachable!("method is called only when the above condition holds")
        };
        if flux_array.len() != phi_values.len() {
            return Err(MachineError::DataError(
                "'flux_array' and 'phi_values' must have the same length".into(),
            ));
        }

        let m = builder.m as f64;
        let n = builder.n as f64;
        let omega = builder.omega;

        let acc = &mut Accelerator::new();
        let mut alpha_array = Array1::<f64>::uninit(flux_array.len());

        for index in 0..flux_array.len() {
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };
            let phi = phi_values[index];
            let q = machine.qfactor().eval_q(flux, acc)?;
            let g = machine.current().eval_g(flux, acc)?;
            let i = machine.current().eval_i(flux, acc)?;
            let numerator = (n * q - m) * phi;
            let denominator = (g * q + i) * omega;

            alpha_array[index] = MaybeUninit::new(numerator / denominator)
        }

        // SAFETY: The loop passes from all elements and initializes them
        let values = unsafe { alpha_array.assume_init() }
            .to_vec()
            .into_boxed_slice();

        Ok(FluxFunction::Values(values))
    }

    /// Calculates the `φ(ψ)` values from the `α(ψ)` values.
    ///
    /// The values are calculated through the formula: `φ(ψ) = ((gq+I)ω) / ((nq-m)φ)`.
    ///
    /// # Errors
    ///
    /// This method returns an [`MachineError`] if any of the evaluations fails or if `flux_array`
    /// and `phi_values` have different lengths.
    fn calculate_phi_values(
        builder: &ArrayFluteModeBuilder,
        machine: Machine,
    ) -> Result<FluxFunction, MachineError> {
        let flux_array = &builder.flux_array;
        let FluxFunction::Values(ref alpha_values) = builder.alpha else {
            unreachable!("method is called only when the above condition holds")
        };
        if flux_array.len() != alpha_values.len() {
            return Err(MachineError::DataError(
                "'flux_array' and 'alpha_values' must have the same length".into(),
            ));
        }

        let m = builder.m as f64;
        let n = builder.n as f64;
        let omega = builder.omega;

        let acc = &mut Accelerator::new();
        let mut phi_array = Array1::<f64>::uninit(flux_array.len());

        for index in 0..flux_array.len() {
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };
            let alpha = alpha_values[index];
            let q = machine.qfactor().eval_q(flux, acc)?;
            let g = machine.current().eval_g(flux, acc)?;
            let i = machine.current().eval_i(flux, acc)?;
            let numerator = (g * q + i) * omega * alpha;
            let denominator = n * q - m;

            phi_array[index] = MaybeUninit::new(numerator / denominator)
        }

        // SAFETY: The loop passes from all elements and initializes them
        let values = unsafe { phi_array.assume_init() }
            .to_vec()
            .into_boxed_slice();

        Ok(FluxFunction::Values(values))
    }

    /// Calculates the `α(ψ)` patch's `β` and `γ` coefficients.
    fn patch_axis_alpha(mut self) -> Result<Self, MachineError> {
        let (interp, xa, ya) = match self.alpha_interp {
            Some(ref interp) => (interp, self.flux.uvalues(), self.alpha.uvalues()),
            None => return Ok(self),
        };

        let acc = &mut Accelerator::new();
        let flux_value = self
            .flux
            .uvalues()
            .get(self.analytical_threshold_index)
            .copied()
            .ok_or(MachineError::InvalidFluteModeAnalyticalThresholdIndex)?;

        let Ok(switch_alpha) = interp.eval(xa, ya, flux_value, acc) else {
            unreachable!("in-bounds if interpolator exists")
        };
        let Ok(switch_dalpha) = interp.eval_deriv(xa, ya, flux_value, acc) else {
            unreachable!("in-bounds if interpolator exists")
        };

        // 1st derivative continuity condition
        let patch_beta = 2.0 * switch_dalpha * flux_value.sqrt();
        // `α` continuity condition
        let patch_gamma = switch_alpha - patch_beta * flux_value.sqrt();

        self.analytical_threshold_flux = Some(flux_value);
        self.alpha_patch_beta = Some(patch_beta);
        self.alpha_patch_gamma = Some(patch_gamma);
        Ok(self)
    }

    /// Calculates the patch's `φ(ψ)` `β` and `γ` coefficients.
    fn patch_axis_phi(mut self) -> Result<Self, MachineError> {
        let (interp, xa, ya) = match self.phi_interp {
            Some(ref interp) => (interp, self.flux.uvalues(), self.phi.uvalues()),
            None => return Ok(self),
        };

        let acc = &mut Accelerator::new();
        let flux_value = self
            .flux
            .uvalues()
            .get(self.analytical_threshold_index)
            .copied()
            .ok_or(MachineError::InvalidFluteModeAnalyticalThresholdIndex)?;

        let Ok(switch_phi) = interp.eval(xa, ya, flux_value, acc) else {
            unreachable!("in-bounds if interpolator exists")
        };
        let Ok(switch_dphi) = interp.eval_deriv(xa, ya, flux_value, acc) else {
            unreachable!("in-bounds if interpolator exists")
        };

        // 1st derivative continuity condition
        let patch_beta = 2.0 * switch_dphi * flux_value.sqrt();
        // `φ` continuity condition
        let patch_gamma = switch_phi - patch_beta * flux_value.sqrt();

        self.analytical_threshold_flux = Some(flux_value);
        self.phi_patch_beta = Some(patch_beta);
        self.phi_patch_gamma = Some(patch_gamma);
        Ok(self)
    }
}

impl MachineObject for ArrayFluteMode {
    fn machine_type(&self) -> MachineType {
        MachineType::Numerical
    }

    fn psit_state(&self) -> FluxCoordinateState {
        self.flux.state()
    }

    fn psip_state(&self) -> FluxCoordinateState {
        self.flux.state()
    }
}

impl Mode for ArrayFluteMode {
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
        self.omega
    }

    fn update_cache(
        &self,
        cache: &mut ModeCache,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
    ) -> Result<(), EvalError> {
        use FluxFunction::*;
        let m = self.intermediate_values.m;
        let n = self.intermediate_values.n;

        cache.flux = flux;
        cache.theta = theta;
        cache.zeta = zeta;
        cache.t = t;

        let xa = self.flux.uvalues();
        let acc = &mut cache.acc;
        let flux = cache.flux.value();

        (cache.alpha, cache.dalpha) = match self.alpha {
            Constant(value) => (value, 0.0),
            Values(ref ya) => {
                if self
                    .analytical_threshold_flux
                    .is_some_and(|threshold| flux < threshold)
                {
                    let root = flux.sqrt();
                    let beta = self.alpha_patch_beta.expect("just checked");
                    let gamma = self.alpha_patch_gamma.expect("just checked");
                    (beta * root + gamma, beta / (2.0 * root))
                } else {
                    let interp = self.alpha_interp.as_ref().expect("unreachable");
                    (
                        interp.eval(xa, ya, flux, acc)?,
                        interp.eval_deriv(xa, ya, flux, acc)?,
                    )
                }
            }
            _ => unreachable!(),
        };

        (cache.phi, cache.dphi) = match self.phi {
            Constant(value) => (value, 0.0),
            Values(ref ya) => {
                if self
                    .analytical_threshold_flux
                    .is_some_and(|threshold| flux < threshold)
                {
                    let root = flux.sqrt();
                    let beta = self.phi_patch_beta.expect("just checked");
                    let gamma = self.phi_patch_gamma.expect("just checked");
                    (beta * root + gamma, beta / (2.0 * root))
                } else {
                    let interp = self.phi_interp.as_ref().expect("unreachable");
                    (
                        interp.eval(xa, ya, flux, acc)?,
                        interp.eval_deriv(xa, ya, flux, acc)?,
                    )
                }
            }
            _ => unreachable!(),
        };

        (cache.phase, cache.dphase) = match self.phase {
            Constant(value) => (value, 0.0),
            Values(ref ya) => {
                let interp = self.phase_interp.as_ref().expect("unreachable");
                (
                    interp.eval(xa, ya, flux, acc)?,
                    interp.eval_deriv(xa, ya, flux, acc)?,
                )
            }
            _ => unreachable!(),
        };

        cache.mod_arg =
            (n * cache.zeta - m * cache.theta - self.omega * t + cache.phase).rem_euclid(TAU);
        (cache.sin, cache.cos) = cache.mod_arg.sin_cos();

        Ok(())
    }

    fn eval_amplitude(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("α({})", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        let (theta, zeta, t) = (cache.theta, cache.zeta, cache.t);
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(cache.alpha))
    }

    fn eval_phi_amplitude(
        &self,
        flux: MagneticFlux,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("φ({})", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        let (theta, zeta, t) = (cache.theta, cache.zeta, cache.t);
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(cache.phi))
    }

    fn eval_phase(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("β({})", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        let (theta, zeta, t) = (cache.theta, cache.zeta, cache.t);
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(cache.phase))
    }

    fn eval_a(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("α({}, θ, ζ, t)", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(cache.alpha * cache.cos))
    }

    fn eval_da_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dα({}, θ, ζ, t)/d{}", flux.symbol(), flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(
            cache.dalpha * cache.cos - cache.alpha * cache.dphase * cache.sin
        ))
    }

    fn eval_da_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dα({}, θ, ζ, t)/dθ", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        let m = self.intermediate_values.m;
        Ok(debug_assert_is_finite!(m * cache.alpha * cache.sin))
    }

    fn eval_da_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dα({}, θ, ζ, t)/dζ", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        let n = self.intermediate_values.n;
        Ok(debug_assert_is_finite!(-n * cache.alpha * cache.sin))
    }

    fn eval_da_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dα({}, θ, ζ, t)/dt", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(
            self.omega * cache.alpha * cache.sin
        ))
    }

    fn eval_phi(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("φ({}, θ, ζ, t)", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(cache.phi * cache.cos))
    }

    fn eval_dphi_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dφ({}, θ, ζ, t)/d{}", flux.symbol(), flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(
            cache.dphi * cache.cos - cache.phi * cache.dphase * cache.sin
        ))
    }

    fn eval_dphi_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dφ({}, θ, ζ, t)/dθ", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        let m = self.intermediate_values.m;
        Ok(debug_assert_is_finite!(m * cache.phi * cache.sin))
    }

    fn eval_dphi_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dφ({}, θ, ζ, t)/dζ", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        let n = self.intermediate_values.n;
        Ok(debug_assert_is_finite!(-n * cache.phi * cache.sin))
    }

    fn eval_dphi_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        if !self.is_good_flux(flux.kind()) {
            cold_path();
            let msg = format!("dφ({}, θ, ζ, t)/dt", flux.symbol());
            return Err(EvalError::UndefinedEvaluation(msg));
        }
        if !cache.is_updated(flux, theta, zeta, t) {
            self.update_cache(cache, flux, theta, zeta, t)?;
        }

        Ok(debug_assert_is_finite!(self.omega * cache.phi * cache.sin))
    }
}

/// Getters.
impl ArrayFluteMode {
    /// Returns a reference to the flux values.
    #[must_use]
    pub fn flux_values(&self) -> &[f64] {
        self.flux.uvalues() // always exist
    }

    /// Returns the kind of the flux coordinate.
    #[must_use]
    pub fn flux_kind(&self) -> MagneticFluxKind {
        self.flux.kind()
    }

    /// Returns the kind of the 1D interpolators.
    #[must_use]
    pub fn interp_type(&self) -> Interpolation1dType {
        self.interp_type
    }

    /// Returns a reference to the `α` values, if they exist.
    #[must_use]
    pub fn alpha_values(&self) -> Option<&[f64]> {
        self.alpha.values()
    }

    /// Returns a reference to the `φ` values, if they exist.
    #[must_use]
    pub fn phi_values(&self) -> Option<&[f64]> {
        self.phi.values()
    }

    /// Returns a reference to the `φ` values, if they exist.
    #[must_use]
    pub fn phase_values(&self) -> Option<&[f64]> {
        self.phase.values()
    }

    /// Returns the constant amplitude `α` value, if it exists.
    #[must_use]
    pub fn constant_alpha(&self) -> Option<f64> {
        match self.alpha {
            FluxFunction::Constant(value) => Some(value),
            _ => None,
        }
    }

    /// Returns the constant potential `φ` value, if it exists.
    #[must_use]
    pub fn constant_phi(&self) -> Option<f64> {
        match self.phi {
            FluxFunction::Constant(value) => Some(value),
            _ => None,
        }
    }

    /// Returns the constant phase `β` value, if it exists.
    #[must_use]
    pub fn constant_phase(&self) -> Option<f64> {
        match self.phase {
            FluxFunction::Constant(value) => Some(value),
            _ => None,
        }
    }

    /// Returns the index of the analytical threshold.
    #[must_use]
    pub fn analytical_threshold_index(&self) -> usize {
        self.analytical_threshold_index
    }
}

impl std::fmt::Debug for FluxFunction {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Constant(arg0) => f.debug_tuple("Constant").field(arg0).finish(),
            Self::Values(values) => {
                let first = match values.first() {
                    Some(value) => format!("{value:.6e}"),
                    None => String::from("No value"),
                };
                let last = match values.last() {
                    Some(value) => format!("{value:.6e}"),
                    None => String::from("No value"),
                };
                f.debug_struct("Values")
                    .field("length", &values.len())
                    .field("first", &first)
                    .field("last", &last)
                    .finish()
            }
            Self::ToBeComputed => write!(f, "ToBeCalculated"),
        }
    }
}

impl std::fmt::Debug for ArrayFluteMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("ArrayFluteMode")
            .field("FluxCoordinateArray", &self.flux)
            .field("m", &self.m)
            .field("n", &self.n)
            .field("omega", &self.omega)
            .field("alpha", &self.alpha)
            .field("phi", &self.phi)
            .field("phase", &self.phase)
            .field(
                "analytical threshold index",
                &self.analytical_threshold_index,
            )
            .finish()
    }
}
