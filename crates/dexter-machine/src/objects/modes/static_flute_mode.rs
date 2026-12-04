//! Representation of a time-independent analytical Flute Mode.

use core::hint::cold_path;
use std::f64::consts::TAU;

use crate::{EvalError, MachineObject, MachineType, Mode, ModeCache};
use crate::{FluxCoordinateState, MagneticFlux, MagneticFlux::*};
use crate::{debug_assert_is_finite, debug_assert_non_negative_flux};

// ===============================================================================================

/// Helper struct to contain static intermediate values used in evaluations.
#[derive(Clone)]
struct IntermediateValues {
    /// The poloidal number `m`, to avoid casting it at every evaluation.
    m: f64,
    /// The toroidal number `n`, to avoid casting it at every evaluation.
    n: f64,
    /// The square root of the flux' value at the last closed flux surface.
    lcfs_sqrt: f64,
}

/// A simple, time-independent, analytical flute mode of the form `ε*sqrt(ψ/ψlast)*cos(nζ-mθ+β)`,
/// where `ε` and `β` are constants and `ψlast` the last closed flux surface.
///
/// The square root is necessary since the modes must behave like the square root of the
/// magnetic flux close to the axis.
///
/// Since the mode is time-independent, the induced electric potential is zero.
#[non_exhaustive]
#[derive(Clone)]
pub struct StaticFluteMode {
    /// The modes's "amplitude" `ε`. Corresponds the value of the amplitude at the last closed
    /// flux surface.
    epsilon: f64,
    /// The modes's poloidal mode number `m`.
    m: i64,
    /// The modes's toroidal mode number `n`.
    n: i64,
    /// The modes's phase.
    phase: f64,
    /// The last closed flux surface.
    lcfs: MagneticFlux,
    /// The value of the last closed toroidal flux surface, if the mode was defined through the
    /// toroidal flux.
    psit_last: Option<f64>,
    /// The value of the last closed poloidal flux surface, if the mode was defined through the
    /// poloidal flux.
    psip_last: Option<f64>,

    /// Static intermediate values.
    intermediate_values: IntermediateValues,
}

impl StaticFluteMode {
    /// Creates a new `StaticFluteMode`.
    ///
    /// # Example
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    /// ```
    #[must_use]
    pub fn new(epsilon: f64, lcfs: MagneticFlux, m: i64, n: i64, phase: f64) -> Self {
        let (psit_last, psip_last) = match lcfs {
            Toroidal(last) => (Some(last), None),
            Poloidal(last) => (None, Some(last)),
        };
        let intermediate_values = IntermediateValues {
            m: m as f64,
            n: n as f64,
            lcfs_sqrt: lcfs.value().sqrt(),
        };

        Self {
            epsilon,
            m,
            n,
            phase,
            lcfs,
            psit_last,
            psip_last,
            intermediate_values,
        }
    }

    /// Returns the mode's last closed flux surface.
    #[must_use]
    pub fn lcfs(&self) -> MagneticFlux {
        self.lcfs
    }

    /// Returns the mode's constant "amplitude" `ε`.
    #[must_use]
    pub fn epsilon(&self) -> f64 {
        self.epsilon
    }

    /// Returns the mode's constant phase `φ`.
    #[must_use]
    pub fn phase(&self) -> f64 {
        self.phase
    }
}

impl MachineObject for StaticFluteMode {
    fn machine_type(&self) -> MachineType {
        MachineType::Analytical
    }

    fn psit_state(&self) -> FluxCoordinateState {
        match self.psit_last {
            Some(_) => FluxCoordinateState::Good,
            None => FluxCoordinateState::Bad,
        }
    }

    fn psip_state(&self) -> FluxCoordinateState {
        match self.psip_last {
            Some(_) => FluxCoordinateState::Good,
            None => FluxCoordinateState::Bad,
        }
    }
}

impl std::fmt::Debug for StaticFluteMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("StaticFluteMode")
            .field("epsilon", &self.epsilon)
            .field("LCFS", &self.lcfs())
            .field("poloidal number `m`", &self.m)
            .field("toroidal number `n`", &self.n)
            .field("phase", &self.phase)
            .finish()
    }
}

impl Mode for StaticFluteMode {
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
        cache: &mut ModeCache,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
    ) -> Result<(), EvalError> {
        let m = self.intermediate_values.m;
        let n = self.intermediate_values.n;
        let lcfs_sqrt = self.intermediate_values.lcfs_sqrt;

        cache.flux = flux;
        cache.theta = theta;
        cache.zeta = zeta;
        cache.t = t;

        cache.mod_arg = (n * cache.zeta - m * cache.theta + self.phase).rem_euclid(TAU);
        (cache.sin, cache.cos) = cache.mod_arg.sin_cos();

        let flux_sqrt = cache.flux.value().sqrt();
        cache.alpha = self.epsilon * flux_sqrt / lcfs_sqrt;
        cache.dalpha = self.epsilon * (2.0 * flux_sqrt * lcfs_sqrt).recip();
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

    fn eval_phi_amplitude(&self, flux: MagneticFlux, _: &mut ModeCache) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(0.0)
    }

    fn eval_phase(&self, flux: MagneticFlux, _: &mut ModeCache) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        Ok(self.phase)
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

        Ok(debug_assert_is_finite!(cache.dalpha * cache.cos))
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

#[cfg(test)]
mod flute_mode_values {
    use super::*;
    use approx::assert_relative_eq;

    #[test]
    #[rustfmt::skip]
    fn desmos_values_toroidal_lcfs() -> Result<(), EvalError> {
        let lcfs = Toroidal(0.45);
        let m = StaticFluteMode::new(10.0, lcfs, 3, 2, 1.0);
        assert_eq!(m.psit_state(), FluxCoordinateState::Good);
        assert_eq!(m.psip_state(), FluxCoordinateState::Bad);

        let c = &mut ModeCache::default();

        let theta = 0.2;
        let zeta = 0.3;
        let t = 0.0; // not used
        let eps = 1e-10;

        let flux = Toroidal(0.1);
        assert_relative_eq!(m.eval_amplitude(flux, c)?, 4.71404520791, epsilon = eps);
        assert_relative_eq!(m.eval_phase(flux, c)?, 1.0, epsilon = eps);
        assert_relative_eq!(m.eval_a(flux, theta, zeta, t, c)?, 2.5470094958, epsilon = eps);
        assert_relative_eq!(m.eval_da_dflux(flux, theta, zeta, t, c)?, 12.735047479, epsilon = eps);
        assert_relative_eq!(m.eval_da_dtheta(flux, theta, zeta, t, c)?, 11.9001967906, epsilon = eps);
        assert_relative_eq!(m.eval_da_dzeta(flux, theta, zeta, t, c)?, -7.93346452706, epsilon = eps);

        let flux = Poloidal(0.1);
        assert!(m.eval_amplitude(flux,c).is_err());
        assert!(m.eval_a(flux, theta, zeta, t,c).is_err());
        assert!(m.eval_da_dflux(flux, theta, zeta, t,c).is_err());
        assert!(m.eval_da_dtheta(flux, theta, zeta, t,c).is_err());
        assert!(m.eval_da_dzeta(flux, theta, zeta, t,c).is_err());

        assert_eq!(c.misses(), 2);
        assert_eq!(c.hits(), 3);

        Ok(())
    }

    #[test]
    #[rustfmt::skip]
    fn desmos_values_poloidal_lcfs() -> Result<(), EvalError> {
        let lcfs = Poloidal(0.45);
        let m = StaticFluteMode::new(10.0, lcfs, 3, 2, 1.0);
        assert_eq!(m.psit_state(), FluxCoordinateState::Bad);
        assert_eq!(m.psip_state(), FluxCoordinateState::Good);

        let c = &mut ModeCache::default();

        let theta = 0.2;
        let zeta = 0.3;
        let t = 0.0; // not used
        let eps = 1e-10;

        let flux = Poloidal(0.1);
        assert_relative_eq!(m.eval_amplitude(flux, c)?, 4.71404520791, epsilon = eps);
        assert_relative_eq!(m.eval_phase(flux, c)?, 1.0, epsilon = eps);
        assert_relative_eq!(m.eval_a(flux, theta, zeta, t, c)?, 2.5470094958, epsilon = eps);
        assert_relative_eq!(m.eval_da_dflux(flux, theta, zeta, t, c)?, 12.735047479, epsilon = eps);
        assert_relative_eq!(m.eval_da_dtheta(flux, theta, zeta, t, c)?, 11.9001967906, epsilon = eps);
        assert_relative_eq!(m.eval_da_dzeta(flux, theta, zeta, t, c)?, -7.93346452706, epsilon = eps);

        let flux = Toroidal(0.1);
        assert!(m.eval_amplitude(flux,c).is_err());
        assert!(m.eval_a(flux, theta, zeta, t, c).is_err());
        assert!(m.eval_da_dflux(flux, theta, zeta, t,c).is_err());
        assert!(m.eval_da_dtheta(flux, theta, zeta, t,c).is_err());
        assert!(m.eval_da_dzeta(flux, theta, zeta, t,c).is_err());

        assert_eq!(c.misses(), 2);
        assert_eq!(c.hits(), 3);

        Ok(())
    }
}

#[cfg(test)]
#[expect(unused_results)]
mod flute_mode_cache {

    use super::*;

    #[test]
    fn counts() {
        let lcfs = Toroidal(0.45);
        let mode = StaticFluteMode::new(10.0, lcfs, 3, 2, 1.0);
        let c = &mut ModeCache::default();
        let t = 0.0; // not checked
        let flux = Toroidal(0.01); // not checked

        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 0);

        mode.eval_phase(flux, c).unwrap(); // Does not check
        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 0);

        mode.eval_da_dtheta(flux, 0.1, 0.1, t, c).unwrap(); // First check
        assert_eq!(c.hits(), 0);
        assert_eq!(c.misses(), 1);

        let theta = 3.14;
        let zeta = 1.0;
        mode.eval_a(flux, theta, zeta, t, c).unwrap();
        mode.eval_da_dtheta(flux, theta, zeta, t, c).unwrap();
        mode.eval_da_dzeta(flux, theta, zeta, t, c).unwrap();

        assert_eq!(c.hits(), 2);
        assert_eq!(c.misses(), 2);

        mode.eval_da_dzeta(flux, theta / 2.0, zeta, t, c).unwrap();

        assert_eq!(c.hits(), 2);
        assert_eq!(c.misses(), 3);
    }
}
