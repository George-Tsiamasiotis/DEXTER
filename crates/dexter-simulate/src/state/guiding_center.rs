//! Implementation of the guiding center Hamiltonian and canonical equations.

#![expect(clippy::missing_docs_in_private_items, reason = "self-explanatory")]
#![expect(clippy::min_ident_chars, reason = "symbols in the Hamiltonian")]

use std::f64::consts::TAU;

use dexter_machine::{EvalError, Machine, MagneticFluxKind};

use crate::particle::IntegrationCaches;
use crate::{MagneticFlux, MagneticFlux::*, SimulationError};

/// Helper container type to store all Perturbation related values, including the value of the modes
/// and the induced perturbative electric potentials.
///
/// This is necessary to avoid confusing the perturbative potential with the potential of the
/// integrable system.
#[derive(Clone, Copy, Debug)]
struct PerturbationTerms {
    a: f64,
    das_dflux: f64,
    das_dtheta: f64,
    das_dzeta: f64,
    das_dt: f64,
    phis: f64,
    dphis_dflux: f64,
    dphis_dtheta: f64,
    dphis_dzeta: f64,
    dphis_dt: f64,
}

/// State of the Guiding Center at each step.
///
/// Stores all the intermediate values needed for the calculation of the final time derivatives.
///
/// Corresponds to a single specific point in configuration space, e.g. all values are calculated
/// at the same (t, ψt, θ, ζ, ρ, μ), or (t, ψp, θ, ζ, ρ, μ) point, depending on the value of the
/// `coordinate` field.
#[derive(Debug, Clone)]
pub(crate) struct GCState {
    /// Keeps track of the coordinate with which the integration is performed.
    ///
    /// It is `None` for the interval where the state is partially initialized, which occurs inside
    /// the solver and when creating initial conditions. It is preferable than setting a default
    /// value for the `MagneticFluxKind`.
    pub(crate) coordinate: Option<MagneticFluxKind>,
    pub(crate) t: f64,

    // Dynamic variables
    pub(crate) psit: MagneticFlux,
    pub(crate) psip: MagneticFlux,
    pub(crate) theta: f64,
    pub(crate) zeta: f64,
    pub(crate) rho: f64,
    pub(crate) mu: f64,

    // Final time derivatives
    pub(crate) psit_dot: f64,
    pub(crate) psip_dot: f64,
    pub(crate) theta_dot: f64,
    pub(crate) zeta_dot: f64,
    pub(crate) rho_dot: f64,
    pub(crate) mu_dot: f64,

    // Modulos of angles, to avoid recalculation
    mod_theta: f64,
    mod_zeta: f64,

    /// The angle `η=nζ-ωt` of the transformed system H'.
    pub(crate) eta: f64,
    pub(crate) eta_dot: f64,

    pub(crate) ptheta: f64,
    pub(crate) pzeta: f64,
    pub(crate) energy: f64,

    b: f64,
    q: f64,
    g: f64,
    i: f64,
    phi: f64,
    db_dflux: f64,
    db_dtheta: f64,
    db_dzeta: f64,
    dg_dflux: f64,
    di_dflux: f64,
    // Electric field potential of the integrable system
    dphi_dflux: f64,
    dphi_dtheta: f64,
    dphi_dzeta: f64,
    dphi_dt: f64,

    pt: PerturbationTerms,

    delta: f64,
    ddelta_dtheta: f64,
    ddelta_dzeta: f64,

    /// Constants D, K, C, F, as they appear in the equations of motion.
    dterm: f64,
    kterm: f64,
    cterm: f64,
    fterm: f64,

    /// The intermediate value (μ + ρ^2Β).
    mu_par: f64,
    /// The intermediate value [dψ derivatives].
    dflux_brace: f64,
    /// The intermediate value [dtheta derivatives].
    dtheta_brace: f64,
    /// The intermediate value [dzeta derivatives].
    dzeta_brace: f64,
    /// The intermediate value ρ*B^2/D.
    rho_bsquared_d: f64,
    /// The intermediate value g/D.
    g_over_d: f64,
    /// The intermediate value I/D.
    i_over_d: f64,
}

/// Creation and evaluation.
impl GCState {
    /// Creates a new `GCState` from a set of boozer initial conditions.
    ///
    /// The rest of the fields are left at their default values.
    pub(crate) fn from_boozer_uninit(
        t: f64,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        rho: f64,
        mu: f64,
    ) -> Self {
        let (psit, psip): (MagneticFlux, MagneticFlux);
        let coordinate = match flux {
            Toroidal(_) => {
                psit = flux;
                psip = Poloidal(f64::NAN);
                Some(MagneticFluxKind::Toroidal)
            }
            Poloidal(_) => {
                psit = Toroidal(f64::NAN);
                psip = flux;
                Some(MagneticFluxKind::Poloidal)
            }
        };
        Self {
            coordinate,
            t,
            psit,
            psip,
            theta,
            zeta,
            rho,
            mu,
            ..Default::default()
        }
    }

    /// Creates a new `GCState` from a set of mixed initial conditions.
    ///
    /// The rest of the fields are left at their default values.
    pub(crate) fn from_mixed_uninit(
        t: f64,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        pzeta: f64,
        mu: f64,
    ) -> Self {
        let (psit, psip): (MagneticFlux, MagneticFlux);
        let coordinate = match flux {
            Toroidal(_) => {
                psit = flux;
                psip = Poloidal(f64::NAN);
                Some(MagneticFluxKind::Toroidal)
            }
            Poloidal(_) => {
                psit = Toroidal(f64::NAN);
                psip = flux;
                Some(MagneticFluxKind::Poloidal)
            }
        };
        Self {
            coordinate,
            t,
            psit,
            psip,
            theta,
            zeta,
            mu,
            pzeta,
            ..Default::default()
        }
    }

    /// Performs all evaluations and calculation of intermediate quantities and final time derivatives.
    pub(crate) fn evaluate(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        debug_assert!(self.flux_value().is_finite(), "NaN flux value encountered");
        // First do all the evaluations
        self.calculate_modulos();
        self.calculate_other_flux(machine, caches)?;
        self.calculate_qfactor_quantities(machine, caches)?;
        self.calculate_current_quantities(machine, caches)?;
        self.calculate_bfield_quantities(machine, caches)?;
        self.calculate_perturbation_quantities(machine, caches)?;
        self.calculate_efield_quantities(machine, caches)?;

        // Multiply with `q` where needed, depending on the `FluxCoordinate`.
        self.adjust_for_flux();

        // Add the integrable and perturbative components of the total electric potential
        self.sum_electric_potentials();

        // Then the intermediate quantities that only depend on the interpolated quantities
        self.calculate_canonical_momenta();
        self.calculate_delta_terms();
        self.calculate_capitals();
        self.calculate_mu_par();
        self.calculate_braces();
        self.calculate_extras();
        self.calculate_energy();

        // And finally the derivatives
        self.calculate_flux_dots();
        self.calculate_theta_dot();
        self.calculate_zeta_dot();
        self.calculate_rho_dot();
        self.calculate_mu_dot();

        if let Some(single) = machine.perturbation().single() {
            // TODO: maybe cache `n` and `ω` to avoid calling the trait object for a single float
            let (n, omega) = (single.nf64(), single.omega());
            self.calculate_etas(n, omega);
        }

        Ok(())
    }

    /// Returns the state evaluated, consuming self.
    pub(crate) fn into_evaluated(
        mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<Self, SimulationError> {
        self.evaluate(machine, caches)?;
        Ok(self)
    }

    /// Returns the kind of the flux coordinate.
    pub(crate) fn coordinate(&self) -> MagneticFluxKind {
        match self.coordinate {
            Some(coordinate) => coordinate,
            None => unreachable!("flux coordinate is decided at this point"),
        }
    }

    /// Returns a reference to the [`MagneticFlux`] with respect to which the integration is
    /// performed.
    pub(crate) fn flux(&self) -> &MagneticFlux {
        match self.coordinate() {
            MagneticFluxKind::Toroidal => &self.psit,
            MagneticFluxKind::Poloidal => &self.psip,
        }
    }

    /// Returns the value of the [`MagneticFlux`] with respect to which the integration is performed.
    pub(crate) fn flux_value(&self) -> f64 {
        self.flux().value()
    }

    /// Returns a mutable reference to the value of the [`MagneticFlux`] with respect to which
    /// the integration is performed.
    pub(crate) fn flux_value_mut(&mut self) -> &mut f64 {
        match self.coordinate() {
            MagneticFluxKind::Toroidal => self.psit.value_mut(),
            MagneticFluxKind::Poloidal => self.psip.value_mut(),
        }
    }

    /// Returns a reference to the **other** [`MagneticFlux`], e.g. **not** the one with respect to
    /// which the integration is performed.
    fn other(&mut self) -> &mut MagneticFlux {
        match self.coordinate() {
            MagneticFluxKind::Toroidal => &mut self.psip,
            MagneticFluxKind::Poloidal => &mut self.psit,
        }
    }
}

/// Field calculations.
impl GCState {
    fn calculate_modulos(&mut self) {
        self.mod_theta = self.theta.rem_euclid(TAU);
        self.mod_zeta = self.zeta.rem_euclid(TAU);
    }

    /// Calculates the non-coordinate flux, if it is defined.
    fn calculate_other_flux(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let flux = *self.flux();
        match machine.qfactor().eval_other(flux, caches.flux_acc()) {
            Ok(other) => *self.other() = other,
            Err(EvalError::UndefinedEvaluation(..)) => (), // leave other flux as `f64::NAN`
            Err(err) => return Err(err.into()),            // but catch any other errors
        }
        Ok(())
    }

    fn calculate_qfactor_quantities(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let flux = *self.flux();
        self.q = machine.qfactor().eval_q(flux, caches.flux_acc())?;
        Ok(())
    }

    fn calculate_current_quantities(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let current = machine.current();
        let flux = *self.flux();
        self.g = current.eval_g(flux, caches.flux_acc())?;
        self.i = current.eval_i(flux, caches.flux_acc())?;
        self.dg_dflux = current.eval_g_deriv(flux, caches.flux_acc())?;
        self.di_dflux = current.eval_i_deriv(flux, caches.flux_acc())?;
        Ok(())
    }

    fn calculate_bfield_quantities(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let bfield = machine.bfield();
        let flux = *self.flux();
        self.b = bfield.eval_b(flux, self.mod_theta, caches.acc())?;
        self.db_dflux = bfield.eval_deriv_flux(flux, self.mod_theta, caches.acc())?;
        self.db_dtheta = bfield.eval_deriv_theta(flux, self.mod_theta, caches.acc())?;
        self.db_dzeta = 0.0; // Axisymmetric configuration for now
        Ok(())
    }

    #[rustfmt::skip]
    fn calculate_perturbation_quantities(
        &mut self,
        machine: Machine,
        caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let perturbation = machine.perturbation();
        let caches = caches.mode_caches();
        let flux = *self.flux();
        let theta = self.mod_theta;
        let zeta = self.mod_zeta;
        let t = self.t;
        self.pt.a            = perturbation.eval_as          (flux, theta, zeta, t, caches)?;
        self.pt.das_dflux    = perturbation.eval_das_dflux   (flux, theta, zeta, t, caches)?;
        self.pt.das_dtheta   = perturbation.eval_das_dtheta  (flux, theta, zeta, t, caches)?;
        self.pt.das_dzeta    = perturbation.eval_das_dzeta   (flux, theta, zeta, t, caches)?;
        self.pt.das_dt       = perturbation.eval_das_dt      (flux, theta, zeta, t, caches)?;
        self.pt.phis         = perturbation.eval_phis        (flux, theta, zeta, t, caches)?;
        self.pt.dphis_dflux  = perturbation.eval_dphis_dflux (flux, theta, zeta, t, caches)?;
        self.pt.dphis_dtheta = perturbation.eval_dphis_dtheta(flux, theta, zeta, t, caches)?;
        self.pt.dphis_dzeta  = perturbation.eval_dphis_dzeta (flux, theta, zeta, t, caches)?;
        self.pt.dphis_dt     = perturbation.eval_dphis_dt    (flux, theta, zeta, t, caches)?;
        Ok(())
    }

    /// Only calculates the values of the integrable component of the total electric field.
    fn calculate_efield_quantities(
        &mut self,
        machine: Machine,
        _caches: &mut IntegrationCaches,
    ) -> Result<(), SimulationError> {
        let efield = machine.efield();
        let flux = *self.flux();
        self.phi = efield.eval_phi(flux)?;
        self.dphi_dflux = efield.eval_phi_deriv(flux)?;
        // Radial electric field for now
        self.dphi_dtheta = 0.0;
        self.dphi_dzeta = 0.0;
        self.dphi_dt = 0.0;
        Ok(())
    }

    /// Since we are solving the equations of motion as expressed through (ψp, θ, ζ, ρ),
    /// to integrate with respect to `ψt` we must apply the chain rule wherever derivatives with
    /// respect to `ψp` appear, in order to obtain the derivatives with respect to `ψt`. This results
    /// to a multiplication with `q`, for which we adjust here.
    ///
    /// Chain rule:
    ///     dF/dψp = dF/dψt * dψt/dψp = q * dF/dψt.
    ///
    /// Still, the final expression of `flux_dot` is actually `psip_dot`, since this adjustment
    /// simply calculates the correct derivatives at the current point in the configuration space.
    /// Therefore, using the chain rule, we must also multiply the final `flux_dot` with `q` to
    /// obtain `psit_dot`.
    fn adjust_for_flux(&mut self) {
        if self.coordinate() == MagneticFluxKind::Toroidal {
            self.dg_dflux *= self.q;
            self.di_dflux *= self.q;
            self.db_dflux *= self.q;
            self.dphi_dflux *= self.q;
            self.pt.das_dflux *= self.q;
            self.pt.dphis_dflux *= self.q;
        };
    }

    /// Add the perturbative potential to the total potential.
    fn sum_electric_potentials(&mut self) {
        self.phi += self.pt.phis;
        self.dphi_dflux += self.pt.dphis_dflux;
        self.dphi_dtheta += self.pt.dphis_dtheta;
        self.dphi_dzeta += self.pt.dphis_dzeta;
        self.dphi_dt += self.pt.dphis_dt;
    }

    fn calculate_canonical_momenta(&mut self) {
        let psit = self.psit.value();
        let psip = self.psip.value();
        let rhoc = self.rho + self.pt.a;
        self.ptheta = rhoc * self.i + psit;
        self.pzeta = rhoc * self.g - psip;
    }

    fn calculate_delta_terms(&mut self) {
        self.delta = 0.0;
        self.ddelta_dtheta = 0.0;
        self.ddelta_dzeta = 0.0;
    }

    /// Calculates the matrix coefficients denoted with capital letters that appear in the
    /// perturbed equations of motion.
    ///
    /// If `ψt` is the coordinate, we must apply the chainrule in all g, I, p derivatives (with
    /// respect to `ψp`), which results in multiplying them with q.
    fn calculate_capitals(&mut self) {
        self.fterm = self.q + (self.rho + self.pt.a) * self.di_dflux + self.i * self.pt.das_dflux;
        self.fterm -= self.q * self.rho * self.ddelta_dtheta;

        self.cterm = -1.0 + (self.rho + self.pt.a) * self.dg_dflux + self.g * self.pt.das_dflux;
        self.cterm -= self.q * self.rho * self.ddelta_dzeta;

        self.kterm = self.g * self.pt.das_dtheta - self.i * self.pt.das_dzeta; // same without δ

        self.dterm = self.g * self.fterm - self.i * self.cterm;
        self.dterm += self.delta * self.q * self.kterm;
    }

    /// Calculates (μ + ρ^2B).
    fn calculate_mu_par(&mut self) {
        self.mu_par = self.mu + self.rho.powi(2) * self.b;
    }

    /// Calculates the brackets:
    ///     - `[mu_par*dB_d<flux> + dΦ_d<flux>]`
    ///     - `[mu_par*dB_dtheta + dΦ_dtheta]`
    /// where Φ = 0.
    ///
    /// Depending on the flux coordinate, it multiplies by q-factor where needed.
    fn calculate_braces(&mut self) {
        self.dflux_brace = self.mu_par * self.db_dflux + self.dphi_dflux;
        self.dtheta_brace = self.mu_par * self.db_dtheta + self.dphi_dtheta;
        self.dzeta_brace = self.mu_par * self.db_dzeta + self.dphi_dzeta;
    }

    /// Calculates intermediate values that appear many times in the time derivatives.
    fn calculate_extras(&mut self) {
        self.rho_bsquared_d = self.rho * self.b.powi(2) / self.dterm;
        self.g_over_d = self.g / self.dterm;
        self.i_over_d = self.i / self.dterm;
    }

    fn calculate_energy(&mut self) {
        // Use the ρ expression here, since the g^2 in the denominator causes numerical instability
        // on configurations with g=0.
        let parallel = (self.rho * self.b).powi(2) / 2.0;
        let perpendicular = self.mu * self.b;
        self.energy = parallel + perpendicular + self.phi;
    }

    /// See [`Self::adjust_for_flux`].
    fn calculate_flux_dots(&mut self) {
        let flux_dot = self.kterm * self.rho_bsquared_d - self.g_over_d * self.dtheta_brace
            + self.i_over_d * self.dzeta_brace;
        self.psit_dot = flux_dot * self.q;
        self.psip_dot = flux_dot;
    }

    fn calculate_theta_dot(&mut self) {
        self.theta_dot = -self.cterm * self.rho_bsquared_d + self.g_over_d * self.dflux_brace;
        self.theta_dot += -self.delta * self.q / self.dterm * self.pt.das_dt;
    }

    fn calculate_zeta_dot(&mut self) {
        self.zeta_dot = self.fterm * self.rho_bsquared_d - self.i_over_d * self.dflux_brace;
        self.zeta_dot += self.delta * self.q / self.dterm * (self.dtheta_brace + self.pt.das_dt);
    }

    fn calculate_rho_dot(&mut self) {
        self.rho_dot = self.cterm / self.dterm * self.dtheta_brace
            - self.kterm / self.dterm * self.dflux_brace
            - self.fterm / self.dterm * self.dzeta_brace
            - self.pt.das_dt;
    }

    fn calculate_mu_dot(&mut self) {
        self.mu_dot = 0.0;
    }

    /// Calculates the angle `η=nζ-ωt` of the transformed system H' and its time derivative.
    pub(crate) fn calculate_etas(&mut self, n: f64, omega: f64) {
        self.eta = n * self.zeta - omega * self.t;
        self.eta_dot = n * self.zeta_dot - omega;
    }
}

// ===============================================================================================

impl GCState {
    /// Returns the array with the final time derivatives.
    pub(crate) fn dots(&self) -> [f64; 5] {
        [
            match self.coordinate() {
                MagneticFluxKind::Toroidal => self.psit_dot,
                MagneticFluxKind::Poloidal => self.psip_dot,
            },
            self.theta_dot,
            self.zeta_dot,
            self.rho_dot,
            self.mu_dot,
        ]
    }

    /// Calculates the "new" conserved quantity `E' = nE-ωPζ`.
    pub(crate) fn calculate_eprime(&self, n: f64, omega: f64) -> f64 {
        n * self.energy - omega * self.pzeta
    }
}

// Set all derived quantities to NaN and use the corresponding methods to set them up.
//
// If NaNs manage to propagate, it means there's something wrong.

impl Default for PerturbationTerms {
    fn default() -> Self {
        Self {
            a: f64::NAN,
            das_dflux: f64::NAN,
            das_dtheta: f64::NAN,
            das_dzeta: f64::NAN,
            das_dt: f64::NAN,
            phis: f64::NAN,
            dphis_dflux: f64::NAN,
            dphis_dtheta: f64::NAN,
            dphis_dzeta: f64::NAN,
            dphis_dt: f64::NAN,
        }
    }
}

impl Default for GCState {
    fn default() -> Self {
        Self {
            coordinate: None,
            t: f64::NAN,
            psit: Toroidal(f64::NAN),
            psip: Poloidal(f64::NAN),
            theta: f64::NAN,
            zeta: f64::NAN,
            rho: f64::NAN,
            mu: f64::NAN,
            psit_dot: f64::NAN,
            psip_dot: f64::NAN,
            theta_dot: f64::NAN,
            zeta_dot: f64::NAN,
            rho_dot: f64::NAN,
            mu_dot: f64::NAN,
            mod_theta: f64::NAN,
            mod_zeta: f64::NAN,
            eta: f64::NAN,
            eta_dot: f64::NAN,
            ptheta: f64::NAN,
            pzeta: f64::NAN,
            energy: f64::NAN,
            b: f64::NAN,
            q: f64::NAN,
            g: f64::NAN,
            i: f64::NAN,
            phi: f64::NAN,
            dg_dflux: f64::NAN,
            di_dflux: f64::NAN,
            db_dflux: f64::NAN,
            db_dtheta: f64::NAN,
            db_dzeta: f64::NAN,
            dphi_dflux: f64::NAN,
            dphi_dtheta: f64::NAN,
            dphi_dzeta: f64::NAN,
            dphi_dt: f64::NAN,
            pt: PerturbationTerms::default(),
            delta: f64::NAN,
            ddelta_dtheta: f64::NAN,
            ddelta_dzeta: f64::NAN,
            dterm: f64::NAN,
            kterm: f64::NAN,
            cterm: f64::NAN,
            fterm: f64::NAN,
            mu_par: f64::NAN,
            dflux_brace: f64::NAN,
            dtheta_brace: f64::NAN,
            dzeta_brace: f64::NAN,
            rho_bsquared_d: f64::NAN,
            g_over_d: f64::NAN,
            i_over_d: f64::NAN,
        }
    }
}
