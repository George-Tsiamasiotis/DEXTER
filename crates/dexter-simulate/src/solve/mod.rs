//! Solver implementation.

mod rkf45;

pub(crate) use rkf45::Stepper;

#[derive(Debug, Clone)]
/// The method used to calculate the next optimal step.
///
/// References:
/// + [`Runge-Kutta Methods`]
///
/// [`Runge-Kutta Methods`]: <https://www.uni-muenster.de/imperia/md/content/physik_tp/lectures/ss2017/numerische_Methoden_fuer_komplexe_Systeme_II/rkm-1.pdf>
pub enum SteppingMethod {
    /// Forces the step size to be small enough so that the Energy difference from step to step is
    /// under a certain threshold.
    ///
    /// This method should be used in the unperturbed system, or in a system with time-independent
    /// perturbations.
    EnergyAdaptiveStep {
        /// The relative tolerance to compare the relative energy error with.
        rel_tol: f64,
        /// The absolute error tolerance. Prevents the relative energy error from becoming too
        /// small, causing the particle to get stuck.
        abs_tol: f64,
    },
    /// Forces the step size to be small enough so that the difference on `Pζ` from step to step is
    /// under a certain threshold.
    ///
    /// This method should be used in the unperturbed system, or in a system with axisymmetric
    /// perturbations.
    PzetaAdaptiveStep {
        /// The relative tolerance to compare the relative `Pζ` error with.
        rel_tol: f64,
        /// The absolute error tolerance. Prevents the relative `Pζ` error from becoming too
        /// small, causing the particle to get stuck.
        abs_tol: f64,
    },
    /// Forces the step size to be small enough so that the difference on the energy `E' = E - ωPζ/n`
    /// of the *perturbed (with a single time-dependent mode) system* from step to step is under a
    /// certain threshold.
    ///
    /// This method should **only** be used in a system with a single, non-axisymmetric,
    /// time-independent mode.
    EprimeAdaptiveStep {
        /// The relative tolerance to compare the relative `E'` error with.
        rel_tol: f64,
        /// The absolute error tolerance. Prevents the relative `E'` error from becoming too
        /// small, causing the particle to get stuck.
        abs_tol: f64,
    },
    /// Classic RK error estimation: Adjust the step size to minimize the local truncation error.
    ///
    /// Note that the errors are *not* normalized, therefore the tolerances must be set according to
    /// the scale of the system's time derivatives. A good starting point is `rel_tol=1e-17` and
    /// `abs_tol=1e-19`.
    ErrorAdaptiveStep {
        /// The relative tolerance to compare the relative error with.
        rel_tol: f64,
        /// The absolute error tolerance. Prevents the relative error from becoming too
        /// small, causing the particle to get stuck.
        abs_tol: f64,
    },
    /// Fixed step size.
    FixedStep(f64),
}

impl std::fmt::Display for SteppingMethod {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

/// Defines the parameters of the integration.
///
/// See [`crate::constants`] for default values.
#[derive(Debug, Clone)]
pub struct SolverParams {
    /// The optimal step calculation method.
    pub method: SteppingMethod,
    /// The maximum amount of steps a particle can make before terminating its integration.
    pub max_steps: usize,
    /// The initial time step for the RKF45 adaptive step method in Normalized Units. The value is
    /// empirical.
    pub first_step: f64,
    /// The safety factor of the solver. Should be less than 1.0.
    pub safety_factor: f64,
    /// Whether or not to store the time series.
    pub store: bool,
}

impl Default for SolverParams {
    fn default() -> Self {
        #[expect(clippy::wildcard_imports, reason = "small scope")]
        use crate::constants::*;
        Self {
            method: DEFAULT_STEPPING_METHOD,
            max_steps: DEFAULT_MAX_STEPS,
            first_step: DEFAULT_FIRST_STEP,
            safety_factor: DEFAULT_SAFETY_FACTOR,
            store: true,
        }
    }
}
