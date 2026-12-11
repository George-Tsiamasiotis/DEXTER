//! Evaluation of the Hamiltonian in 1D arrays and 2D meshgrids.

#![expect(clippy::min_ident_chars, reason = "Hamiltonian terms")]

use approx::relative_eq;
use ndarray::{Array1, Array2, ArrayRef1};
use parabola::{Line, Parabola, Roots};
use rsl_interpolation::Accelerator2d;
use std::f64::consts::{SQRT_2, TAU};
use std::mem::MaybeUninit;

use dexter_machine::{Machine, MagneticFluxArray, MagneticFluxKind, PerturbationKind};

use crate::{COMError, GCHamiltonian};

impl GCHamiltonian {
    /// Evaluates the Hamiltonian in a `([θ], [ψ]; Pζ, μ)` 1D array.
    ///
    /// The produced array has the form:
    ///
    /// ```text
    /// | H(θ0,ψ0), H(θ1,ψ1), ..., H(θN,ψN) |
    /// ```
    ///
    /// This method uses the [`flux_array.kind()`][MagneticFluxKind] flux coordinate to perform all
    /// evaluations. Since only `ψp` appears explicitly in the Hamiltonian, if
    /// `flux_array.kind() == Toroidal` then an extra evaluation is needed to calculate `ψp`.
    ///
    /// # Errors
    ///
    /// + Returns a [`COMError::BadFluxCoordinate`] if `flux_array.kind()` is not a [`Good`]
    ///   coordinate of `machine`.
    /// + Returns a [`COMError::ShapeMismatch`] if `theta_array` and `flux_array` do not have the
    ///   same length.
    /// + Returns a [`COMError::EvalError`] if `flux_array` contains any out-of-bounds values or
    ///   if any evaluation fails.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_comspace::*;
    /// # use ndarray::*;
    /// # use std::f64::consts::TAU;
    /// let lcfs = MagneticFlux::Toroidal(0.05);
    /// let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_efield(&efield)
    ///     .build();
    ///
    /// // ===========
    ///
    /// let pzeta = -0.1 * machine.psip_last().value();
    /// let mu = 1e-4;
    ///
    /// let theta_array = Array1::linspace(0.0, TAU, 10);
    /// let psit_array = MagneticFluxArray::Toroidal(
    ///     Array1::linspace(1e-3, 1.0 - 1e-3, 10) * qfactor.psit_last().value(),
    /// );
    ///
    /// let energy_array: Array1<f64> =
    ///     GCHamiltonian::eval_array(machine, &theta_array, &psit_array, pzeta, mu)?;
    /// # Ok::<_, COMError>(())
    /// ```
    ///
    /// [`Good`]: dexter_machine::FluxCoordinateState::Good
    pub fn eval_array(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        pzeta: f64,
        mu: f64,
    ) -> Result<Array1<f64>, COMError> {
        if !machine.is_good_flux(flux_array.kind()) {
            return Err(COMError::BadFluxCoordinate);
        }
        if !(theta_array.len() == flux_array.len()) {
            return Err(COMError::ShapeMismatch);
        }

        let acc = &mut Accelerator2d::new();
        let mut array = Array1::<f64>::uninit(theta_array.len());

        // Use the passed `flux_array` to evaluate all machine quantities, and only calculate `psip`
        // if it is necessary, that is, `flux_array.kind() == Toroidal`
        for index in 0..array.len() {
            let theta = theta_array[index].rem_euclid(TAU);
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };
            let psip = match flux.kind() {
                MagneticFluxKind::Toroidal => flux.to_other(machine.qfactor())?,
                MagneticFluxKind::Poloidal => flux,
            };

            let g = machine.current().eval_g(flux, acc.xacc())?;
            let b = machine.bfield().eval_b(flux, theta, acc)?;
            let phi = machine.efield().eval_phi(flux)?;

            let parallel = ((pzeta + psip.value()) * b / g).powi(2) / 2.0;
            let perpendicular = mu * b;

            array[index] = MaybeUninit::new(parallel + perpendicular + phi)
        }

        // SAFETY: The loop passes from all elements and initializes them
        Ok(unsafe { array.assume_init() })
    }

    /// Evaluates the Hamiltonian in a `([θ], [ψ]; Pζ, μ)` 2D grid.
    ///
    /// The `theta` and `flux` arrays do not need to have the same length. The produced grid has the form:
    ///
    /// ```text
    /// | H(θ0,ψ0), H(θ1,ψ0), ..., H(θM,ψ0) |
    /// | H(θ0,ψ1), H(θ1,ψ1), ..., H(θM,ψ1) |
    /// |     .         .     ...,     .    |
    /// | H(θ0,ψN), H(θ1,ψN), ..., H(θM,ψN) |
    /// ```
    ///
    /// This method uses the [`flux_array.kind()`][MagneticFluxKind] flux coordinate to perform all
    /// evaluations. Since only `ψp` appears explicitly in the Hamiltonian, if
    /// `flux_array.kind() == Toroidal` then an extra evaluation is needed to calculate `ψp`.
    ///
    /// The only allocation that takes place is the allocation of the returned grid. No extra
    /// allocations for the `(θ, ψ)` meshgrid are needed.
    ///
    /// # Errors
    ///
    /// + Returns a [`COMError::BadFluxCoordinate`] if `flux_array.kind()` is not a [`Good`]
    ///   coordinate of `machine`.
    /// + Returns a [`COMError::EvalError`] if `flux_array` contains any out-of-bounds values or
    ///   if any evaluation fails.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_comspace::*;
    /// # use ndarray::*;
    /// # use std::f64::consts::TAU;
    /// let lcfs = MagneticFlux::Toroidal(0.05);
    /// let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_efield(&efield)
    ///     .build();
    ///
    /// // ===========
    ///
    /// let pzeta = -0.1 * machine.psip_last().value();
    /// let mu = 1e-4;
    ///
    /// let theta_array = Array1::linspace(0.0, TAU, 20);
    /// let psit_array = MagneticFluxArray::Toroidal(
    ///     Array1::linspace(1e-3, 1.0 - 1e-3, 10) * qfactor.psit_last().value(),
    /// );
    ///
    /// let energy_grid: Array2<f64> =
    ///     GCHamiltonian::eval_grid(machine, &theta_array, &psit_array, pzeta, mu)?;
    /// # Ok::<_, COMError>(())
    /// ```
    ///
    /// [`Good`]: dexter_machine::FluxCoordinateState::Good
    pub fn eval_grid(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        pzeta: f64,
        mu: f64,
    ) -> Result<Array2<f64>, COMError> {
        if !machine.is_good_flux(flux_array.kind()) {
            return Err(COMError::BadFluxCoordinate);
        }

        let shape = (flux_array.len(), theta_array.len());
        let mut grid = Array2::<f64>::uninit(shape);

        let acc = &mut Accelerator2d::new();

        // Use the passed `flux_array` to evaluate all machine quantities, and only calculate `psip`
        // if it is necessary, that is, `flux_array.kind() == Toroidal`
        //
        // Iterate through the rows first: `rho` only depends on `flux`, therefore we only need to
        // calculate it once per row.
        for m in 0..grid.nrows() {
            let Some(flux) = flux_array.get(m) else {
                unreachable!("index is in-bounds")
            };
            let psip = match flux.kind() {
                MagneticFluxKind::Toroidal => flux.to_other(machine.qfactor())?,
                MagneticFluxKind::Poloidal => flux,
            };

            let g = machine.current().eval_g(flux, acc.xacc())?;
            let rho = (pzeta + psip.value()) / g;
            let phi = machine.efield().eval_phi(flux)?;
            for n in 0..grid.ncols() {
                let theta = theta_array[n].rem_euclid(TAU);
                let b = machine.bfield().eval_b(flux, theta, acc)?;

                let parallel = (rho * b).powi(2) / 2.0;
                let perpendicular = mu * b;

                grid[[m, n]] = MaybeUninit::new(parallel + perpendicular + phi)
            }
        }

        // SAFETY: The loop passes from all elements and initializes them
        Ok(unsafe { grid.assume_init() })
    }

    /// Calculates `ρ` from a given energy and μ value by solving the Hamiltonian w.r.t. `ρ`.
    ///
    /// This method is useful for instantiating particles in *Boozer* coordinates with equal energy.
    ///
    /// To calculate `ρ` on a line of the form `E=ωPζ/n + E'` in the presence of a single mode, see
    /// [`GCHamiltonian::eval_rho_array_line`].
    ///
    /// # Note
    ///
    /// The computed `ρ` values are always non-negative, as they are the result of a square root. To
    /// instantiate Counter-Passing particles, the values must be negated manually.
    ///
    /// If no energetically allowed orbits exist for the given `ψ`, `θ` and `E`, the corresponding
    /// array element is set to [`f64::NAN`].
    ///
    /// Perturbations are ignored.
    ///
    /// # Errors
    ///
    /// + Returns a [`COMError::BadFluxCoordinate`] if `flux_array.kind()` is not a [`Good`]
    ///   coordinate of `machine`.
    /// + Returns a [`COMError::ShapeMismatch`] if `theta_array` and `flux_array` do not have the
    ///   same length.
    /// + Returns a [`COMError::EvalError`] if `flux_array` contains any out-of-bounds values or
    ///   if any evaluation fails.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_comspace::*;
    /// # use ndarray::*;
    /// # use std::f64::consts::TAU;
    /// let lcfs = MagneticFlux::Toroidal(0.05);
    /// let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_efield(&efield)
    ///     .build();
    ///
    /// // ===========
    ///
    /// let energy = 1e-4; // Normalized units
    /// let mu = 1e-5;
    ///
    /// let theta_array = Array1::linspace(0.0, TAU, 10);
    /// let psit_array = MagneticFluxArray::Toroidal(
    ///     Array1::linspace(1e-3, 1.0 - 1e-3, 10) * qfactor.psit_last().value(),
    /// );
    ///
    /// let rho_array: Array1<f64> =
    ///     GCHamiltonian::eval_rho_array(machine, &theta_array, &psit_array, energy, mu)?;
    /// # Ok::<_, COMError>(())
    /// ```
    ///
    /// [`Good`]: dexter_machine::FluxCoordinateState::Good
    pub fn eval_rho_array(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        energy: f64,
        mu: f64,
    ) -> Result<Array1<f64>, COMError> {
        let mut integrable_machine = machine;
        integrable_machine.remove_perturbation();
        let unused = Array1::<f64>::from_elem(theta_array.len(), f64::NAN);
        Self::eval_rho_array_perturbed(
            integrable_machine,
            theta_array,
            flux_array,
            &unused,
            &unused,
            energy,
            mu,
        )
    }

    /// Like [`Self::eval_rho_array`], but takes the perturbation into account.
    ///
    /// Only the induced electric potential enters the calculations.
    ///
    /// # Errors
    ///
    /// See [`Self::eval_rho_array`].
    pub fn eval_rho_array_perturbed(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        zeta_array: &ArrayRef1<f64>,
        t_array: &ArrayRef1<f64>,
        energy: f64,
        mu: f64,
    ) -> Result<Array1<f64>, COMError> {
        if !machine.is_good_flux(flux_array.kind()) {
            return Err(COMError::BadFluxCoordinate);
        }
        if !(theta_array.len() == flux_array.len()) {
            return Err(COMError::ShapeMismatch);
        }

        let acc = &mut Accelerator2d::new();
        let caches = &mut machine.perturbation().generate_caches();
        let mut array = Array1::<f64>::uninit(theta_array.len());

        for index in 0..array.len() {
            let theta = theta_array[index].rem_euclid(TAU);
            let zeta = zeta_array[index].rem_euclid(TAU);
            let t = t_array[index];
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };

            let b = machine.bfield().eval_b(flux, theta, acc)?;
            let phi = machine.efield().eval_phi(flux)?;
            let phi_per = machine
                .perturbation()
                .eval_phis(flux, theta, zeta, t, caches)?;

            let rho = SQRT_2 * (energy - mu * b - (phi + phi_per)).sqrt() / b;

            array[index] = MaybeUninit::new(rho)
        }

        // SAFETY: The loop passes from all elements and initializes them
        Ok(unsafe { array.assume_init() })
    }

    /// Solves the **perturbed** Hamiltonian for `ρ` on a straight line of the form `E(Pζ) = ωPζ/n + E'`.
    ///
    /// This method only works when the perturbation is comprised of a **single** mode. The line's slope
    /// is defined through the mode's `ω` and `n` parameters while `E'` is defined through the `efield`
    /// argument, which must be in *Normalized Units*.
    ///
    /// The `line` equation is inserted on the expression of the Hamiltonian `H(ψ,θ,Pζ,ζ,t)`, where
    /// the dependence on `ζ` and `t` arises due to the induced perturbative electric potential and
    /// the definition of `Pζ`. This results in a quadratic equation on the energy `E`, which in
    /// general yields two, non-negative  solutions. The `line` equation is then used to obtain the
    /// corresponding `Pζ`, which are finally used to obtain the `ρ` values. The two returned
    /// arrays correspond to the smaller and larger roots of the quadratic equation.
    ///
    /// # Note
    ///
    /// + If the mode is time-independent then [`eval_rho_array`][GCHamiltonian::eval_rho_array] is
    ///   called. The returned arrays contain the resulting `ρ` values with opposite signs (negative first).
    ///
    /// + Due to the way that the term `ω/n` enters the computation, extremely small values of `ω`
    ///   cause significant numeric instabilities, so consider using
    ///   [`eval_rho_array`][GCHamiltonian::eval_rho_array] instead.
    ///
    /// # Errors
    ///
    /// In addition to the errors returned by [`Self::eval_rho_array`], this method also returns
    /// a [`COMError::PerturbationError`] if the perturbation is not comprised of a single mode.
    ///
    /// # Panics
    ///
    /// This method asserts that the resulting E-Pζ points are *close enough* to the given `line`,
    /// with a relative tolerance of `10e-10`.
    #[expect(clippy::panic_in_result_fn, reason = "assert")]
    pub fn eval_rho_array_line(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        zeta_array: &ArrayRef1<f64>,
        t_array: &ArrayRef1<f64>,
        eprime: f64,
        mu: f64,
    ) -> Result<(Array1<f64>, Array1<f64>), COMError> {
        if !machine.is_good_flux(flux_array.kind()) {
            return Err(COMError::BadFluxCoordinate);
        }
        let len = theta_array.len();
        if !((flux_array.len() == len) && (zeta_array.len() == len) && (t_array.len() == len)) {
            return Err(COMError::ShapeMismatch);
        }

        let pkind = machine.perturbation().kind();
        let single = match machine.perturbation().single() {
            Some(single) if pkind == PerturbationKind::SingleTimeDependent => single,
            Some(_) if pkind == PerturbationKind::SingleTimeIndependent => {
                let rho = Self::eval_rho_array_perturbed(
                    machine,
                    theta_array,
                    flux_array,
                    zeta_array,
                    t_array,
                    eprime,
                    mu,
                )?;
                return Ok((-rho.clone(), rho));
            }
            _ => {
                return Err(COMError::PerturbationError(
                    "'eval_rho_array_line' can only be used in the presence of a single mode"
                        .into(),
                ));
            }
        };

        // Line: E(Pζ) = ωPζ/n + E'
        // Inverse: Pζ(Ε) = n(Ε-E')/ω = γΕ + δ
        let inverse_slope = single.n() as f64 / single.omega();
        let inverse = Line {
            slope: inverse_slope,
            intercept: -inverse_slope * eprime,
        };
        let gamma = inverse.slope;
        let delta = inverse.intercept;

        let acc = &mut Accelerator2d::new();
        let caches = &mut machine.perturbation().generate_caches();
        let mut rho_min_array = Array1::<f64>::uninit(len);
        let mut rho_max_array = Array1::<f64>::uninit(len);

        for index in 0..theta_array.len() {
            let theta = theta_array[index].rem_euclid(TAU);
            let zeta = zeta_array[index].rem_euclid(TAU);
            let t = t_array[index];
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };
            let psip = match flux.kind() {
                MagneticFluxKind::Toroidal => flux.to_other(machine.qfactor())?,
                MagneticFluxKind::Poloidal => flux,
            };

            let g = machine.current().eval_g(flux, acc.xacc())?;
            let b = machine.bfield().eval_b(flux, theta, acc)?;
            let phi = machine.efield().eval_phi(flux)?;
            let a = machine
                .perturbation()
                .eval_as(flux, theta, zeta, t, caches)?;
            let phi_per = machine
                .perturbation()
                .eval_phis(flux, theta, zeta, t, caches)?;

            // repeated terms
            let par = delta + psip.value() - a * g;
            let g2 = g.powi(2);
            let b2 = b.powi(2);

            let parabola = Parabola {
                a: b2 * gamma.powi(2),                                       // B²γ²
                b: 2.0 * (gamma * b2 * par - g2),                            // 2[γB²(δ+ψp-αg) − g²]
                c: b2 * par.powi(2) + 2.0 * g2 * (mu * b + (phi + phi_per)), // B²(δ+ψp-αg)² + 2g²(μB+Φ+φ)
            };

            let (emin, emax) = match parabola.roots() {
                Roots::NoRoots => {
                    // No energetically allowed orbits
                    (f64::NAN, f64::NAN)
                }
                Roots::One(_) => {
                    // Linear case: occurs when `ω=0`
                    unreachable!()
                }
                Roots::Two(emin, emax) => {
                    debug_assert!(emin < emax, "ensured by `Parabola::roots`");
                    (emin, emax)
                }
            };

            let pzeta_min = inverse.eval(emin);
            let pzeta_max = inverse.eval(emax);

            // Sanity check
            {
                let epsilon = 1e-10;
                if emin.is_finite() {
                    assert!(
                        relative_eq!(pzeta_min, inverse.eval(emin), epsilon = epsilon),
                        "first E-Pζ point did not land on the given E(Pζ) line"
                    );
                }
                if emax.is_finite() {
                    assert!(
                        relative_eq!(pzeta_max, inverse.eval(emax), epsilon = epsilon),
                        "second E-Pζ point did not land on the given E(Pζ) line"
                    );
                }
            }

            let rho_min = (pzeta_min + psip.value()) / g - a;
            let rho_max = (pzeta_max + psip.value()) / g - a;

            rho_min_array[index] = MaybeUninit::new(rho_min);
            rho_max_array[index] = MaybeUninit::new(rho_max);
        }

        // SAFETY: The loop passes from all elements and initializes them
        Ok(unsafe { (rho_min_array.assume_init(), rho_max_array.assume_init()) })
    }

    /// Evaluates `dot(θ)` as given by the canonical equation of motion for a charged particle in an
    /// axisymmetric configuration.
    ///
    /// This method uses the [`flux_array.kind()`][MagneticFluxKind] flux coordinate to perform all
    /// evaluations. Since only `ψp` appears explicitly in the equation (inside the `rho` term), if
    /// `flux_array.kind() == Toroidal` then an extra evaluation is needed to calculate `ψp`.
    ///
    /// # Errors
    ///
    /// + Returns a [`COMError::BadFluxCoordinate`] if `flux_array.kind()` is not a [`Good`]
    ///   coordinate of `machine`.
    /// + Returns a [`COMError::ShapeMismatch`] if `theta_array` and `flux_array` do not have the
    ///   same length.
    /// + Returns a [`COMError::EvalError`] if `flux_array` contains any out-of-bounds values or
    ///   if any evaluation fails.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use dexter_comspace::*;
    /// # use ndarray::Array1;
    /// # use std::f64::consts::TAU;
    /// let lcfs = MagneticFlux::Toroidal(0.05);
    /// let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    /// let current = LarCurrent;
    /// let bfield = LarBfield;
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let machine = MachineBuilder::new(&qfactor, &current, &bfield)
    ///     .with_efield(&efield)
    ///     .build();
    ///
    /// // ===========
    ///
    /// let theta_array = Array1::linspace(0.0, TAU, 10);
    /// let psit_array = MagneticFluxArray::Toroidal(
    ///     Array1::linspace(1e-5, 1.0, 10) * machine.psit_last().value()
    /// );
    /// let pzeta = -0.1 * machine.psip_last().value();
    /// let mu = 1e-4;
    ///
    /// let theta_dot =
    ///     GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psit_array, pzeta, mu)?;
    /// # Ok::<_, COMError>(())
    ///
    /// ```
    ///
    /// [`Good`]: dexter_machine::FluxCoordinateState::Good
    pub fn eval_theta_dot_array(
        machine: Machine,
        theta_array: &ArrayRef1<f64>,
        flux_array: &MagneticFluxArray,
        pzeta: f64,
        mu: f64,
    ) -> Result<Array1<f64>, COMError> {
        if !machine.is_good_flux(flux_array.kind()) {
            return Err(COMError::BadFluxCoordinate);
        }
        if !(theta_array.len() == flux_array.len()) {
            return Err(COMError::ShapeMismatch);
        }

        let acc = &mut Accelerator2d::new();
        let mut array = Array1::<f64>::uninit(theta_array.len());

        for index in 0..array.len() {
            let theta = theta_array[index].rem_euclid(TAU);
            let Some(flux) = flux_array.get(index) else {
                unreachable!("index is in-bounds")
            };

            let q = machine.qfactor().eval_q(flux, acc.xacc())?;
            let g = machine.current().eval_g(flux, acc.xacc())?;
            let i = machine.current().eval_i(flux, acc.xacc())?;
            let b = machine.bfield().eval_b(flux, theta, acc)?;

            let mut dg = machine.current().eval_g_deriv(flux, acc.xacc())?;
            let mut di = machine.current().eval_i_deriv(flux, acc.xacc())?;
            let mut db = machine.bfield().eval_deriv_flux(flux, theta, acc)?;
            let mut dphi = machine.efield().eval_phi_deriv(flux)?;

            if flux_array.kind() == MagneticFluxKind::Toroidal {
                dg *= q;
                di *= q;
                db *= q;
                dphi *= q;
            };

            let psip = match flux_array.kind() {
                MagneticFluxKind::Toroidal => flux.to_other(machine.qfactor())?,
                MagneticFluxKind::Poloidal => flux,
            };

            let rho = (pzeta + psip.value()) / g;
            let dterm = g * q + i + rho * (g * di - i * dg);
            let mu_par = mu + rho.powi(2) * b;
            let brace = mu_par * db + dphi;

            let theta_dot_first = rho * b.powi(2) * (1.0 - rho * dg) / dterm;
            let theta_dot_second = g * brace / dterm;

            array[index] = MaybeUninit::new(theta_dot_first + theta_dot_second)
        }

        // SAFETY: The loop passes from all elements and initializes them
        Ok(unsafe { array.assume_init() })
    }
}

#[cfg(test)]
mod test {
    use super::*;
    use dexter_machine::extract::{POLOIDAL_TEST_NETCDF_PATH, TEST_NETCDF_PATH};
    use dexter_machine::*;
    use dexter_machine::{Interpolation1dType::*, Interpolation2dType::*, MagneticFlux::*};
    use ndarray::{arr1, arr2, array};

    #[test]
    fn gcmotion_check() {
        let qfactor = UnityQfactor::new(Toroidal(0.1));
        let current = LarCurrent;
        let bfield = LarBfield;
        let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

        let theta_array = arr1(&vec![-1.0, 1.0]);
        let psit_array = MagneticFluxArray::Toroidal(array![0.01, 0.02]);

        let hamiltonian_grid =
            GCHamiltonian::eval_grid(machine, &theta_array, &psit_array, -0.03, 1e-4).unwrap();

        let expected = arr2(&[
            [0.00026296256388989685, 0.00026296256388989685],
            [0.00012897176092872728, 0.00012897176092872728],
        ])
        .to_owned();

        assert!(hamiltonian_grid.relative_eq(&expected, 1e-15, 1e-20));
    }

    #[test]
    #[rustfmt::skip]
    fn toroidal_poloidal_equivalence() {
        let path = std::path::PathBuf::from(TEST_NETCDF_PATH);
        let qfactor = NcQfactorBuilder::new(&path, Steffen).build().unwrap();
        let current = NcCurrentBuilder::new(&path, Steffen).build().unwrap();
        let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
        let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

        let pzeta = -0.0123;
        let mu = 1e-4;
        // Avoid spline edges
        let theta_array = Array1::linspace(1e-3, TAU - 1e-3, 10);
        let psit_array = MagneticFluxArray::Toroidal(
            Array1::linspace(1e-3, 1.0 - 1e-3, 10) * qfactor.psit_last().value(),
        );
        let psip_array = psit_array.to_other(&qfactor).unwrap();

        let hamiltonian_psit_array = GCHamiltonian::eval_array(machine, &theta_array, &psit_array, pzeta, mu).unwrap();
        let hamiltonian_psip_array = GCHamiltonian::eval_array(machine, &theta_array, &psip_array, pzeta, mu).unwrap();
        assert!(hamiltonian_psit_array.relative_eq(&hamiltonian_psip_array, 1e-7, 1e-7));

        let psit_array = MagneticFluxArray::Toroidal(
            Array1::linspace(1e-3, 1.0 - 1e-3, 20) * qfactor.psit_last().value(),
        );
        let psip_array = psit_array.to_other(&qfactor).unwrap();

        let hamiltonian_psit_grid = GCHamiltonian::eval_grid(machine, &theta_array, &psit_array, pzeta, mu).unwrap();
        let hamiltonian_psip_grid = GCHamiltonian::eval_grid(machine, &theta_array, &psip_array, pzeta, mu).unwrap();
        assert!(hamiltonian_psit_grid.relative_eq(&hamiltonian_psip_grid, 1e-7, 1e-7));
    }

    /// Data taken from a particle integration at two random, but far away points.
    #[test]
    #[rustfmt::skip]
    fn toroidal_theta_dot_particle_integration_check() {
        let geometry = LarGeometry::new(3.0, 1.75, 0.5);
        let qfactor = ParabolicQfactor::new(1.1, 3.9, geometry.psit_last());
        let current = LarCurrent;
        let bfield = LarBfield;
        let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

        let pzeta = -0.4 * machine.psip_last().value();
        let mu = 8e-5;
        let psit_array = MagneticFluxArray::Toroidal(array![0.0150416641300857, 0.024489797620614817]);
        let theta_array = array![-1.5110542958752977, -0.00026883737083318703];
        let expected = array![0.0019260499850548007, 0.001795964125966984];

        let theta_dot =
            GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psit_array, pzeta, mu)
                .unwrap();

        assert!(theta_dot.relative_eq(&expected, 1e-8, 1e-8))
    }

    /// Data taken from a particle integration at two random, but far away points.
    #[test]
    #[rustfmt::skip]
    fn poloidal_theta_dot_particle_integration_check() {
        let path = std::path::PathBuf::from(POLOIDAL_TEST_NETCDF_PATH);
        let qfactor = NcQfactorBuilder::new(&path, Steffen).build().unwrap();
        let current = NcCurrentBuilder::new(&path, Steffen).build().unwrap();
        let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
        let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

        let pzeta = -0.4 * machine.psip_last().value();
        let mu = 8e-5;
        let psip_array = MagneticFluxArray::Poloidal(array![0.29966848976708177, 0.29999983281970255]);
        let theta_array = array![6.455595873394714, 25.132729132920748];
        let expected = array![0.1471131794676396, 0.1469008481486111];

        let theta_dot =
            GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psip_array, pzeta, mu)
                .unwrap();

        assert!(theta_dot.relative_eq(&expected, 1e-12, 1e-12))
    }

    /// Data taken from a particle integration at two random, but far away points.
    #[test]
    #[rustfmt::skip]
    fn toroidal_theta_dot_with_efield_particle_integration_check() {
        let geometry = LarGeometry::new(1.0, 1.75, 0.5);
        let lcfs = geometry.psit_last();
        let qfactor = ParabolicQfactor::new(1.1, 2.3, lcfs);
        let current = LarCurrent;
        let bfield = LarBfield;
        let efield = GaussianEfield::new(
            0.005368980811138206,
            Toroidal(0.01020408163265306),
            0.004081632653061224,
        );
        let machine = MachineBuilder::new(&qfactor, &current, &bfield)
            .with_efield(&efield)
            .build();

        let pzeta = -0.6 * machine.psip_last().value();
        let mu = 1e-4;
        let psit_array = MagneticFluxArray::Toroidal(array![0.0060339611482704445, 0.005714231256686681]);
        let theta_array = array![0.44352209173203894, 7.52938591323585e-5];
        let expected = array![-0.007135282034392367, -0.007768155477877859];

        let theta_dot =
            GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psit_array, pzeta, mu)
                .unwrap();

        assert!(theta_dot.relative_eq(&expected, 1e-7, 1e-7))
    }

    /// Data from py-dexter with particles plotted on the E-Pζ plane
    #[test]
    fn eval_rho_array() {
        let geometry = LarGeometry::new(1.0, 1.75, 0.5);
        let qfactor = ParabolicQfactor::new(1.1, 3.5, geometry.psit_last());
        let current = LarCurrent;
        let bfield = LarBfield;
        let lcfs = qfactor.psit_last();
        let rmean = geometry.rlast().unwrap() * 0.6;
        let mean = geometry
            .eval_psit_of_r(rmean, &mut Accelerator::new())
            .unwrap();
        let efield = GaussianEfield::new(1e-3, mean, 0.2 * lcfs.value()); // about 170 kV/m
        let machine = MachineBuilder::new(&qfactor, &current, &bfield)
            .with_efield(&efield)
            .build();

        let energy = 7e-5; // about 20.5 keV
        let mu = 5e-5;

        #[rustfmt::skip]
        let psit_values = array![
            0.0,
            0.004535147392290249, 0.009070294784580497, 0.013605442176870746, 0.018140589569160995,
            0.022675736961451243, 0.027210884353741492, 0.031746031746031744, 0.03628117913832199,
            0.04081632653061224
        ];
        let psit_array = MagneticFluxArray::Toroidal(psit_values.clone());
        let theta_array = Array1::zeros(psit_values.len());

        let rho_array =
            GCHamiltonian::eval_rho_array(machine, &theta_array, &psit_array, energy, mu).unwrap();

        #[rustfmt::skip]
        let expected_rhos = array![
            0.006324555320337, 0.007547329072227, 0.007743237553148, 0.007543033237666,
            0.007135019636106, 0.006789849389576, 0.006706017357177, 0.006881218831293,
            0.007197109779325, 0.007558112099838
        ];

        dbg!(&rho_array - &expected_rhos);
        assert!(rho_array.relative_eq(&expected_rhos, 1e-7, 1e-7))
    }

    #[test]
    fn toroidal_theta_dot_array_and_single() {
        let geometry = LarGeometry::new(3.0, 1.75, 0.5);
        let qfactor = ParabolicQfactor::new(1.1, 3.9, geometry.psit_last());
        let current = LarCurrent;
        let bfield = LarBfield;
        let lcfs = qfactor.psit_last();
        let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
        let machine = MachineBuilder::new(&qfactor, &current, &bfield)
            .with_efield(&efield)
            .build();

        let pzeta = -0.4 * machine.psip_last().value();
        let mu = 8e-5;
        let psit_values = Array1::linspace(1e-6, 0.999, 100) * machine.psit_last().value();
        let psit_array = MagneticFluxArray::Toroidal(psit_values);
        let theta_array = Array1::linspace(0.0, TAU, 100);

        let theta_dot_array =
            GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psit_array, pzeta, mu)
                .unwrap();

        theta_dot_array
            .iter()
            .enumerate()
            .for_each(|(index, theta_dot)| {
                let theta = theta_array[index];
                let flux = psit_array.get(index).unwrap();
                let theta_dot_single =
                    GCHamiltonian::eval_theta_dot(machine, theta, flux, pzeta, mu).unwrap();
                assert_eq!(theta_dot_single, *theta_dot);
            });
    }

    #[test]
    fn poloidal_theta_dot_array_and_single() {
        let path = std::path::PathBuf::from(POLOIDAL_TEST_NETCDF_PATH);
        let qfactor = NcQfactorBuilder::new(&path, Steffen).build().unwrap();
        let current = NcCurrentBuilder::new(&path, Steffen).build().unwrap();
        let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
        let lcfs = qfactor.psip_last();
        let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
        let machine = MachineBuilder::new(&qfactor, &current, &bfield)
            .with_efield(&efield)
            .build();

        let pzeta = -0.4 * machine.psip_last().value();
        let mu = 8e-5;
        let psip_values = Array1::linspace(1e-6, 0.999, 100) * machine.psip_last().value();
        let psip_array = MagneticFluxArray::Poloidal(psip_values);
        let theta_array = Array1::linspace(0.0, TAU, 100);

        let theta_dot_array =
            GCHamiltonian::eval_theta_dot_array(machine, &theta_array, &psip_array, pzeta, mu)
                .unwrap();

        theta_dot_array
            .iter()
            .enumerate()
            .for_each(|(index, theta_dot)| {
                let theta = theta_array[index];
                let flux = psip_array.get(index).unwrap();
                let theta_dot_single =
                    GCHamiltonian::eval_theta_dot(machine, theta, flux, pzeta, mu).unwrap();
                assert_eq!(theta_dot_single, *theta_dot);
            });
    }
}
