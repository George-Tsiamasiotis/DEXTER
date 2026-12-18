//! Definitions of evaluation methods of machine objects.
//!
//! For analytical machines, this is achieved by evaluation of analytical formulas, while for
//! numerical machines by interpolation over the reconstructed data arrays.

use std::fmt::Debug;

use ndarray::Array1;
use rsl_interpolation::{Accelerator, Accelerator2d};

use crate::debug_assert_non_negative_flux;
use crate::{
    EvalError, FluxCoordinateState, MachineType, MagneticFlux, MagneticFluxKind, ModeCache,
};

/// Reference to a dynamically dispatched [`Mode`] object.
pub type DynMode = Box<dyn Mode>;

/// Basic machine object methods.
pub trait MachineObject: Debug + Send + Sync {
    /// Returns the machine object's type.
    fn machine_type(&self) -> MachineType;

    /// Returns the [`FluxCoordinateState`] of the toroidal `ψt` flux coordinate.
    fn psit_state(&self) -> FluxCoordinateState;

    /// Returns the [`FluxCoordinateState`] of the toroidal `ψp` flux coordinate.
    fn psip_state(&self) -> FluxCoordinateState;

    /// Returns `true` if `kind` is a [`Good`][`FluxCoordinateState::Good`] magnetic flux coordinate.
    fn is_good_flux(&self, kind: MagneticFluxKind) -> bool {
        match kind {
            MagneticFluxKind::Toroidal => self.psit_state() == FluxCoordinateState::Good,
            MagneticFluxKind::Poloidal => self.psip_state() == FluxCoordinateState::Good,
        }
    }
}

/// Machine geometry related quantities computation.
pub trait Geometry: MachineObject + Debug + Send + Sync {
    /// Returns the magnetic field strength on the axis `B0` in **\[T\]**.
    fn baxis(&self) -> f64;

    /// Returns the horizontal position of the magnetic axis `R0` in **\[m\]**.
    fn raxis(&self) -> f64;

    /// Returns the vertical position of the magnetic axis in **\[m\]**.
    fn zaxis(&self) -> f64;

    /// Returns the horizontal positinon of the geometrical axis (device major radius) **in \[m\]**.
    fn rgeo(&self) -> f64;

    /// Returns the `r` coordinate's value at the last closed flux surface **in \[m\]**.
    fn rlast(&self) -> Option<f64>;

    /// Calculates the radial coordinate `r(ψ)` in **\[m\]**.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let interp1d_type = Interpolation1dType::Akima;
    /// # let interp2d_type = Interpolation2dType::Bicubic;
    /// # let geometry = NcGeometryBuilder::new(&path, interp1d_type, interp2d_type).build()?;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let r_of_psit: f64 = geometry.eval_r(psit, acc)?;
    /// let r_of_psip: f64 = geometry.eval_r(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_r(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the toroidal flux `ψt(r)` from the radial coordinate `r` **in \[m\]**.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let interp1d_type = Interpolation1dType::Akima;
    /// # let interp2d_type = Interpolation2dType::Bicubic;
    /// # let geometry = NcGeometryBuilder::new(&path, interp1d_type, interp2d_type).build()?;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit_of_r: MagneticFlux = geometry.eval_psit_of_r(0.02, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_psit_of_r(&self, r: f64, acc: &mut Accelerator) -> Result<MagneticFlux, EvalError>;

    /// Calculates the poloidal flux `ψp(r)` from the radial coordinate `r` **in \[m\]**.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let interp1d_type = Interpolation1dType::Akima;
    /// # let interp2d_type = Interpolation2dType::Bicubic;
    /// # let geometry = NcGeometryBuilder::new(&path, interp1d_type, interp2d_type).build()?;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psip_of_r: MagneticFlux = geometry.eval_psip_of_r(0.02, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_psip_of_r(&self, r: f64, acc: &mut Accelerator) -> Result<MagneticFlux, EvalError>;

    /// Calculates `R(ψ, θ)` **in \[m\]**.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let interp1d_type = Interpolation1dType::Akima;
    /// # let interp2d_type = Interpolation2dType::Bicubic;
    /// # let geometry = NcGeometryBuilder::new(&path, interp1d_type, interp2d_type).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psip = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let rlab_of_psip = geometry.eval_rlab(psip, 3.14, acc)?;
    /// let rlab_of_psip = geometry.eval_rlab(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_rlab(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Calculates `Z(ψ, θ)` **in \[m\]**.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let interp1d_type = Interpolation1dType::Akima;
    /// # let interp2d_type = Interpolation2dType::Bicubic;
    /// # let geometry = NcGeometryBuilder::new(&path, interp1d_type, interp2d_type).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psip = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let zlab_of_psip = geometry.eval_zlab(psip, 3.14, acc)?;
    /// let zlab_of_psip = geometry.eval_zlab(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_zlab(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Returns the last `Rlab` values that correspond to the device's last closed flux surface.
    fn rlab_last(&self) -> Array1<f64>;

    /// Returns the last `Zlab` values that correspond to the device's last closed flux surface.
    fn zlab_last(&self) -> Array1<f64>;
}

/// q-factor related quantities computation.
pub trait Qfactor: MachineObject + Debug + Send + Sync {
    /// Returns the value of the last closed toroidal flux `ψt_last`.
    fn psit_last(&self) -> MagneticFlux;

    /// Returns the value of the last closed poloidal flux `ψp_last`.
    fn psip_last(&self) -> MagneticFlux;

    /// Returns the qfactor's value at the last closed flux surface.
    fn qlast(&self) -> f64;

    /// Returns the qfactor's value at the magnetic axis.
    fn qaxis(&self) -> f64;

    /// Calculates the safety factor `q(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let q_of_psit = qfactor.eval_q(psit, acc)?;
    /// let q_of_psip = qfactor.eval_q(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_q(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the safety factor's derivative `dq(ψ)/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let dq_dpsit = qfactor.eval_q_deriv(psit, acc)?;
    /// let dq_dpsip = qfactor.eval_q_deriv(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_q_deriv(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Optimized version of [`Qfactor::eval_q`] and [`Qfactor::eval_q_deriv`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_q_packed(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64), EvalError>;

    /// Converts a [`MagneticFlux`] to one of the other variant.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the conversion fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Toroidal(0.015);
    ///
    /// let psip_of_psit: MagneticFlux = qfactor.eval_other(psit, acc)?;
    /// let psit_of_psip: MagneticFlux = qfactor.eval_other(psip, acc)?;
    ///
    /// assert_eq!(psit.to_other(&qfactor)?, psip_of_psit);
    /// assert_eq!(psip.to_other(&qfactor)?, psit_of_psip);
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_other(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<MagneticFlux, EvalError>;

    /// Calculates `ψt(q)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit_of_q: MagneticFlux = qfactor.eval_psit_of_q(1.2, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_psit_of_q(&self, q: f64, acc: &mut Accelerator) -> Result<MagneticFlux, EvalError>;

    /// Calculates `ψp(q)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psip_of_q: MagneticFlux = qfactor.eval_psip_of_q(1.2, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_psip_of_q(&self, q: f64, acc: &mut Accelerator) -> Result<MagneticFlux, EvalError>;

    /// Calculates the derivative of the **other** [`MagneticFlux`] with respect to `flux`.
    ///
    /// + If a [`MagneticFlux::Toroidal`] is passed, then `dψp/dψt=ι(ψt)` is calculated.
    /// + If a [`MagneticFlux::Poloidal`] is passed, then `dψt/dψp=q(ψp)` is calculated.
    ///
    /// In contrast to [`Qfactor::eval_deriv_wrt_other`], this method only requires one of the
    /// fluxes to be in a "good" state (the one corresponding to the passed `flux` argument).
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the conversion fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.1);
    /// let psip = MagneticFlux::Poloidal(0.15);
    ///
    /// let dpsip_dpsit: f64 = qfactor.eval_deriv_of_other(psit, acc)?;
    /// let dpsit_dpsip: f64 = qfactor.eval_deriv_of_other(psip, acc)?;
    ///
    /// let q = qfactor.eval_q(psip, acc)?;
    /// let i = qfactor.eval_iota(psit, acc)?;
    /// assert_eq!(dpsit_dpsip, q);
    /// assert_eq!(dpsip_dpsit, i);
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_of_other(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<f64, EvalError>;

    /// Calculates a [`MagneticFlux`]'s derivative with respect to the other.
    ///
    /// + If a [`MagneticFlux::Toroidal`] is passed, then `dψt/dψp` is calculated.
    /// + If a [`MagneticFlux::Poloidal`] is passed, then `dψp/dψt` is calculated.
    ///
    /// This method requires **both** fluxes to be in a "good" state. If this is not true,
    /// [`Qfactor::eval_deriv_of_other`] should be used.
    ///
    /// # Note
    ///
    /// For numerically represented q-factor profiles, the condition `dψp/dψt = ι(ψt)` (and
    /// similarly `dψt/dψp = q(ψp)`) does not hold exactly due to numerical inconsistencies arising
    /// from the need to switch to the other magnetic flux.
    ///
    /// This method is still useful for ensuring that `dψt/dψp ≈ q` and `dψp/dψt ≈ ι`. The deviation
    /// between the two quantities is a measure of the afformentioned inconsistency.
    ///
    /// The corresponding methods [`Qfactor::eval_q`] and [`Qfactor::eval_iota`] should be used in
    /// calculations as they are faster and more accurate.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the conversion fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// # use approx::assert_relative_eq;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.1);
    /// let psip = MagneticFlux::Poloidal(0.15);
    ///
    /// let dpsit_dpsip: f64 = qfactor.eval_deriv_wrt_other(psit, acc)?;
    /// let dpsip_dpsit: f64 = qfactor.eval_deriv_wrt_other(psip, acc)?;
    ///
    /// let q = qfactor.eval_q(psit, acc)?;
    /// let i = qfactor.eval_iota(psip, acc)?;
    /// assert_relative_eq!(dpsit_dpsip, q);
    /// assert_relative_eq!(dpsip_dpsit, i);
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_wrt_other(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<f64, EvalError> {
        debug_assert_non_negative_flux!(flux);
        let other = self.eval_other(flux, acc)?;
        self.eval_deriv_of_other(other, &mut Accelerator::new())
    }

    /// Calculates the rotational number `ι(ψ) = 1/q(ψ)`.
    ///
    /// This method returns the reciprocal of [`Qfactor::eval_q`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let iota_of_psit = qfactor.eval_iota(psit, acc)?;
    /// let iota_of_psip = qfactor.eval_iota(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_iota(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError> {
        Ok(self.eval_q(flux, acc)?.recip())
    }

    /// Calculates the rotational number's derivative `dι(ψ)/dψ = -q'/q²`.
    ///
    /// This method uses [`Qfactor::eval_q_packed`] to obtain the `q` and `q_deriv` values
    /// immediately.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let lcfs = MagneticFlux::Toroidal(0.45);
    /// # let qfactor = ParabolicQfactor::new(1.1, 3.8, lcfs);
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let diota_dpsit = qfactor.eval_iota_deriv(psit, acc)?;
    /// let diota_dpsip = qfactor.eval_iota_deriv(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_iota_deriv(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError> {
        let (q, q_deriv) = self.eval_q_packed(flux, acc)?;
        Ok(-q_deriv / q.powi(2))
    }

    /// Optimized version of [`Qfactor::eval_iota`] and [`Qfactor::eval_iota_deriv`].
    ///
    /// This method uses [`Qfactor::eval_q_packed`] to obtain the `q` and `q_deriv` values
    /// immediately.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_iota_packed(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64), EvalError> {
        let (q, q_deriv) = self.eval_q_packed(flux, acc)?;
        let iota = q.recip();
        let iota_deriv = -q_deriv / q.powi(2);

        Ok((iota, iota_deriv))
    }
}

/// Magnetic field related quantities computation.
pub trait Bfield: MachineObject + Debug + Send + Sync {
    /// Calculates the poloidal current `g(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let g_of_psit = bfield.eval_g(psit, acc)?;
    /// let g_of_psip = bfield.eval_g(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_g(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the toroidal current `I(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let i_of_psit = bfield.eval_i(psit, acc)?;
    /// let i_of_psip = bfield.eval_i(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_i(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the poloidal current's derivative `dg/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let dg_dpsit = bfield.eval_g_deriv(psit, acc)?;
    /// let dg_dpsip = bfield.eval_g_deriv(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_g_deriv(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the toroidal current's derivative `dI/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let di_dpsit = bfield.eval_i_deriv(psit, acc)?;
    /// let di_dpsip = bfield.eval_i_deriv(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_i_deriv(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the poloidal current's second derivative `d²g/dψ²`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let dg_dpsit2 = bfield.eval_g_deriv2(psit, acc)?;
    /// let dg_dpsip2 = bfield.eval_g_deriv2(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_g_deriv2(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Calculates the toroidal current's second derivative `d²I/dψ²`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use std::path::PathBuf;
    /// # use rsl_interpolation::Accelerator;
    /// #
    /// # let bfield = LarBfield;
    /// #
    /// let acc = &mut Accelerator::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let di_dpsit2 = bfield.eval_i_deriv2(psit, acc)?;
    /// let di_dpsip2 = bfield.eval_i_deriv2(psip, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_i_deriv2(&self, flux: MagneticFlux, acc: &mut Accelerator) -> Result<f64, EvalError>;

    /// Optimized version of [`Bfield::eval_g`] and [`Bfield::eval_g_deriv`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_g_packed(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64), EvalError>;

    /// Optimized version of [`Bfield::eval_i`] and [`Bfield::eval_i_deriv`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_i_packed(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64), EvalError>;

    /// Optimized version of [`Bfield::eval_g`], [`Bfield::eval_g_deriv`] and [`Bfield::eval_g_deriv2`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed2`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_g_packed2(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64, f64), EvalError>;

    /// Optimized version of [`Bfield::eval_i`], [`Bfield::eval_i_deriv`] and [`Bfield::eval_i_deriv2`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed2`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_i_packed2(
        &self,
        flux: MagneticFlux,
        acc: &mut Accelerator,
    ) -> Result<(f64, f64, f64), EvalError>;

    /// Calculates `B(ψ, θ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let b_of_psit = bfield.eval_b(psit, 3.14, acc)?;
    /// let b_of_psip = bfield.eval_b(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_b(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Calculates `dB(ψ, θ)/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let db_dpsit = bfield.eval_deriv_flux(psit, 3.14, acc)?;
    /// let db_dpsip = bfield.eval_deriv_flux(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_flux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Calculates `dB(ψ, θ)/dθ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let db_of_psit_dtheta = bfield.eval_deriv_theta(psit, 3.14, acc)?;
    /// let db_of_psip_dtheta = bfield.eval_deriv_theta(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_theta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Optimized version of [`Bfield::eval_b`], [`Bfield::eval_deriv_flux`] and [`Bfield::eval_deriv_theta`].
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// For numerical objects, see [`rsl_interpolation::Interpolation::eval_packed`].
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_packed(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<(f64, f64, f64), EvalError>;

    /// Calculates `d²B(ψ, θ)/dψ²`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let db_dpsit2 = bfield.eval_deriv_flux2(psit, 3.14, acc)?;
    /// let db_dpsip2 = bfield.eval_deriv_flux2(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_flux2(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Calculates `d²B(ψ, θ)/dθ²`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let db_of_psit_dtheta2 = bfield.eval_deriv_theta2(psit, 3.14, acc)?;
    /// let db_of_psip_dtheta2 = bfield.eval_deriv_theta2(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_theta2(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Calculates `d²B(ψ, θ)/dθdψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// # use rsl_interpolation::*;
    /// # use std::path::PathBuf;
    /// # use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
    /// #
    /// # let path = PathBuf::from("./netcdf.nc");
    /// # let bfield = NcBfieldBuilder::new(&path, Linear, Bilinear).build()?;
    /// #
    /// let acc = &mut Accelerator2d::new();
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let psip = MagneticFlux::Poloidal(0.015);
    ///
    /// let db_dpsit_dtheta = bfield.eval_deriv_mixed(psit, 3.14, acc)?;
    /// let db_dpsip_dtheta = bfield.eval_deriv_mixed(psip, 3.14, acc)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_deriv_mixed(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<f64, EvalError>;

    /// Optimized version of:
    /// + [`Bfield::eval_b`]
    /// + [`Bfield::eval_deriv_flux`]
    /// + [`Bfield::eval_deriv_theta`]
    /// + [`Bfield::eval_deriv_flux2`]
    /// + [`Bfield::eval_deriv_theta2`]
    /// + [`Bfield::eval_deriv_mixed`]
    ///
    /// For analytical objects, calculating both quantities on the same function *may* enable some
    /// compiler optimizations.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn eval_packed2(
        &self,
        flux: MagneticFlux,
        theta: f64,
        acc: &mut Accelerator2d,
    ) -> Result<(f64, f64, f64, f64, f64, f64), EvalError>;
}

/// Electric field related quantities computation.
pub trait Efield: MachineObject + Debug + Send + Sync {
    /// Calculates `E(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let e = efield.eval_e(psit)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_e(&self, flux: MagneticFlux) -> Result<f64, EvalError>;

    /// Calculates `Φ(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.35);
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let psip = MagneticFlux::Poloidal(0.01);
    /// let phi = efield.eval_phi(psip)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phi(&self, flux: MagneticFlux) -> Result<f64, EvalError>;

    /// Calculates `dΦ(ψ)/dψ`.
    ///
    /// Since the field is radial, this method is equivalent to `-E(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let dphi = efield.eval_phi_deriv(psit)?;
    ///
    /// assert_eq!(dphi, -efield.eval_e(psit)?);
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phi_deriv(&self, flux: MagneticFlux) -> Result<f64, EvalError> {
        Ok(-self.eval_e(flux)?)
    }

    /// Calculates `d²Φ(ψ)/dψ²`.
    ///
    /// Since the field is radial, this method is equivalent to `-dE(ψ)/d(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let efield = GaussianEfield::new(5e-4, lcfs * 0.9, 0.02 * lcfs.value());
    ///
    /// let psit = MagneticFlux::Toroidal(0.01);
    /// let dphi2 = efield.eval_phi_deriv2(psit)?;
    ///
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phi_deriv2(&self, flux: MagneticFlux) -> Result<f64, EvalError>;
}

/// Single perturbation mode related quantities computation.
///
/// Provides methods for the evaluation of the mode `m` itself as well as the perturbative parallel
/// electric field `φ` it may induce. Time-independent implementors must always return 0.0 for all
/// `φ` related methods.
#[expect(
    private_bounds,
    reason = "only used internally for creating Perturbation"
)]
pub trait Mode: MachineObject + DynModeClone + Debug + Send + Sync {
    /// Returns the poloidal mode number `m`.
    fn m(&self) -> i64;

    /// Returns the toroidal mode number `n`.
    fn n(&self) -> i64;

    /// Returns the poloidal mode number `m` as an `f64`.
    fn mf64(&self) -> f64;

    /// Returns the toroidal mode number `n` as an `f64`.
    fn nf64(&self) -> f64;

    /// Returns the mode frequency `ω`.
    fn omega(&self) -> f64;

    /// Updates the `cache`'s dynamical variables `ψ`, `θ`, `ζ` and `t` as well as any derived
    /// quantities to be used in the evaluations.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    fn update_cache(
        &self,
        cache: &mut ModeCache,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
    ) -> Result<(), EvalError>;

    /// Calculates the mode's amplitude `α(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let ampl_of_psit = mode.eval_amplitude(psit, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_amplitude(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError>;

    /// Calculates the induced electric potential's amplitude `φ(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let phi_of_psit = mode.eval_phi_amplitude(psit, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phi_amplitude(
        &self,
        flux: MagneticFlux,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the mode's phase `β(ψ)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let phase_of_psip = mode.eval_phase(psip, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phase(&self, flux: MagneticFlux, cache: &mut ModeCache) -> Result<f64, EvalError>;

    /// Calculates the mode's value `α(ψ, θ, ζ, t)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let a_of_psip = mode.eval_a(psip, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_a(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the mode's derivative with respect to the magnetic flux `dα(ψ, θ, ζ, t)/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let da_dpsit = mode.eval_da_dflux(psit, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_da_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the mode's derivative with respect to `θ`, `dα(ψ, θ, ζ, t)/dθ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Toroidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let da_dtheta = mode.eval_da_dtheta(psit, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_da_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the mode's derivative with respect to `ζ`, `dα(ψ, θ, ζ, t)/dζ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let da_dzeta = mode.eval_da_dzeta(psip, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_da_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the mode's derivative with respect to `t`, `dα(ψ, θ, ζ, t)/dt`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let da_dt = mode.eval_da_dt(psip, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_da_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the value of the induced electric potential, `φ(ψ, θ, ζ, t)`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let phi_of_psit = mode.eval_phi(psit, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_phi(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the derivative of the induced electric potential `φ` with respect to `ψ`,
    /// `dφ(ψ, θ, ζ, t)/dψ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dphi_dpsip = mode.eval_dphi_dflux(psip, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_dphi_dflux(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the derivative of the induced electric potential `φ` with respect to `θ`,
    /// `dφ(ψ, θ, ζ, t)/dθ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let dphi_dtheta = mode.eval_dphi_dtheta(psit, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_dphi_dtheta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the derivative of the induced electric potential `φ` with respect to `ζ`,
    /// `dφ(ψ, θ, ζ, t)/dζ`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psip = MagneticFlux::Poloidal(0.01);
    ///
    /// let dphi_dzeta = mode.eval_dphi_dzeta(psip, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_dphi_dzeta(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;

    /// Calculates the derivative of the induced electric potential `φ` with respect to `t`,
    /// `dφ(ψ, θ, ζ, t)/dt`.
    ///
    /// # Errors
    ///
    /// Returns an [`EvalError`] if the evaluation fails for any reason.
    ///
    /// # Example
    ///
    /// ```
    /// # use dexter_machine::*;
    /// let lcfs = MagneticFlux::Poloidal(0.45);
    /// let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, 0.0);
    ///
    /// let mut cache = ModeCache::default();
    /// let psit = MagneticFlux::Toroidal(0.01);
    ///
    /// let dphi_dt = mode.eval_dphi_dt(psit, 0.2, 0.3, 0.0, &mut cache)?;
    /// # Ok::<_, MachineError>(())
    /// ```
    fn eval_dphi_dt(
        &self,
        flux: MagneticFlux,
        theta: f64,
        zeta: f64,
        t: f64,
        cache: &mut ModeCache,
    ) -> Result<f64, EvalError>;
}

// ================================================================================================

/// Convenient implementation for calling `obj.into()` when creating an `OwnedMachine`
/// or `Perturbation`.
macro_rules! impl_into_box_from_object {
    ($trait: ident) => {
        /// For convenience, mostly for test 'fixtures'.
        impl<T> From<T> for Box<dyn $trait>
        where
            T: $trait + 'static,
        {
            fn from(value: T) -> Self {
                Box::new(value)
            }
        }
    };
}

impl_into_box_from_object!(Geometry);
impl_into_box_from_object!(Qfactor);
impl_into_box_from_object!(Bfield);
impl_into_box_from_object!(Efield);
impl_into_box_from_object!(Mode);

// ================================================================================================

// HACK: This is necessary to clone `dynMode` = `Box<dyn Mode>`.
// https://stackoverflow.com/questions/30353462/how-to-clone-a-struct-storing-a-boxed-trait-object

/// Clone `Box<dyn Mode>`.
trait DynModeClone {
    /// Clone box.
    fn clone_box(&self) -> DynMode;
}

impl<M> DynModeClone for M
where
    M: 'static + Mode + Clone,
{
    fn clone_box(&self) -> DynMode {
        Box::new(self.clone())
    }
}

impl Clone for DynMode {
    fn clone(&self) -> Self {
        self.clone_box()
    }
}
