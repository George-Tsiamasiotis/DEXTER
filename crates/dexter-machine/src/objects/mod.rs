//! Machine representation objects.

pub(crate) mod flux_coordinate_array;
pub(crate) mod getters;

pub(crate) mod bfields;
pub(crate) mod efields;
pub(crate) mod geometries;
pub(crate) mod modes;
pub(crate) mod perturbation;
pub(crate) mod qfactors;

pub(crate) use flux_coordinate_array::{FluxCoordinateArray, FluxCoordinateState};
use rsl_interpolation::InterpolationError;

use crate::{MachineError, NcError};
use dexter_common::{Interpolation1dType, prepend_value_to_array, prepend_value_to_slice};
use ndarray::{Array1, Array2, concatenate, s};

/// Describes the type of machine.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MachineType {
    /// Machine reconstructed from numerical data.
    ///
    /// Evaluations are calculated by interpolation.
    Numerical,
    /// Machine described by analytical formulas.
    ///
    /// Evaluations are calculated by simply evaluating the formulas.
    Analytical,
}

/// Patches the `FluxCoordinateArrays` and any dependent values with the correct value on the axis
/// by extrapolating the first 5 values.
///
/// This method assumes that neither of the fluxes start at `ψ=0`.
///
/// The `arrays` parameter contains all the arrays that must be extrapolated w.r.t. the flux.
///
/// # Errors
///
/// This method returns a [`MachineError::InterpolationError`] if the 'good' flux array does not
/// have enough points to build the interpolator.
#[expect(clippy::panic_in_result_fn, reason = "assertions")]
fn extrap_fluxes_and_arrays_to_axis(
    psit: &mut FluxCoordinateArray,
    psip: &mut FluxCoordinateArray,
    arrays: &mut [&mut Array1<f64>],
    interp_type: Interpolation1dType,
) -> Result<(), MachineError> {
    use dexter_common::make_interp;
    use rsl_interpolation::Accelerator;

    const POINTS: usize = 5;

    // Use a good flux to perform the interpolations.
    let (flux, starting_length) = if psit.state() == FluxCoordinateState::Good {
        (&psit, psit.len())
    } else {
        (&psip, psip.len())
    };

    if flux.len() < POINTS {
        // max of all interpolators' minima number of points
        return Err(MachineError::InterpolationError(
            InterpolationError::NotEnoughPoints,
        ));
    }

    if flux.first().is_some_and(|first| first != 0.0) {
        for array in arrays.iter_mut() {
            let xa = &flux.uvalues()[0..POINTS];
            let yarray = &array.slice(s![0..POINTS]);
            let Some(ya) = yarray.as_slice() else {
                unreachable!("length checked")
            };
            let Ok(interp) = make_interp(interp_type, xa, ya) else {
                unreachable!("min points checked, flux is good and arrays have the same length")
            };

            let axis_value = interp.eval_extrap(xa, ya, 0.0, &mut Accelerator::new());
            **array = prepend_value_to_array(array, axis_value);
        }
    }

    /// Updates the `FluxCoordinateArray` with the prepended values.
    fn prepend_zero(flux: &mut FluxCoordinateArray) {
        if let Some(values) = flux.values() {
            flux.update_values(prepend_value_to_slice(values, 0.0));
        }
    }
    prepend_zero(psit);
    prepend_zero(psip);

    // Sanity check
    for new_flux in [psit, psip] {
        if new_flux.state() != FluxCoordinateState::NoValues {
            assert_eq!(new_flux.first(), Some(0.0), "flux axis extrap error");
            assert_eq!(
                new_flux.len(),
                starting_length + 1,
                "flux axis extrap error"
            );
        }
    }
    for array in arrays {
        assert_eq!(array.len(), starting_length + 1, "array axis extrap error");
    }

    Ok(())
}

/// Extrapolates a 2D array (e.g. B, R and Z) to the magnetic axis by adding an extra row with
/// the on-axis value.
fn extrap_2d_array_to_axis(array: &Array2<f64>, value: f64) -> Result<Array2<f64>, NcError> {
    let axis = Array2::from_elem((1, array.ncols()), value);

    concatenate(ndarray::Axis(0), &[axis.view(), array.view()]).or(Err(NcError::PaddingError(
        "2D axis extrapolation concatenation error.".into(),
    )))
}

/// Debug-asserts that `r` is non-negative.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_non_negative_r {
    ($r: expr) => {
        debug_assert!($r >= 0.0, "Encountered negative r")
    };
}

/// Debug-asserts that `flux` is non-negative.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_non_negative_flux {
    ($flux: expr) => {
        debug_assert!($flux.value() >= 0.0, "Encountered negative magnetic flux")
    };
}

/// Debug-asserts that `psit` is non-negative.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_non_negative_psit {
    ($psit: expr) => {
        debug_assert!($psit >= 0.0, "Encountered negative ψt")
    };
}

/// Debug-asserts that `psip` is non-negative.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_non_negative_psip {
    ($psip: expr) => {
        debug_assert!($psip >= 0.0, "Encountered negative ψp")
    };
}

/// Debug-asserts that `theta` is 2π-modulo.
///
/// This is needed since the B array padding extends the interpolation domain.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_is_2pi_modulo {
    ($theta: expr) => {
        debug_assert!((0.0..=TAU).contains(&$theta), "Encountered non-2π-modulo θ")
    };
}

/// Debug-asserts that the wrapped expression `is_finite()` and returns it.
///
/// Use `std::debug_assert` and `std::dbg` syntax.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_is_finite {
    ($arg: expr) => {
        if std::cfg!(debug_assertions) {
            if $arg.is_finite() {
                $arg
            } else {
                panic!(
                    "[{}:{}:{}]: NaN value encountered",
                    std::file!(),
                    std::line!(),
                    std::column!(),
                )
            }
        } else {
            $arg
        }
    };
}

/// Debug-asserts that the packed wrapped expression `is_finite()` and returns it.
///
/// Use `std::debug_assert` and `std::dbg` syntax.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_packed_is_finite {
    ($arg: expr) => {
        if std::cfg!(debug_assertions) {
            if $arg.0.is_finite() && $arg.1.is_finite() {
                $arg
            } else {
                panic!(
                    "[{}:{}:{}]: NaN value encountered in packed evaluation method",
                    std::file!(),
                    std::line!(),
                    std::column!(),
                )
            }
        } else {
            $arg
        }
    };
}

/// Debug-asserts that the packed2 wrapped expression `is_finite()` and returns it.
///
/// Use `std::debug_assert` and `std::dbg` syntax.
#[doc(hidden)]
#[macro_export]
macro_rules! debug_assert_packed2_is_finite {
    ($arg: expr) => {
        if std::cfg!(debug_assertions) {
            if $arg.0.is_finite() && $arg.1.is_finite() && $arg.2.is_finite() {
                $arg
            } else {
                panic!(
                    "[{}:{}:{}]: NaN value encountered in packed2 evaluation method",
                    std::file!(),
                    std::line!(),
                    std::column!(),
                )
            }
        } else {
            $arg
        }
    };
}
