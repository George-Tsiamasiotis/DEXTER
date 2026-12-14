//! Test Bfields functionality.

#![allow(unused_variables)]

use std::path::PathBuf;

use approx::assert_abs_diff_eq;
use dexter_common::{Interpolation1dType::Linear, Interpolation2dType::Bilinear};
use dexter_machine::*;
use ndarray::ArrayView2;

#[test]
#[rustfmt::skip]
fn lar_bfield() {
    let bfield = LarBfield;
    assert_eq!(bfield.psit_state(), FluxCoordinateState::Good);
    assert_eq!(bfield.psip_state(), FluxCoordinateState::Bad);

    let acc = &mut Accelerator2d::new();
    let psit = MagneticFlux::Toroidal(0.01);
    let psip = MagneticFlux::Poloidal(0.015);
    let theta = 3.14;

    assert_eq!(bfield.eval_g(psit, acc.xacc()).unwrap(), 1.0);
    assert_eq!(bfield.eval_g(psip, acc.xacc()).unwrap(), 1.0);
    assert_eq!(bfield.eval_i(psit, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_i(psip, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_g_deriv(psit, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_g_deriv(psip, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_i_deriv(psit, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_i_deriv(psip, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_g_deriv2(psit, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_g_deriv2(psip, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_i_deriv2(psit, acc.xacc()).unwrap(), 0.0);
    assert_eq!(bfield.eval_i_deriv2(psip, acc.xacc()).unwrap(), 0.0);
    assert!(bfield.eval_b(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux2(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta2(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_mixed(psit, theta, acc).unwrap().is_finite());

    assert!(matches!(
        bfield.eval_b(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
    assert!(matches!(
        bfield.eval_deriv_flux(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
    assert!(matches!(
        bfield.eval_deriv_theta(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
    assert!(matches!(
        bfield.eval_deriv_flux2(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
    assert!(matches!(
        bfield.eval_deriv_theta2(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
    assert!(matches!(
        bfield.eval_deriv_mixed(psip, theta, acc),
        Err(EvalError::UndefinedEvaluation(..))
    ));
}

#[test]
#[rustfmt::skip]
fn nc_bfield_no_pad() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let builder = NcBfieldBuilder::new(&path, Linear, Bilinear).with_padding(0);
    let bfield = dbg!(builder.build().unwrap());
    assert_eq!(bfield.psit_state(), FluxCoordinateState::Good);
    assert_eq!(bfield.psip_state(), FluxCoordinateState::Good);

    let machine_type: MachineType = bfield.machine_type();
    let netcdf_version: semver::Version = bfield.netcdf_version();
    let path: PathBuf = bfield.path();
    let interp1d_type: Interpolation1dType = bfield.interp1d_type();
    let interp2d_type: Interpolation2dType = bfield.interp2d_type();
    let baxis: f64 = bfield.baxis();
    let shape: (usize, usize) = bfield.shape();
    let psit_state: FluxCoordinateState = bfield.psit_state();
    let psip_state: FluxCoordinateState = bfield.psip_state();
    let psit_array: &[f64] = bfield.psit_values().unwrap();
    let psip_array: &[f64] = bfield.psip_values().unwrap();
    let theta_array: &[f64] = bfield.theta_values();
    let theta_array_padded: &[f64] = bfield.theta_array_padded();
    let g_array: &[f64] = bfield.g_values();
    let i_array: &[f64] = bfield.i_values();
    let b_array: ArrayView2<f64> = bfield.b_array();
    let b_array_padded: ArrayView2<f64> = bfield.b_array_padded();

    assert_eq!(theta_array, theta_array_padded);
    assert_eq!(b_array, b_array_padded);
    assert_eq!(bfield.padding_theta(), 0.0);

    let acc = &mut Accelerator2d::new();
    let psit = MagneticFlux::Toroidal(0.01);
    let psip = MagneticFlux::Poloidal(0.015);
    let theta = 3.14;

    assert!(bfield.eval_g(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_g(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_g_deriv(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_g_deriv(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i_deriv(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i_deriv(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_g_deriv2(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_g_deriv2(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i_deriv2(psit, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_i_deriv2(psip, acc.xacc()).unwrap().is_finite());
    assert!(bfield.eval_b(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_b(psip, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux(psip, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta(psip, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux2(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_flux2(psip, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta2(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_theta2(psip, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_mixed(psit, theta, acc).unwrap().is_finite());
    assert!(bfield.eval_deriv_mixed(psip, theta, acc).unwrap().is_finite());
}

#[test]
fn nc_bfield_pad() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let no_pad_builder = NcBfieldBuilder::new(&path, Linear, Bilinear).with_padding(0);
    let pad_builder = NcBfieldBuilder::new(&path, Linear, Bilinear).with_padding(10);
    let no_pad_bfield = dbg!(no_pad_builder.build().unwrap());
    let pad_bfield = dbg!(pad_builder.build().unwrap());

    assert_eq!(no_pad_bfield.padding(), 0);
    assert_eq!(pad_bfield.padding(), 10);

    // Since the `θ` values are equidistant by construction, the padding angle should be
    // equal to `-dθ * padding`, where `dθ` the distance between to neighboring `θ` values
    let theta_array = pad_bfield.theta_values();
    let dtheta0 = theta_array[1] - theta_array[0];
    assert_abs_diff_eq!(
        pad_bfield.padding_theta(),
        -dtheta0 * pad_bfield.padding() as f64,
        epsilon = 1e-10
    );

    let netcdf_shape = no_pad_bfield.shape();

    assert_eq!(netcdf_shape.0, pad_bfield.shape().0);
    assert_eq!(
        netcdf_shape.1,
        pad_bfield.shape_padded().1 - 2 * pad_bfield.padding()
    );
}
