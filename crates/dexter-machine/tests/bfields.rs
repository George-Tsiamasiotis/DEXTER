//! Test Bfields functionality.

#![allow(unused_variables)]

use std::{f64::consts::TAU, path::PathBuf};

use approx::{assert_abs_diff_eq, assert_relative_eq};
use dexter_common::{Interpolation1dType::*, Interpolation2dType::*};
use dexter_machine::MagneticFlux::*;
use dexter_machine::*;
use ndarray::{Array1, ArrayView2};

#[test]
#[rustfmt::skip]
fn lar_bfield() {
    let bfield = LarBfield;
    assert_eq!(bfield.psit_state(), FluxCoordinateState::Good);
    assert_eq!(bfield.psip_state(), FluxCoordinateState::Bad);

    let acc = &mut Accelerator2d::new();
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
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
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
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

#[test]
fn bfield_1d_packed_evals() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let nc = NcBfieldBuilder::new(&path, Akima, Bicubic).build().unwrap();
    let lar = LarBfield;

    for lcfs in [Toroidal(0.05), Poloidal(0.05)] {
        let flux_values = Array1::linspace(1e-6, (lcfs * 0.99).value(), 10);
        let flux_array = lcfs.kind().to_magnetic_flux_array(flux_values);

        let test_bfield = |bfield: &dyn Bfield| {
            let acc = &mut Accelerator::new();
            for i in 0..flux_array.len() {
                let flux = flux_array.get(i).unwrap();
                let eval_g = bfield.eval_g(flux, acc).unwrap();
                let eval_i = bfield.eval_i(flux, acc).unwrap();
                let eval_g_deriv = bfield.eval_g_deriv(flux, acc).unwrap();
                let eval_i_deriv = bfield.eval_i_deriv(flux, acc).unwrap();
                let eval_g_deriv2 = bfield.eval_g_deriv2(flux, acc).unwrap();
                let eval_i_deriv2 = bfield.eval_i_deriv2(flux, acc).unwrap();

                let (eval_g_packed, eval_g_deriv_packed) = bfield.eval_g_packed(flux, acc).unwrap();
                let (eval_i_packed, eval_i_deriv_packed) = bfield.eval_i_packed(flux, acc).unwrap();

                assert_eq!(eval_g, eval_g_packed);
                assert_eq!(eval_i, eval_i_packed);
                assert_eq!(eval_g_deriv, eval_g_deriv_packed);
                assert_eq!(eval_i_deriv, eval_i_deriv_packed);

                let (eval_g_packed2, eval_g_deriv_packed2, eval_g_deriv2_packed2) =
                    bfield.eval_g_packed2(flux, acc).unwrap();
                let (eval_i_packed2, eval_i_deriv_packed2, eval_i_deriv2_packed2) =
                    bfield.eval_i_packed2(flux, acc).unwrap();

                assert_eq!(eval_g, eval_g_packed2);
                assert_eq!(eval_i, eval_i_packed2);
                assert_eq!(eval_g_deriv, eval_g_deriv_packed2);
                assert_eq!(eval_i_deriv, eval_i_deriv_packed2);
                assert_eq!(eval_g_deriv2, eval_g_deriv2_packed2);
                assert_eq!(eval_i_deriv2, eval_i_deriv2_packed2);
            }
        };

        test_bfield(&lar); // currents don't check the flux' kind
        test_bfield(&nc);
    }
}

#[test]
#[rustfmt::skip]
fn bfield_2d_packed_evals() {
    let lcfs = Toroidal(0.05);
    let lar = LarBfield;
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let nc = NcBfieldBuilder::new(&path, Akima, Bicubic).build().unwrap();

    let theta_values = Array1::linspace(0.0, TAU, 10);
    let flux_values = Array1::linspace(1e-6, (lcfs * 0.99).value(), 10);
    let flux_array = lcfs.kind().to_magnetic_flux_array(flux_values);

    let test_bfield = |bfield: &dyn Bfield| {
        let acc = &mut Accelerator2d::new();
        for i in 0..flux_array.len() {
            let flux = flux_array.get(i).unwrap();
            let theta = theta_values[i];
            let eval = bfield.eval_b(flux, theta, acc).unwrap();
            let eval_deriv_flux = bfield.eval_deriv_flux(flux, theta, acc).unwrap();
            let eval_deriv_theta = bfield.eval_deriv_theta(flux, theta, acc).unwrap();
            let eval_deriv_flux2 = bfield.eval_deriv_flux2(flux, theta, acc).unwrap();
            let eval_deriv_theta2 = bfield.eval_deriv_theta2(flux, theta, acc).unwrap();
            let eval_deriv_mixed = bfield.eval_deriv_mixed(flux, theta, acc).unwrap();

            let (eval_packed, eval_deriv_flux_packed, eval_deriv_theta_packed) =
                bfield.eval_packed(flux, theta, acc).unwrap();

            assert_eq!(eval, eval_packed);
            assert_eq!(eval_deriv_flux, eval_deriv_flux_packed);
            assert_eq!(eval_deriv_theta, eval_deriv_theta_packed);

            let (
                eval_packed2,
                eval_deriv_flux_packed2,
                eval_deriv_theta_packed2,
                eval_deriv_flux2_packed2,
                eval_deriv_theta2_packed2,
                eval_deriv_mixed_packed2,
            ) = bfield.eval_packed2(flux, theta, acc).unwrap();

            assert_relative_eq!(eval, eval_packed2, epsilon=1e-15);
            assert_relative_eq!(eval_deriv_flux, eval_deriv_flux_packed2, epsilon=1e-15);
            assert_relative_eq!(eval_deriv_theta, eval_deriv_theta_packed2, epsilon=1e-15);
            assert_relative_eq!(eval_deriv_flux2, eval_deriv_flux2_packed2, epsilon=1e-15);
            assert_relative_eq!(eval_deriv_theta2, eval_deriv_theta2_packed2, epsilon=1e-15);
            assert_relative_eq!(eval_deriv_mixed, eval_deriv_mixed_packed2, epsilon=1e-15);
        }
    };

    test_bfield(&lar);
    test_bfield(&nc);
}
