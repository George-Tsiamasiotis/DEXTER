//! Test Qfactors functionality.

#![allow(unused_variables)]

use std::path::PathBuf;

use approx::{assert_abs_diff_eq, assert_relative_eq};
use dexter_machine::{MagneticFlux::*, *};
use ndarray::Array1;

#[test]
fn unity_qfactor() {
    let qfactor = UnityQfactor::new(Toroidal(0.45));

    assert_eq!(qfactor.psit_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.psip_state(), FluxCoordinateState::Good);

    let mut acc = Accelerator::new();
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
    assert_abs_diff_eq!(qfactor.eval_q(psit, &mut acc).unwrap(), 1.0);
    assert_abs_diff_eq!(qfactor.eval_q(psip, &mut acc).unwrap(), 1.0);
    assert_abs_diff_eq!(qfactor.eval_q_deriv(psit, &mut acc).unwrap(), 0.0);
    assert_abs_diff_eq!(qfactor.eval_q_deriv(psip, &mut acc).unwrap(), 0.0);
    assert_abs_diff_eq!(qfactor.eval_iota(psit, &mut acc).unwrap(), 1.0);
    assert_abs_diff_eq!(qfactor.eval_iota(psip, &mut acc).unwrap(), 1.0);
    assert_abs_diff_eq!(qfactor.eval_iota_deriv(psit, &mut acc).unwrap(), 0.0);
    assert_abs_diff_eq!(qfactor.eval_iota_deriv(psip, &mut acc).unwrap(), 0.0);
    assert_abs_diff_eq!(qfactor.eval_other(psit, &mut acc).unwrap(), Poloidal(0.01));
    assert_abs_diff_eq!(qfactor.eval_other(psip, &mut acc).unwrap(), Toroidal(0.015));
    assert_abs_diff_eq!(qfactor.eval_deriv_of_other(psit, &mut acc).unwrap(), 1.0);
    assert_abs_diff_eq!(qfactor.eval_deriv_of_other(psip, &mut acc).unwrap(), 1.0);

    assert!(qfactor.eval_psit_of_q(1.0, &mut acc).is_err());
    assert!(qfactor.eval_psip_of_q(1.0, &mut acc).is_err());

    assert_eq!(qfactor.psit_last(), Toroidal(0.45));
    assert_eq!(qfactor.psip_last(), Poloidal(0.45));
}

#[test]
fn parabolic_qfactor() {
    let qfactor = ParabolicQfactor::new(1.1, 3.8, Toroidal(0.45));

    assert_eq!(qfactor.psit_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.psip_state(), FluxCoordinateState::Good);

    let qaxis: f64 = qfactor.qaxis();
    let qlast: f64 = qfactor.qlast();
    let psit_last: MagneticFlux = qfactor.psit_last();
    let psip_last: MagneticFlux = qfactor.psip_last();

    let acc = &mut Accelerator::new();
    let q = 1.3;
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
    assert!(qfactor.eval_q(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_other(psit, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_other(psip, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_deriv_of_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_of_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_psit_of_q(q, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_psip_of_q(q, acc).unwrap().value().is_finite());
}

#[test]
fn array_qfactor_toroidal() {
    let psit_array = MagneticFluxArray::Toroidal(Array1::linspace(0.0, 0.5, 50));
    let q_values = 1.5 + &psit_array.values().powi(2) * 20.0;

    let qfactor = ArrayQfactor::build(
        &psit_array,
        q_values.as_slice().unwrap(),
        Interpolation1dType::Akima,
    )
    .unwrap();

    assert_eq!(qfactor.psit_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.psip_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.interp_type(), Interpolation1dType::Akima);
    assert_eq!(qfactor.defining_flux(), MagneticFluxKind::Toroidal);

    let machine_type: MachineType = qfactor.machine_type();
    let psit_state: FluxCoordinateState = qfactor.psit_state();
    let psip_state: FluxCoordinateState = qfactor.psip_state();
    let qaxis: f64 = qfactor.qaxis();
    let qlast: f64 = qfactor.qlast();
    let psi_last: MagneticFlux = qfactor.psit_last();
    let psip_last: MagneticFlux = qfactor.psip_last();
    let psi_array: &[f64] = qfactor.psit_values();
    let psip_array: &[f64] = qfactor.psip_values();
    let q_array: &[f64] = qfactor.q_values();

    let acc = &mut Accelerator::new();
    let q = 1.6;
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
    assert!(qfactor.eval_q(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_other(psit, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_other(psip, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_deriv_of_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_of_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_psit_of_q(q, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_psip_of_q(q, acc).unwrap().value().is_finite());
}

#[test]
fn array_qfactor_poloidal() {
    let psit_array = MagneticFluxArray::Poloidal(Array1::linspace(0.0, 0.5, 50));
    let q_values = 1.5 + &psit_array.values().powi(2) * 20.0;

    let qfactor = ArrayQfactor::build(
        &psit_array,
        q_values.as_slice().unwrap(),
        Interpolation1dType::Akima,
    )
    .unwrap();

    assert_eq!(qfactor.psit_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.psip_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.interp_type(), Interpolation1dType::Akima);
    assert_eq!(qfactor.defining_flux(), MagneticFluxKind::Poloidal);

    let machine_type: MachineType = qfactor.machine_type();
    let psit_state: FluxCoordinateState = qfactor.psit_state();
    let psip_state: FluxCoordinateState = qfactor.psip_state();
    let qaxis: f64 = qfactor.qaxis();
    let qlast: f64 = qfactor.qlast();
    let psi_last: MagneticFlux = qfactor.psit_last();
    let psip_last: MagneticFlux = qfactor.psip_last();
    let psi_array: &[f64] = qfactor.psit_values();
    let psip_array: &[f64] = qfactor.psip_values();
    let q_array: &[f64] = qfactor.q_values();

    let acc = &mut Accelerator::new();
    let q = 1.6;
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
    assert!(qfactor.eval_q(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_other(psit, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_other(psip, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_deriv_of_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_of_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_psit_of_q(q, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_psip_of_q(q, acc).unwrap().value().is_finite());
}

#[test]
fn nc_qfactor() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let typ = Interpolation1dType::Cubic;
    let builder = NcQfactorBuilder::new(&path, typ);
    let qfactor = dbg!(builder.build().unwrap());

    assert_eq!(qfactor.psit_state(), FluxCoordinateState::Good);
    assert_eq!(qfactor.psip_state(), FluxCoordinateState::Good);

    let machine_type: MachineType = qfactor.machine_type();
    let netcdf_version: semver::Version = qfactor.netcdf_version();
    let path: PathBuf = qfactor.path();
    let interp_type: Interpolation1dType = qfactor.interp_type();
    let psit_state: FluxCoordinateState = qfactor.psit_state();
    let psip_state: FluxCoordinateState = qfactor.psip_state();
    let qaxis: f64 = qfactor.qaxis();
    let qlast: f64 = qfactor.qlast();
    let psi_last: MagneticFlux = qfactor.psit_last();
    let psip_last: MagneticFlux = qfactor.psip_last();
    let psi_array: &[f64] = qfactor.psit_values();
    let psip_array: &[f64] = qfactor.psip_values();
    let q_array: &[f64] = qfactor.q_values();

    let acc = &mut Accelerator::new();
    let q = 1.2;
    let psit = Toroidal(0.01);
    let psip = Poloidal(0.015);
    assert!(qfactor.eval_q(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_q_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_iota_deriv(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_other(psit, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_other(psip, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_deriv_of_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_of_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psit, acc).unwrap().is_finite());
    assert!(qfactor.eval_deriv_wrt_other(psip, acc).unwrap().is_finite());
    assert!(qfactor.eval_psit_of_q(q, acc).unwrap().value().is_finite());
    assert!(qfactor.eval_psip_of_q(q, acc).unwrap().value().is_finite());
}

#[test]
fn nc_qfactor_inverse_q() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let typ = Interpolation1dType::Akima;
    let builder = NcQfactorBuilder::new(&path, typ);
    let qfactor = dbg!(builder.build().unwrap());
    let acc = &mut Accelerator::new();

    let psit = Toroidal(0.1);
    let q_of_psit = qfactor.eval_q(psit, acc).unwrap();
    let psit_inverse = qfactor.eval_psit_of_q(q_of_psit, acc).unwrap();
    assert_relative_eq!(psit, psit_inverse, epsilon = 1e-6);

    let psip = Poloidal(0.1);
    let q_of_psip = qfactor.eval_q(psip, acc).unwrap();
    let psip_inverse = qfactor.eval_psip_of_q(q_of_psip, acc).unwrap();
    assert_relative_eq!(psip, psip_inverse, epsilon = 1e-6);
}

#[test]
fn qfactor_packed_evals() {
    for lcfs in [Toroidal(0.05), Poloidal(0.05)] {
        let flux_array = lcfs
            .kind()
            .to_magnetic_flux_array(Array1::linspace(0.0, 0.5, 50));
        let q_values = (1.5 + &flux_array.values().powi(2) * 20.0).to_vec();
        let path = PathBuf::from(extract::TEST_NETCDF_PATH);
        let typ = Interpolation1dType::Akima;

        let unity = UnityQfactor::new(lcfs);
        let parabolic = ParabolicQfactor::new(1.1, 3.8, lcfs);
        let array =
            ArrayQfactor::build(&flux_array, &q_values, Interpolation1dType::Akima).unwrap();
        let nc = NcQfactorBuilder::new(&path, typ).build().unwrap();

        let flux_values = Array1::linspace(1e-6, (lcfs * 0.99).value(), 10);
        let flux_array = lcfs.kind().to_magnetic_flux_array(flux_values);

        let test_qfactor = |qfactor: &dyn Qfactor| {
            let acc = &mut Accelerator::new();
            for i in 0..flux_array.len() {
                let flux = flux_array.get(i).unwrap();
                let eval_q = qfactor.eval_q(flux, acc).unwrap();
                let eval_q_deriv = qfactor.eval_q_deriv(flux, acc).unwrap();
                let eval_iota = qfactor.eval_iota(flux, acc).unwrap();
                let eval_iota_deriv = qfactor.eval_iota_deriv(flux, acc).unwrap();

                let (eval_q_packed, eval_q_deriv_packed) =
                    qfactor.eval_q_packed(flux, acc).unwrap();
                let (eval_iota_packed, eval_iota_deriv_packed) =
                    qfactor.eval_iota_packed(flux, acc).unwrap();

                assert_eq!(eval_q, eval_q_packed);
                assert_eq!(eval_q_deriv, eval_q_deriv_packed);
                // These two produce a ~1bit error for some reason, even though they are calculated
                // the exact same way as provided by the trait.
                assert_relative_eq!(eval_iota, eval_iota_packed, epsilon = 1e-15);
                assert_relative_eq!(eval_iota_deriv, eval_iota_deriv_packed, epsilon = 1e-15);
            }
        };

        test_qfactor(&unity);
        test_qfactor(&parabolic);
        test_qfactor(&array);
        test_qfactor(&nc);
    }
}
