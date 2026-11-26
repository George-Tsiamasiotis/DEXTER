//! Test Modes functionality.

#![allow(unused_variables)]

use approx::assert_relative_eq;
use dexter_common::Interpolation1dType::Cubic;
use dexter_machine::*;
use ndarray::Array1;
use std::{
    f64::consts::{PI, TAU},
    path::PathBuf,
};

#[rustfmt::skip]
fn _test_potentials_of_time_independent_mode(mode: &dyn Mode, flux: MagneticFlux) {
    let mut c = ModeCache::default();
    let (theta, zeta, t) = (1.0, 2.0, 3.0);
    assert_eq!(mode.eval_da_dt(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(mode.eval_phi_amplitude(flux, &mut c).unwrap(),0.0);
    assert_eq!(mode.eval_phi(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(mode.eval_dphi_dflux(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(mode.eval_dphi_dtheta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(mode.eval_dphi_dzeta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(mode.eval_dphi_dt(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
}

#[test]
#[rustfmt::skip]
fn flute_mode_toroidal_lcfs() {
    let lcfs = MagneticFlux::Toroidal(0.45);
    let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, PI);
    assert_eq!(mode.psit_state(), FluxCoordinateState::Good);
    assert_eq!(mode.psip_state(), FluxCoordinateState::Bad);

    assert_eq!(mode.machine_type(), MachineType::Analytical);
    assert_eq!(mode.epsilon(), 1e-3);
    assert_eq!(mode.m(), 3);
    assert_eq!(mode.n(), 2);
    assert_eq!(mode.phase(), PI);

    let psit = MagneticFlux::Toroidal(0.01);
    let theta = 3.14;
    let zeta = 1.0;
    let t = 8.0;
    let mut c = ModeCache::default();

    assert!(mode.eval_amplitude(psit, &mut c).unwrap().is_finite());
    assert!(mode.eval_phase(psit, &mut c).unwrap().is_finite());
    assert!(mode.eval_a(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dflux(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dtheta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dzeta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    _test_potentials_of_time_independent_mode(&mode, psit);

    let psip = MagneticFlux::Poloidal(0.01);
    assert!(mode.eval_amplitude(psip, &mut c).is_err());
    assert!(mode.eval_phase(psip, &mut c).is_ok()); // returns a constant
    assert!(mode.eval_a(psip, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dflux(psip, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dtheta(psip, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dzeta(psip, theta, zeta, t, &mut c).is_err());
    _test_potentials_of_time_independent_mode(&mode, psip);

    assert_eq!(c.misses(), 2);
    assert_eq!(c.hits(), 3);
}

#[test]
#[rustfmt::skip]
fn flute_mode_poloidal_lcfs() {
    let lcfs = MagneticFlux::Poloidal(0.45);
    let mode = StaticFluteMode::new(1e-3, lcfs, 3, 2, PI);
    assert_eq!(mode.psit_state(), FluxCoordinateState::Bad);
    assert_eq!(mode.psip_state(), FluxCoordinateState::Good);

    assert_eq!(mode.machine_type(), MachineType::Analytical);
    assert_eq!(mode.epsilon(), 1e-3);
    assert_eq!(mode.m(), 3);
    assert_eq!(mode.n(), 2);
    assert_eq!(mode.phase(), PI);

    let psip = MagneticFlux::Poloidal(0.01);
    let theta = 3.14;
    let zeta = 1.0;
    let t = 8.0;
    let mut c = ModeCache::default();

    assert!(mode.eval_amplitude(psip, &mut c).unwrap().is_finite());
    assert!(mode.eval_phase(psip, &mut c).unwrap().is_finite());
    assert!(mode.eval_a(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dflux(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dtheta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dzeta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    _test_potentials_of_time_independent_mode(&mode, psip);

    let psit = MagneticFlux::Toroidal(0.01);
    assert!(mode.eval_amplitude(psit, &mut c).is_err());
    assert!(mode.eval_phase(psit, &mut c).is_ok()); // returns a constant
    assert!(mode.eval_a(psit, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dflux(psit, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dtheta(psit, theta, zeta, t, &mut c).is_err());
    assert!(mode.eval_da_dzeta(psit, theta, zeta, t, &mut c).is_err());
    _test_potentials_of_time_independent_mode(&mode, psit);

    assert_eq!(c.misses(), 2);
    assert_eq!(c.hits(), 3);
}

#[test]
#[rustfmt::skip]
fn nc_flute_mode() {
    let path = PathBuf::from(extract::TEST_NETCDF_PATH);
    let typ = Interpolation1dType::Steffen;
    let (m, n) = (3, 2);
    use PhaseMethod::Interpolation;
    let builder = NcFluteModeBuilder::new(&path, typ, m, n).with_phase_method(Interpolation);
    let mode = builder.build().unwrap();
    assert_eq!(mode.psit_state(), FluxCoordinateState::Good);
    assert_eq!(mode.psip_state(), FluxCoordinateState::Good);

    assert_eq!(mode.machine_type(), MachineType::Numerical);
    assert_eq!(mode.m(), 3);
    assert_eq!(mode.n(), 2);
    assert!(matches!(mode.phase_method(), Interpolation));

    let netcdf_version: semver::Version = mode.netcdf_version();
    let path: PathBuf = mode.path();
    let interp_type: Interpolation1dType = mode.interp_type();
    let psit_state: FluxCoordinateState = mode.psit_state();
    let psip_state: FluxCoordinateState = mode.psip_state();
    let psit_values: &[f64] = mode.psit_values().unwrap();
    let psip_values: &[f64] = mode.psip_values().unwrap();
    let alpha_values: &[f64] = mode.alpha_values();
    let phase_values: &[f64] = mode.phase_values().unwrap();
    assert!(mode.constant_phase().is_none());
    assert_eq!(mode.analytical_threshold_index(), 3);


    let psit = MagneticFlux::Toroidal(0.01);
    let psip = MagneticFlux::Poloidal(0.015);
    let theta = 3.14;
    let zeta = 1.0;
    let t = 8.0;
    let mut c = ModeCache::default();

    assert!(mode.eval_amplitude(psit, &mut c).unwrap().is_finite());
    assert!(mode.eval_amplitude(psip, &mut c).unwrap().is_finite());
    assert!(mode.eval_phase(psit, &mut c).unwrap().is_finite());
    assert!(mode.eval_phase(psip, &mut c).unwrap().is_finite());
    assert!(mode.eval_a(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_a(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dtheta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dtheta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dzeta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(mode.eval_da_dzeta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    _test_potentials_of_time_independent_mode(&mode, psit);
    _test_potentials_of_time_independent_mode(&mode, psip);
}

#[test]
#[rustfmt::skip]
fn analytical_array_flute_mode_equivalence() {
    let lcfs = MagneticFlux::Toroidal(0.45);
    let qfactor = UnityQfactor::new(lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .build();

    let statf = StaticFluteMode::new(1e-3, lcfs, 3, 2, PI);
    let num = 1000;
    let psits = Array1::linspace(0.0, lcfs.value(),num);
    let statc = &mut ModeCache::default();
    let alphas = psits.map(|psit| {
        statf.eval_amplitude(MagneticFlux::Toroidal(*psit), statc)
            .unwrap()
    });

    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let array = ArrayFluteModeBuilder::new(&flux_array, Cubic, statf.m(), statf.n(), 0.0)
        .from_alpha_values(alphas.as_slice().unwrap())
        .with_constant_phi(0.0)
        .with_constant_phase(statf.phase())
        .with_analytical_threshold_index(0)
        .build(machine)
        .unwrap();

    let thetas = Array1::linspace(0.0, TAU, num);
    let zetas = Array1::linspace(0.0, TAU, num);
    let ts= Array1::linspace(0.0, 1e10, num);

    let arrayc = &mut ModeCache::default();
    let epsilon = 1e-6;
    for i in 10..(num-10) {
        let flux = MagneticFlux::Toroidal(psits[i]);
        let theta = thetas[i];
        let zeta =zetas[i];
        let t= ts[i];
        assert_relative_eq!(
            statf.eval_amplitude(flux, statc).unwrap(),
            array.eval_amplitude(flux, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_phase(flux, statc).unwrap(),
            array.eval_phase(flux, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_a(flux, theta, zeta, t, statc).unwrap(),
            array.eval_a(flux, theta, zeta, t, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_da_dflux(flux, theta, zeta, t, statc).unwrap(),
            array.eval_da_dflux(flux, theta, zeta, t, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_da_dtheta(flux, theta, zeta, t, statc).unwrap(),
            array.eval_da_dtheta(flux, theta, zeta, t, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_da_dzeta(flux, theta, zeta, t, statc).unwrap(),
            array.eval_da_dzeta(flux, theta, zeta, t, arrayc).unwrap(),
            epsilon=epsilon,
        );
        assert_relative_eq!(
            statf.eval_da_dt(flux, theta, zeta, t, statc).unwrap(),
            array.eval_da_dt(flux, theta, zeta, t, arrayc).unwrap(),
            epsilon=epsilon,
        );
    }
}
