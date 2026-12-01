//! Test Perturbation's functionality.

#![allow(unused_variables)]

use std::path::PathBuf;

use dexter_machine::{extract::TEST_NETCDF_PATH, *};

#[rustfmt::skip]
fn _test_potentials_of_time_dependent_perturbations(per: &Perturbation, flux: MagneticFlux) {
    let mut c = per.generate_caches();
    let (theta, zeta, t) = (1.0, 2.0, 3.0);
    assert_eq!(per.eval_das_dt(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(per.eval_phis(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(per.eval_dphis_dflux(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(per.eval_dphis_dtheta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(per.eval_dphis_dzeta(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
    assert_eq!(per.eval_dphis_dt(flux, theta, zeta, t,&mut c).unwrap(), 0.0);
}

#[test]
#[rustfmt::skip]
fn empty_perturbation() {
    let p = Perturbation::zero();
    assert_eq!(p.kind(), PerturbationKind::Zero);
    assert_eq!(p.len(), 0);
    assert!(p.is_empty());
    let mut caches: Box<[ModeCache]>= p.generate_caches();

    let (psit, theta, zeta, t) = (MagneticFlux::Toroidal(0.01), 1.0, 2.0, 0.0);
    assert_eq!(p.eval_as(psit, theta, zeta, t, &mut caches).unwrap(), 0.0);
    assert_eq!(p.eval_das_dflux(psit, theta, zeta, t, &mut caches).unwrap(), 0.0);
    assert_eq!(p.eval_das_dtheta(psit, theta, zeta, t, &mut caches).unwrap(), 0.0);
    assert_eq!(p.eval_das_dzeta(psit, theta, zeta, t, &mut caches).unwrap(), 0.0);
    _test_potentials_of_time_dependent_perturbations(&p, psit);
}

#[test]
#[rustfmt::skip]
fn cos_toroidal_lcfs_perturbation() {
    let lcfs = MagneticFlux::Toroidal(0.45);
    let per = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 1, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    ]);
    assert_eq!(per.kind(), PerturbationKind::Many);
    assert_eq!(per.len(), 3);

    let mut c: Box<[ModeCache]>= per.generate_caches();

    let (psit, theta, zeta, t) = (MagneticFlux::Toroidal(0.01), 1.0, 2.0, 0.0);

    assert!(per.eval_as(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dflux(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dtheta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dzeta(psit, theta, zeta, t, &mut c).unwrap().is_finite());
    _test_potentials_of_time_dependent_perturbations(&per, psit);

    let psip = MagneticFlux::Poloidal(0.015);
    assert!(per.eval_as(psip, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dflux(psip, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dtheta(psip, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dzeta(psip, theta, zeta, t, &mut c).is_err());
    _test_potentials_of_time_dependent_perturbations(&per, psip);
}

#[test]
#[rustfmt::skip]
fn cos_poloidal_lcfs_perturbation() {
    let lcfs = MagneticFlux::Poloidal(0.45);
    let per = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 1, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0)),
    ]);
    assert_eq!(per.kind(), PerturbationKind::Many);
    assert_eq!(per.len(), 3);
    let mut c: Box<[ModeCache]> = per.generate_caches();


    let (psip, theta, zeta, t) = (MagneticFlux::Poloidal(0.01), 1.0, 2.0, 0.0);

    assert!(per.eval_as(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dflux(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dtheta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    assert!(per.eval_das_dzeta(psip, theta, zeta, t, &mut c).unwrap().is_finite());
    _test_potentials_of_time_dependent_perturbations(&per, psip);

    let psit = MagneticFlux::Toroidal(0.01);
    assert!(per.eval_as(psit, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dflux(psit, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dtheta(psit, theta, zeta, t, &mut c).is_err());
    assert!(per.eval_das_dzeta(psit, theta, zeta, t, &mut c).is_err());
    _test_potentials_of_time_dependent_perturbations(&per, psit);
}

#[test]
#[rustfmt::skip]
fn nc_perturbation() {
    let path = PathBuf::from(TEST_NETCDF_PATH);
    let typ = Interpolation1dType::Steffen;
    let m1 = NcFluteModeBuilder::new(&path, typ, 2, 1).build().unwrap();
    let m2 = NcFluteModeBuilder::new(&path, typ, 2, 2).build().unwrap();
    let m3 = NcFluteModeBuilder::new(&path, typ, 3, 2).build().unwrap();

    let per = dbg!(Perturbation::new(vec![Box::new(m1), Box::new(m2), Box::new(m3)]));
    assert_eq!(per.kind(), PerturbationKind::Many);
    assert_eq!(per.len(), 3);

    let mut caches: Box<[ModeCache]> = per.generate_caches();

    let (psit, theta, zeta, t) = (MagneticFlux::Toroidal(0.01), 1.0, 2.0, 0.0);
    assert!(per.eval_as(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dflux(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dtheta(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dzeta(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dt(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    _test_potentials_of_time_dependent_perturbations(&per, psit);
}

#[test]
#[rustfmt::skip]
fn mixed_perturbation() {
    let path = PathBuf::from(TEST_NETCDF_PATH);
    let lcfs = MagneticFlux::Toroidal(0.45);
    let typ = Interpolation1dType::Cubic;
    let nc_mode = NcFluteModeBuilder::new(&path, typ, 2, 1).build().unwrap();
    let mode = StaticFluteMode::new(1e-3, lcfs, 1, 3, 0.0);

    let per = dbg!(Perturbation::new(vec![Box::new(nc_mode), Box::new(mode)]));
    assert_eq!(per.kind(), PerturbationKind::Many);
    assert_eq!(per.len(), 2);

    let mut caches: Box<[ModeCache]> = per.generate_caches();

    let (psit, theta, zeta, t) = (MagneticFlux::Toroidal(0.01), 1.0, 2.0, 0.0);
    assert!(per.eval_as(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dflux(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dtheta(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dzeta(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    assert!(per.eval_das_dt(psit, theta, zeta, t, &mut caches).unwrap().is_finite());
    _test_potentials_of_time_dependent_perturbations(&per, psit);
}
