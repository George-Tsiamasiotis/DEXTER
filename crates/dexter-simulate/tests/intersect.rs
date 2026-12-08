//! `Particle::intersect` testing.

#![allow(non_snake_case)]

mod common;

use crate::common::check_integrated_particle_time_series;
use approx::*;
use dexter_common::Interpolation1dType::Cubic;
use dexter_machine::extract::{POLOIDAL_TEST_NETCDF_PATH, TEST_NETCDF_PATH};
use dexter_machine::*;
use dexter_machine::{Interpolation1dType::Akima, Interpolation2dType::Bicubic};
use dexter_simulate::*;
use ndarray::Array1;
use std::path::PathBuf;

#[test]
#[rustfmt::skip]
fn lar_toroidal_intersect_unperturbed() {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.45);
    let qfactor = UnityQfactor::new(lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

    let initial = InitialConditions::boozer(0.0, Toroidal(0.02), 3.14, 0.0, 1e-4, 1e-6);
    let solver_params = SolverParams::default();

    // ConstZeta
    let intersect_params = IntersectParams::new(Intersection::ConstZeta, 3.14, 10, Directionality::Initial);

    let mut particle = Particle::new(&initial);
    assert_eq!(particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);

    particle.intersect(machine, &intersect_params, &solver_params);

    assert!(matches!(particle.integration_status(), IntegrationStatus::Intersected));
    assert_eq!(particle.steps_stored(), 10);
    assert!(particle.steps_taken() > 10);
    assert!(particle.energy_rsd().unwrap() < 1e-5);
    assert_relative_eq!(particle.initial_energy().unwrap(), particle.final_energy().unwrap(), epsilon = 1e-8);

    check_integrated_particle_time_series(&particle);

    // ConstTheta
    let intersect_params = IntersectParams::new(Intersection::ConstTheta, 3.14, 10, Directionality::Initial);

    let mut particle = Particle::new(&initial);
    assert_eq!(particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);

    particle.intersect(machine, &intersect_params, &solver_params);

    assert!(matches!(particle.integration_status(), IntegrationStatus::Intersected));
    assert_eq!(particle.steps_stored(), 10);
    assert!(particle.steps_taken() > 10);
    assert!(particle.energy_rsd().unwrap() < 1e-5);
    assert_relative_eq!(particle.initial_energy().unwrap(), particle.final_energy().unwrap(), epsilon = 1e-8);

    check_integrated_particle_time_series(&particle);
}

#[test]
#[rustfmt::skip]
fn nc_poloidal_intersect_unperturbed() {
    use MagneticFlux::*;
    let path = PathBuf::from(POLOIDAL_TEST_NETCDF_PATH);
    let qfactor = NcQfactorBuilder::new(&path, Akima).build().unwrap();
    let current = NcCurrentBuilder::new(&path, Akima).build().unwrap();
    let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
    let machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

    let initial = InitialConditions::boozer(0.0, Poloidal(0.1), 3.14, 0.0, 1e-4, 1e-6);
    let solver_params = SolverParams::default();

    // ConstZeta
    let intersect_params = IntersectParams::new(Intersection::ConstZeta, 3.14, 3,Directionality::Initial);

    let mut particle = Particle::new(&initial);
    assert_eq!(particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);

    particle.intersect(machine, &intersect_params, &solver_params);
    dbg!(&particle);

    assert!(matches!(particle.integration_status(), IntegrationStatus::Intersected));
    assert!(particle.steps_stored() == 3);
    assert!(particle.steps_taken() > 3);
    assert!(particle.energy_rsd().unwrap() < 1e-5);
    assert_relative_eq!(particle.initial_energy().unwrap(), particle.final_energy().unwrap(), epsilon = 1e-8);

    check_integrated_particle_time_series(&particle);

    // ConstTheta
    let intersect_params = IntersectParams::new(Intersection::ConstTheta, 3.14, 3, Directionality::Initial);

    let mut particle = Particle::new(&initial);
    assert_eq!(particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);

    particle.intersect(machine, &intersect_params, &solver_params);
    dbg!(&particle);

    assert!(matches!(particle.integration_status(), IntegrationStatus::Intersected));
    assert!(particle.steps_stored() == 3);
    assert!(particle.steps_taken() > 3);
    assert!(particle.energy_rsd().unwrap() < 1e-5);
    assert_relative_eq!(particle.initial_energy().unwrap(), particle.final_energy().unwrap(), epsilon = 1e-8);

    check_integrated_particle_time_series(&particle);
}

#[test]
#[rustfmt::skip]
fn toroidal_poloidal_equivalence_const_theta() {
    use MagneticFlux::*;
    use PhaseMethod::Interpolation;
    let path = PathBuf::from(TEST_NETCDF_PATH);
    let qfactor = NcQfactorBuilder::new(&path, Akima).build().unwrap();
    let current = NcCurrentBuilder::new(&path, Akima).build().unwrap();
    let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
    let perturbation = Perturbation::new(vec![
        Box::new(NcFluteModeBuilder::new(&path, Akima, 2, 1).with_phase_method(Interpolation).build().unwrap()),
        Box::new(NcFluteModeBuilder::new(&path, Akima, 2, 2).with_phase_method(Interpolation).build().unwrap()),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield).with_perturbation(&perturbation).build();

    let solver_params = SolverParams::default();

    let psit0 = Toroidal(0.2);
    let psip0 = machine.qfactor().eval_other(psit0, &mut Accelerator::new()).unwrap();
    let tor_initial = InitialConditions::boozer(0.0, psit0, 0.0, 0.0, 1e-4, 0.0);
    let pol_initial = InitialConditions::boozer(0.0, psip0, 0.0, 0.0, 1e-4, 0.0);

    let mut tor_particle = Particle::new(&tor_initial);
    let mut pol_particle = Particle::new(&pol_initial);
    assert_eq!(tor_particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);
    assert_eq!(pol_particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);


    let intersect_params = IntersectParams::new(Intersection::ConstTheta, 1.0, 10, Directionality::Initial);
    tor_particle.intersect(machine, &intersect_params, &solver_params);
    pol_particle.intersect(machine, &intersect_params, &solver_params);
    dbg!(&tor_particle);
    dbg!(&pol_particle);

    assert!(matches!(tor_particle.integration_status(), IntegrationStatus::Intersected));
    assert!(matches!(pol_particle.integration_status(), IntegrationStatus::Intersected));

    assert_eq!(tor_particle.steps_stored(), 10);
    assert_eq!(pol_particle.steps_stored(), 10);

    check_integrated_particle_time_series(&tor_particle);
    check_integrated_particle_time_series(&pol_particle);

    assert_relative_eq!(tor_particle.initial_energy().unwrap(), pol_particle.initial_energy().unwrap(), epsilon=1e-12);
    assert_relative_eq!(tor_particle.final_energy().unwrap(), pol_particle.final_energy().unwrap(), epsilon=1e-11);

    assert!(tor_particle.t_values().relative_eq(&pol_particle.t_values(), 1e-6, 1e-4));
    assert!(tor_particle.psit_values().relative_eq(&pol_particle.psit_values(), 1e-8, 1e-5));
    assert!(tor_particle.psip_values().relative_eq(&pol_particle.psip_values(), 1e-8, 1e-5));
    assert!(tor_particle.theta_values().relative_eq(&pol_particle.theta_values(), 1e-8, 1e-5));
    assert!(tor_particle.zeta_values().relative_eq(&pol_particle.zeta_values(), 1e-8, 1e-5));
    assert!(tor_particle.rho_values().relative_eq(&pol_particle.rho_values(), 1e-8, 1e-5));
    assert!(tor_particle.ptheta_values().relative_eq(&pol_particle.ptheta_values(), 1e-8, 1e-5));
    assert!(tor_particle.pzeta_values().relative_eq(&pol_particle.pzeta_values(), 1e-8, 1e-5));
    assert!(tor_particle.energy_values().relative_eq(&pol_particle.energy_values(), 1e-8, 1e-5));
}

#[test]
#[rustfmt::skip]
fn toroidal_poloidal_equivalence_const_zeta() {
    use MagneticFlux::*;
    use PhaseMethod::Interpolation;
    let path = PathBuf::from(TEST_NETCDF_PATH);
    let qfactor = NcQfactorBuilder::new(&path, Akima).build().unwrap();
    let current = NcCurrentBuilder::new(&path, Akima).build().unwrap();
    let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
    let perturbation = Perturbation::new(vec![
        Box::new(NcFluteModeBuilder::new(&path, Akima, 2, 1).with_phase_method(Interpolation).build().unwrap()),
        Box::new(NcFluteModeBuilder::new(&path, Akima, 2, 2).with_phase_method(Interpolation).build().unwrap()),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield).with_perturbation(&perturbation).build();


    let solver_params = SolverParams::default();

    let psit0 = Toroidal(0.2);
    let psip0 = machine.qfactor().eval_other(psit0, &mut Accelerator::new()).unwrap();
    let tor_initial = InitialConditions::boozer(0.0, psit0, 0.0, 0.0, 1e-4, 0.0);
    let pol_initial = InitialConditions::boozer(0.0, psip0, 0.0, 0.0, 1e-4, 0.0);

    let mut tor_particle = Particle::new(&tor_initial);
    let mut pol_particle = Particle::new(&pol_initial);
    assert_eq!(tor_particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);
    assert_eq!(pol_particle.initial_conditions().status(), InitialConditionsStatus::Instantiated);


    let intersect_params = IntersectParams::new(Intersection::ConstZeta, 1.0, 10, Directionality::Initial);
    tor_particle.intersect(machine, &intersect_params, &solver_params);
    pol_particle.intersect(machine, &intersect_params, &solver_params);
    dbg!(&tor_particle);
    dbg!(&pol_particle);

    assert!(matches!(tor_particle.integration_status(), IntegrationStatus::Intersected));
    assert!(matches!(pol_particle.integration_status(), IntegrationStatus::Intersected));

    assert_eq!(tor_particle.steps_stored(), 10);
    assert_eq!(pol_particle.steps_stored(), 10);

    check_integrated_particle_time_series(&tor_particle);
    check_integrated_particle_time_series(&pol_particle);

    assert_relative_eq!(tor_particle.initial_energy().unwrap(), pol_particle.initial_energy().unwrap(), epsilon=1e-12);
    assert_relative_eq!(tor_particle.final_energy().unwrap(), pol_particle.final_energy().unwrap(), epsilon=1e-11);

    assert!(tor_particle.t_values().relative_eq(&pol_particle.t_values(), 1e-6, 1e-4));
    assert!(tor_particle.psit_values().relative_eq(&pol_particle.psit_values(), 1e-8, 1e-5));
    assert!(tor_particle.psip_values().relative_eq(&pol_particle.psip_values(), 1e-8, 1e-5));
    assert!(tor_particle.theta_values().relative_eq(&pol_particle.theta_values(), 1e-8, 1e-5));
    assert!(tor_particle.zeta_values().relative_eq(&pol_particle.zeta_values(), 1e-8, 1e-5));
    assert!(tor_particle.rho_values().relative_eq(&pol_particle.rho_values(), 1e-8, 1e-5));
    assert!(tor_particle.ptheta_values().relative_eq(&pol_particle.ptheta_values(), 1e-8, 1e-5));
    assert!(tor_particle.pzeta_values().relative_eq(&pol_particle.pzeta_values(), 1e-8, 1e-5));
    assert!(tor_particle.energy_values().relative_eq(&pol_particle.energy_values(), 1e-8, 1e-5));
}

#[test]
fn lar_toroidal_intersect_time_dependent_mode() {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.45);
    let qfactor = ParabolicQfactor::new(1.1, 4.0, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let mut machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

    let num = 30;
    let psits = Array1::linspace(0.0, lcfs.value(), num);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let phase_values = 1e-2 * psits.sqrt();
    let phi_values = 0.09e-5 * &psits / lcfs.value();

    let (m, n, omega) = (4, 2, 1e-3);

    let mode = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega)
        .with_phase_values(phase_values.as_slice().unwrap())
        .from_phi_values(phi_values.as_slice().unwrap())
        .build(machine)
        .unwrap();
    let perturbation = Perturbation::new(vec![Box::new(mode)]);
    machine.add_perturbation(&perturbation);

    let initial = InitialConditions::mixed(
        0.0,
        lcfs * 0.21,
        0.0,
        0.0,
        -0.2 * machine.psip_last().value(),
        3e-5,
    );
    let solver_params = SolverParams {
        method: SteppingMethod::EprimeAdaptiveStep {
            rel_tol: 1e-8,
            abs_tol: 1e-10,
        },
        ..Default::default()
    };

    let intersect_params =
        IntersectParams::new(Intersection::ConstEta, 2.0, 5, Directionality::Initial);

    let mut particle = Particle::new(&initial);
    assert_eq!(
        particle.initial_conditions().status(),
        InitialConditionsStatus::Instantiated
    );

    particle.intersect(machine, &intersect_params, &solver_params);

    assert!(matches!(
        particle.integration_status(),
        IntegrationStatus::Intersected
    ));
    check_integrated_particle_time_series(&particle);
    assert_eq!(particle.steps_stored(), 5);
    assert!(particle.steps_taken() > 5);
    assert!(particle.energy_rsd().unwrap() > 1e-4);
    assert!(particle.pzeta_rsd().unwrap() > 1e-4);

    let eprime = particle.eprime_array(n as f64, omega);
    let eprime_rsd = eprime.std(1.0) / eprime.mean().unwrap();
    assert!(eprime_rsd < 1e-6);
}
