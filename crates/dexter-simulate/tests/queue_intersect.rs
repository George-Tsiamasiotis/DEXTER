//! Test `Queue::intersect` routine.

#![allow(non_snake_case)]

use dexter_machine::extract::POLOIDAL_TEST_NETCDF_PATH;
use dexter_machine::*;
use dexter_machine::{Interpolation1dType::Akima, Interpolation2dType::Bicubic};
use dexter_simulate::*;
use ndarray::Array1;
use std::path::PathBuf;

#[test]
fn queue_intersect_const_theta_parQ_larC_larB_cosP() -> Result<(), SimulationError> {
    let lcfs = MagneticFlux::Toroidal(0.45);
    let qfactor = ParabolicQfactor::new(1.1, 1.9, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 4, 0.0)),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .with_perturbation(&perturbation)
        .build();

    // Initial Conditions setup
    let particle_count = 10;
    let psit0_values =
        machine.qfactor().psit_last().value() * Array1::linspace(0.1, 0.5, particle_count);
    let initial_conditions = QueueInitialConditions::boozer(
        &vec![0.0; particle_count],
        &MagneticFluxArray::Toroidal(psit0_values),
        &vec![0.0; particle_count],
        &vec![0.0; particle_count],
        &vec![1e-6; particle_count],
        &vec![2e-6; particle_count],
    )?;

    let mut queue = Queue::new(&initial_conditions);

    assert_eq!(queue.particle_count(), particle_count);
    assert_eq!(queue.routines(), vec![]);
    assert_eq!(
        queue
            .particles()
            .iter()
            .filter(|particle| particle.initial_conditions().status()
                == InitialConditionsStatus::Instantiated)
            .count(),
        particle_count
    );

    let intersect_params =
        IntersectParams::new(Intersection::ConstTheta, 0.0, 10, Directionality::default());
    queue.intersect(machine, &intersect_params, &SolverParams::default());

    assert_eq!(queue.routines(), vec![Routine::Intersect]);
    assert!(
        queue
            .particles()
            .iter()
            .all(|particle| particle.integration_status() == IntegrationStatus::Intersected)
    );
    println!("{queue:#?}");
    Ok(())
}

#[test]
fn queue_poloidal_intersect_const_zeta_ncdQ_ncdC_ncdB_ncdP() -> Result<(), SimulationError> {
    use PhaseMethod::Interpolation;
    let path = PathBuf::from(POLOIDAL_TEST_NETCDF_PATH);
    let qfactor = NcQfactorBuilder::new(&path, Akima).build().unwrap();
    let current = NcCurrentBuilder::new(&path, Akima).build().unwrap();
    let bfield = NcBfieldBuilder::new(&path, Bicubic).build().unwrap();
    let perturbation = Perturbation::new(vec![
        Box::new(
            NcFluteModeBuilder::new(&path, Akima, 2, 1)
                .with_phase_method(Interpolation)
                .build()
                .unwrap(),
        ),
        Box::new(
            NcFluteModeBuilder::new(&path, Akima, 2, 2)
                .with_phase_method(Interpolation)
                .build()
                .unwrap(),
        ),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .with_perturbation(&perturbation)
        .build();

    // Initial Conditions setup
    let particle_count = 10;
    let psip0_values =
        machine.qfactor().psip_last().value() * Array1::linspace(0.1, 0.3, particle_count);
    let initial_conditions = QueueInitialConditions::boozer(
        &vec![0.0; particle_count],
        &MagneticFluxArray::Poloidal(psip0_values),
        &vec![0.0; particle_count],
        &vec![0.0; particle_count],
        &vec![1e-6; particle_count],
        &vec![2e-9; particle_count],
    )?;

    let mut queue = Queue::new(&initial_conditions);

    assert_eq!(queue.particle_count(), particle_count);
    assert_eq!(queue.routines(), vec![]);
    assert_eq!(
        queue
            .particles()
            .iter()
            .filter(|particle| particle.initial_conditions().status()
                == InitialConditionsStatus::Instantiated)
            .count(),
        particle_count
    );

    let intersect_params =
        IntersectParams::new(Intersection::ConstZeta, 0.0, 10, Directionality::default());
    queue.intersect(machine, &intersect_params, &SolverParams::default());

    assert!(
        queue
            .particles()
            .iter()
            .all(|particle| particle.integration_status() == IntegrationStatus::Intersected)
    );

    println!("{queue:#?}");
    Ok(())
}
