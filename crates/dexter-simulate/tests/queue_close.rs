//! Test `Queue::close` routine.

#![allow(non_snake_case)]
#![allow(unused_variables)]

use dexter_machine::*;
use dexter_simulate::*;
use ndarray::Array1;

#[test]
fn queue_close_parQ_larC_larB_cosP() -> Result<(), SimulationError> {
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
        machine.qfactor().psit_last().value() * Array1::linspace(0.001, 0.5, particle_count);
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

    queue.close(machine, 1, &SolverParams::default());

    assert_eq!(queue.routines(), vec![Routine::Close]);
    assert_eq!(
        queue
            .particles()
            .iter()
            .filter(|particle| particle.integration_status() == IntegrationStatus::ClosedPeriods(1))
            .count(),
        particle_count
    );

    queue.retain_closed();
    assert_eq!(queue.particle_count(), 10);

    println!("{queue:#?}");

    let steps_taken = queue.steps_taken_array();
    let steps_stored = queue.steps_stored_array();
    let energy_array = queue.energy_array();
    let theta_dot_array = queue.theta_dot_array();
    let pzeta_array = queue.pzeta_array();
    let energy_rsd_array = queue.energy_rsd_array();
    let qkinetic_array = queue.qkinetic_array();
    let omega_theta_array = queue.omega_theta_array();
    let omega_zeta_array = queue.omega_zeta_array();
    let durations = queue.durations();

    assert!(steps_taken.iter().all(|steps| *steps > 0));
    assert!(steps_stored.iter().all(|steps| *steps != 0));
    assert!(energy_array.iter().all(|energy| energy.is_finite()));
    assert!(energy_rsd_array.iter().all(|energy| energy.is_finite()));
    assert!(qkinetic_array.iter().all(|qkinetic| qkinetic.is_finite()));
    assert!(omega_theta_array.iter().all(|omega| omega.is_finite()));
    assert!(omega_zeta_array.iter().all(|omega| omega.is_finite()));
    assert!(durations.iter().all(|duration| !duration.is_zero()));

    Ok(())
}
