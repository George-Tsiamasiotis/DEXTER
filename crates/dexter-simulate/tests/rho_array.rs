//! Test [`GCHamiltonian::eval_rho_array_line`] method.

use std::f64::consts::TAU;

use approx::assert_relative_eq;
use dexter_common::Interpolation1dType::Cubic;
use dexter_comspace::*;
use dexter_machine::*;
use dexter_simulate::*;
use ndarray::*;

/// Parameters from `py-dexter/examples/eprime_initial_conditions.py`
fn owned_machine() -> OwnedMachine {
    const LCFS: MagneticFlux = MagneticFlux::Toroidal(0.0408163);
    let qfactor = ParabolicQfactor::new(1.1, 4.0, LCFS);
    let current = LarCurrent;
    let bfield = LarBfield;
    let efield = GaussianEfield::new(5e-4, LCFS * 0.9, 0.02 * LCFS.value());
    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .with_efield(&efield)
        .build();

    let psits = Array1::linspace(0.0, LCFS.value(), 50);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let phi_values = 3e-2 * psits.sqrt();
    let phase_values = psits.sin();

    let (m, n, omega) = (3.0, 2.0, 8e-4);
    let mode = ArrayFluteModeBuilder::new(&flux_array, Cubic, m as i64, n as i64, omega)
        .from_alpha_values(phi_values.as_slice().unwrap())
        .with_phase_values(phase_values.as_slice().unwrap())
        .build(machine)
        .unwrap();
    let perturbation = Perturbation::new(vec![Box::new(mode)]);
    OwnedMachine {
        geometry: None,
        qfactor: Box::new(qfactor),
        current: Box::new(current),
        bfield: Box::new(bfield),
        efield: Box::new(efield),
        perturbation: Box::new(perturbation),
    }
}

/// Make sure most initial conditions are valid.
fn count_nans(queue: &Queue) -> usize {
    queue
        .particles()
        .iter()
        .filter(|particle| {
            particle.initial_conditions().status() == InitialConditionsStatus::NanInitialConditions
        })
        .count()
}

// ===============================================================================================

#[test]
fn rho_array_unperturbed_perturbed() {
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();
    machine.remove_perturbation();

    let mu = 7e-5;
    let eprime = 2.2 * mu;

    let num = 100;
    let psit_values = Array1::linspace(1e-6, 0.9999, num) * machine.psit_last().value();
    let psit_array = MagneticFluxArray::Toroidal(psit_values.clone());
    let zeta_array = Array1::linspace(0.0, TAU, num);
    let t_array = Array1::linspace(0.0, 100.0, num);

    let rho_unperturbed =
        GCHamiltonian::eval_rho_array(machine, &zeta_array, &psit_array, eprime, mu).unwrap();
    let rho_perturbed = GCHamiltonian::eval_rho_array_perturbed(
        machine,
        &zeta_array,
        &psit_array,
        &zeta_array,
        &t_array,
        eprime,
        mu,
    )
    .unwrap();
    assert!(rho_unperturbed.relative_eq(&rho_perturbed, 1e-10, 1e-10));
}

#[test]
fn unperturbed() {
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();
    machine.remove_perturbation();

    let mu = 7e-5;
    let eprime = 2.2 * mu;

    let num = 100;
    let psit_values = Array1::linspace(1e-6, 0.9999, num) * machine.psit_last().value();
    let psit_array = MagneticFluxArray::Toroidal(psit_values.clone());
    let array = Array1::linspace(0.0, TAU, num);

    assert!(
        GCHamiltonian::eval_rho_array_line(
            machine,
            &array,
            &psit_array,
            &array,
            &array,
            eprime,
            mu,
        )
        .is_err()
    );
}

#[test]
fn single_time_independent_mode() -> Result<(), SimulationError> {
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();
    let mode = StaticFluteMode::new(1e-4, machine.psit_last(), 3, 2, 0.0);
    let perturbation = Perturbation::new(vec![Box::new(mode)]);
    machine.add_perturbation(&perturbation);

    let mu = 7e-5;
    let eprime = 2.2 * mu;

    let num = 100;
    let psit_values = Array1::linspace(1e-6, 0.9999, num) * machine.psit_last().value();
    let psit_array = MagneticFluxArray::Toroidal(psit_values.clone());
    let theta_array = Array1::linspace(0.0, TAU, num);
    let zeta_array = Array1::linspace(0.0, TAU, num);
    let t_array = Array1::linspace(0.0, 100.0, num);
    let mus = Array1::from_elem(num, mu).to_vec();

    let (rho_min_array, rho_max_array) = GCHamiltonian::eval_rho_array_line(
        machine,
        &theta_array,
        &psit_array,
        &zeta_array,
        &t_array,
        eprime,
        mu,
    )?;
    let rho_min_initials = QueueInitialConditions::boozer(
        &t_array.to_vec(),
        &psit_array,
        &theta_array.to_vec(),
        &zeta_array.to_vec(),
        &rho_min_array.to_vec(),
        &mus,
    )?;
    let rho_max_initials = QueueInitialConditions::boozer(
        &t_array.to_vec(),
        &psit_array,
        &theta_array.to_vec(),
        &zeta_array.to_vec(),
        &rho_max_array.to_vec(),
        &mus,
    )?;
    let mut rho_min_queue = Queue::new(&rho_min_initials);
    let mut rho_max_queue = Queue::new(&rho_max_initials);
    rho_min_queue.finalize_initial_conditions(machine);
    rho_max_queue.finalize_initial_conditions(machine);

    assert_eq!(count_nans(&rho_min_queue), 0);
    assert_eq!(count_nans(&rho_max_queue), 0);

    let epsilon = 1e-14;
    for queue in [rho_min_queue, rho_max_queue] {
        for p in queue.particles() {
            if p.initial_conditions().status() == InitialConditionsStatus::NanInitialConditions {
                continue;
            }
            assert_eq!(
                p.initial_conditions().status(),
                InitialConditionsStatus::Finalized
            );
            let energy = p.initial_energy().unwrap();
            assert_relative_eq!(energy, eprime, epsilon = epsilon);
        }
    }

    Ok(())
}

/// Parameters from `py-dexter/examples/eprime_initial_conditions.py`
#[test]
fn single_time_dependent_mode() -> Result<(), SimulationError> {
    let owned_machine = owned_machine();
    let machine = owned_machine.as_ref();
    let mode = machine.perturbation().single().unwrap().as_ref();
    let omega = mode.omega();
    let n = mode.n() as f64;

    let mu = 7e-6;
    let slope = omega / n;
    let eprime = 2.2 * mu;
    let line = Line {
        slope,
        intercept: eprime,
    };

    let num = 100;
    let psit_values = Array1::linspace(1e-6, 0.9999, num) * machine.psit_last().value();
    let psit_array = MagneticFluxArray::Toroidal(psit_values.clone());
    let theta_array = Array1::linspace(0.0, TAU, num);
    let zeta_array = Array1::linspace(0.0, TAU, num);
    let t_array = Array1::linspace(0.0, 100.0, num);
    let mus = Array1::from_elem(num, mu).to_vec();

    let (rho_min_array, rho_max_array) = GCHamiltonian::eval_rho_array_line(
        machine,
        &theta_array,
        &psit_array,
        &zeta_array,
        &t_array,
        eprime,
        mu,
    )?;
    let rho_min_initials = QueueInitialConditions::boozer(
        &t_array.to_vec(),
        &psit_array,
        &theta_array.to_vec(),
        &zeta_array.to_vec(),
        &rho_min_array.to_vec(),
        &mus,
    )?;
    let rho_max_initials = QueueInitialConditions::boozer(
        &t_array.to_vec(),
        &psit_array,
        &theta_array.to_vec(),
        &zeta_array.to_vec(),
        &rho_max_array.to_vec(),
        &mus,
    )?;
    let mut rho_min_queue = Queue::new(&rho_min_initials);
    let mut rho_max_queue = Queue::new(&rho_max_initials);
    rho_min_queue.finalize_initial_conditions(machine);
    rho_max_queue.finalize_initial_conditions(machine);

    assert_eq!(count_nans(&rho_min_queue), 29);
    assert_eq!(count_nans(&rho_max_queue), 29);

    let epsilon = 1e-14;
    for queue in [rho_min_queue, rho_max_queue] {
        for p in queue.particles() {
            if p.initial_conditions().status() == InitialConditionsStatus::NanInitialConditions {
                continue;
            }
            assert_eq!(
                p.initial_conditions().status(),
                InitialConditionsStatus::Finalized
            );
            let pzeta = p.initial_conditions().pzeta0().unwrap();
            let energy = p.initial_energy().unwrap();
            assert_relative_eq!(energy, line.eval(pzeta), epsilon = epsilon);
            assert_relative_eq!(energy, omega / n * pzeta + eprime, epsilon = epsilon);
        }
    }

    Ok(())
}
