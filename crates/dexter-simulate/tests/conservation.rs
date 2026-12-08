//! Tests for the conservation of the constants of motion during integration.

mod common;

use crate::common::check_integrated_particle_time_series;
use approx::assert_relative_eq;
use dexter_common::Interpolation1dType::Cubic;
use dexter_machine::*;
use dexter_simulate::*;
use ndarray::Array1;

fn owned_machine() -> OwnedMachine {
    const LCFS: MagneticFlux = MagneticFlux::Toroidal(0.0408163);
    let qfactor = ParabolicQfactor::new(1.1, 3.9, LCFS);
    let current = LarCurrent;
    let bfield = LarBfield;
    let efield = GaussianEfield::new(5e-2, LCFS * 0.9, 0.02 * LCFS.value());
    OwnedMachine {
        geometry: None,
        qfactor: Box::new(qfactor),
        current: Box::new(current),
        bfield: Box::new(bfield),
        efield: Box::new(efield),
        perturbation: Box::new(Perturbation::zero()),
    }
}

// ===============================================================================================

#[test]
fn unperturbed_energy_adaptive() {
    use MagneticFlux::*;
    let owned_machine = owned_machine();
    let machine = owned_machine.as_ref();

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 0.0, 0.0, 1e-4, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 1e5);
    let solver_params = SolverParams {
        method: SteppingMethod::EnergyAdaptiveStep {
            rel_tol: 1e-8,
            abs_tol: 1e-10,
        },
        ..Default::default()
    };
    particle.integrate(machine, teval, &solver_params);
    check_integrated_particle_time_series(&particle);

    assert_eq!(particle.integration_status(), IntegrationStatus::Integrated);
    assert!(particle.steps_stored() > 1000);
    assert!(particle.steps_stored() < 10000);
    assert!(particle.energy_rsd().unwrap() < 1e-8); // scale with rel_tol
    assert_relative_eq!(
        particle.initial_energy().unwrap(),
        particle.final_energy().unwrap(),
        epsilon = 1e-10
    );

    assert!(particle.pzeta_rsd().unwrap() < 1e-11);
}

#[test]
fn unperturbed_pzeta_adaptive() {
    use MagneticFlux::*;
    let owned_machine = owned_machine();
    let machine = owned_machine.as_ref();

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 0.0, 0.0, 1e-4, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 1e5);
    let solver_params = SolverParams {
        method: SteppingMethod::PzetaAdaptiveStep {
            rel_tol: 1e-11,
            abs_tol: 1e-13,
        },
        ..Default::default()
    };
    particle.integrate(machine, teval, &solver_params);
    check_integrated_particle_time_series(&particle);

    assert_eq!(particle.integration_status(), IntegrationStatus::Integrated);
    assert!(particle.steps_stored() > 1000);
    assert!(particle.steps_stored() < 10000);
    assert!(particle.energy_rsd().unwrap() < 1e-6);
    assert!(particle.pzeta_rsd().unwrap() < 1e-9);
}

// ===============================================================================================

#[test]
fn axisymmetric_time_independent_modes_energy_adaptive() {
    use MagneticFlux::*;
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();

    let lcfs = machine.psit_last();
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(3e-4, lcfs, 1, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 0, 0.0)),
    ]);
    machine.add_perturbation(&perturbation);

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 2.0, 0.0, 1e-3, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 8e2);
    let solver_params = SolverParams {
        method: SteppingMethod::EnergyAdaptiveStep {
            rel_tol: 1e-9,
            abs_tol: 1e-11,
        },
        ..Default::default()
    };
    particle.integrate(machine, teval, &solver_params);
    check_integrated_particle_time_series(&particle);

    assert_eq!(particle.integration_status(), IntegrationStatus::Integrated);
    assert!(particle.steps_stored() > 1000);
    assert!(particle.steps_stored() < 10000);
    assert!(particle.energy_rsd().unwrap() < 1e-9);
    assert!(particle.pzeta_rsd().unwrap() < 1e-9);
}

#[test]
fn axisymmetric_time_independent_modes_pzeta_adaptive() {
    use MagneticFlux::*;
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();

    let lcfs = machine.psit_last();
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(3e-4, lcfs, 1, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 0, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 0, 0.0)),
    ]);
    machine.add_perturbation(&perturbation);

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 2.0, 0.0, 1e-3, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 8e2);
    let solver_params = SolverParams {
        method: SteppingMethod::PzetaAdaptiveStep {
            rel_tol: 1e-10,
            abs_tol: 1e-13,
        },
        ..Default::default()
    };
    particle.integrate(machine, teval, &solver_params);
    check_integrated_particle_time_series(&particle);

    assert_eq!(particle.integration_status(), IntegrationStatus::Integrated);
    assert!(particle.steps_stored() > 1000);
    assert!(particle.steps_stored() < 10000);
    assert!(particle.energy_rsd().unwrap() < 1e-8); // scale with rel_tol
    assert!(particle.pzeta_rsd().unwrap() < 1e-8);
}

#[test]
fn axisymmetric_time_dependent_modes_pzeta_adaptive() -> Result<(), MachineError> {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.05);
    let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let mut machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

    let flux_array = MagneticFluxArray::Toroidal(Array1::linspace(0.0, lcfs.value(), 50));
    let phi_array = 3e-5 * flux_array.values().sqrt();
    let phi_values = phi_array.as_slice().unwrap();

    let (m, n, omega) = (2, 0, 1e-3);
    let mode = Box::new(
        ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega)
            .from_phi_values(phi_values)
            .with_analytical_threshold_index(3)
            .build(machine)?,
    );
    let perturbation = Perturbation::new(vec![mode]);
    machine.add_perturbation(&perturbation);

    let solver_params = SolverParams {
        method: SteppingMethod::PzetaAdaptiveStep {
            rel_tol: 1e-9,
            abs_tol: 1e-11,
        },
        max_steps: 50_000,
        ..Default::default()
    };
    let initial = InitialConditions::mixed(
        0.0,
        lcfs * 0.21,
        0.0,
        0.0,
        -0.2 * machine.psip_last().value(),
        3e-5,
    );

    let mut particle = Particle::new(&initial);

    // Make sure its the same particle
    let mut unperturbed_machine = machine;
    unperturbed_machine.remove_perturbation();
    particle.close(unperturbed_machine, 1, &SolverParams::default());
    assert_relative_eq!(particle.omega_theta().unwrap(), 0.0012874093784357224);
    assert_relative_eq!(particle.omega_zeta().unwrap(), 0.000224450891391543);
    assert_relative_eq!(particle.qkinetic().unwrap(), 0.17434306068537728);

    let teval = (0.0, 1e20);
    particle.integrate(machine, teval, &solver_params);
    assert_eq!(particle.steps_stored(), solver_params.max_steps);

    let pzeta = Array1::from(particle.pzeta_values().to_vec());
    // new conserved quantity
    let eprime = particle.eprime_array(n as f64, omega);
    let eprime_rsd = eprime.std(1.0) / eprime.mean().unwrap();
    assert!(eprime_rsd < 1e-7);

    assert!(particle.energy_rsd().unwrap() > 1e-2);
    assert!(particle.pzeta_rsd().unwrap() < 1e-7);

    let eprime = particle.eprime_array(n as f64, omega);
    assert_eq!(eprime, -omega * pzeta);

    Ok(())
}

#[test]
fn non_axisymmetric_time_independent_modes_energy_adaptive() {
    use MagneticFlux::*;
    let owned_machine = owned_machine();
    let mut machine = owned_machine.as_ref();

    let lcfs = machine.psit_last();
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 1, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 2, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 2, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 3, 0.0)),
    ]);
    machine.add_perturbation(&perturbation);

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 2.0, 0.0, 1e-3, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 8e2);
    let solver_params = SolverParams {
        method: SteppingMethod::EnergyAdaptiveStep {
            rel_tol: 1e-9,
            abs_tol: 1e-10,
        },
        ..Default::default()
    };
    particle.integrate(machine, teval, &solver_params);
    check_integrated_particle_time_series(&particle);

    assert_eq!(particle.integration_status(), IntegrationStatus::Integrated);
    assert!(particle.steps_stored() > 1000);
    assert!(particle.steps_stored() < 10000);
    assert!(particle.energy_rsd().unwrap() < 1e-8);
    assert_relative_eq!(
        particle.initial_energy().unwrap(),
        particle.final_energy().unwrap(),
        epsilon = 1e-10
    );
    assert!(particle.pzeta_rsd().unwrap() > 1e-3);
}

// ===============================================================================================

#[test]
fn non_axisymmetric_time_dependent_modes_eprime_adaptive() -> Result<(), MachineError> {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.05);
    let qfactor = ParabolicQfactor::new(1.1, 3.9, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let mut machine = MachineBuilder::new(&qfactor, &current, &bfield).build();

    let flux_array = MagneticFluxArray::Toroidal(Array1::linspace(0.0, lcfs.value(), 50));
    let phi_array = 3e-5 * flux_array.values().sqrt();
    let phi_values = phi_array.as_slice().unwrap();

    let (m, n, omega) = (2, 1, 1e-3);
    let mode = Box::new(
        ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega)
            .from_phi_values(phi_values)
            .with_analytical_threshold_index(3)
            .build(machine)?,
    );
    let perturbation = Perturbation::new(vec![mode]);
    machine.add_perturbation(&perturbation);

    let solver_params = SolverParams {
        method: SteppingMethod::EprimeAdaptiveStep {
            rel_tol: 1e-8,
            abs_tol: 1e-10,
        },
        max_steps: 50_000,
        ..Default::default()
    };
    let initial = InitialConditions::mixed(
        0.0,
        lcfs * 0.21,
        0.0,
        0.0,
        -0.2 * machine.psip_last().value(),
        3e-5,
    );

    let mut particle = Particle::new(&initial);

    // Make sure its the same particle
    let mut unperturbed_machine = machine;
    unperturbed_machine.remove_perturbation();
    particle.close(unperturbed_machine, 1, &SolverParams::default());
    assert_relative_eq!(particle.omega_theta().unwrap(), 0.0012874093784357224);
    assert_relative_eq!(particle.omega_zeta().unwrap(), 0.000224450891391543);
    assert_relative_eq!(particle.qkinetic().unwrap(), 0.17434306068537728);

    let teval = (0.0, 1e20);
    particle.integrate(machine, teval, &solver_params);
    assert_eq!(particle.steps_stored(), solver_params.max_steps);

    let energy = Array1::from(particle.energy_values().to_vec());
    let pzeta = Array1::from(particle.pzeta_values().to_vec());
    // new conserved quantity
    let conserved = n as f64 * energy - omega * pzeta.clone();
    let conserved_rsd = conserved.std(1.0) / conserved.mean().unwrap();

    assert!(conserved_rsd < 1e-6);

    assert!(particle.energy_rsd().unwrap() > 1e-2); // would be about 1e-7
    assert!(particle.pzeta_rsd().unwrap() > 1e-2); // ~1e-9 in the unperturbed

    Ok(())
}
