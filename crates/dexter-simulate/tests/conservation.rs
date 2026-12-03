//! Tests for the conservation of the constants of motion during integration.

mod common;

use crate::common::check_integrated_particle_time_series;
use approx::assert_relative_eq;
use dexter_common::Interpolation1dType::Cubic;
use dexter_machine::*;
use dexter_simulate::*;
use ndarray::Array1;

#[test]
fn lar_with_efield_unperturbed() {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.05);
    let qfactor = ParabolicQfactor::new(1.1, 1.9, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;

    let strength = 5e-2;
    let mean = lcfs * 0.9;
    let width = 0.02 * lcfs.value();
    let efield = GaussianEfield::new(strength, mean, width);

    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .with_efield(&efield)
        .build();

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

    let pzeta = Array1::from(particle.pzeta_values().to_vec());
    let pzeta_rsd = pzeta.std(1.0) / pzeta.mean().unwrap();
    assert!(pzeta_rsd.abs() < 1e-12);
}

#[test]
fn lar_with_time_independent_modes() {
    use MagneticFlux::*;
    let lcfs = Toroidal(0.05);
    let qfactor = ParabolicQfactor::new(1.1, 3.5, lcfs);
    let current = LarCurrent;
    let bfield = LarBfield;
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 1, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 3, 2, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 2, 0.0)),
        Box::new(StaticFluteMode::new(3e-4, lcfs, 5, 3, 0.0)),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield)
        .with_perturbation(&perturbation)
        .build();

    let initial = InitialConditions::boozer(0.0, Toroidal(0.03), 2.0, 0.0, 1e-3, 1e-6);
    let mut particle = Particle::new(&initial);

    let teval = (0.0, 5e3);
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
    assert!(particle.energy_rsd().unwrap() < 1e-8); // scale with rel_tol
    assert_relative_eq!(
        particle.initial_energy().unwrap(),
        particle.final_energy().unwrap(),
        epsilon = 1e-10
    );

    let pzeta = Array1::from(particle.pzeta_values().to_vec());
    let pzeta_rsd = pzeta.std(1.0) / pzeta.mean().unwrap();
    assert!(pzeta_rsd.abs() > 1e-3); // ~1e-12 in the unperturbed
}

#[test]
fn gc_single_time_dependent_flute_mode_conservation() -> Result<(), MachineError> {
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
        method: SteppingMethod::ErrorAdaptiveStep {
            rel_tol: 1e-18,
            abs_tol: 1e-20,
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
    particle.close(unperturbed_machine, 1, &solver_params);
    assert_relative_eq!(particle.omega_theta().unwrap(), 0.0012874093897070173);
    assert_relative_eq!(particle.omega_zeta().unwrap(), 0.000224450909558355);
    assert_relative_eq!(particle.qkinetic().unwrap(), 0.17434307327013865);

    let teval = (0.0, 1e20);
    particle.integrate(machine, teval, &solver_params);

    let energy = Array1::from(particle.energy_values().to_vec());
    let pzeta = Array1::from(particle.pzeta_values().to_vec());
    // new conserved quantity
    let conserved = n as f64 * energy - omega * pzeta.clone();
    let conserved_rsd = conserved.std(1.0) / conserved.mean().unwrap();

    assert!(conserved_rsd < 1e-6);

    assert!(particle.energy_rsd().unwrap() > 1e-2); // would be about 1e-7
    let pzeta_rsd = pzeta.std(1.0) / pzeta.mean().unwrap();
    assert!(pzeta_rsd.abs() > 1e-2); // ~1e-9 in the unperturbed

    Ok(())
}
