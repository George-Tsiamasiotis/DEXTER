//! Different integration `SteppingMethods` testing.

mod common;

use crate::common::check_integrated_particle_time_series;
use dexter_machine::*;
use dexter_simulate::*;
use ndarray::{ArrayView1, Axis};

#[test]
#[rustfmt::skip]
fn different_stepping_methods() {
    let lcfs = MagneticFlux::Toroidal(0.45);
    let qfactor = UnityQfactor::new(MagneticFlux::Toroidal(0.5));
    let current = LarCurrent;
    let bfield = LarBfield;
    let perturbation = Perturbation::new(vec![
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 2, 0.0)),
        Box::new(StaticFluteMode::new(1e-3, lcfs, 1, 4, 0.0)),
    ]);
    let machine = MachineBuilder::new(&qfactor, &current, &bfield).with_perturbation(&perturbation).build();

    let energy_params =  SolverParams{
            method: SteppingMethod::EnergyAdaptiveStep{
                rel_tol: 1e-13,
                abs_tol: 1e-15,
            },
            ..Default::default()
        };
    let error_params =  SolverParams{
            method: SteppingMethod::ErrorAdaptiveStep{
                rel_tol: 1e-13,
                abs_tol: 1e-15,
            },
            ..Default::default()
        };

    let fixed_params =  SolverParams{
            method: SteppingMethod::FixedStep(10.0),
            ..Default::default()
        };

    let initial = InitialConditions::boozer(0.0, MagneticFlux::Toroidal(0.3), 0.0, 0.0, 1e-4, 1e-6);

    let mut energy_particle = Particle::new(&initial);
    let mut error_particle = Particle::new(&initial);
    let mut fixed_particle = Particle::new(&initial);

    let teval = (0.0, 1e4);
    energy_particle.integrate(machine, teval, &energy_params);
    error_particle.integrate(machine, teval, &error_params);
    fixed_particle.integrate(machine, teval, &fixed_params);

    dbg!(&energy_particle);
    dbg!(&error_particle);
    dbg!(&fixed_particle);

    assert!(matches!(energy_particle.integration_status(), IntegrationStatus::Integrated));
    assert!(matches!(error_particle.integration_status(), IntegrationStatus::Integrated));
    assert!(matches!(fixed_particle.integration_status(), IntegrationStatus::Integrated));

    let t_array = ArrayView1::from(fixed_particle.t_values());
    assert!(t_array.diff(1, Axis(0)).iter().all(|d| *d == 10.0));

    check_integrated_particle_time_series(&energy_particle);
    check_integrated_particle_time_series(&error_particle);
    check_integrated_particle_time_series(&fixed_particle);
}
