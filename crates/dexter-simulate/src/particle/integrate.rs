//! Integration of a [`Particle`] for a specific time interval.

use std::time::Instant;

use dexter_machine::Machine;

use crate::particle::{IntegrationCaches, Particle};
use crate::solve::{SolverParams, Stepper};
use crate::state::GCState;
use crate::{InitialConditionsStatus, IntegrationStatus};

// ===============================================================================================

/// We dont want this function to return an error; Instead, we want to set a corresponding
/// [`IntegrationStatus`] variant for each possible error.
pub(super) fn integrate(
    particle: &mut Particle,
    machine: Machine,
    teval: (f64, f64),
    solver_params: &SolverParams,
) {
    if particle.initial_conditions.status() != InitialConditionsStatus::Finalized {
        let status_str = format!("{:?}", particle.initial_conditions.status()).into();
        particle.integration_status = IntegrationStatus::Failed(status_str);
        return;
    }

    // =============== Setup

    let start = Instant::now();
    particle.evolution.reset();

    let mut caches = IntegrationCaches {
        mode_caches: machine.perturbation().generate_caches(),
        ..Default::default()
    };

    let mut state1 = particle.initial_conditions.state.clone();
    let mut state2: GCState;
    let mut dt = solver_params.first_step;

    // =============== Main loop

    loop {
        if particle.evolution.steps_taken == solver_params.max_steps {
            particle.integration_status = IntegrationStatus::TimedOut(start.elapsed());
            break;
        }
        if particle.evolution.tf().is_some_and(|t| t > teval.1) {
            particle.integration_status = IntegrationStatus::Integrated;
            break;
        }

        // Perform a step
        let mut stepper = Stepper::new(&state1);
        state2 = if let Ok(state) = stepper
            .start(dt, machine, &mut caches)
            .inspect(|_| dt = stepper.calculate_optimal_step(machine, solver_params, dt))
            .and_then(|_| stepper.next_state(dt, machine, &mut caches))
        {
            state
        } else {
            // `start()` and `next_state()` can only fail if an evaluation is out of bounds.
            particle.integration_status = IntegrationStatus::Escaped;
            break;
        };

        // Store and continue
        if solver_params.store {
            particle.evolution.push_state(&state1);
        }
        particle.evolution.steps_taken += 1;
        state1 = state2;
    }

    // =============== Finalize

    particle.evolution.duration = start.elapsed();
    particle.evolution.finish();
    particle.store_caches(caches);
}
