//! Tests the different `ArrayFluteMode` constructors and evaluation methods.

use approx::assert_relative_eq;
use dexter_common::Interpolation1dType::Cubic;
use dexter_machine::*;
use ndarray::Array1;

const LCFS: MagneticFlux = MagneticFlux::Toroidal(0.45);
const QFACTOR: UnityQfactor = UnityQfactor::new(LCFS);
const CURRENT: LarCurrent = LarCurrent;
const BFIELD: LarBfield = LarBfield;

#[test]
#[rustfmt::skip]
fn builds() -> Result<(), MachineError> {
    let machine = MachineBuilder::new(&QFACTOR, &CURRENT, &BFIELD).build();

    let num = 10;
    let psits = Array1::linspace(0.0, LCFS.value(), num);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let alpha_values = psits.as_slice().unwrap();
    let phi_values = psits.as_slice().unwrap();
    let phase_values = psits.as_slice().unwrap();

    let (m, n, omega) = (3, 2, 1e-3);

    let builder = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega);

    let m1 = builder.clone().build(machine)?;
    let m2 = builder.clone().with_constant_alpha(1.0).build(machine)?;
    let m3 = builder.clone().with_constant_phi(1.0).build(machine)?;
    let m4 = builder.clone().with_constant_phase(1.0).build(machine)?;
    let m5 = builder.clone().from_alpha_values(alpha_values).build(machine)?;
    let m6 = builder.clone().from_phi_values(phi_values).build(machine)?;
    let m7 = builder.clone()
        .with_alpha_values(alpha_values)
        .build(machine)?;
    let m8 = builder.clone()
        .with_phi_values(phi_values)
        .build(machine)?;
    let m9 = builder.clone()
        .with_phase_values(phi_values)
        .build(machine)?;
    let m10 = builder.clone()
        .from_alpha_values(alpha_values)
        .with_phi_values(phi_values)
        .build(machine)?;
    let m11 = builder.clone()
        .from_phi_values(phi_values)
        .with_alpha_values(alpha_values)
        .build(machine)?;
    let m12 = builder.clone()
        .with_phase_values(phase_values)
        .build(machine)?;


    let cache = &mut ModeCache::default();
    let flux = MagneticFlux::Toroidal(0.2);
    let theta = 3.0;
    let zeta = 5.0;
    let t = 7.0;

    let modes = vec![m1, m2, m3, m4, m5, m6, m7, m8, m9, m10, m11, m12];
    for m in modes {
        assert_eq!(m.interp_type(), Cubic);
        assert!(m.eval_phase(flux, cache)?.is_finite());
        assert!(m.eval_a(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_da_dflux(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_da_dtheta(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_da_dzeta(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_da_dt(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_phi(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_dphi_dflux(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_dphi_dtheta(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_dphi_dzeta(flux, theta, zeta, t, cache)?.is_finite());
        assert!(m.eval_dphi_dt(flux, theta, zeta, t, cache)?.is_finite());
    }

    Ok(())
}

#[test]
#[rustfmt::skip]
fn erroneous_builds() -> Result<(), MachineError> {
    let machine = MachineBuilder::new(&QFACTOR, &CURRENT, &BFIELD).build();
    let (m, n, omega) = (3, 2, 1e-3);

    let num = 10;

    let psits = Array1::linspace(1e-5, LCFS.value(), num);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let builder = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega);
    assert!(matches!(builder.build(machine), Err(MachineError::DataError(..))));

    let psits = Array1::linspace(1e-5, LCFS.value(), num/2);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let builder = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega);
    assert!(matches!(builder.build(machine), Err(MachineError::DataError(..))));

    Ok(())
}

/// Tested against symbolically evaluated values at `py-dexter/pytests/sympy/array_flute_mode.py`.
#[test]
#[rustfmt::skip]
fn array_flute_mode_sympy() -> Result<(), MachineError> {
    let machine = MachineBuilder::new(&QFACTOR, &CURRENT, &BFIELD).build();

    let num = 1000;
    let psits = Array1::linspace(0.0, LCFS.value(), num);
    let flux_array = MagneticFluxArray::Toroidal(psits.clone());
    let phase_values = 1e-2 * psits.sqrt();
    let alpha_values = 1e-3 * psits.sqrt();
    let phi_values = 1e-4 * psits.sqrt();

    let (m, n, omega) = (3, 2, 1e-3);

    let mode = ArrayFluteModeBuilder::new(&flux_array, Cubic, m, n, omega)
        .with_phase_values(phase_values.as_slice().unwrap())
        .with_alpha_values(alpha_values.as_slice().unwrap())
        .with_phi_values(phi_values.as_slice().unwrap())
        .build(machine)
        .unwrap();

    let c = &mut ModeCache::default();
    let eps = 1e-14;

    let flux = MagneticFlux::Toroidal(0.2);
    let theta = 3.0;
    let zeta = 5.0;
    let t = 7.0;

    assert_relative_eq!(mode.eval_phase(flux, c)?, 0.00447213595499958, epsilon = eps);
    assert_relative_eq!(mode.eval_a(flux, theta, zeta, t, c)?, 0.000242581042713011, epsilon = eps);
    assert_relative_eq!(mode.eval_da_dflux(flux, theta, zeta, t, c)?, 0.000602252094347773, epsilon = eps);
    assert_relative_eq!(mode.eval_da_dtheta(flux, theta, zeta, t, c)?, 0.00112711576133351, epsilon = eps);
    assert_relative_eq!(mode.eval_da_dzeta(flux, theta, zeta, t, c)?, -0.000751410507555672, epsilon = eps);
    assert_relative_eq!(mode.eval_da_dt(flux, theta, zeta, t, c)?, 3.75705253777836e-7, epsilon = eps);

    assert_relative_eq!(mode.eval_phi(flux, theta, zeta, t, c)?, 2.42581042713011e-5, epsilon = eps);
    assert_relative_eq!(mode.eval_dphi_dflux(flux, theta, zeta, t, c)?, 6.02252094347773e-5, epsilon = eps);
    assert_relative_eq!(mode.eval_dphi_dtheta(flux, theta, zeta, t, c)?, 0.000112711576133351, epsilon = eps);
    assert_relative_eq!(mode.eval_dphi_dzeta(flux, theta, zeta, t, c)?, -7.51410507555672e-5, epsilon = eps);
    assert_relative_eq!(mode.eval_dphi_dt(flux, theta, zeta, t, c)?, 3.75705253777836e-8, epsilon = eps);
    Ok(())
}
