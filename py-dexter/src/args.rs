use pyo3::{exceptions::PyValueError, types::PyTuple};

use crate::*;
use dexter::dexter_machine::*;

pub fn resolve_interpolation_1d_type(interp_type: String) -> Result<Interpolation1dType> {
    use Interpolation1dType::*;
    Ok(match interp_type.to_lowercase().as_str() {
        "linear" => Linear,
        "cubic" => Cubic,
        "akima" => Akima,
        "cubicperiodic" => CubicPeriodic,
        "akimaperiodic" => AkimaPeriodic,
        "steffen" => Steffen,
        _ => return Err(DexterError::InvalidInterpolation1dType),
    })
}

pub fn resolve_interpolation_2d_type(interp_type: String) -> Result<Interpolation2dType> {
    use Interpolation2dType::*;
    Ok(match interp_type.to_lowercase().as_str() {
        "bilinear" => Bilinear,
        "bicubic" => Bicubic,
        _ => return Err(DexterError::InvalidInterpolation2dType),
    })
}

pub fn resolve_phase_method<'py>(arg: Bound<'py, PyAny>) -> Result<PhaseMethod> {
    use PhaseMethod::*;

    match arg.to_string().to_lowercase().as_str() {
        "zero" => return Ok(Zero),
        "average" => return Ok(Average),
        "interpolation" => return Ok(Interpolation),
        _ => (),
    }

    let tuple = match arg.cast::<PyTuple>() {
        Ok(tuple) => tuple,
        Err(_) => return Err(DexterError::InvalidPhaseMethod),
    };
    let string = tuple.get_item(0)?.extract::<String>()?.to_lowercase();
    let value = tuple.get_item(1)?.extract::<f64>()?;
    match string.as_str() {
        "custom" if value.is_finite() => Ok(Custom(value)),
        _ => Err(DexterError::InvalidPhaseMethod),
    }
}

pub fn flux_from_params(psit: f64, psip: f64) -> MagneticFlux {
    if !(psit.is_nan() ^ psip.is_nan()) {
        // This is guaranteed to be unreachable as the python decorator would have already raised an
        // exception.
        unreachable!("Only one of `psi` or `psip` must be finite")
    }
    // The above check ensures that at only one of them will be finite.
    if psit.is_finite() {
        MagneticFlux::Toroidal(psit)
    } else {
        MagneticFlux::Poloidal(psip)
    }
}

pub(crate) fn resolve_magnetic_flux_kind(kind: String) -> PyResult<MagneticFluxKind> {
    match kind.to_lowercase().as_str() {
        "toroidal" => Ok(MagneticFluxKind::Toroidal),
        "poloidal" => Ok(MagneticFluxKind::Poloidal),
        _ => Err(PyValueError::new_err(format!("Invalid 'kind' ({kind})"))),
    }
}
