//! Defines the PyMode enum that holds one of the Mode objects.

use std::sync::Arc;

use ndarray::Array1;
use numpy::{IntoPyArray, PyArray1, PyArrayMethods, PyReadonlyArray1};
use pyo3::prelude::*;
use pyo3::types::PyType;

use crate::*;
use dexter::dexter_machine::*;

// ===============================================================================================

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyStaticFluteMode(Arc<StaticFluteMode>);

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyArrayFluteMode(Arc<ArrayFluteMode>);

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyNcFluteMode(Arc<NcFluteMode>);

// ===============================================================================================

/// Actual export
#[pyclass(name = "_PyMode", frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub enum PyMode {
    Static(PyStaticFluteMode),
    Array(PyArrayFluteMode),
    Nc(PyNcFluteMode),
}

#[pymethods] // Builders
impl PyMode {
    #[classmethod]
    pub fn build_flute<'py>(
        _: Bound<'py, PyType>,
        epsilon: f64,
        lcfs: &PyMagneticFlux,
        m: i64,
        n: i64,
        phase: f64,
    ) -> Result<Self> {
        let inner = PyStaticFluteMode(Arc::new(StaticFluteMode::new(epsilon, lcfs.0, m, n, phase)));
        Ok(Self::Static(inner))
    }

    #[classmethod]
    pub fn build_nc<'py>(
        _: Bound<'py, PyType>,
        path: String,
        interp_type: String,
        m: i64,
        n: i64,
        phase_method: Bound<'py, PyAny>,
        analytical_threshold_index: usize,
    ) -> Result<Self> {
        let path = std::path::PathBuf::from(path);
        let typ = resolve_interpolation_1d_type(interp_type)?;
        let phase_method = resolve_phase_method(phase_method)?;
        let builder = NcFluteModeBuilder::new(&path, typ, m, n)
            .with_phase_method(phase_method)
            .with_analytical_threshold_index(analytical_threshold_index);
        let mode = builder.build()?;
        let inner = PyNcFluteMode(Arc::new(mode));

        assert_eq!(Arc::strong_count(&inner.0), 1);
        Ok(Self::Nc(inner))
    }
}

/// ArrayFluteMode builders
#[pymethods]
impl PyMode {
    #[classmethod]
    pub fn build_array_from_phi_values<'py>(
        _: Bound<'py, PyType>,
        flux_array: &PyMagneticFluxArray,
        phi_array: PyReadonlyArray1<f64>,
        interp_type: String,
        m: i64,
        n: i64,
        omega: f64,
        //
        ati: usize,
        phase: Option<Bound<'py, PyAny>>,
        //
        qfactor: &PyQfactor,
        bfield: &PyBfield,
    ) -> Result<Self> {
        let mut builder = standard_builder(flux_array, interp_type, m, n, omega, ati)?
            .from_phi_values(phi_array.as_slice().expect("contiguous"));

        builder = add_phase_to_builder(builder, phase)?;

        finalize_builder(builder, qfactor, bfield)
    }

    #[classmethod]
    pub fn build_array_from_alpha_values<'py>(
        _: Bound<'py, PyType>,
        flux_array: &PyMagneticFluxArray,
        alpha_array: PyReadonlyArray1<f64>,
        interp_type: String,
        m: i64,
        n: i64,
        omega: f64,
        //
        ati: usize,
        phase: Option<Bound<'py, PyAny>>,
        //
        qfactor: &PyQfactor,
        bfield: &PyBfield,
    ) -> Result<Self> {
        let mut builder = standard_builder(flux_array, interp_type, m, n, omega, ati)?
            .from_alpha_values(alpha_array.as_slice().expect("contiguous"));

        builder = add_phase_to_builder(builder, phase)?;

        finalize_builder(builder, qfactor, bfield)
    }

    #[classmethod]
    pub fn build_array_from_custom_values<'py>(
        _: Bound<'py, PyType>,
        flux_array: &PyMagneticFluxArray,
        interp_type: String,
        m: i64,
        n: i64,
        omega: f64,
        //
        ati: usize,
        alpha: Option<Bound<'py, PyAny>>,
        phi: Option<Bound<'py, PyAny>>,
        phase: Option<Bound<'py, PyAny>>,
    ) -> Result<Self> {
        let mut builder = standard_builder(flux_array, interp_type, m, n, omega, ati)?;

        builder = add_alpha_to_builder(builder, alpha)?;
        builder = add_phi_to_builder(builder, phi)?;
        builder = add_phase_to_builder(builder, phase)?;

        // If created from custom values, the machine is not used.
        let phony_qfactor = &PyQfactor::Unity(PyUnityQfactor(Arc::new(UnityQfactor::new(
            MagneticFlux::Toroidal(f64::NAN),
        ))));
        let phony_bfield = &PyBfield::Lar(PyLarBfield(Arc::new(LarBfield)));

        finalize_builder(builder, phony_qfactor, phony_bfield)
    }
}

/// References to the trait object and variants
impl PyMode {
    pub fn inner(&self) -> &dyn Mode {
        match self {
            PyMode::Static(mode) => mode.0.as_ref(),
            PyMode::Array(mode) => mode.0.as_ref(),
            PyMode::Nc(mode) => mode.0.as_ref(),
        }
    }

    pub fn boxed_mode(&self) -> Box<dyn Mode> {
        match self {
            PyMode::Static(mode) => Box::new(Arc::unwrap_or_clone(mode.0.clone())),
            PyMode::Array(mode) => Box::new(Arc::unwrap_or_clone(mode.0.clone())),
            PyMode::Nc(mode) => Box::new(Arc::unwrap_or_clone(mode.0.clone())),
        }
    }

    pub fn static_mode(&self) -> Result<&StaticFluteMode> {
        match self {
            Self::Static(mode) => Ok(&mode.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Mode".into(),
                inner: "FluteMode".into(),
            }),
        }
    }

    pub fn array(&self) -> Result<&ArrayFluteMode> {
        match self {
            Self::Array(mode) => Ok(&mode.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Mode".into(),
                inner: "ArrayFluteMode".into(),
            }),
        }
    }

    pub fn nc(&self) -> Result<&NcFluteMode> {
        match self {
            Self::Nc(mode) => Ok(&mode.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Mode".into(),
                inner: "NcFluteMode".into(),
            }),
        }
    }

    pub fn inner_array(&self) -> Result<&ArrayFluteMode> {
        match self {
            Self::Array(array) => Ok(array.0.as_ref()),
            Self::Nc(nc) => Ok(nc.0.__get_one_single__()),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Mode".into(),
                inner: "NcFluteMode/ArrayFluteMode".into(),
            }),
        }
    }
}

// ===============================================================================================

#[pymethods] // MachineObject Trait
impl PyMode {
    #[getter]
    pub fn machine_type(&self) -> String {
        format!("{:?}", self.inner().machine_type())
    }

    #[getter]
    pub fn psit_state(&self) -> String {
        format!("{:?}", self.inner().psit_state())
    }

    #[getter]
    pub fn psip_state(&self) -> String {
        format!("{:?}", self.inner().psip_state())
    }

    pub fn is_good_flux(&self, kind: String) -> PyResult<bool> {
        let kind = resolve_magnetic_flux_kind(kind)?;
        Ok(self.inner().is_good_flux(kind))
    }
}

#[pymethods] // Mode Trait
#[rustfmt::skip]
impl PyMode {
    #[getter]
    pub fn m(&self) -> i64 {
        self.inner().m()
    }

    #[getter]
    pub fn n(&self) -> i64 {
        self.inner().n()
    }

    #[getter]
    pub fn omega(&self) -> f64 {
        self.inner().omega()
    }

    pub fn eval_amplitude(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_amplitude(flux, &mut ModeCache::default())?)
    }

    pub fn eval_phi_amplitude(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_phi_amplitude(flux, &mut ModeCache::default())?)
    }

    pub fn eval_phase(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_phase(flux, &mut ModeCache::default())?)
    }

    pub fn eval_a(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_a(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_da_dflux(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_da_dflux(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_da_dtheta(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_da_dtheta(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_da_dzeta(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_da_dzeta(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_da_dt(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_da_dt(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_phi(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_phi(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_dphi_dflux(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_dphi_dflux(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_dphi_dtheta(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_dphi_dtheta(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_dphi_dzeta(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64,) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_dphi_dzeta(flux, theta, zeta, t, &mut ModeCache::default())?)
    }

    pub fn eval_dphi_dt(&self, theta: f64, zeta: f64, t: f64, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_dphi_dt(flux, theta, zeta, t, &mut ModeCache::default())?)
    }
}

// ===============================================================================================

#[pymethods] // Flute
impl PyMode {
    #[getter]
    pub fn lcfs(&self) -> Result<PyMagneticFlux> {
        Ok(self.static_mode()?.lcfs().into())
    }

    #[getter]
    pub fn epsilon(&self) -> Result<f64> {
        Ok(self.static_mode()?.epsilon())
    }

    #[getter]
    pub fn phase(&self) -> Result<f64> {
        Ok(self.static_mode()?.phase())
    }
}

#[pymethods] // Array
impl PyMode {
    #[getter]
    pub fn flux_kind(&self) -> Result<String> {
        Ok(format!("{:?}", self.inner_array()?.flux_kind()))
    }

    #[getter]
    pub fn interp_type(&self) -> Result<String> {
        Ok(format!("{:?}", self.inner_array()?.interp_type()))
    }

    #[getter]
    pub fn constant_alpha(&self) -> Result<Option<f64>> {
        Ok(self.inner_array()?.constant_alpha())
    }

    #[getter]
    pub fn constant_phi(&self) -> Result<Option<f64>> {
        Ok(self.inner_array()?.constant_phi())
    }

    #[getter]
    pub fn constant_phase(&self) -> Result<Option<f64>> {
        Ok(self.inner_array()?.constant_phase())
    }

    #[getter]
    pub fn analytical_threshold_index(&self) -> Result<usize> {
        Ok(self.nc()?.analytical_threshold_index())
    }

    pub fn get_array<'py>(
        &self,
        py: Python<'py>,
        name: &str,
    ) -> Result<Option<Bound<'py, PyArray1<f64>>>> {
        let mode = self.inner_array()?;
        let values: Option<&[f64]> = match name {
            "flux_array" => Some(mode.flux_values()),
            "alpha_array" => mode.alpha_values(),
            "phi_array" => mode.phi_values(),
            "phase_array" => mode.phase_values(),
            _ => {
                return Err(DexterError::AttributeError {
                    obj: "ArrayFluteMode/NcFluteMode".into(),
                    attr: name.into(),
                });
            }
        };
        Ok(values.map(|values| Array1::from(values.to_vec()).into_pyarray(py)))
    }
}

#[pymethods] // NcFlute
impl PyMode {
    #[getter]
    pub fn path(&self) -> Result<String> {
        Ok(self.nc()?.path().to_str().unwrap_or_default().to_string())
    }

    #[getter]
    pub fn netcdf_version(&self) -> Result<String> {
        Ok(self.nc()?.netcdf_version().to_string())
    }

    #[getter]
    pub fn phase_method(&self) -> Result<String> {
        Ok(format!("{:?}", self.nc()?.phase_method()))
    }

    pub fn get_nc_array<'py>(
        &self,
        py: Python<'py>,
        name: &str,
    ) -> Result<Option<Bound<'py, PyArray1<f64>>>> {
        let mode = self.nc()?;
        let values: Option<&[f64]> = match name {
            "psit_array" => mode.psit_values(),
            "psip_array" => mode.psip_values(),
            _ => {
                return Err(DexterError::AttributeError {
                    obj: "NcFluteMode".into(),
                    attr: name.into(),
                });
            }
        };
        Ok(values.map(|values| Array1::from(values.to_vec()).into_pyarray(py)))
    }
}

// ===============================================================================================

/// Constructs an [`ArrayFluteModeBuilder`] with the standard required arguments.
fn standard_builder<'py>(
    // `ArrayFluteModeBuilder::new()` arguments
    flux_array: &PyMagneticFluxArray,
    interp_type: String,
    m: i64,
    n: i64,
    omega: f64,
    analytical_threshold_index: usize,
) -> Result<ArrayFluteModeBuilder> {
    let typ = resolve_interpolation_1d_type(interp_type)?;
    Ok(ArrayFluteModeBuilder::new(&flux_array.0, typ, m, n, omega)
        .with_analytical_threshold_index(analytical_threshold_index))
}

/// Finalizes an [`ArrayFluteModeBuilder`], returning the wrapped python type.
fn finalize_builder(
    builder: ArrayFluteModeBuilder,
    qfactor: &PyQfactor,
    bfield: &PyBfield,
) -> Result<PyMode> {
    let machine = MachineBuilder::new(qfactor.inner(), bfield.inner()).build();
    let mode = builder.build(machine)?;
    let inner = PyArrayFluteMode(Arc::new(mode));

    assert_eq!(Arc::strong_count(&inner.0), 1);
    Ok(PyMode::Array(inner))
}

/// Performs the logic required to construct `α` on an [`ArrayFluteModeBuilder`].
fn add_alpha_to_builder<'py>(
    mut builder: ArrayFluteModeBuilder,
    alpha: Option<Bound<'py, PyAny>>,
) -> std::result::Result<ArrayFluteModeBuilder, DexterError> {
    if let Some(alpha) = alpha {
        builder = match alpha.extract::<f64>() {
            Ok(value) => builder.with_constant_alpha(value),
            Err(_) => match alpha.cast_into::<PyArray1<f64>>() {
                Ok(array) => builder.with_alpha_values(&array.to_vec().unwrap_or_default()),
                Err(_) => {
                    return Err(DexterError::CastError(
                        "Could not cast 'alpha' to a 'PyArray1' or 'f64'".into(),
                    ));
                }
            },
        };
    }
    Ok(builder)
}

/// Performs the logic required to construct `φ` on an [`ArrayFluteModeBuilder`].
fn add_phi_to_builder<'py>(
    mut builder: ArrayFluteModeBuilder,
    phi: Option<Bound<'py, PyAny>>,
) -> std::result::Result<ArrayFluteModeBuilder, DexterError> {
    if let Some(phi) = phi {
        builder = match phi.extract::<f64>() {
            Ok(value) => builder.with_constant_phi(value),
            Err(_) => match phi.cast_into::<PyArray1<f64>>() {
                Ok(array) => builder.with_phi_values(&array.to_vec().unwrap_or_default()),
                Err(_) => {
                    return Err(DexterError::CastError(
                        "Could not cast 'phi' to a 'PyArray1' or 'f64'".into(),
                    ));
                }
            },
        };
    }
    Ok(builder)
}

/// Performs the logic required to construct `β` on an [`ArrayFluteModeBuilder`].
fn add_phase_to_builder<'py>(
    mut builder: ArrayFluteModeBuilder,
    phase: Option<Bound<'py, PyAny>>,
) -> std::result::Result<ArrayFluteModeBuilder, DexterError> {
    if let Some(phase) = phase {
        builder = match phase.extract::<f64>() {
            Ok(value) => builder.with_constant_phase(value),
            Err(_) => match phase.cast_into::<PyArray1<f64>>() {
                Ok(array) => builder.with_phase_values(&array.to_vec().unwrap_or_default()),
                Err(_) => {
                    return Err(DexterError::CastError(
                        "Could not cast 'phase' to a 'PyArray1' or 'f64'".into(),
                    ));
                }
            },
        };
    }
    Ok(builder)
}

// ===============================================================================================

#[pymethods]
impl PyMode {
    pub fn __repr__(&self) -> String {
        format!("{:#?}", self.inner())
    }
}
