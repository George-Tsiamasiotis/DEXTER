//! Defines the PyQfactor enum that holds one of the Qfactor objects.

use std::sync::Arc;

use ndarray::Array1;
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::prelude::*;
use pyo3::types::PyType;

use crate::*;
use dexter::dexter_machine::*;

// ===============================================================================================

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyUnityQfactor(pub(crate) Arc<UnityQfactor>);

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyParabolicQfactor(Arc<ParabolicQfactor>);

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyArrayQfactor(Arc<ArrayQfactor>);

#[pyclass(frozen, immutable_type, from_py_object)]
#[derive(Clone)]
pub struct PyNcQfactor(Arc<NcQfactor>);

// ===============================================================================================

/// Actual export
#[pyclass(name = "_PyQfactor", frozen, immutable_type)]
pub enum PyQfactor {
    Unity(PyUnityQfactor),
    Parabolic(PyParabolicQfactor),
    Array(PyArrayQfactor),
    Nc(PyNcQfactor),
}

#[pymethods] // Builders
impl PyQfactor {
    #[classmethod]
    pub fn build_unity<'py>(_: Bound<'py, PyType>, lcfs: &PyMagneticFlux) -> Result<Self> {
        let inner = PyUnityQfactor(Arc::new(UnityQfactor::new(lcfs.0)));
        Ok(Self::Unity(inner))
    }

    #[classmethod]
    pub fn build_parabolic<'py>(
        _: Bound<'py, PyType>,
        qaxis: f64,
        qlast: f64,
        lcfs: &PyMagneticFlux,
    ) -> Result<Self> {
        let inner = PyParabolicQfactor(Arc::new(ParabolicQfactor::new(qaxis, qlast, lcfs.0)));
        Ok(Self::Parabolic(inner))
    }

    #[classmethod]
    pub fn build_array<'py>(
        _: Bound<'py, PyType>,
        flux_array: &PyMagneticFluxArray,
        q_array: PyReadonlyArray1<f64>,
        interp_type: String,
    ) -> Result<Self> {
        let typ = resolve_interpolation_1d_type(interp_type)?;
        let inner = PyArrayQfactor(Arc::new(ArrayQfactor::build(
            &flux_array.0,
            q_array.as_slice()?,
            typ,
        )?));
        Ok(Self::Array(inner))
    }

    #[classmethod]
    pub fn build_nc<'py>(_: Bound<'py, PyType>, path: String, interp_type: String) -> Result<Self> {
        let path = std::path::PathBuf::from(path);
        let typ = resolve_interpolation_1d_type(interp_type)?;
        let builder = NcQfactorBuilder::new(&path, typ);
        let qfactor = builder.build()?;
        let inner = PyNcQfactor(Arc::new(qfactor));
        Ok(Self::Nc(inner))
    }
}

/// References to the trait object and variants
impl PyQfactor {
    pub fn inner(&self) -> &dyn Qfactor {
        match self {
            PyQfactor::Unity(qfactor) => qfactor.0.as_ref(),
            PyQfactor::Parabolic(qfactor) => qfactor.0.as_ref(),
            PyQfactor::Array(qfactor) => qfactor.0.as_ref(),
            PyQfactor::Nc(qfactor) => qfactor.0.as_ref(),
        }
    }

    pub fn unity(&self) -> Result<&UnityQfactor> {
        match self {
            Self::Unity(qfactor) => Ok(&qfactor.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Qfactor".into(),
                inner: "UnityQfactor".into(),
            }),
        }
    }

    pub fn parabolic(&self) -> Result<&ParabolicQfactor> {
        match self {
            Self::Parabolic(qfactor) => Ok(&qfactor.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Qfactor".into(),
                inner: "ParabolicQfactor".into(),
            }),
        }
    }

    pub fn array(&self) -> Result<&ArrayQfactor> {
        match self {
            Self::Array(qfactor) => Ok(&qfactor.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Qfactor".into(),
                inner: "ArrayQfactor".into(),
            }),
        }
    }

    pub fn nc(&self) -> Result<&NcQfactor> {
        match self {
            Self::Nc(qfactor) => Ok(&qfactor.0),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Qfactor".into(),
                inner: "NcQfactor".into(),
            }),
        }
    }

    pub fn inner_array(&self) -> Result<&ArrayQfactor> {
        match self {
            Self::Array(array) => Ok(array.0.as_ref()),
            Self::Nc(nc) => Ok(nc.0.array_qfactor()),
            _ => Err(DexterError::InvalidVariant {
                wrapper: "Qfactor".into(),
                inner: "NcQfactor/ArrayQfactor".into(),
            }),
        }
    }
}

// ===============================================================================================

#[pymethods] // MachineObject Trait
impl PyQfactor {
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

#[pymethods] // Qfactor Trait
impl PyQfactor {
    #[getter]
    pub fn psit_last(&self) -> PyMagneticFlux {
        self.inner().psit_last().into()
    }

    #[getter]
    pub fn psip_last(&self) -> PyMagneticFlux {
        self.inner().psip_last().into()
    }

    #[getter]
    pub fn qlast(&self) -> f64 {
        self.inner().qlast()
    }

    #[getter]
    pub fn qaxis(&self) -> f64 {
        self.inner().qaxis()
    }

    pub fn eval_q(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_q(flux, &mut Accelerator::new())?)
    }

    pub fn eval_q_deriv(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_q_deriv(flux, &mut Accelerator::new())?)
    }

    pub fn eval_other(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self
            .inner()
            .eval_other(flux, &mut Accelerator::new())?
            .value())
    }

    pub fn eval_psit_of_q(&self, q: f64) -> Result<f64> {
        Ok(self
            .inner()
            .eval_psit_of_q(q, &mut Accelerator::new())?
            .value())
    }

    pub fn eval_psip_of_q(&self, q: f64) -> Result<f64> {
        Ok(self
            .inner()
            .eval_psip_of_q(q, &mut Accelerator::new())?
            .value())
    }

    pub fn eval_deriv_of_other(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self
            .inner()
            .eval_deriv_of_other(flux, &mut Accelerator::new())?)
    }

    pub fn eval_deriv_wrt_other(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self
            .inner()
            .eval_deriv_wrt_other(flux, &mut Accelerator::new())?)
    }

    pub fn eval_iota(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self.inner().eval_iota(flux, &mut Accelerator::new())?)
    }

    pub fn eval_iota_deriv(&self, psit: f64, psip: f64) -> Result<f64> {
        let flux = flux_from_params(psit, psip);
        Ok(self
            .inner()
            .eval_iota_deriv(flux, &mut Accelerator::new())?)
    }
}

// ===============================================================================================

// #[pymethods] // Unity
// impl PyQfactor {}
//
// #[pymethods] // Parabolic
// impl PyQfactor {}
//
// #[pymethods] // Array
// impl PyQfactor {}

#[pymethods] // Nc
impl PyQfactor {
    #[getter]
    pub fn path(&self) -> Result<String> {
        Ok(self.nc()?.path().to_str().unwrap_or_default().to_string())
    }

    #[getter]
    pub fn netcdf_version(&self) -> Result<String> {
        Ok(self.nc()?.netcdf_version().to_string())
    }
}

#[pymethods] // Array wrappers
impl PyQfactor {
    #[getter]
    pub fn interp_type(&self) -> Result<String> {
        Ok(format!("{:?}", self.inner_array()?.interp_type()))
    }

    #[getter]
    pub fn defining_flux(&self) -> Result<String> {
        Ok(format!("{:?}", self.inner_array()?.defining_flux()))
    }

    pub fn get_array<'py>(&self, py: Python<'py>, name: &str) -> Result<Bound<'py, PyArray1<f64>>> {
        let qfactor = self.inner_array()?;
        let values: &[f64] = match name {
            "q_array" => qfactor.q_values(),
            "psit_array" => qfactor.psit_values(),
            "psip_array" => qfactor.psip_values(),
            _ => {
                return Err(DexterError::AttributeError {
                    obj: "NcQfactor".into(),
                    attr: name.into(),
                });
            }
        };
        Ok(Array1::from(values.to_vec()).into_pyarray(py))
    }
}

// ===============================================================================================

#[pymethods]
impl PyQfactor {
    pub fn __repr__(&self) -> String {
        format!("{:#?}", self.inner())
    }
}
