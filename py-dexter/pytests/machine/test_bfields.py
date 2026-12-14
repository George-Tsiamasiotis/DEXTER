import numpy as np
import dexter as dex
from math import isfinite

from semver import Version


def test_lar():
    bfield = dex.LarBfield()
    assert bfield.is_good_flux("Toroidal")
    assert not bfield.is_good_flux("Poloidal")
    _test_bfield_base(bfield)


def test_nc(nc_bfield: dex.NcBfield):
    assert nc_bfield.is_good_flux("Toroidal")
    assert nc_bfield.is_good_flux("Poloidal")
    _test_bfield_base(nc_bfield)
    assert isinstance(nc_bfield.path, str)
    assert isinstance(nc_bfield.netcdf_version, Version)
    assert nc_bfield.interp1d_type == "Akima"
    assert nc_bfield.interp2d_type == "Bicubic"
    assert isfinite(nc_bfield.baxis)
    assert isfinite(nc_bfield.padding)
    assert isinstance(nc_bfield.padding_theta, float)
    assert isinstance(nc_bfield.i_array, np.ndarray)
    assert isinstance(nc_bfield.g_array, np.ndarray)
    assert isinstance(nc_bfield.psit_array, np.ndarray)
    assert isinstance(nc_bfield.psip_array, np.ndarray)
    assert isinstance(nc_bfield.theta_array, np.ndarray)
    assert isinstance(nc_bfield.theta_array_padded, np.ndarray)
    b_array = nc_bfield.b_array
    assert isinstance(b_array, np.ndarray)
    assert b_array.shape == nc_bfield.shape
    b_array_padded = nc_bfield.b_array_padded
    assert isinstance(b_array_padded, np.ndarray)
    assert b_array_padded.shape == nc_bfield.shape_padded


def _test_bfield_base(bfield: dex.BfieldObject):

    bfield.__repr__()
    bfield.__str__()

    assert bfield.machine_type in ["Numerical", "Analytical"]
    assert bfield.psit_state in ["Good", "Bad"]
    assert bfield.psip_state in ["Good", "Bad"]

    flux = 0.02
    fluxes = np.linspace(0, 0.04, 10)
    theta = 1.2
    thetas = np.linspace(0, np.pi, 10)

    try:

        bfield.eval_g(psit=flux)
        bfield.eval_g(psit=fluxes)
        bfield.eval_g(psip=flux)
        bfield.eval_g(psip=fluxes)

        bfield.eval_i(psit=flux)
        bfield.eval_i(psit=fluxes)
        bfield.eval_i(psip=flux)
        bfield.eval_i(psip=fluxes)

        bfield.eval_g_deriv(psit=flux)
        bfield.eval_g_deriv(psit=fluxes)
        bfield.eval_g_deriv(psip=flux)
        bfield.eval_g_deriv(psip=fluxes)

        bfield.eval_i_deriv(psit=flux)
        bfield.eval_i_deriv(psit=fluxes)
        bfield.eval_i_deriv(psip=flux)
        bfield.eval_i_deriv(psip=fluxes)

        bfield.eval_g_deriv2(psit=flux)
        bfield.eval_g_deriv2(psit=fluxes)
        bfield.eval_g_deriv2(psip=flux)
        bfield.eval_g_deriv2(psip=fluxes)

        bfield.eval_i_deriv2(psit=flux)
        bfield.eval_i_deriv2(psit=fluxes)
        bfield.eval_i_deriv2(psip=flux)
        bfield.eval_i_deriv2(psip=fluxes)

        bfield.eval_b(psit=flux, theta=theta)
        bfield.eval_b(psit=fluxes, theta=thetas)
        bfield.eval_b(psip=flux, theta=theta)
        bfield.eval_b(psip=fluxes, theta=thetas)

        bfield.eval_deriv_flux(psit=flux, theta=theta)
        bfield.eval_deriv_flux(psit=fluxes, theta=thetas)
        bfield.eval_deriv_flux(psip=flux, theta=theta)
        bfield.eval_deriv_flux(psip=fluxes, theta=thetas)

        bfield.eval_deriv_theta(psit=flux, theta=theta)
        bfield.eval_deriv_theta(psit=fluxes, theta=thetas)
        bfield.eval_deriv_theta(psip=flux, theta=theta)
        bfield.eval_deriv_theta(psip=fluxes, theta=thetas)

        bfield.eval_deriv_flux2(psit=flux, theta=theta)
        bfield.eval_deriv_flux2(psit=fluxes, theta=thetas)
        bfield.eval_deriv_flux2(psip=flux, theta=theta)
        bfield.eval_deriv_flux2(psip=fluxes, theta=thetas)

        bfield.eval_deriv_theta2(psit=flux, theta=theta)
        bfield.eval_deriv_theta2(psit=fluxes, theta=thetas)
        bfield.eval_deriv_theta2(psip=flux, theta=theta)
        bfield.eval_deriv_theta2(psip=fluxes, theta=thetas)

        bfield.eval_deriv_mixed(psit=flux, theta=theta)
        bfield.eval_deriv_mixed(psit=fluxes, theta=thetas)
        bfield.eval_deriv_mixed(psip=flux, theta=theta)
        bfield.eval_deriv_mixed(psip=fluxes, theta=thetas)

    except Exception as e:
        if not "[D] EvalError" in str(e):
            raise RuntimeError(
                f"only testing the vectorized functions here (error: {e})"
            )
