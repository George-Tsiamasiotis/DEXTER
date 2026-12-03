from typing import Any

import numpy as np
import pytest
import matplotlib
import dexter as dex

from math import sqrt

TEST_NETCDF_PATH = "./crates/dexter-machine/test_netcdf.nc"
TOROIDAL_TEST_NETCDF_PATH = "./crates/dexter-machine/toroidal_test_netcdf.nc"
POLOIDAL_TEST_NETCDF_PATH = "./crates/dexter-machine/poloidal_test_netcdf.nc"


@pytest.fixture(autouse=True)
def add_imports(doctest_namespace: Any):
    matplotlib.use("agg")  # Disable interactive plots
    doctest_namespace["path"] = TEST_NETCDF_PATH
    doctest_namespace["dex"] = dex
    doctest_namespace["np"] = np


@pytest.fixture(scope="session")
def nc_qfactor() -> dex.NcQfactor:
    """Creates an NcQfactor object from the test NetCDF file."""
    return dex.NcQfactor(TEST_NETCDF_PATH, "Cubic")


@pytest.fixture(scope="session")
def nc_current() -> dex.NcCurrent:
    """Creates an NcCurrent object from the test NetCDF file."""
    return dex.NcCurrent(TEST_NETCDF_PATH, "Cubic")


@pytest.fixture(scope="session")
def nc_bfield() -> dex.NcBfield:
    """Creates an NcBfield object from the test NetCDF file."""
    return dex.NcBfield(TEST_NETCDF_PATH, "Bicubic")


@pytest.fixture(scope="session")
def nc_geometry() -> dex.NcGeometry:
    """Creates an NcGeometry object from the test NetCDF file."""
    return dex.NcGeometry(TEST_NETCDF_PATH, "Cubic", "Bicubic")


@pytest.fixture(scope="session")
def nc_flute_mode() -> dex.NcFluteMode:
    """Creates an NcFluteMode object from the test NetCDF file."""
    return dex.NcFluteMode(TEST_NETCDF_PATH, "Cubic", 3, 2)


@pytest.fixture(scope="session")
def lar_machine() -> dex.Machine:
    """Creates a typical LAR configuration."""
    LCFS = dex.MagneticFlux.Toroidal(0.03)
    raxis = 1.75
    rlast = sqrt(2 * LCFS.value) * raxis  # [m]
    return dex.Machine(
        geometry=dex.LarGeometry(baxis=1, raxis=raxis, rlast=rlast),
        qfactor=dex.ParabolicQfactor(1.1, 3.9, LCFS),
        current=dex.LarCurrent(),
        bfield=dex.LarBfield(),
    )


@pytest.fixture(scope="session")
def lar_machine_perturbed() -> dex.Machine:
    """Creates a typical LAR configuration with two flute modes."""
    LCFS = dex.MagneticFlux.Toroidal(0.03)
    raxis = 1.75
    rlast = sqrt(2 * LCFS.value) * raxis  # [m]
    return dex.Machine(
        geometry=dex.LarGeometry(baxis=1, raxis=raxis, rlast=rlast),
        qfactor=dex.ParabolicQfactor(1.1, 3.9, LCFS),
        current=dex.LarCurrent(),
        bfield=dex.LarBfield(),
        perturbation=dex.Perturbation(
            [
                dex.StaticFluteMode(1e-4, LCFS, m=3, n=1),
                dex.StaticFluteMode(1e-4, LCFS, m=3, n=2),
            ]
        ),
    )


@pytest.fixture(scope="session")
def nc_machine(
    nc_geometry: dex.NcGeometry,
    nc_qfactor: dex.NcQfactor,
    nc_current: dex.NcCurrent,
    nc_bfield: dex.NcBfield,
) -> dex.Machine:
    """Creates a typical Nc configuration."""
    LCFS = nc_geometry.psit_last
    assert LCFS is not None
    return dex.Machine(
        geometry=nc_geometry,
        qfactor=nc_qfactor,
        current=nc_current,
        bfield=nc_bfield,
    )


@pytest.fixture(scope="session")
def nc_machine_perturbed(
    nc_geometry: dex.NcGeometry,
    nc_qfactor: dex.NcQfactor,
    nc_current: dex.NcCurrent,
    nc_bfield: dex.NcBfield,
    nc_flute_mode: dex.NcFluteMode,
) -> dex.Machine:
    """Creates a typical Nc configuration with one flute mode."""
    LCFS = nc_geometry.psit_last
    assert LCFS is not None
    return dex.Machine(
        geometry=nc_geometry,
        qfactor=nc_qfactor,
        current=nc_current,
        bfield=nc_bfield,
        perturbation=dex.Perturbation([nc_flute_mode]),
    )


@pytest.fixture(scope="session")
def machine_with_singe_array_flute_mode(lar_machine: dex.Machine) -> dex.Machine:
    """Creates a LAR machine with a single `ArrayFluteMode`."""
    machine = lar_machine

    m = 3
    n = 2
    omega = 8e-4

    psit_values = np.linspace(0, 1, 50) * lar_machine.psit_last.value
    psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
    phi_array = 8e-5 * np.sqrt(psit_values)

    mode = dex.ArrayFluteMode.FromPhiValues(
        flux_array=psit_array,
        phi_array=phi_array,
        interp_type="Cubic",
        m=m,
        n=n,
        omega=omega,
        analytical_threshold_index=2,
        machine=machine,
    )
    machine.perturbation = dex.Perturbation(mode)
    return machine
