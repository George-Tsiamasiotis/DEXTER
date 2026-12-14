import numpy as np
import dexter as dex

from semver import Version

LCFS = dex.MagneticFlux.Toroidal(0.03)  # from `lar_machine` fixture


def test_static_flute_mode():
    mode = dex.StaticFluteMode(1e-4, LCFS, m=3, n=2, phase=0)
    assert mode.is_good_flux("Toroidal")
    assert not mode.is_good_flux("Poloidal")
    assert mode.omega == 0
    _test_mode_base(mode)
    assert mode.lcfs == LCFS
    assert mode.phase == 0
    assert mode.epsilon == 1e-4


def test_nc(nc_flute_mode: dex.NcFluteMode):
    assert nc_flute_mode.is_good_flux("Toroidal")
    assert nc_flute_mode.is_good_flux("Poloidal")
    assert nc_flute_mode.omega == 0
    _test_mode_base(nc_flute_mode)
    assert nc_flute_mode.interp_type == "Cubic"
    assert isinstance(nc_flute_mode.path, str)
    assert isinstance(nc_flute_mode.netcdf_version, Version)
    assert nc_flute_mode.phase_method == "Interpolation"
    assert nc_flute_mode.analytical_threshold_index == 3
    assert nc_flute_mode.phase_average is None
    assert isinstance(nc_flute_mode.psit_array, np.ndarray)
    assert isinstance(nc_flute_mode.psip_array, np.ndarray)
    assert isinstance(nc_flute_mode.alpha_array, np.ndarray)
    assert isinstance(nc_flute_mode.phase_array, np.ndarray)


class TestArrayFluteMode:
    psit_values = np.linspace(0, 1, 20) * LCFS.value
    psit_array = dex.MagneticFluxArray.Toroidal(psit_values)
    alpha_array = 1e-4 * np.sqrt(psit_values)
    phi_array = 1e-7 * np.sqrt(psit_values)
    phase_array = np.sqrt(psit_values)

    interp_type: dex.Interpolation1dType = "Cubic"
    m = 3
    n = 2
    omega = 1e-3

    def _subs(self) -> dict:  # pyright: ignore
        r"""Standard builder arguments."""
        raxis = 1.75
        rlast = np.sqrt(2 * LCFS.value) * raxis  # [m]
        machine = dex.Machine(
            geometry=dex.LarGeometry(baxis=1, raxis=raxis, rlast=rlast),
            qfactor=dex.ParabolicQfactor(1.1, 3.9, LCFS),
            bfield=dex.LarBfield(),
        )
        return dict(
            flux_array=self.psit_array,
            interp_type=self.interp_type,
            m=self.m,
            n=self.n,
            omega=self.omega,
            machine=machine,
        )

    def test_from_phi_array_no_phase(self, lar_machine: dex.Machine):
        mode = dex.ArrayFluteMode.FromPhiValues(
            **self._subs(),  # pyright: ignore
            phi_array=self.phi_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert not np.all(mode.alpha_array == mode.alpha_array[0])
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert np.all(mode.phi_array == self.phi_array)
        assert mode.constant_phi is None

        assert mode.phase_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phase(psit=0.001) == 0
        _test_mode_base(mode)

    def test_from_phi_array_with_constant_phase(self):
        mode = dex.ArrayFluteMode.FromPhiValues(
            **self._subs(),  # pyright: ignore
            phi_array=self.phi_array,
            phase=2,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert not np.all(mode.alpha_array == mode.alpha_array[0])
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert np.all(mode.phi_array == self.phi_array)
        assert mode.constant_phi is None

        assert mode.phase_array is None
        assert mode.constant_phase == 2
        assert mode.eval_phase(psit=0.001) == 2
        _test_mode_base(mode)

    def test_from_phi_array_with_phase_array(self):
        mode = dex.ArrayFluteMode.FromPhiValues(
            **self._subs(),  # pyright: ignore
            phi_array=self.phi_array,
            phase=self.phase_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert not np.all(mode.alpha_array == mode.alpha_array[0])
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert np.all(mode.phi_array == self.phi_array)
        assert mode.constant_phi is None

        assert np.all(mode.phase_array == self.phase_array)
        assert mode.constant_phase is None
        assert mode.eval_phase(psit=0.001) != 0
        _test_mode_base(mode)

    def test_from_alpha_array_no_phase(self):
        mode = dex.ArrayFluteMode.FromAlphaValues(
            **self._subs(),  # pyright: ignore
            alpha_array=self.alpha_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert np.all(mode.alpha_array == self.alpha_array)
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert not np.all(mode.phi_array != mode.phi_array[0])
        assert mode.constant_phi is None

        assert mode.phase_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phase(psit=0.001) == 0
        _test_mode_base(mode)

    def test_from_alpha_array_with_constant_phase(self):
        mode = dex.ArrayFluteMode.FromAlphaValues(
            **self._subs(),  # pyright: ignore
            alpha_array=self.alpha_array,
            phase=2,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert np.all(mode.alpha_array == self.alpha_array)
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert not np.all(mode.phi_array != mode.phi_array[0])
        assert mode.constant_phi is None

        assert mode.phase_array is None
        assert mode.constant_phase == 2
        assert mode.eval_phase(psit=0.001) == 2
        _test_mode_base(mode)

    def test_from_alpha_array_with_phase_array(self):
        mode = dex.ArrayFluteMode.FromAlphaValues(
            **self._subs(),  # pyright: ignore
            alpha_array=self.alpha_array,
            phase=self.phase_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert np.all(mode.alpha_array == self.alpha_array)
        assert mode.constant_alpha is None

        assert isinstance(mode.phi_array, np.ndarray)
        assert not np.all(mode.phi_array != mode.phi_array[0])
        assert mode.constant_phi is None

        assert np.all(mode.phase_array == self.phase_array)
        assert mode.constant_phase is None
        assert mode.eval_phase(psit=0.001) != 0
        _test_mode_base(mode)

    def test_custom_no_values(self):
        _subs = self._subs()  # pyright: ignore
        _subs.pop("machine")
        mode = dex.ArrayFluteMode.FromCustomValues(
            **_subs,  # pyright: ignore
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert mode.alpha_array is None
        assert mode.constant_alpha == 0
        assert mode.eval_amplitude(psit=0.001) == 0

        assert mode.phi_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phi(psit=0.001, theta=1, zeta=1, t=1) == 0

        assert mode.phase_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phase(psit=0.001) == 0
        _test_mode_base(mode)

    def test_custom_alpha(self):
        _subs = self._subs()  # pyright: ignore
        _subs.pop("machine")
        mode = dex.ArrayFluteMode.FromCustomValues(
            **_subs,  # pyright: ignore
            alpha=self.alpha_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert np.all(mode.alpha_array == self.alpha_array)
        assert mode.constant_alpha is None

        assert mode.phi_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phi(psit=0.001, theta=1, zeta=1, t=1) == 0

        assert mode.phase_array is None
        assert mode.constant_phase == 0
        assert mode.eval_phase(psit=0.001) == 0
        _test_mode_base(mode)

    def test_custom_phi(self):
        _subs = self._subs()  # pyright: ignore
        _subs.pop("machine")
        mode = dex.ArrayFluteMode.FromCustomValues(
            **_subs,  # pyright: ignore
            phi=self.phi_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert mode.alpha_array is None
        assert mode.constant_alpha == 0
        assert mode.eval_amplitude(psit=0.001) == 0

        assert isinstance(mode.phi_array, np.ndarray)
        assert np.all(mode.phi_array == self.phi_array)
        assert mode.constant_phi is None

        assert mode.constant_phase == 0
        assert mode.eval_phase(psit=0.001) == 0
        _test_mode_base(mode)

    def test_custom_all(self):
        _subs = self._subs()  # pyright: ignore
        _subs.pop("machine")
        mode = dex.ArrayFluteMode.FromCustomValues(
            **_subs,  # pyright: ignore
            alpha=self.alpha_array,
            phi=self.phi_array,
            phase=self.phase_array,
        )
        assert mode.m == self.m
        assert mode.n == self.n
        assert mode.omega == self.omega
        assert np.all(mode.flux_array == self.psit_values)

        assert isinstance(mode.alpha_array, np.ndarray)
        assert np.all(mode.alpha_array == self.alpha_array)
        assert mode.constant_alpha is None
        assert mode.eval_amplitude(psit=0.01) != 0.0

        assert isinstance(mode.phi_array, np.ndarray)
        assert np.all(mode.phi_array == self.phi_array)
        assert mode.constant_phi is None
        assert mode.eval_phi(psit=0.01, theta=1, zeta=1, t=1) != 0.0

        assert isinstance(mode.phase_array, np.ndarray)
        assert np.all(mode.phase_array == self.phase_array)
        assert mode.constant_phase is None
        assert mode.eval_phase(psit=0.01) != 0.0

        _test_mode_base(mode)


def _test_mode_base(mode: dex.ModeObject):
    dex.plot_mode(mode, points=30, data=True, show=False)

    mode.__repr__()
    mode.__str__()

    assert mode.machine_type in ["Numerical", "Analytical"]
    assert mode.psit_state in ["Good", "Bad"]
    assert mode.psip_state in ["Good", "Bad"]

    assert mode.m == 3
    assert mode.n == 2

    flux = 0.02
    fluxes = np.linspace(0.01, 0.04, 10)
    theta = zeta = t = 1.2
    thetas = zetas = ts = np.linspace(0.01, np.pi, 10)

    try:

        mode.eval_amplitude(psit=flux)
        mode.eval_amplitude(psit=fluxes)
        mode.eval_amplitude(psip=flux)
        mode.eval_amplitude(psip=fluxes)

        mode.eval_phase(psit=flux)
        mode.eval_phase(psit=fluxes)
        mode.eval_phase(psip=flux)
        mode.eval_phase(psip=fluxes)

        mode.eval_a(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_a(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_a(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_a(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_da_dflux(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dflux(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_da_dflux(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dflux(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_da_dtheta(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dtheta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_da_dtheta(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dtheta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_da_dzeta(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dzeta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_da_dzeta(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dzeta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_da_dt(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dt(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_da_dt(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_da_dt(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_phi(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_phi(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_phi(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_phi(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_dphi_dflux(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dflux(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_dphi_dflux(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dflux(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_dphi_dtheta(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dtheta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_dphi_dtheta(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dtheta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_dphi_dzeta(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dzeta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_dphi_dzeta(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dzeta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        mode.eval_dphi_dt(psit=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dt(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        mode.eval_dphi_dt(psip=flux, theta=theta, zeta=zeta, t=t)
        mode.eval_dphi_dt(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

    except Exception as e:
        if not "[D] EvalError" in str(e):
            raise RuntimeError(
                f"only testing the vectorized functions here (error: {e})"
            )
