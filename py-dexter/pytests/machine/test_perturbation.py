import numpy as np
import dexter as dex

LCFS = dex.MagneticFlux.Toroidal(0.05)


def test_empty_perturbation():
    per = dex.Perturbation()
    assert per.kind == "Zero"
    assert len(per) == 0
    per.__repr__()
    per.__str__()
    _test_evals(per)


def test_flute_perturbation():
    mode1 = dex.StaticFluteMode(1e-4, LCFS, m=3, n=2)
    mode2 = dex.StaticFluteMode(2e-4, LCFS, m=4, n=3)
    mode3 = dex.StaticFluteMode(3e-4, LCFS, m=5, n=4)
    per = dex.Perturbation([mode1, mode2, mode3])
    assert per.kind == "Many"
    assert len(per) == 3
    per.__repr__()
    per.__str__()
    _test_evals(per)
    per = dex.Perturbation(mode2)
    assert per.kind == "SingleTimeIndependent"
    assert len(per) == 1
    _test_evals(per)


def test_nc_perturbation(nc_flute_mode: dex.NcFluteMode):
    per = dex.Perturbation([nc_flute_mode, nc_flute_mode])
    assert per.kind == "Many"
    assert len(per) == 2
    per.__repr__()
    per.__str__()
    _test_evals(per)


def _test_evals(per: dex.Perturbation):
    flux = 0.02
    fluxes = np.linspace(0.01, 0.04, 10)
    theta = zeta = t = 1.2
    thetas = zetas = ts = np.linspace(0.01, np.pi, 10)

    try:

        per.eval_as(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_as(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_as(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_as(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_das_dflux(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dflux(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_das_dflux(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dflux(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_das_dtheta(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dtheta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_das_dtheta(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dtheta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_das_dzeta(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dzeta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_das_dzeta(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dzeta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_das_dt(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dt(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_das_dt(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_das_dt(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_phis(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_phis(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_phis(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_phis(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_dphis_dflux(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dflux(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_dphis_dflux(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dflux(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_dphis_dtheta(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dtheta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_dphis_dtheta(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dtheta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_dphis_dzeta(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dzeta(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_dphis_dzeta(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dzeta(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

        per.eval_dphis_dt(psit=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dt(psit=fluxes, theta=thetas, zeta=zetas, t=ts)
        per.eval_dphis_dt(psip=flux, theta=theta, zeta=zeta, t=t)
        per.eval_dphis_dt(psip=fluxes, theta=thetas, zeta=zetas, t=ts)

    except Exception as e:
        if not "[D] EvalError" in str(e):
            raise RuntimeError(
                f"only testing the vectorized functions here (error: {e})"
            )
