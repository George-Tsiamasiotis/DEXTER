import numpy as np
import dexter as dex


def test_no_efield():
    efield = dex.NoEfield()
    assert efield.is_good_flux("Toroidal")
    assert efield.is_good_flux("Poloidal")
    _test_efield_base(efield)


def test_gaussian_efield(lar_machine: dex.Machine):
    strength = (
        lar_machine.quantity(750, "kiloVolt / meter")
        .to("NormPotential / NormDistance")
        .m
    )
    mean = lar_machine.psit_last / 2
    width = lar_machine.psit_last.value / 50
    efield = dex.GaussianEfield(strength, mean, width)

    assert efield.is_good_flux("Toroidal")
    assert not efield.is_good_flux("Poloidal")

    assert efield.strength == strength
    assert efield.mean == mean
    assert efield.width == width

    _test_efield_base(efield)


def _test_efield_base(efield: dex.EfieldObject):

    efield.__repr__()
    efield.__str__()

    assert efield.machine_type in ["Numerical", "Analytical"]
    assert efield.psit_state in ["Good", "Bad"]
    assert efield.psip_state in ["Good", "Bad"]

    flux = 0.02
    fluxes = np.linspace(0, 0.04, 10)

    try:

        efield.eval_e(psit=flux)
        efield.eval_e(psit=fluxes)
        efield.eval_e(psip=flux)
        efield.eval_e(psip=fluxes)

        efield.eval_phi(psit=flux)
        efield.eval_phi(psit=fluxes)
        efield.eval_phi(psip=flux)
        efield.eval_phi(psip=fluxes)

        efield.eval_phi_deriv(psit=flux)
        efield.eval_phi_deriv(psit=fluxes)
        efield.eval_phi_deriv(psip=flux)
        efield.eval_phi_deriv(psip=fluxes)

        efield.eval_phi_deriv2(psit=flux)
        efield.eval_phi_deriv2(psit=fluxes)
        efield.eval_phi_deriv2(psip=flux)
        efield.eval_phi_deriv2(psip=fluxes)

    except Exception as e:
        if not "[D] EvalError" in str(e):
            raise RuntimeError(
                f"only testing the vectorized functions here (error: {e})"
            )
