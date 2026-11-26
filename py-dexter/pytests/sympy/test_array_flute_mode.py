"""Test of a time-dependent flute mode of the form 'α(ψ)cos(nζ-mθ-ωt+β(ψ))' and an induced electric potential."""

# pyright: basic

from math import isclose

from sympy import symbols, sqrt, cos


def test_array_flute_mode():
    psit = symbols("ψ")
    theta = symbols("θ")
    zeta = symbols("ζ")
    t = symbols("t")

    m = 3
    n = 2
    omega = 1e-3

    phase = 1e-2 * sqrt(psit)
    mode = 1e-3 * sqrt(psit) * cos(n * zeta - m * theta - omega * t + phase)
    phi = 1e-4 * sqrt(psit) * cos(n * zeta - m * theta - omega * t + phase)

    da_dflux = mode.diff(psit)
    da_dtheta = mode.diff(theta)
    da_dzeta = mode.diff(zeta)
    da_dt = mode.diff(t)

    dphi_dflux = phi.diff(psit)
    dphi_dtheta = phi.diff(theta)
    dphi_dzeta = phi.diff(zeta)
    dphi_dt = phi.diff(t)

    print(phase)
    print(mode)
    print(phi)

    subs = {
        psit: 0.2,
        theta: 3,
        zeta: 5,
        t: 7,
    }

    assert isclose(phase.subs(subs), 0.00447213595499958)

    assert isclose(mode.subs(subs), 0.000242581042713011)
    assert isclose(da_dflux.subs(subs), 0.000602252094347773)
    assert isclose(da_dtheta.subs(subs), 0.00112711576133351)
    assert isclose(da_dzeta.subs(subs), -0.000751410507555672)
    assert isclose(da_dt.subs(subs), 3.75705253777836e-7)

    assert isclose(phi.subs(subs), 2.42581042713011e-5)
    assert isclose(dphi_dflux.subs(subs), 6.02252094347773e-5)
    assert isclose(dphi_dtheta.subs(subs), 0.000112711576133351)
    assert isclose(dphi_dzeta.subs(subs), -7.51410507555672e-5)
    assert isclose(dphi_dt.subs(subs), 3.75705253777836e-8)
