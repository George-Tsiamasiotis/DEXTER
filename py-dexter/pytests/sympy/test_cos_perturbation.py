"""Test of a sum of 3 harmonics of the form 'α(ψ)cos(nζ-μθ+β)'."""

# pyright: basic

from math import isclose

from sympy import symbols, sqrt, cos


def test_cos_perturbation():

    psit = symbols("ψ")
    theta = symbols("θ")
    zeta = symbols("ζ")

    lcfs = 0.45
    root = sqrt(psit / lcfs)
    a1, m1, n1, b1 = (1 * root, 2, 3, 4)
    a2, m2, n2, b2 = (5 * root, 6, 7, 8)
    a3, m3, n3, b3 = (9 * root, 1, 2, 3)

    mode1 = a1 * cos(n1 * zeta - m1 * theta + b1)
    mode2 = a2 * cos(n2 * zeta - m2 * theta + b2)
    mode3 = a3 * cos(n3 * zeta - m3 * theta + b3)

    p = mode1 + mode2 + mode3
    print(p)

    dp_dflux = p.diff(psit)
    dp_dtheta = p.diff(theta)
    dp_dzeta = p.diff(zeta)

    subs = {
        psit: 0.2,
        theta: 3,
        zeta: 5,
    }

    assert isclose(p.subs(subs), -1.12545528061367)
    assert isclose(dp_dflux.subs(subs), -2.81363820153418)
    assert isclose(dp_dtheta.subs(subs), -5.35093895152283)
    assert isclose(dp_dzeta.subs(subs), 8.77612675930053)
