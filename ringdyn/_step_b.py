"""Element-level propagator factories. Inputs are DA variables; outputs are DA
state derivatives along the arc-length parameter.

The two element families are:
    DI  -- pure magnetic dipole
    DIQ -- magnetic dipole with a superimposed electrostatic quadrupole

Horizontal-plane factories operate on (x, a, dK).
Vertical-plane factories operate on (y, b, dK) with the horizontal closed orbit
already substituted in linearly via the dispersion factors Dx, Da.
"""
import numpy as np
from daceypy import DA, array, integrator
from daceypy.RK import RK78

from ringdyn._const_a import (
    GAMMA0, H_CURV, ETA_E, INV_SQ, SQ_G0,
)


def build_h_pair():
    """Return (DI, DIQ) horizontal integrators."""

    class _DI(integrator):
        @staticmethod
        def f(z, s):
            x, a, dK = z[0], z[1], DA(3)
            g = GAMMA0 + (GAMMA0 - 1.0) * dK
            pp = DA.sqrt(g * g - 1.0) * INV_SQ
            ps = DA.sqrt(pp * pp - a * a)
            ohx = 1.0 + H_CURV * x
            return array([ohx * a / ps, H_CURV * ps - H_CURV * ohx])

    class _DIQ(integrator):
        @staticmethod
        def f(z, s):
            x, a, dK = z[0], z[1], DA(3)
            g = GAMMA0 + (GAMMA0 - 1.0) * dK + ETA_E * x * x
            sqgx = DA.sqrt(g * g - 1.0)
            pp = sqgx * INV_SQ
            dpp = g * 2.0 * ETA_E * x / (sqgx * SQ_G0)
            ps = DA.sqrt(pp * pp - a * a)
            ohx = 1.0 + H_CURV * x
            return array([ohx * a / ps, H_CURV * ps + ohx * pp * dpp / ps - H_CURV * ohx])

    return _DI(RKcoeff=RK78(), stateType=array), _DIQ(RKcoeff=RK78(), stateType=array)


def build_v_pair(D_x, D_a):
    """Return (DI, DIQ) vertical integrators evaluated along the linear horizontal
    closed orbit x_h = D_x * dK, a_h = D_a * dK.

    The DIQ vertical Hamiltonian uses the off-midplane Laplace extension of the
    electrostatic potential, Phi(x, y) = -E_0 (x^2 - y^2)/2, derived from
    Laplace's equation given the midplane form Phi(x, 0) = -E_0 x^2/2.
    """

    class _DI_y(integrator):
        @staticmethod
        def f(z, s):
            y, b, dK = z[0], z[1], DA(3)
            x_h = D_x * dK
            a_h = D_a * dK
            g = GAMMA0 + (GAMMA0 - 1.0) * dK
            pp = DA.sqrt(g * g - 1.0) * INV_SQ
            ps = DA.sqrt(pp * pp - a_h * a_h - b * b)
            ohx = 1.0 + H_CURV * x_h
            return array([ohx * b / ps, DA(0.0)])

    class _DIQ_y(integrator):
        @staticmethod
        def f(z, s):
            y, b, dK = z[0], z[1], DA(3)
            x_h = D_x * dK
            a_h = D_a * dK
            g = GAMMA0 + (GAMMA0 - 1.0) * dK + ETA_E * (x_h * x_h - y * y)
            sqgx = DA.sqrt(g * g - 1.0)
            pp = sqgx * INV_SQ
            dpp_y = g * (-2.0 * ETA_E * y) / (sqgx * SQ_G0)
            ps = DA.sqrt(pp * pp - a_h * a_h - b * b)
            ohx = 1.0 + H_CURV * x_h
            return array([ohx * b / ps, ohx * pp * dpp_y / ps])

    return _DI_y(RKcoeff=RK78(), stateType=array), _DIQ_y(RKcoeff=RK78(), stateType=array)
