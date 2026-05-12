"""Scalar extractors that read off invariants from a propagated DA state."""
import numpy as np
from daceypy import DA

from ringdyn._const_a import GAMMA0


def tune_from_trace(trace_half_DA, M01_sign):
    """Convert the on-momentum half-trace to a betatron tune.

    Floquet branch disambiguation: M[0,1] > 0 picks the natural arccos branch
    (nu in [0, 0.5]); M[0,1] < 0 picks the complementary branch
    (nu = 1 - arccos(.)/(2*pi)).
    """
    tr0 = trace_half_DA.getCoefficient([0, 0, 0])
    if abs(tr0) > 1.0:
        raise ValueError(f"Off-energy band: |Tr/2| = {abs(tr0):.4f} > 1, no stable tune.")
    if M01_sign > 0:
        return DA.acos(trace_half_DA) / (2.0 * np.pi)
    return DA(1.0) - DA.acos(trace_half_DA) / (2.0 * np.pi)


def linear_chromaticity_from_tune(nu_DA, delta_var=3):
    """Linear chromaticity in kinetic-energy coordinates: ksi^(K) = dnu/d(dK)."""
    return nu_DA.deriv(delta_var).getCoefficient([0, 0, 0])


def to_momentum_chromaticity(ksi_K):
    """Convert kinetic-energy chromaticity to momentum-based chromaticity.

    The relativistic kinematic relation gives delta_K = (1+gamma_0)/gamma_0 * delta_p
    to first order, so xi^(p) = xi^(K) * (1+gamma_0)/gamma_0.
    """
    return ksi_K * (1.0 + GAMMA0) / GAMMA0
