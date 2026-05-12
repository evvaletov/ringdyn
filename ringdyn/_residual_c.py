"""Multi-pass DA reduction: ring sweep + linear closed-orbit + Floquet trace."""
import numpy as np
from daceypy import DA, array

from ringdyn._const_a import ARCS, ELEM_IS_DIQ, NORD_A


def _sweep_ring(z, di_prop, diq_prop):
    for _ in range(4):
        for arc, is_diq in zip(ARCS, ELEM_IS_DIQ):
            p = diq_prop if is_diq else di_prop
            p.loadTime(0.0, arc)
            p.loadTol(1e-14, 1e-14)
            p.loadStepSize()
            z = p.propagate(z, 0.0, arc)
    return z


def horizontal_sub_block(build_h_pair, build_v_pair):
    """Horizontal + vertical reduction.

    Returns:
        (Tr_half_h_DA, Dx, Da, M01_h, Tr_half_v_DA, M01_v)

    where M01_h and M01_v are the off-diagonal entries of the on-momentum
    horizontal and vertical sub-blocks; they are used downstream to
    disambiguate the Floquet branch of the tune.
    """
    DA.init(NORD_A, 3)
    pdi_h, pdiq_h = build_h_pair()
    z = _sweep_ring(array([DA(1), DA(2)]), pdi_h, pdiq_h)
    M0 = np.array([
        [z[0].getCoefficient([1, 0, 0]), z[0].getCoefficient([0, 1, 0])],
        [z[1].getCoefficient([1, 0, 0]), z[1].getCoefficient([0, 1, 0])],
    ])
    disp = np.array([z[0].getCoefficient([0, 0, 1]), z[1].getCoefficient([0, 0, 1])])
    Dx, Da = np.linalg.solve(np.eye(2) - M0, disp)

    DA.init(NORD_A, 3)
    pdi_h, pdiq_h = build_h_pair()
    dK = DA(3)
    z_h = _sweep_ring(array([Dx * dK + DA(1), Da * dK + DA(2)]), pdi_h, pdiq_h)
    J11 = z_h[0].deriv(1).plug(1, 0.0).plug(2, 0.0)
    J12 = z_h[0].deriv(2).plug(1, 0.0).plug(2, 0.0)
    J22 = z_h[1].deriv(2).plug(1, 0.0).plug(2, 0.0)
    Tr_half_h = (J11 + J22) / 2.0
    M01_h = J12.getCoefficient([0, 0, 0])

    DA.init(NORD_A, 3)
    pdi_v, pdiq_v = build_v_pair(Dx, Da)
    z_v = _sweep_ring(array([DA(1), DA(2)]), pdi_v, pdiq_v)
    K11 = z_v[0].deriv(1).plug(1, 0.0).plug(2, 0.0)
    K12 = z_v[0].deriv(2).plug(1, 0.0).plug(2, 0.0)
    K22 = z_v[1].deriv(2).plug(1, 0.0).plug(2, 0.0)
    Tr_half_v = (K11 + K22) / 2.0
    M01_v = K12.getCoefficient([0, 0, 0])

    return Tr_half_h, Dx, Da, M01_h, Tr_half_v, M01_v
