"""Top-level entry point: compute_chromaticities() runs the full reduction
and returns a dict of scalar invariants."""
from ringdyn._step_b import build_h_pair, build_v_pair
from ringdyn._residual_c import horizontal_sub_block
from ringdyn._pick_d import (
    tune_from_trace,
    linear_chromaticity_from_tune,
    to_momentum_chromaticity,
)


def compute_chromaticities():
    """Return scalar ring invariants in a dict.

    Keys: nu_x_0, nu_y_0, xi_x_K, xi_y_K, xi_x_p, xi_y_p, Dx_linear, Da_linear.
    """
    Tr_h, Dx, Da, M01_h, Tr_v, M01_v = horizontal_sub_block(build_h_pair, build_v_pair)

    nu_x_DA = tune_from_trace(Tr_h, M01_h)
    nu_y_DA = tune_from_trace(Tr_v, M01_v)

    nu_x_0 = nu_x_DA.getCoefficient([0, 0, 0])
    nu_y_0 = nu_y_DA.getCoefficient([0, 0, 0])

    xi_x_K = linear_chromaticity_from_tune(nu_x_DA)
    xi_y_K = linear_chromaticity_from_tune(nu_y_DA)

    xi_x_p = to_momentum_chromaticity(xi_x_K)
    xi_y_p = to_momentum_chromaticity(xi_y_K)

    return {
        "nu_x_0": nu_x_0,
        "nu_y_0": nu_y_0,
        "xi_x_K": xi_x_K,
        "xi_y_K": xi_y_K,
        "xi_x_p": xi_x_p,
        "xi_y_p": xi_y_p,
        "Dx_linear": Dx,
        "Da_linear": Da,
    }
