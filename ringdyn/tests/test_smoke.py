"""Smoke tests for the ringdyn one-turn map analyser."""
import math

import pytest

from ringdyn import compute_chromaticities


# Published horizontal linear momentum-based chromaticity for this ring
# (Valetov, Makino, Berz, CPO-11 Proceedings 2026); validated against
# COSY INFINITY at the 1e-10 level.
REFERENCE_XI_X_P = -0.12339042997957946


def test_horizontal_chromaticity_matches_reference():
    out = compute_chromaticities()
    diff = abs(out["xi_x_p"] - REFERENCE_XI_X_P)
    assert diff < 1e-3, (
        f"xi_x_p disagrees with the published reference: "
        f"got {out['xi_x_p']!r}, expected {REFERENCE_XI_X_P!r}, |diff|={diff:.4e}"
    )


def test_tunes_in_unit_interval():
    out = compute_chromaticities()
    assert math.isfinite(out["nu_x_0"]), "nu_x_0 not finite"
    assert math.isfinite(out["nu_y_0"]), "nu_y_0 not finite"
    assert 0.0 <= out["nu_x_0"] < 1.0, f"nu_x_0 out of band: {out['nu_x_0']!r}"
    assert 0.0 <= out["nu_y_0"] < 1.0, f"nu_y_0 out of band: {out['nu_y_0']!r}"


def test_vertical_chromaticity_finite_and_positive():
    """For n ~ 0.238 the vertical chromaticity has positive sign (ICNFP 2025)."""
    out = compute_chromaticities()
    assert math.isfinite(out["xi_y_p"]), "xi_y_p not finite"
    assert out["xi_y_p"] > 0.0, f"xi_y_p should be positive, got {out['xi_y_p']!r}"


def test_jacobian_kinetic_to_momentum_ratio():
    """xi^(p) = xi^(K) * (1 + gamma_0)/gamma_0, with gamma_0 = 29.300124824596928."""
    out = compute_chromaticities()
    jac = (1.0 + 29.300124824596928) / 29.300124824596928
    ratio = out["xi_x_p"] / out["xi_x_K"]
    assert abs(ratio - jac) < 1e-9, (
        f"Jacobian K->p mismatch: ratio = {ratio!r}, expected {jac!r}"
    )
