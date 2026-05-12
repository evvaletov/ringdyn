# ringdyn

Differential-algebra one-turn map analyser for a four-cell combined-function
ring. Built on top of [daceypy](https://github.com/giovannipurpura/daceypy)
v1.3.0 (a Python wrapper for the DACE differential-algebra C++ backend).

## Lattice

Each of the four identical 90 deg cells contains four hard-edge sector
elements:

| index | type | bending angle |
|-------|------|---------------|
| 1     | DI   | 47 deg        |
| 2     | DIQ  | 13 deg        |
| 3     | DI   | 4 deg         |
| 4     | DIQ  | 26 deg        |

Ring constants:

- `R_0 = 7.112` m (curvature `h = 1/R_0`)
- `gamma_0 = 29.300124824596928`
- field index `n = 0.23816484010681533`
- DIQ midplane potential `Phi(x, 0) = -E_0 x^2 / 2` with `n h^2 = q E_0 / (p_0 v_0)`
- DIQ off-midplane potential (Laplace extension): `Phi(x, y) = -E_0 (x^2 - y^2) / 2`

The Hamiltonian along the arc length `s` is

```
K(x, a, y, b; s) = -(1 + h x) sqrt(p_tilde^2 - a^2 - b^2) + h (x + h x^2 / 2)
```

with the local momentum `p_tilde = p/p_0` set by total-energy conservation in
DIQ. Phase-space variables are `(x, a, y, b, delta_K)` where `x`, `y` are
displacements, `a = p_x/p_0`, `b = p_y/p_0`, and `delta_K = (K - K_0)/K_0` is
the kinetic-energy offset. Linear chromaticities are reported in momentum
coordinates: `xi^(p) = xi^(K) * (1 + gamma_0) / gamma_0`.

## Install

```sh
pip install -e .
```

This pulls `numpy` and `daceypy` from PyPI; `daceypy==1.3.0` is a pure-Python
wheel that bundles a pre-built DACE C++ backend, so no compile-time toolchain
is required.

## Public API

```python
from ringdyn import compute_chromaticities

out = compute_chromaticities()
print(out["xi_x_p"])  # horizontal momentum-based chromaticity
print(out["xi_y_p"])  # vertical   momentum-based chromaticity
print(out["nu_x_0"])  # horizontal on-momentum tune
print(out["nu_y_0"])  # vertical   on-momentum tune
```

## Run the smoke tests

```sh
pytest -q ringdyn/tests
```

The tests verify the package against a published reference value for
horizontal linear chromaticity, that both tunes are finite and in `(0, 1)`,
that the vertical chromaticity has the sign predicted by the analytic
formula at this field index, and that the kinetic-to-momentum Jacobian
is applied consistently.

## References

- E. Valetov, K. Makino, M. Berz, "Analytic Chromaticity Formulas for the
  Muon g-2 Experiment at Fermilab", CPO-11 Proceedings, FERMILAB-PUB-25-0718-PPD,
  Feb 2026. Horizontal-plane analytical derivation; cross-checked against
  COSY INFINITY at the `1e-10` level.
- E. Valetov, K. Makino, M. Berz, "Analytic Derivation of Vertical
  Chromaticity in the Fermilab Muon g-2 Storage Ring", ICNFP 2025
  Proceedings, FERMILAB-PUB-26-0333-PPD. Vertical-plane analytical
  derivation; the off-midplane Laplace extension and the resulting
  vertical chromaticity formula are taken from this paper.
- G. Purpura, *daceypy*, PyPI v1.3.0, 2025-12-24,
  <https://github.com/giovannipurpura/daceypy>.

## Versioning

This is a small reference implementation. v0.4.2 is the current release.
The version pinned by downstream callers is the only public release.

## License

MIT. See `LICENSE`.
