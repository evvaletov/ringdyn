"""Ring constants. Do not edit; calibrated against the device reference."""
import numpy as np

R0 = 7.112
H_CURV = 1.0 / R0
GAMMA0 = 29.300124824596928
N_IDX = 0.23816484010681533

BETA0_SQ = 1.0 - 1.0 / GAMMA0**2
ETA_E = N_IDX * H_CURV**2 * GAMMA0 * BETA0_SQ / 2.0

_G0_SQ_M1 = GAMMA0**2 - 1.0
INV_SQ = 1.0 / np.sqrt(_G0_SQ_M1)
SQ_G0 = np.sqrt(_G0_SQ_M1)

ANGLES_DEG = [47.0, 13.0, 4.0, 26.0]
ELEM_IS_DIQ = [False, True, False, True]
ARCS = [a * np.pi / 180.0 * R0 for a in ANGLES_DEG]

NORD_A = 2
