"""Lattice dynamics of the Rosensweig spike crystal.

Units: rho = g = sigma = 1, so k_c = 1 and the capillary length l_c = 1.
The reduced field eps is defined by A_m = 2*sqrt(rho*g*sigma)*(1 + eps).
"""

from .model import L, A_m, beta, S_vertex
from .bloch_or import (
    bloch_matrix_1d,
    bloch_matrix_hex,
    gap_1d_prediction,
    t_K_prediction,
    dirac_levels_prediction,
)
from .transmission import traction_collocation, traction_second_order
from .lattice import HexCell
from .toy import ToyModel
from .static import HexSolver, StaticState, stress_free_kp, refine_fold
from .bloch import bloch_eigs, gamma_pattern_modes, acoustic_speeds, phonon_prediction

__all__ = [
    "L",
    "A_m",
    "beta",
    "S_vertex",
    "bloch_matrix_1d",
    "bloch_matrix_hex",
    "gap_1d_prediction",
    "t_K_prediction",
    "dirac_levels_prediction",
    "traction_collocation",
    "traction_second_order",
    "HexCell",
    "ToyModel",
    "HexSolver",
    "StaticState",
    "stress_free_kp",
    "refine_fold",
    "bloch_eigs",
    "gamma_pattern_modes",
    "acoustic_speeds",
    "phonon_prediction",
]
