"""RLHABC demonstration package (educational, not production crypto)."""

from .cipher import RLHABC
from .dk import RoundParams, generate_round_params
from .mathmod import modinv, inv_3x3_mod
from .primitives import add_round_key, inv_add_round_key, diffuse, inv_diffuse, permute, inv_permute

__all__ = [
    "RLHABC",
    "RoundParams",
    "generate_round_params",
    "modinv",
    "inv_3x3_mod",
    "add_round_key",
    "inv_add_round_key",
    "diffuse",
    "inv_diffuse",
    "permute",
    "inv_permute",
]
