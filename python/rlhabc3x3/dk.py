"""Dynamic key generation and construction of RLHABC round parameters."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from typing import List, Tuple

import numpy as np

from .mathmod import inv_3x3_mod, is_elemwise_invertible, is_invertible_mod


def _sha256(data: bytes) -> bytes:
    return hashlib.sha256(data).digest()


class BytePRG:
    """Deterministic byte generator: HKDF-like SHA-256 expansion."""

    def __init__(self, seed: bytes) -> None:
        self._seed = seed
        self._t = b""
        self._counter = 1
        self._buffer = b""

    def _next_block(self) -> None:
        counter_bytes = self._counter.to_bytes(4, "big")
        self._t = _sha256(self._t + self._seed + counter_bytes)
        self._counter += 1
        self._buffer += self._t

    def get_bytes(self, length: int) -> bytes:
        if length < 0:
            raise ValueError("length must be non-negative")
        while len(self._buffer) < length:
            self._next_block()
        out = self._buffer[:length]
        self._buffer = self._buffer[length:]
        return out


def expand(seed: bytes, length: int) -> bytes:
    """Expand seed into deterministic bytes using BytePRG."""
    prg = BytePRG(seed)
    return prg.get_bytes(length)


def _derive_dk_parts(seed: bytes) -> tuple[bytes, bytes, bytes, bytes]:
    """
    Split DK into k_pi/k_dm/k_rk/k_iv with bit-length adaptation.

    The paper uses 24/52/52/64 bits. We map to bytes:
    - k_pi: 3 bytes (24 bits) from DK
    - k_dm: 7 bytes (56 bits, use 52 LSBs)
    - k_rk: 7 bytes (56 bits, use 52 LSBs)
    - k_iv: 8 bytes (64 bits) derived from an extra expansion domain
    """
    dk_bytes = expand(seed, 24)
    k_pi = dk_bytes[0:3]
    k_dm = dk_bytes[3:10]
    k_rk = dk_bytes[10:17]
    seed_iv = _sha256(seed + b"IV")
    k_iv = expand(seed_iv, 8)
    return k_pi, k_dm, k_rk, k_iv


def _matrix_from_prg(prg: BytePRG, n: int, word_bytes: int) -> np.ndarray:
    raw = prg.get_bytes(9 * word_bytes)
    vals = []
    for i in range(0, len(raw), word_bytes):
        val = int.from_bytes(raw[i : i + word_bytes], "big") % n
        vals.append(val)
    return np.array(vals, dtype=np.int64).reshape((3, 3))


def _psumk_coefficients_from_prg(prg: BytePRG) -> tuple[np.ndarray, np.ndarray]:
    """Build the eight forward and eight backward 16-bit PSumK coefficients."""
    raw = prg.get_bytes(32)
    values = [int.from_bytes(raw[offset : offset + 2], "big") | 1 for offset in range(0, 32, 2)]
    return (
        np.array(values[:8], dtype=np.int64),
        np.array(values[8:], dtype=np.int64),
    )


def _make_permutation(prg: BytePRG) -> np.ndarray:
    # Fisher-Yates using 9 bytes as deterministic entropy.
    ks = prg.get_bytes(9)
    idx = list(range(9))
    pos = 0
    for i in range(8, 0, -1):
        j = ks[pos % len(ks)] % (i + 1)
        idx[i], idx[j] = idx[j], idx[i]
        pos += 1
    return np.array(idx, dtype=np.int64)


def _prg_for_label(seed: bytes, key_part: bytes, label: bytes) -> BytePRG:
    return BytePRG(_sha256(key_part + seed + label))


@dataclass
class RoundParams:
    RK: List[np.ndarray]  # len nr+1
    IV: List[np.ndarray]  # len nr+1
    PI: List[np.ndarray]  # len nr
    DM: List[tuple[np.ndarray, ...]]  # len nr


def generate_round_params(
    SK: bytes,
    nonce: bytes,
    nr: int,
    N: int,
    add_variant: int,
    diff_variant: int,
) -> RoundParams:
    """Generate RLHABC round parameters deterministically from (SK, nonce, nr)."""
    if nr <= 0:
        raise ValueError("nr must be positive")
    if N <= 1:
        raise ValueError("N must be > 1")
    seed = _sha256(SK + nonce)
    k_pi, k_dm, k_rk, k_iv = _derive_dk_parts(seed)

    prg_pi = _prg_for_label(seed, k_pi, b"PI")
    prg_dm = _prg_for_label(seed, k_dm, b"DM")
    prg_rk = _prg_for_label(seed, k_rk, b"RK")
    prg_iv = _prg_for_label(seed, k_iv, b"IV")
    word_bytes = max(1, (int(N).bit_length() + 7) // 8)

    PI = [_make_permutation(prg_pi) for _ in range(nr)]

    DM: List[tuple[np.ndarray, ...]] = []
    for _ in range(nr):
        if diff_variant == 1:
            for _tries in range(10_000):
                DM_mat = _matrix_from_prg(prg_dm, N, word_bytes)
                if is_invertible_mod(DM_mat, N):
                    DM_inv = inv_3x3_mod(DM_mat, N)
                    DM.append((DM_mat, DM_inv))
                    break
            else:
                raise ValueError("failed to generate invertible DM matrix")
        elif diff_variant == 3:
            # RLHABC-Lite: one-sided diffusion M * DM.
            for _tries in range(10_000):
                DM_mat = _matrix_from_prg(prg_dm, N, word_bytes)
                if is_invertible_mod(DM_mat, N):
                    DM.append((DM_mat, inv_3x3_mod(DM_mat, N)))
                    break
            else:
                raise ValueError("failed to generate invertible Lite DM matrix")
        elif diff_variant == 4:
            # RLHABC-PSumK: two unitriangular passes need no matrix inverse.
            alpha, beta = _psumk_coefficients_from_prg(prg_dm)
            DM.append((alpha, beta))
        else:
            raise ValueError("diff_variant must be 1, 3, or 4")

    RK: List[np.ndarray] = []
    for _ in range(nr + 1):
        for _tries in range(10_000):
            rk = _matrix_from_prg(prg_rk, N, word_bytes)
            if add_variant == 1 and not is_elemwise_invertible(rk, N):
                continue
            RK.append(rk)
            break
        else:
            raise ValueError("failed to generate element-wise invertible RK matrix")

    IV: List[np.ndarray] = []
    for _ in range(nr + 1):
        IV.append(_matrix_from_prg(prg_iv, N, word_bytes))

    return RoundParams(RK=RK, IV=IV, PI=PI, DM=DM)

