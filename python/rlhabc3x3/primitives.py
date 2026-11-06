"""RLHABC primitives: AddRoundKey, Permutation, Diffusion."""

from __future__ import annotations

import numpy as np

from .mathmod import matmul_mod, modinv


def _require_3x3(M: np.ndarray, name: str) -> None:
    if M.shape != (3, 3):
        raise ValueError(f"{name} must be 3x3 matrix")


def _elemwise_mul_add(A: np.ndarray, B: np.ndarray, C: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=np.int64)
    for i in range(3):
        for j in range(3):
            out[i, j] = (int(A[i, j]) * int(B[i, j]) + int(C[i, j])) % n
    return out


def _elemwise_sub_mul(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=np.int64)
    for i in range(3):
        for j in range(3):
            out[i, j] = (int(A[i, j]) * int(B[i, j])) % n
    return out


def _elemwise_inv(RK: np.ndarray, n: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=np.int64)
    for i in range(3):
        for j in range(3):
            out[i, j] = modinv(int(RK[i, j]), n)
    return out


def _cross(u: np.ndarray, v: np.ndarray, n: int) -> np.ndarray:
    u1, u2, u3 = (int(u[0]), int(u[1]), int(u[2]))
    v1, v2, v3 = (int(v[0]), int(v[1]), int(v[2]))
    c1 = u2 * v3 - u3 * v2
    c2 = v1 * u3 - u1 * v3
    c3 = u1 * v2 - u2 * v1
    return np.array([c1 % n, c2 % n, c3 % n], dtype=np.int64)


def add_round_key(M: np.ndarray, RK: np.ndarray, IV: np.ndarray, n: int, variant: int) -> np.ndarray:
    """AddRoundKey variants (v1/v2/v3)."""
    _require_3x3(M, "M")
    _require_3x3(RK, "RK")
    _require_3x3(IV, "IV")
    if variant == 1:
        return _elemwise_mul_add(M, RK, IV, n)
    if variant == 2:
        tmp = _elemwise_mul_add(RK, IV, M, n)
        return tmp
    if variant == 3:
        out = np.zeros((3, 3), dtype=np.int64)
        for j in range(3):
            cross_val = _cross(RK[:, j], IV[:, j], n)
            for i in range(3):
                out[i, j] = (int(cross_val[i]) + int(M[i, j])) % n
        return out
    raise ValueError("AddRoundKey variant must be 1, 2, or 3")


def inv_add_round_key(C: np.ndarray, RK: np.ndarray, IV: np.ndarray, n: int, variant: int) -> np.ndarray:
    """Inverse AddRoundKey variants (v1/v2/v3)."""
    _require_3x3(C, "C")
    _require_3x3(RK, "RK")
    _require_3x3(IV, "IV")
    if variant == 1:
        rk_inv = _elemwise_inv(RK, n)
        out = np.zeros((3, 3), dtype=np.int64)
        for i in range(3):
            for j in range(3):
                out[i, j] = (int(C[i, j]) - int(IV[i, j])) % n
        return _elemwise_sub_mul(out, rk_inv, n)
    if variant == 2:
        out = np.zeros((3, 3), dtype=np.int64)
        for i in range(3):
            for j in range(3):
                out[i, j] = (int(C[i, j]) - int(RK[i, j]) * int(IV[i, j])) % n
        return out
    if variant == 3:
        out = np.zeros((3, 3), dtype=np.int64)
        for j in range(3):
            cross_val = _cross(RK[:, j], IV[:, j], n)
            for i in range(3):
                out[i, j] = (int(C[i, j]) - int(cross_val[i])) % n
        return out
    raise ValueError("AddRoundKey variant must be 1, 2, or 3")


def permute(M: np.ndarray, pi: np.ndarray) -> np.ndarray:
    """Permutation of 3x3 matrix using row-major indexing."""
    _require_3x3(M, "M")
    if pi.shape != (9,):
        raise ValueError("pi must have shape (9,)")
    v = M.reshape(9)
    out = v[pi]
    return out.reshape((3, 3)).astype(np.int64)


def inv_permute(C: np.ndarray, pi: np.ndarray) -> np.ndarray:
    """Inverse permutation using pi."""
    _require_3x3(C, "C")
    if pi.shape != (9,):
        raise ValueError("pi must have shape (9,)")
    pi_inv = np.empty_like(pi)
    pi_inv[pi] = np.arange(9, dtype=np.int64)
    v = C.reshape(9)
    out = v[pi_inv]
    return out.reshape((3, 3)).astype(np.int64)


def _psumk_passes(M: np.ndarray, alpha: np.ndarray, beta: np.ndarray, n: int, inverse: bool) -> np.ndarray:
    """Apply or undo the two 9-element unitriangular PSumK passes."""
    if alpha.shape != (8,) or beta.shape != (8,):
        raise ValueError("PSumK alpha and beta must contain eight coefficients")
    values = [int(value) for value in M.reshape(9)]
    if inverse:
        for k in range(8):
            values[k] = (values[k] - int(beta[k]) * values[k + 1]) % n
        for k in range(8, 0, -1):
            values[k] = (values[k] - int(alpha[k - 1]) * values[k - 1]) % n
    else:
        for k in range(1, 9):
            values[k] = (values[k] + int(alpha[k - 1]) * values[k - 1]) % n
        for k in range(7, -1, -1):
            values[k] = (values[k] + int(beta[k]) * values[k + 1]) % n
    return np.array(values, dtype=np.int64).reshape((3, 3))


def diffuse(M: np.ndarray, DM_pack: tuple[np.ndarray, ...], n: int, variant: int) -> np.ndarray:
    """Diffusion variants: classic v1, Lite v3, and PSumK v4."""
    _require_3x3(M, "M")
    if variant == 1:
        DM, DM_inv = DM_pack
        _require_3x3(DM, "DM")
        _require_3x3(DM_inv, "DM_inv")
        tmp = matmul_mod(DM_inv, M, n)
        return matmul_mod(tmp, DM, n)
    if variant == 3:
        DM, _DM_inv = DM_pack
        _require_3x3(DM, "DM")
        return matmul_mod(M, DM, n)
    if variant == 4:
        alpha, beta = DM_pack
        return _psumk_passes(M, alpha, beta, n, inverse=False)
    raise ValueError("Diffusion variant must be 1, 3, or 4")


def inv_diffuse(C: np.ndarray, DM_pack: tuple[np.ndarray, ...], n: int, variant: int) -> np.ndarray:
    """Inverse diffusion variants: classic v1, Lite v3, and PSumK v4."""
    _require_3x3(C, "C")
    if variant == 1:
        DM, DM_inv = DM_pack
        _require_3x3(DM, "DM")
        _require_3x3(DM_inv, "DM_inv")
        tmp = matmul_mod(DM, C, n)
        return matmul_mod(tmp, DM_inv, n)
    if variant == 3:
        _DM, DM_inv = DM_pack
        _require_3x3(DM_inv, "DM_inv")
        return matmul_mod(C, DM_inv, n)
    if variant == 4:
        alpha, beta = DM_pack
        return _psumk_passes(C, alpha, beta, n, inverse=True)
    raise ValueError("Diffusion variant must be 1, 3, or 4")

