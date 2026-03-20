"""Modular arithmetic helpers for RLHABC (3x3 matrices)."""

from __future__ import annotations

import math
from typing import Iterable

import numpy as np


def egcd(a: int, b: int) -> tuple[int, int, int]:
    """Extended GCD: returns (g, x, y) such that a*x + b*y = g."""
    x0, x1 = 1, 0
    y0, y1 = 0, 1
    aa, bb = int(a), int(b)
    while bb != 0:
        q = aa // bb
        aa, bb = bb, aa - q * bb
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    return aa, x0, y0


def modinv(a: int, n: int) -> int:
    """Multiplicative inverse of a mod n, raises ValueError if not invertible."""
    g, x, _y = egcd(a, n)
    if g != 1:
        raise ValueError(f"no modular inverse for a={a} mod n={n}")
    return x % n


def matmul_mod(A: np.ndarray, B: np.ndarray, n: int) -> np.ndarray:
    """3x3 matrix multiplication mod n."""
    if A.shape != (3, 3) or B.shape != (3, 3):
        raise ValueError("matmul_mod expects 3x3 matrices")
    out = np.zeros((3, 3), dtype=np.int64)
    for i in range(3):
        for j in range(3):
            s = 0
            for k in range(3):
                s += int(A[i, k]) * int(B[k, j])
            out[i, j] = s % n
    return out


def det_3x3_mod(A: np.ndarray, n: int) -> int:
    """Determinant of a 3x3 matrix mod n."""
    if A.shape != (3, 3):
        raise ValueError("det_3x3_mod expects 3x3 matrix")
    a, b, c = (int(A[0, 0]), int(A[0, 1]), int(A[0, 2]))
    d, e, f = (int(A[1, 0]), int(A[1, 1]), int(A[1, 2]))
    g, h, i = (int(A[2, 0]), int(A[2, 1]), int(A[2, 2]))
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return det % n


def inv_3x3_mod(A: np.ndarray, n: int) -> np.ndarray:
    """Inverse of a 3x3 matrix mod n using adjugate * det^{-1}."""
    if A.shape != (3, 3):
        raise ValueError("inv_3x3_mod expects 3x3 matrix")
    a, b, c = (int(A[0, 0]), int(A[0, 1]), int(A[0, 2]))
    d, e, f = (int(A[1, 0]), int(A[1, 1]), int(A[1, 2]))
    g, h, i = (int(A[2, 0]), int(A[2, 1]), int(A[2, 2]))

    c00 = (e * i - f * h) % n
    c01 = (-(d * i - f * g)) % n
    c02 = (d * h - e * g) % n
    c10 = (-(b * i - c * h)) % n
    c11 = (a * i - c * g) % n
    c12 = (-(a * h - b * g)) % n
    c20 = (b * f - c * e) % n
    c21 = (-(a * f - c * d)) % n
    c22 = (a * e - b * d) % n

    det = (a * c00 + b * c01 + c * c02) % n
    det_inv = modinv(det, n)

    adj = np.array(
        [
            [c00, c10, c20],
            [c01, c11, c21],
            [c02, c12, c22],
        ],
        dtype=np.int64,
    )

    out = np.zeros((3, 3), dtype=np.int64)
    for i in range(3):
        for j in range(3):
            out[i, j] = (int(adj[i, j]) * det_inv) % n
    return out


def is_invertible_mod(A: np.ndarray, n: int) -> bool:
    """True if det(A) is coprime with n."""
    det = det_3x3_mod(A, n)
    return math.gcd(int(det), int(n)) == 1


def is_elemwise_invertible(RK: np.ndarray, n: int) -> bool:
    """True if each element of RK is coprime with n."""
    if RK.shape != (3, 3):
        raise ValueError("is_elemwise_invertible expects 3x3 matrix")
    for val in RK.reshape(9):
        if math.gcd(int(val), int(n)) != 1:
            return False
    return True
