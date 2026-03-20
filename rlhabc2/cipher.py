"""RLHABC encryption/decryption for bytes with 3x3 block matrices."""

from __future__ import annotations

import os
from typing import Iterable, List

import numpy as np

from .dk import RoundParams, generate_round_params
from .primitives import (
    add_round_key,
    diffuse,
    inv_add_round_key,
    inv_diffuse,
    inv_permute,
    permute,
)


def word_bytes_from_n(n: int) -> int:
    return max(1, (int(n).bit_length() + 7) // 8)


def bytes_to_blocks(plaintext: bytes) -> List[np.ndarray]:
    """Split bytes into 3x3 blocks (row-major), padding final block with zeros."""
    blocks: List[np.ndarray] = []
    if not plaintext:
        return blocks
    for i in range(0, len(plaintext), 9):
        chunk = plaintext[i : i + 9]
        if len(chunk) < 9:
            chunk = chunk + b"\x00" * (9 - len(chunk))
        vals = np.frombuffer(chunk, dtype=np.uint8).astype(np.int64)
        blocks.append(vals.reshape((3, 3)))
    return blocks


def blocks_to_bytes(blocks: Iterable[np.ndarray], original_length: int) -> bytes:
    """Reassemble blocks into bytes, trimming to original length."""
    out = bytearray()
    for block in blocks:
        for val in block.reshape(9):
            out.append(int(val) & 0xFF)
    return bytes(out[:original_length])


def blocks_to_ciphertext(blocks: Iterable[np.ndarray], n: int) -> tuple[bytes, int]:
    """Serialize blocks into ciphertext bytes (fixed-width words)."""
    word_bytes = word_bytes_from_n(n)
    out = bytearray()
    for block in blocks:
        for val in block.reshape(9):
            out.extend(int(val).to_bytes(word_bytes, "big", signed=False))
    return bytes(out), word_bytes


def ciphertext_to_blocks(ciphertext: bytes, word_bytes: int) -> List[np.ndarray]:
    """Deserialize ciphertext bytes into blocks."""
    if word_bytes <= 0:
        raise ValueError("word_bytes must be positive")
    block_size = 9 * word_bytes
    if len(ciphertext) % block_size != 0:
        raise ValueError("ciphertext length is not a multiple of block size")
    blocks: List[np.ndarray] = []
    for i in range(0, len(ciphertext), block_size):
        chunk = ciphertext[i : i + block_size]
        vals = []
        for j in range(0, block_size, word_bytes):
            vals.append(int.from_bytes(chunk[j : j + word_bytes], "big", signed=False))
        blocks.append(np.array(vals, dtype=np.int64).reshape((3, 3)))
    return blocks


_FORMAT_BASE = "dec"


def set_format_base(base: str) -> None:
    """Set global number formatting base: bin, oct, dec, hex."""
    base = base.lower()
    if base not in {"bin", "oct", "dec", "hex"}:
        raise ValueError("base must be one of: bin, oct, dec, hex")
    global _FORMAT_BASE
    _FORMAT_BASE = base


def _format_int(value: int) -> str:
    if _FORMAT_BASE == "dec":
        return str(value)
    if _FORMAT_BASE == "bin":
        return format(value, "#b")
    if _FORMAT_BASE == "oct":
        return format(value, "#o")
    if _FORMAT_BASE == "hex":
        return format(value, "#x")
    return str(value)


def format_mat(M: np.ndarray) -> str:
    """Pretty-print a 3x3 matrix with integer values."""
    arr = np.array(M, dtype=np.int64)
    rows = ["[" + " ".join(_format_int(int(v)) for v in row) + "]" for row in arr.tolist()]
    return "[\n " + "\n ".join(rows) + "\n]"

def format_pi(pi: np.ndarray) -> str:
    """Pretty-print a permutation vector (length 9) as 3x3 layout."""
    if pi.shape != (9,):
        raise ValueError("pi must have shape (9,)")
    arr = np.array(pi, dtype=np.int64).reshape((3, 3))
    rows = ["[" + " ".join(_format_int(int(v)) for v in row) + "]" for row in arr.tolist()]
    return "[\n " + "\n ".join(rows) + "\n]"


def mat_stats(M: np.ndarray) -> tuple[int, int, float]:
    """Return min, max, mean for matrix values."""
    arr = np.array(M, dtype=np.int64)
    return int(arr.min()), int(arr.max()), float(arr.mean())


def trace(
    prefix: str,
    title: str,
    M: np.ndarray,
    n: int,
    extra: str | None = None,
    show_stats: bool = True,
) -> None:
    """Emit a stable, readable trace entry for a matrix."""
    header = f"{prefix} {title}"
    if extra:
        header = f"{header} {extra}"
    header = f"{header} (mod N):"
    print(header)
    print(format_mat(M))
    if show_stats:
        mn, mx, mean_v = mat_stats(M)
        print(f"stats min={mn} max={mx} mean={mean_v:.2f}")

def trace_pi(prefix: str, title: str, pi: np.ndarray) -> None:
    """Emit a readable trace entry for a permutation vector."""
    print(f"{prefix} {title}:")
    print(format_pi(pi))
    print(f"vector {pi.tolist()}")


def _encrypt_block(
    M: np.ndarray,
    params: RoundParams,
    n: int,
    block_index: int,
    add_variant: int,
    diff_variant: int,
    verbose: bool = False,
    show_keys: bool = False,
    show_stats: bool = True,
    max_blocks_to_trace: int = 1,
) -> np.ndarray:
    nr = len(params.PI)
    do_trace = verbose and block_index < max_blocks_to_trace
    prefix = f"[ENC][block {block_index}]"
    if do_trace:
        trace(prefix, "M", M, n, show_stats=show_stats)
    temp = add_round_key(M, params.RK[0], params.IV[0], n, add_variant)
    if do_trace:
        trace(
            prefix,
            f"after AddRoundKey r=0 (variant={add_variant})",
            temp,
            n,
            show_stats=show_stats,
        )
        if show_keys:
            trace(prefix, "RK[0]", params.RK[0], n, show_stats=show_stats)
            trace(prefix, "IV[0]", params.IV[0], n, show_stats=show_stats)
    for r in range(1, nr + 1):
        idx = (block_index + r) % nr
        temp = permute(temp, params.PI[idx])
        if do_trace:
            trace(
                prefix,
                f"after Permutation r={r} (pi_index={idx})",
                temp,
                n,
                show_stats=show_stats,
            )
            if show_keys:
                trace_pi(prefix, f"PI[{idx}]", params.PI[idx])
        temp = diffuse(temp, params.DM[idx], n, diff_variant)
        if do_trace:
            trace(
                prefix,
                f"after Diffusion r={r} (variant={diff_variant})",
                temp,
                n,
                show_stats=show_stats,
            )
            if show_keys:
                if diff_variant == 1:
                    dm, _dm_inv = params.DM[idx]
                    trace(prefix, f"DM[{idx}]", dm, n, show_stats=show_stats)
                else:
                    dm1, _dm1_inv, dm2, _dm2_inv = params.DM[idx]
                    trace(prefix, f"DM1[{idx}]", dm1, n, show_stats=show_stats)
                    trace(prefix, f"DM2[{idx}]", dm2, n, show_stats=show_stats)
        temp = add_round_key(temp, params.RK[idx], params.IV[idx], n, add_variant)
        if do_trace:
            trace(prefix, f"after AddRoundKey r={r}", temp, n, show_stats=show_stats)
            if show_keys:
                trace(prefix, f"RK[{idx}]", params.RK[idx], n, show_stats=show_stats)
                trace(prefix, f"IV[{idx}]", params.IV[idx], n, show_stats=show_stats)
    if do_trace:
        trace(prefix, "C", temp, n, show_stats=show_stats)
    return temp


def _decrypt_block(
    C: np.ndarray,
    params: RoundParams,
    n: int,
    block_index: int,
    add_variant: int,
    diff_variant: int,
    verbose: bool = False,
    show_keys: bool = False,
    show_stats: bool = True,
    max_blocks_to_trace: int = 1,
) -> np.ndarray:
    nr = len(params.PI)
    do_trace = verbose and block_index < max_blocks_to_trace
    prefix = f"[DEC][block {block_index}]"
    temp = C
    if do_trace:
        trace(prefix, "C", temp, n, show_stats=show_stats)
    for r in range(nr, 0, -1):
        idx = (block_index + r) % nr
        temp = inv_add_round_key(temp, params.RK[idx], params.IV[idx], n, add_variant)
        if do_trace:
            trace(prefix, f"after inv_AddRoundKey r={r}", temp, n, show_stats=show_stats)
            if show_keys:
                trace(prefix, f"RK[{idx}]", params.RK[idx], n, show_stats=show_stats)
                trace(prefix, f"IV[{idx}]", params.IV[idx], n, show_stats=show_stats)
        temp = inv_diffuse(temp, params.DM[idx], n, diff_variant)
        if do_trace:
            trace(prefix, f"after inv_Diffusion r={r}", temp, n, show_stats=show_stats)
            if show_keys:
                if diff_variant == 1:
                    dm, _dm_inv = params.DM[idx]
                    trace(prefix, f"DM[{idx}]", dm, n, show_stats=show_stats)
                else:
                    dm1, _dm1_inv, dm2, _dm2_inv = params.DM[idx]
                    trace(prefix, f"DM1[{idx}]", dm1, n, show_stats=show_stats)
                    trace(prefix, f"DM2[{idx}]", dm2, n, show_stats=show_stats)
        temp = inv_permute(temp, params.PI[idx])
        if do_trace:
            trace(prefix, f"after inv_Permutation r={r}", temp, n, show_stats=show_stats)
            if show_keys:
                trace_pi(prefix, f"PI[{idx}]", params.PI[idx])
    temp = inv_add_round_key(temp, params.RK[0], params.IV[0], n, add_variant)
    if do_trace:
        trace(prefix, "after inv_AddRoundKey r=0", temp, n, show_stats=show_stats)
        if show_keys:
            trace(prefix, "RK[0]", params.RK[0], n, show_stats=show_stats)
            trace(prefix, "IV[0]", params.IV[0], n, show_stats=show_stats)
        trace(prefix, "M", temp, n, show_stats=show_stats)
    return temp


class RLHABC:
    """RLHABC cipher for bytes (educational demo)."""

    def __init__(
        self,
        p: int,
        q: int,
        nr: int = 2,
        add_variant: int = 1,
        diff_variant: int = 1,
    ) -> None:
        self.p = int(p)
        self.q = int(q)
        self.N = self.p * self.q
        self.nr = int(nr)
        self.add_variant = int(add_variant)
        self.diff_variant = int(diff_variant)
        if self.N <= 255:
            raise ValueError("N must be > 255 to preserve plaintext bytes")
        if self.N >= 2**63:
            raise ValueError("N too large for int64 matrix storage")
        if self.nr <= 0:
            raise ValueError("nr must be positive")

    def encrypt(
        self,
        plaintext: bytes,
        sk: bytes,
        nonce: bytes | None = None,
        verbose: bool = False,
        show_keys: bool = False,
        show_stats: bool = True,
        max_blocks_to_trace: int = 1,
    ) -> dict:
        """Encrypt bytes, returning a payload dict with ciphertext bytes."""
        if nonce is None:
            nonce = os.urandom(16)
        params = generate_round_params(
            SK=sk,
            nonce=nonce,
            nr=self.nr,
            N=self.N,
            add_variant=self.add_variant,
            diff_variant=self.diff_variant,
        )

        blocks = bytes_to_blocks(plaintext)
        enc_blocks: List[np.ndarray] = []
        for i, block in enumerate(blocks):
            enc_blocks.append(
                _encrypt_block(
                    block,
                    params=params,
                    n=self.N,
                    block_index=i,
                    add_variant=self.add_variant,
                    diff_variant=self.diff_variant,
                    verbose=verbose,
                    show_keys=show_keys,
                    show_stats=show_stats,
                    max_blocks_to_trace=max_blocks_to_trace,
                )
            )

        cipher_bytes, word_bytes = blocks_to_ciphertext(enc_blocks, self.N)
        return {
            "N": self.N,
            "nr": self.nr,
            "cipher": cipher_bytes,
            "length": len(plaintext),
            "params_meta": {
                "add_variant": self.add_variant,
                "diff_variant": self.diff_variant,
                "word_bytes": word_bytes,
            },
            "nonce": nonce,
        }

    def decrypt(
        self,
        payload: dict,
        sk: bytes,
        nonce: bytes | None = None,
        verbose: bool = False,
        show_keys: bool = False,
        show_stats: bool = True,
        max_blocks_to_trace: int = 1,
    ) -> bytes:
        """Decrypt payload dict produced by encrypt."""
        if payload.get("N") != self.N:
            raise ValueError("payload N does not match cipher N")
        if payload.get("nr") != self.nr:
            raise ValueError("payload nr does not match cipher nr")
        if nonce is None:
            nonce = payload.get("nonce")
        if nonce is None:
            raise ValueError("nonce must be provided for decryption")

        params = generate_round_params(
            SK=sk,
            nonce=nonce,
            nr=self.nr,
            N=self.N,
            add_variant=self.add_variant,
            diff_variant=self.diff_variant,
        )

        meta = payload.get("params_meta", {})
        if int(meta.get("add_variant", self.add_variant)) != self.add_variant:
            raise ValueError("payload add_variant does not match cipher settings")
        if int(meta.get("diff_variant", self.diff_variant)) != self.diff_variant:
            raise ValueError("payload diff_variant does not match cipher settings")
        word_bytes = int(meta.get("word_bytes", word_bytes_from_n(self.N)))
        ciphertext = payload.get("cipher", b"")
        blocks = ciphertext_to_blocks(ciphertext, word_bytes)

        dec_blocks: List[np.ndarray] = []
        for i, block in enumerate(blocks):
            dec_blocks.append(
                _decrypt_block(
                    block,
                    params=params,
                    n=self.N,
                    block_index=i,
                    add_variant=self.add_variant,
                    diff_variant=self.diff_variant,
                    verbose=verbose,
                    show_keys=show_keys,
                    show_stats=show_stats,
                    max_blocks_to_trace=max_blocks_to_trace,
                )
            )

        return blocks_to_bytes(dec_blocks, int(payload.get("length", 0)))
