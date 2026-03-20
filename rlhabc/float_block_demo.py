"""Небольшой пример: сумма двух шифртекстов (1 и 2) в одном блоке."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Iterable, List

import numpy as np


ROOT = Path(__file__).resolve().parent
HOMO_DIR = ROOT / "homocipher"
if str(HOMO_DIR) not in sys.path:
    sys.path.insert(0, str(HOMO_DIR))

from homocipher.rlhabc.cipher import RLHABC, _decrypt_block, _encrypt_block, bytes_to_blocks  # noqa: E402
from homocipher.rlhabc.dk import RoundParams, generate_round_params  # noqa: E402


def _int_to_le_bytes(value: int, *, width: int) -> bytes:
    min_v = -(1 << (width * 8 - 1))
    max_v = (1 << (width * 8 - 1)) - 1
    if value < min_v or value > max_v:
        raise ValueError(f"value {value} does not fit in {width} bytes signed")
    return int(value).to_bytes(width, "little", signed=True)


def pack_floats(values: Iterable[float], *, scale: int, width: int) -> bytes:
    out = bytearray()
    for v in values:
        iv = int(round(v * scale))
        out.extend(_int_to_le_bytes(iv, width=width))
    return bytes(out)


def _apply_carry(digits: List[int], *, width: int) -> bytes:
    """Convert per-byte sums into a signed little-endian integer with carry."""
    out = bytearray(width)
    carry = 0
    for i in range(width):
        total = int(digits[i]) + carry
        out[i] = total & 0xFF
        carry = total >> 8
    # For fixed-width signed integers, discard any final carry (two's complement wrap).
    return bytes(out)


def blocks_to_floats(
    blocks: Iterable[np.ndarray],
    *,
    count: int,
    scale: int,
    width: int,
) -> List[float]:
    """Unpack floats from 3x3 blocks using per-byte carry."""
    digits: List[int] = []
    for block in blocks:
        digits.extend(int(v) for v in block.reshape(9))
    digits = digits[: count * width]

    out: List[float] = []
    for i in range(count):
        chunk = digits[i * width : (i + 1) * width]
        raw = _apply_carry(chunk, width=width)
        iv = int.from_bytes(raw, "little", signed=True)
        out.append(iv / float(scale))
    return out


def _fmt_block(block: np.ndarray) -> str:
    rows = []
    for row in block.tolist():
        rows.append("[" + " ".join(f"{int(v):02x}" for v in row) + "]")
    return "[\n " + "\n ".join(rows) + "\n]"


def _fmt_block_dec(block: np.ndarray) -> str:
    rows = []
    for row in block.tolist():
        rows.append("[" + " ".join(f"{int(v)}" for v in row) + "]")
    return "[\n " + "\n ".join(rows) + "\n]"


def _print_blocks(title: str, blocks: List[np.ndarray], *, mode: str = "hex") -> None:
    print(f"\n{title}")
    for i, b in enumerate(blocks):
        print(f"block[{i}]:")
        if mode == "hex":
            print(_fmt_block(b))
        else:
            print(_fmt_block_dec(b))

    
def main() -> None:
    # Два разных сообщения (каждое с одним float)
    values_a = [301759.0]
    values_b = [101791.0]
    scale = 1
    width = 4  # bytes per value (signed, little-endian)
    if len(values_a) != len(values_b):
        raise ValueError("values_a and values_b must have the same length for summation")

    # RLHABC параметры
    p, q = 65537, 65521
    cipher = RLHABC(p, q, nr=2, add_variant=1, diff_variant=1)
    sk = b"\x01" * 32
    nonce = b"\x02" * 16

    # Общие RK/PI/DM и разные IV
    params_base = generate_round_params(
        SK=sk,
        nonce=nonce,
        nr=cipher.nr,
        N=cipher.N,
        add_variant=cipher.add_variant,
        diff_variant=cipher.diff_variant,
    )

    rng = np.random.default_rng(42)

    def _rand_iv_list(nr: int, n: int) -> list[np.ndarray]:
        return [
            rng.integers(0, n, size=(3, 3), dtype=np.int64) for _ in range(nr + 1)
        ]

    iv1 = _rand_iv_list(cipher.nr, cipher.N)
    iv2 = _rand_iv_list(cipher.nr, cipher.N)
    iv_sum = [(iv1[i] + iv2[i]) % cipher.N for i in range(cipher.nr + 1)]

    params1 = RoundParams(RK=params_base.RK, IV=iv1, PI=params_base.PI, DM=params_base.DM)
    params2 = RoundParams(RK=params_base.RK, IV=iv2, PI=params_base.PI, DM=params_base.DM)
    params_sum = RoundParams(RK=params_base.RK, IV=iv_sum, PI=params_base.PI, DM=params_base.DM)

    print("=== Исходные значения ===")
    print("A =", values_a)
    print("B =", values_b)

    print("\n=== Разделенные блоки (plaintext, bytes) ===")
    plain_a = pack_floats(values_a, scale=scale, width=width)
    plain_b = pack_floats(values_b, scale=scale, width=width)
    blocks_a = bytes_to_blocks(plain_a)
    blocks_b = bytes_to_blocks(plain_b)
    _print_blocks("A blocks (hex):", blocks_a, mode="hex")
    _print_blocks("B blocks (hex):", blocks_b, mode="hex")

    print("\n=== Шифрованные блоки (ciphertext, mod N) ===")
    enc_a = [
        _encrypt_block(
            block,
            params1,
            cipher.N,
            i,
            cipher.add_variant,
            cipher.diff_variant,
        )
        for i, block in enumerate(blocks_a)
    ]
    enc_b = [
        _encrypt_block(
            block,
            params2,
            cipher.N,
            i,
            cipher.add_variant,
            cipher.diff_variant,
        )
        for i, block in enumerate(blocks_b)
    ]
    _print_blocks("C1 blocks (hex):", enc_a, mode="hex")
    _print_blocks("C2 blocks (hex):", enc_b, mode="hex")

    print("\n=== Суммированный блок (ciphertext sum, mod N) ===")
    sum_blocks = [(enc_a[i] + enc_b[i]) % cipher.N for i in range(len(enc_a))]
    _print_blocks("Csum blocks (dec):", sum_blocks, mode="hex")

    print("\n=== Дешифрованные блоки (plaintext, bytes sum) ===")
    dec_sum = [
        _decrypt_block(
            block,
            params_sum,
            cipher.N,
            i,
            cipher.add_variant,
            cipher.diff_variant,
        )
        for i, block in enumerate(sum_blocks)
    ]

    dec_a = [
        _decrypt_block(block, params1, cipher.N, i, cipher.add_variant, cipher.diff_variant)
        for i, block in enumerate(enc_a)
    ]
    dec_b = [
        _decrypt_block(block, params2, cipher.N, i, cipher.add_variant, cipher.diff_variant)
        for i, block in enumerate(enc_b)
    ]

    _print_blocks("dec_a (hex):", dec_a, mode="hex")
    _print_blocks("dec_b (hex):", dec_b, mode="hex")
    _print_blocks("Msum blocks (hex):", dec_sum, mode="hex")

    print("\n=== Обратная сборка в float ===")
    restored = blocks_to_floats(
        dec_sum,
        count=len(values_a),
        scale=scale,
        width=width,
    )
    expected = [a + b for a, b in zip(values_a, values_b)]
    print("ожидаемая сумма:", expected)
    print("восстановленная сумма:", restored)


if __name__ == "__main__":
    main()
