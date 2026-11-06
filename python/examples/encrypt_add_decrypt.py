"""Encrypt two int32 values, add ciphertexts, decrypt, and compare the sum.

Run from the ``python`` directory with ``python -m examples.encrypt_add_decrypt``.
The fixed key and nonce make the demonstration reproducible; do not reuse them
for real data.
"""

from __future__ import annotations

import numpy as np

from rlhabc3x3 import RLHABC, RoundParams, generate_round_params
from rlhabc3x3.cipher import _decrypt_block, _encrypt_block, bytes_to_blocks


FIRST = 301_759
SECOND = 101_791
SECRET_KEY = b"\x01" * 32
NONCE = b"\x02" * 16
ROUNDS = (2, 3, 4)
DIFFUSION = ((1, "classic"), (3, "Lite"), (4, "PSumK"))


def _recover_int32(block: np.ndarray, *, carry: bool) -> int:
    digits = [int(value) for value in block.reshape(9)[:4]]
    result = bytearray(4)
    propagated = 0
    for index, digit in enumerate(digits):
        total = digit + propagated if carry else digit
        result[index] = total & 0xFF
        propagated = total >> 8 if carry else 0
    return int.from_bytes(result, "little", signed=True)


def _with_iv(base: RoundParams, iv: list[np.ndarray]) -> RoundParams:
    return RoundParams(RK=base.RK, IV=iv, PI=base.PI, DM=base.DM)


def run_case(rounds: int, variant: int) -> tuple[int, int, int]:
    cipher = RLHABC(65537, 65521, nr=rounds, add_variant=1, diff_variant=variant)
    base = generate_round_params(
        SK=SECRET_KEY,
        nonce=NONCE,
        nr=rounds,
        N=cipher.N,
        add_variant=1,
        diff_variant=variant,
    )
    rng = np.random.default_rng(1000 + rounds * 10 + variant)
    iv_first = [rng.integers(0, cipher.N, size=(3, 3), dtype=np.int64) for _ in range(rounds + 1)]
    iv_second = [rng.integers(0, cipher.N, size=(3, 3), dtype=np.int64) for _ in range(rounds + 1)]
    iv_sum = [(left + right) % cipher.N for left, right in zip(iv_first, iv_second)]
    first_params = _with_iv(base, iv_first)
    second_params = _with_iv(base, iv_second)
    sum_params = _with_iv(base, iv_sum)

    first_plain = bytes_to_blocks(FIRST.to_bytes(4, "little", signed=True))[0]
    second_plain = bytes_to_blocks(SECOND.to_bytes(4, "little", signed=True))[0]
    first_cipher = _encrypt_block(first_plain, first_params, cipher.N, 0, 1, variant)
    second_cipher = _encrypt_block(second_plain, second_params, cipher.N, 0, 1, variant)
    first_restored = _decrypt_block(first_cipher, first_params, cipher.N, 0, 1, variant)
    second_restored = _decrypt_block(second_cipher, second_params, cipher.N, 0, 1, variant)
    cipher_sum = (first_cipher + second_cipher) % cipher.N
    sum_restored = _decrypt_block(cipher_sum, sum_params, cipher.N, 0, 1, variant)

    first_value = _recover_int32(first_restored, carry=False)
    second_value = _recover_int32(second_restored, carry=False)
    sum_value = _recover_int32(sum_restored, carry=True)
    assert first_value == FIRST
    assert second_value == SECOND
    assert sum_value == FIRST + SECOND
    return first_value, second_value, sum_value


def main() -> None:
    print("rounds  diffusion  decrypted A  decrypted B  decrypted sum  expected  match")
    for rounds in ROUNDS:
        for variant, name in DIFFUSION:
            first, second, restored_sum = run_case(rounds, variant)
            expected = FIRST + SECOND
            print(f"{rounds:>6}  {name:<9}  {first:>11}  {second:>11}  "
                  f"{restored_sum:>13}  {expected:>8}  {restored_sum == expected}")


if __name__ == "__main__":
    main()
