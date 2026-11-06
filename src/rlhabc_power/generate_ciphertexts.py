"""Generate fixed RLHABC ciphertext inputs for each power measurement build.

This is a standalone, standard-library implementation of the selected C++
parameters. Run it from the repository root after changing weights_q.h.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import struct
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
DATA = Path(__file__).resolve().parent / "data"
WEIGHTS = ROOT / "src" / "main" / "weights_q.h"
N = 65537 * 65521
ROUND_COUNTS = (2, 3, 4)
VARIANTS = (1, 3, 4)
SECRET = b"\x01" * 32
NONCE = b"\x02" * 16


class BytePRG:
    def __init__(self, seed: bytes):
        self.seed = seed
        self.previous = b""
        self.counter = 1
        self.buffer = b""

    def get(self, size: int) -> bytes:
        while len(self.buffer) < size:
            self.previous = hashlib.sha256(
                self.previous + self.seed + self.counter.to_bytes(4, "big")
            ).digest()
            self.counter += 1
            self.buffer += self.previous
        result, self.buffer = self.buffer[:size], self.buffer[size:]
        return result


def matrix(prg: BytePRG) -> list[int]:
    width = (N.bit_length() + 7) // 8
    raw = prg.get(9 * width)
    return [int.from_bytes(raw[i:i + width], "big") % N for i in range(0, len(raw), width)]


def multiply(a: list[int], b: list[int]) -> list[int]:
    return [sum(a[row * 3 + k] * b[k * 3 + col] for k in range(3)) % N
            for row in range(3) for col in range(3)]


def transpose(a: list[int]) -> list[int]:
    return [a[col * 3 + row] for row in range(3) for col in range(3)]


def inverse_matrix(a: list[int]) -> list[int] | None:
    x, y, z, u, v, w, r, s, t = a
    cofactors = [v*t-w*s, w*r-u*t, u*s-v*r,
                 z*s-y*t, x*t-z*r, y*r-x*s,
                 y*w-z*v, z*u-x*w, x*v-y*u]
    determinant = (x*cofactors[0] + y*cofactors[1] + z*cofactors[2]) % N
    if math.gcd(determinant, N) != 1:
        return None
    factor = pow(determinant, -1, N)
    return [(value * factor) % N for value in transpose(cofactors)]


def invertible_matrix(prg: BytePRG) -> tuple[list[int], list[int]]:
    for _ in range(10_000):
        candidate = matrix(prg)
        inverse = inverse_matrix(candidate)
        if inverse is not None:
            return candidate, inverse
    raise RuntimeError("could not generate an invertible diffusion matrix")


def parameters(variant: int, rounds: int):
    seed = hashlib.sha256(SECRET + NONCE).digest()
    dk = BytePRG(seed).get(24)
    iv_key = BytePRG(hashlib.sha256(seed + b"IV").digest()).get(8)
    def labeled(key: bytes, label: bytes) -> BytePRG:
        return BytePRG(hashlib.sha256(key + seed + label).digest())
    pi_prg = labeled(dk[:3], b"PI")
    dm_prg = labeled(dk[3:10], b"DM")
    rk_prg = labeled(dk[10:17], b"RK")
    iv_prg = labeled(iv_key, b"IV")

    permutations = []
    for _ in range(rounds):
        entropy = pi_prg.get(9)
        order = list(range(9))
        for i in range(8, 0, -1):
            j = entropy[8 - i] % (i + 1)
            order[i], order[j] = order[j], order[i]
        permutations.append(order)

    diffusion = []
    for _ in range(rounds):
        if variant in (1, 3):
            diffusion.append(invertible_matrix(dm_prg))
        else:
            raw = dm_prg.get(32)
            coefficients = [int.from_bytes(raw[i:i + 2], "big") | 1 for i in range(0, 32, 2)]
            diffusion.append((coefficients[:8], coefficients[8:]))

    round_keys = []
    for _ in range(rounds + 1):
        for _attempt in range(10_000):
            key = matrix(rk_prg)
            if all(math.gcd(cell, N) == 1 for cell in key):
                round_keys.append(key)
                break
        else:
            raise RuntimeError("could not generate an invertible round key")
    offsets = [matrix(iv_prg) for _ in range(rounds + 1)]
    return permutations, diffusion, round_keys, offsets


def diffuse(block: list[int], params, variant: int) -> list[int]:
    if variant == 1:
        dm, dm_inverse = params
        return multiply(multiply(dm_inverse, block), dm)
    if variant == 3:
        dm, _dm_inverse = params
        return multiply(block, dm)
    alpha, beta = params
    result = block[:]
    for k in range(1, 9):
        result[k] = (result[k] + alpha[k - 1] * result[k - 1]) % N
    for k in range(7, -1, -1):
        result[k] = (result[k] + beta[k] * result[k + 1]) % N
    return result


def encrypt(weight: int, block_index: int, variant: int, rounds: int, params) -> list[int]:
    permutations, diffusion_params, round_keys, offsets = params
    raw = struct.pack("<i", weight)
    block = [*raw, 0, 0, 0, 0, 0]
    block = [(block[i] * round_keys[0][i] + offsets[0][i]) % N for i in range(9)]
    for round_number in range(1, rounds + 1):
        index = (block_index + round_number) % rounds
        block = [block[position] for position in permutations[index]]
        block = diffuse(block, diffusion_params[index], variant)
        block = [(block[i] * round_keys[index][i] + offsets[index][i]) % N for i in range(9)]
    return block


def read_weights() -> list[int]:
    source = WEIGHTS.read_text(encoding="utf-8")
    count = int(re.search(r"WEIGHTS_COUNT\s*=\s*(\d+)", source).group(1))
    values = re.search(r"WEIGHTS_Q\[WEIGHTS_COUNT\]\s*=\s*\{(.*?)\}", source, re.S).group(1)
    weights = [int(number) for number in re.findall(r"-?\d+", values)]
    if len(weights) != count:
        raise ValueError(f"weights header declares {count} values but contains {len(weights)}")
    return weights


def main() -> None:
    all_weights = read_weights()
    if len(all_weights) % 2:
        raise ValueError("the power benchmark requires an even number of weights")
    weights = all_weights[:len(all_weights) // 2]
    DATA.mkdir(exist_ok=True)
    plain = b"".join(struct.pack("<i", weight) for weight in weights)
    manifest = {"weights": len(weights), "modulus": N,
                "plaintext_sha256": hashlib.sha256(plain).hexdigest(), "rounds": {}}
    for rounds in ROUND_COUNTS:
        manifest["rounds"][str(rounds)] = {}
        for variant in VARIANTS:
            params = parameters(variant, rounds)
            suffix = "" if rounds == 2 else f"_r{rounds}"
            path = DATA / f"ciphertext_v{variant}{suffix}.bin"
            digest = hashlib.sha256()
            with path.open("wb") as output:
                for index, weight in enumerate(weights):
                    ciphertext = struct.pack("<9I", *encrypt(weight, index, variant, rounds, params))
                    output.write(ciphertext)
                    digest.update(ciphertext)
            manifest["rounds"][str(rounds)][str(variant)] = {
                "file": path.name, "bytes": path.stat().st_size, "sha256": digest.hexdigest()
            }
            print(f"r{rounds} v{variant}: {path.stat().st_size} bytes, SHA-256 {digest.hexdigest()}")
    (DATA / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
