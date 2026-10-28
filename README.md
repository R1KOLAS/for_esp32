# RLHABC on ESP32-S3

This repository contains Arduino firmware for ESP32-S3 and two Python packages used to study the RLHABC matrix cipher: `rlhabc/` and `rlhabc2/`. The Python code is an educational implementation, not a production encryption library.

## How RLHABC works in this repository

RLHABC represents data as 3×3 matrices over the integers modulo `N = p × q`. Each plaintext matrix holds nine bytes. A message is split into nine-byte blocks; the final block is padded with zeros, and the original byte length is kept for decryption. With the example values `p = 65537` and `q = 65521`, each encrypted matrix cell is serialized as four bytes, so one nine-byte plaintext block becomes 36 ciphertext bytes.

A secret key (`SK`) and nonce determine the round parameters. `dk.py` hashes `SK || nonce` with SHA-256 and uses a deterministic SHA-256-based byte generator to produce round-key matrices (`RK`), offset matrices (`IV`), permutations (`PI`), and invertible diffusion matrices (`DM`). The same key, nonce, modulus, round count, and variants are needed to reproduce these parameters for decryption. `RLHABC.encrypt()` generates a 16-byte nonce when none is supplied and includes it in the returned payload.

For each block, encryption applies an initial AddRoundKey step, then performs the configured number of rounds. Each round permutes the nine cells, applies matrix diffusion, and applies AddRoundKey again. The parameter index is `(block_index + round_number) % round_count`. Decryption reverses these steps in reverse round order.

The Python implementation supports these transformations, all modulo `N`:

| Step | Variant | Operation |
| --- | --- | --- |
| AddRoundKey | 1 | Element-wise `M × RK + IV`; each `RK` cell must be invertible modulo `N`. |
| AddRoundKey | 2 | Element-wise `M + RK × IV`. |
| AddRoundKey | 3 | Add the cross product of the corresponding `RK` and `IV` columns to each plaintext column. |
| Permutation | — | Reorder the nine matrix cells using a generated permutation. |
| Diffusion | 1 | Matrix conjugation: `DM⁻¹ × M × DM`. |
| Diffusion | 2 | Two-matrix transform: `(DM1 × M)ᵀ × DM2`. |

The floating-point demonstrations show a constrained additive property. They encode numbers as fixed-width, little-endian signed integers, encrypt two byte sequences with shared `RK`, `PI`, and `DM` but different `IV` matrices, add the ciphertext matrices cell by cell modulo `N`, and decrypt with the sum of the two `IV` sets. The resulting plaintext cells are per-byte sums; the demonstration then propagates carries to reconstruct the numeric sum. This example does not provide arbitrary operations on encrypted data.

## Python files

The four core files `cipher.py`, `dk.py`, `primitives.py`, and `mathmod.py` currently have identical contents in `rlhabc/` and `rlhabc2/`. Both folders expose their API through `__init__.py`.

| File in each folder | Purpose |
| --- | --- |
| `__init__.py` | Exposes `RLHABC`, round-parameter generation, and selected matrix operations. |
| `cipher.py` | Splits and restores byte blocks, serializes ciphertext, runs the encryption/decryption rounds, and defines the public `RLHABC` class. |
| `dk.py` | Derives deterministic round parameters from the secret key and nonce; generates valid round-key and diffusion matrices. |
| `primitives.py` | Implements AddRoundKey, permutation, diffusion, and their inverse operations. |
| `mathmod.py` | Provides modular arithmetic, matrix multiplication, modular inverses, and invertibility checks. |
| `float_block_demo.py` | Demonstrates ciphertext addition and reconstruction of a numeric sum from byte-level results. |

The two `float_block_demo.py` files use different example values. The `rlhabc2/` version raises an error if carry reconstruction overflows its chosen width; the `rlhabc/` version discards the final carry, matching fixed-width wraparound.

### Run the Python API

Install NumPy, then run Python from the repository root:

```powershell
python -m pip install numpy
python
```

```python
import os
from rlhabc import RLHABC

cipher = RLHABC(p=65537, q=65521, nr=2, add_variant=1, diff_variant=1)
secret_key = os.urandom(32)
payload = cipher.encrypt(b"Hello RLHABC", secret_key)
assert cipher.decrypt(payload, secret_key) == b"Hello RLHABC"
```

The `float_block_demo.py` scripts currently import `homocipher.rlhabc`, which is not included in this repository. Running either demo directly raises `ModuleNotFoundError` until those imports are adapted to the local packages. The public API example above runs with the checked-in files.

## Connect and program the ESP32 with PlatformIO

1. Install Visual Studio Code and the **PlatformIO IDE** extension.
2. Open the repository root (the folder containing `platformio.ini`) in VS Code. Let PlatformIO install the `espressif32` platform and Arduino packages.
3. Connect an **ESP32-S3-DevKitC-1 N16R8V** board with a data-capable USB cable. Select its serial port in PlatformIO if necessary.
4. Select an environment from `platformio.ini`, then build and upload it. For the `main` environment, run:

```powershell
pio run -e main
pio run -e main -t upload
pio device monitor -b 115200
```

Run these commands in a terminal where PlatformIO Core (`pio`) is available. In VS Code, you can also use **PlatformIO: Build**, **Upload**, and **Monitor**. To build another firmware example, replace `main` with its environment name from `platformio.ini`. Build one environment at a time.
