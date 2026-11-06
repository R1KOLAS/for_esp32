# RLHABC: Python and ESP32-S3

This repository contains a Python implementation of the 3×3 RLHABC cipher and matching ESP32-S3 firmware for measuring encryption and decryption of quantized weights. It includes three diffusion variants: classic v1, Lite v3, and PSumK v4. The excluded diffusion v2 has no Python implementation or ESP32 build in the published project. The code and fixed measurement key are for experiments, not production security.

## Project layout

| Path | Contents |
| --- | --- |
| `python/rlhabc3x3/` | Python cipher, round-parameter generation, modular arithmetic, permutation, and diffusion. |
| `python/examples/encrypt_add_decrypt.py` | Runnable encryption, ciphertext addition, decryption, and comparison example. |
| `python/requirements.txt` | Python dependency: NumPy. |
| `lib/rlhabc/src/` | Matching C++ cipher used by the ESP32 firmware. |
| `src/main/weights_q.h` | 9,328 quantized weights; power firmware uses the first 4,664. |
| `src/rlhabc_power/` | Separate encryption and decryption firmware, ciphertext generator, and measurement instructions. |
| `src/rlhabc_power/data/` | Nine fixed ciphertext inputs and their SHA-256 manifest for decryption. |
| `platformio.ini` | The 18 ESP32 environments listed below. |

The Git ignore list deliberately leaves out the local dashboard, article materials and skills, old firmware experiments, `samat's_scripts`, generated build files, and the local measurement workbook. These local files are not needed to build or run the published code.

## Cipher and diffusion

RLHABC stores each block as a 3×3 matrix over integers modulo `N = p × q`. The example parameters use `p = 65537`, `q = 65521`, and `N = 4294049777`. A plaintext block contains up to nine bytes, padded with zeros. Each of the nine ciphertext cells occupies four bytes with this modulus, giving 36 ciphertext bytes per block. The ESP32 experiment places one signed 32-bit weight (four bytes) in each block and pads the other five cells.

A secret key and nonce deterministically generate round keys (`RK`), offsets (`IV`), permutations (`PI`), and diffusion parameters (`DM`). Encryption first applies element-wise `M × RK + IV` modulo `N`. Each of 2, 3, or 4 rounds then permutes the nine cells, applies the selected diffusion, and applies the round key and offset again. Decryption reverses these steps. The ESP32 firmware uses AddRoundKey variant 1 throughout.

| Diffusion | Formula / operation | Inverse used for decryption |
| --- | --- | --- |
| v1 classic | `DM⁻¹ × M × DM` | `DM × C × DM⁻¹` |
| v3 Lite | `M × DM` | `C × DM⁻¹` |
| v4 PSumK | Forward prefix pass with coefficients `α`, then backward pass with `β` over the nine cells. | Undo the backward pass, then the forward pass. |

All arithmetic in these operations is modulo `N`. For PSumK, the forward pass updates cell `k` with `α[k−1] × cell[k−1]` for `k = 1…8`; the backward pass updates cell `k` with `β[k] × cell[k+1]` for `k = 7…0`. The round parameter index for block `i` and round `r` is `(i + r) % nr`.

## Run the Python implementation

Use Python 3.10 or later. From the repository root:

```powershell
cd python
python -m pip install -r requirements.txt
python -m examples.encrypt_add_decrypt
```

The example encrypts the integers `301759` and `101791` using separate IV sets and shared key, permutations, and diffusion. It adds their ciphertext matrices modulo `N`, decrypts with the sum of the IV sets, propagates byte carries, and checks the result against `403550`. It runs v1, v3, and v4 with 2, 3, and 4 rounds and prints `True` for all nine comparisons. The example uses block-level functions to set the independent IVs; the public `RLHABC.encrypt()` API returns a payload with a nonce and ciphertext for ordinary encrypt/decrypt use.

For a direct round trip from the `python` directory:

```python
import os
from rlhabc3x3 import RLHABC

cipher = RLHABC(65537, 65521, nr=3, add_variant=1, diff_variant=3)
secret_key = os.urandom(32)
payload = cipher.encrypt(b"Hello RLHABC", secret_key)
assert cipher.decrypt(payload, secret_key) == b"Hello RLHABC"
```

## Build and run the ESP32 firmware

Install PlatformIO Core or the PlatformIO extension for VS Code. Open the repository root, which contains `platformio.ini`. The board profile is `esp32-s3-devkitc-1-n16r8v` (ESP32-S3 with 8 MB PSRAM). Choose one environment at a time; `_enc` and `_dec` are separate firmware images.

| Rounds | Diffusion | Encrypt environment | Decrypt environment |
| ---: | --- | --- | --- |
| 2 | v1 classic | `rlhabc_power_v1_dminv_m_dm_enc` | `rlhabc_power_v1_dminv_m_dm_dec` |
| 2 | v3 Lite | `rlhabc_power_v3_m_dm_enc` | `rlhabc_power_v3_m_dm_dec` |
| 2 | v4 PSumK | `rlhabc_power_v4_psumk_enc` | `rlhabc_power_v4_psumk_dec` |
| 3 | v1 classic | `rlhabc_power_v1_dminv_m_dm_r3_enc` | `rlhabc_power_v1_dminv_m_dm_r3_dec` |
| 3 | v3 Lite | `rlhabc_power_v3_m_dm_r3_enc` | `rlhabc_power_v3_m_dm_r3_dec` |
| 3 | v4 PSumK | `rlhabc_power_v4_psumk_r3_enc` | `rlhabc_power_v4_psumk_r3_dec` |
| 4 | v1 classic | `rlhabc_power_v1_dminv_m_dm_r4_enc` | `rlhabc_power_v1_dminv_m_dm_r4_dec` |
| 4 | v3 Lite | `rlhabc_power_v3_m_dm_r4_enc` | `rlhabc_power_v3_m_dm_r4_dec` |
| 4 | v4 PSumK | `rlhabc_power_v4_psumk_r4_enc` | `rlhabc_power_v4_psumk_r4_dec` |

For example, to build, upload, and monitor the three-round Lite decryption firmware:

```powershell
pio run -e rlhabc_power_v3_m_dm_r3_dec
pio run -e rlhabc_power_v3_m_dm_r3_dec -t upload
pio device monitor -b 115200
```

After setup, the firmware waits for a LOW-to-HIGH transition on GPIO2. Connect the external trigger and share ground with the ESP32. Each new pulse starts one operation; Serial reports `Timing: enc=... ms` or `Timing: dec=... ms`. The encryption firmware prints its output SHA-256 for comparison with `src/rlhabc_power/data/manifest.json`. The decryption firmware reads the matching precomputed ciphertext from flash and reports the number of weight mismatches (`errors=0` on success). The measurement covers the operation loop; key generation, allocation, Serial output, hashing, and result verification are outside the timed loop.

The first 4,664 weights amount to 18,656 plaintext bytes. Each ciphertext file stores 4,664 × 36 = 167,904 bytes. To regenerate ciphertext after changing the weights, key, nonce, rounds, or cipher, run from the repository root:

```powershell
python -B src/rlhabc_power/generate_ciphertexts.py
```

PlatformIO does not track changes to files included with assembler `.incbin`. Clean the affected `_dec` environment before rebuilding it after regeneration:

```powershell
pio run -e rlhabc_power_v3_m_dm_r3_dec -t clean
pio run -e rlhabc_power_v3_m_dm_r3_dec
```

See [the firmware measurement guide](src/rlhabc_power/README.md) for the trigger, power-measurement setup, and recorded board timings. Those timings are single-run checks; electrical energy requires current and supply-voltage measurements from an external instrument.
