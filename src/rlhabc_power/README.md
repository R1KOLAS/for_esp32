# RLHABC power measurement on ESP32-S3

Encryption and decryption are separate firmware builds. Each environment waits for a rising edge on GPIO2, then runs one operation and one diffusion variant. A new rising edge starts the same operation again:

| Rounds | Diffusion | Encryption environment | Decryption environment |
| ---: | --- | --- | --- |
| 2 | v1, `DM^-1 * M * DM` | `rlhabc_power_v1_dminv_m_dm_enc` | `rlhabc_power_v1_dminv_m_dm_dec` |
| 2 | v3, `M * DM` (Lite) | `rlhabc_power_v3_m_dm_enc` | `rlhabc_power_v3_m_dm_dec` |
| 2 | v4, two PSumK passes | `rlhabc_power_v4_psumk_enc` | `rlhabc_power_v4_psumk_dec` |
| 3 | v1, `DM^-1 * M * DM` | `rlhabc_power_v1_dminv_m_dm_r3_enc` | `rlhabc_power_v1_dminv_m_dm_r3_dec` |
| 3 | v3, `M * DM` (Lite) | `rlhabc_power_v3_m_dm_r3_enc` | `rlhabc_power_v3_m_dm_r3_dec` |
| 3 | v4, two PSumK passes | `rlhabc_power_v4_psumk_r3_enc` | `rlhabc_power_v4_psumk_r3_dec` |
| 4 | v1, `DM^-1 * M * DM` | `rlhabc_power_v1_dminv_m_dm_r4_enc` | `rlhabc_power_v1_dminv_m_dm_r4_dec` |
| 4 | v3, `M * DM` (Lite) | `rlhabc_power_v3_m_dm_r4_enc` | `rlhabc_power_v3_m_dm_r4_dec` |
| 4 | v4, two PSumK passes | `rlhabc_power_v4_psumk_r4_enc` | `rlhabc_power_v4_psumk_r4_dec` |

All 18 builds use the first 4,664 of the 9,328 quantized weights from `src/main/weights_q.h`, one 3x3 block per weight, AddRoundKey variant 1, the same fixed demonstration key and nonce, and `N = 65537 * 65521`. Each environment uses the round count shown in the table. The source weight list is unchanged; only this benchmark uses half of it.

## Saved ciphertext inputs

The first 4,664 weights were encrypted once locally for each diffusion variant and round count. The two-round inputs retain the names `data/ciphertext_v1.bin`, `data/ciphertext_v3.bin`, and `data/ciphertext_v4.bin`. The three- and four-round inputs add `_r3` or `_r4` before `.bin`. Each file contains 4,664 blocks of nine little-endian `uint32` cells (167,904 bytes). `data/manifest.json` records the SHA-256 digest of every file under its round count and diffusion variant, plus the plaintext weights. The decryption firmware embeds the matching `.bin` file in flash; it does not encrypt weights before or during the measurement. After measuring, it compares every restored weight with the original and prints `errors=0` on success.

The encryption firmware performs the same operation on the ESP32 and stores its output in PSRAM. It prints the output SHA-256 after reporting encryption time. Compare that digest with the matching entry in `data/manifest.json` to check that device-side encryption matches the locally saved ciphertext. If `weights_q.h`, the key, nonce, rounds, or cipher implementation change, regenerate the inputs from the repository root:

```powershell
python -B src/rlhabc_power/generate_ciphertexts.py
```

PlatformIO does not track files included through the assembler `.incbin` directive. After regenerating ciphertext, clean and rebuild the affected decryption environment before uploading it. For example:

```powershell
pio run -e rlhabc_power_v1_dminv_m_dm_r3_dec -t clean
pio run -e rlhabc_power_v1_dminv_m_dm_r3_dec
```

## Build and run

Select one environment at a time. For example:

```powershell
pio run -e rlhabc_power_v1_dminv_m_dm_enc
pio run -e rlhabc_power_v1_dminv_m_dm_enc -t upload
pio device monitor -b 115200
```

Flash the matching `_dec` environment to measure decryption. The board is `esp32-s3-devkitc-1-n16r8v` with 8 MB PSRAM. A failed PSRAM allocation prints `error=psram_allocation` and prevents a measurement.

## External power measurement

- Connect the external trigger to GPIO2 and share ground with the ESP32. Each firmware waits for a LOW-to-HIGH transition after startup preparation, then prints `signal RISE -> start encrypt` or `signal RISE -> start decrypt`, followed by `Timing: enc=... ms` or `Timing: dec=... ms` over Serial. Send another pulse to repeat the operation. The signal starts the operation; it is not an output marker.
- Measure current through the actual ESP32 supply path. A parallel USB supply would bypass a shunt in the other path. Keep supply voltage and CPU settings the same for all 18 builds.

For a shunt resistor `R_shunt`, calculate current as `I(t) = V_shunt(t) / R_shunt`. Energy over the operation interval is `E = integral(V_supply(t) * I(t) dt)`; at nearly constant supply voltage, `E ≈ V_supply * integral(I(t) dt)`. The firmware reports elapsed time, not electrical energy, because it has no current sensor. Measure idle current separately if you want energy above the idle baseline.

The timed encryption loop includes block packing, RLHABC encryption, PSRAM ciphertext storage, and periodic `yield()` calls. The timed decryption loop includes reading the saved ciphertext from flash, RLHABC decryption, restored-value storage, and `yield()` calls. Key generation, memory allocation, Serial output, hashing, and result verification are outside the timed loops. Repeat the measurement and report the spread of energy values.

## ESP32 results

One run of each two-round environment on the connected ESP32-S3 (COM8), using 4,664 weights. These timings were captured before the startup and logging settings were aligned with the older power examples; rerun the measurements for direct comparison under the current firmware. Three- and four-round decryption checks are recorded separately below. These are firmware elapsed times, not electrical energy measurements.

| Diffusion | Encrypt, ms | Decrypt, ms | Verification |
| --- | ---: | ---: | --- |
| v1, `DM^-1 * M * DM` | 13,064 | 15,666 | SHA-256 matches saved ciphertext; 0 decryption errors |
| v3, `M * DM` (Lite) | 7,812 | 10,458 | SHA-256 matches saved ciphertext; 0 decryption errors |
| v4, PSumK | 5,662 | 8,558 | SHA-256 matches saved ciphertext; 0 decryption errors |

The board was reprogrammed between runs. No current waveform or supply voltage was recorded, so energy in joules cannot be calculated from this table.

### Three- and four-round decryption check

Each new decryption firmware was uploaded to the ESP32-S3 and run once with a temporary automatic start because no GPIO2 pulse was available. The original GPIO2 wait was restored afterward and the `rlhabc_power_v4_psumk_r4_dec` measurement firmware was uploaded again. These are single-run elapsed times and correctness checks, not electrical energy measurements.

| Rounds | Diffusion | Decrypt, ms | Weight mismatches |
| ---: | --- | ---: | ---: |
| 3 | v1, `DM^-1 * M * DM` | 22,633 | 0 |
| 3 | v3, `M * DM` (Lite) | 14,821 | 0 |
| 3 | v4, PSumK | 11,931 | 0 |
| 4 | v1, `DM^-1 * M * DM` | 29,508 | 0 |
| 4 | v3, `M * DM` (Lite) | 19,094 | 0 |
| 4 | v4, PSumK | 15,215 | 0 |
