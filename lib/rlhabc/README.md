# RLHABC C++ library

This PlatformIO library implements the 3×3 RLHABC cipher used by the ESP32 power-measurement environments in `src/rlhabc_power/`. The published environments select diffusion v1 (classic), v3 (Lite), or v4 (PSumK), with AddRoundKey v1 and 2, 3, or 4 rounds. Diffusion v2 is excluded.

See the repository README for the cipher formulas, Python counterpart, environment names, and upload instructions.
