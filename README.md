# RLHABC on ESP32-S3

This repository contains Arduino firmware for ESP32-S3 and two Python packages for RLHABC experiments:

- `rlhabc/` implements encryption and decryption of 3×3 blocks, round-parameter generation, and a floating-point demonstration.
- `rlhabc2/` is a separate copy of the same cipher. Its floating-point demonstration uses different input values and raises an error on fixed-width overflow; the `rlhabc/` demonstration discards the final carry.

Both Python packages require NumPy. Run their examples from the project root:

```powershell
python -m pip install numpy
python -m rlhabc.float_block_demo
python -m rlhabc2.float_block_demo
```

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
