// ===================== RLHABC decryption latency test – 9 bytes =====================

#include <Arduino.h>
#include <esp_log.h>
#include <esp_task_wdt.h>
#include <esp_system.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>

#include <rlhabc.h>

#define TAG "RLHABC"

using namespace rlhabc;

volatile uint32_t dec_cyc = 0;

static void decrypt_block_timed(const mat_t& C, const RoundParams& params, int64_t n,
                                int block_index, int add_variant, int diff_variant, mat_t& out) {
    uint32_t start = ESP.getCycleCount();
    rlhabc::decrypt_block(C, params, n, block_index, add_variant, diff_variant, out);
    dec_cyc += ESP.getCycleCount() - start;
}

static void run_test() {
    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32];   memset(sk,   0xAA, 32);
    uint8_t nonce[16]; memset(nonce, 0xBB, 16);

    RoundParams params;
    Serial.println("Generating round keys...");
    if (!generate_round_params(sk, 32, nonce, 16, cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params)) {
        Serial.println("generate_round_params failed");
        return;
    }
    Serial.println("Keys ready.");

    // Encrypted input block (hex)
    mat_t C = {{
        {0x5CF70C68, 0x5A315CF,  0x55E1719C},
        {0xDCAE453F, 0x696AA8A9, 0xC72EADFD},
        {0xB09E3983, 0x71293429, 0xDD1ED7C2}
    }};

    mat_t dec;

    Serial.println("\n=== Single decryption ===");

    noInterrupts();
    uint32_t t0 = ESP.getCycleCount();
    decrypt_block_timed(C, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);
    uint32_t cycles = ESP.getCycleCount() - t0;
    interrupts();

    float us = cycles / (float)ESP.getCpuFreqMHz();

    Serial.printf("Decryption: %lu cycles > %.2f µs\n", (unsigned long)cycles, us);
    Serial.printf("Per byte:   %.2f µs/byte > %.1f bytes/sec\n", us / 9.0, (9.0 * 1000000.0) / us);

    Serial.println("\nDecrypted (hex):");
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Serial.printf("%02llX ", (unsigned long long)dec[i][j] & 0xFF);
        }
        Serial.println();
    }

    Serial.println("\n=== Test completed ===");
}

void setup() {
    Serial.begin(115200);
    while (!Serial) delay(10);
    delay(2000);
    Serial.println("\n=== RLHABC decryption latency benchmark ===");
    run_test();
}

void loop() {
    delay(10000);
}
