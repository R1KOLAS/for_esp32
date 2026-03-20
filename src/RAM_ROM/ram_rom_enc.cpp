// ===================== RLHABC latency test – encryption only =====================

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

volatile uint32_t enc_cyc = 0;

static void encrypt_block_timed(const mat_t& M, const RoundParams& params, int64_t n,
                                int block_index, int add_variant, int diff_variant, mat_t& out) {
    uint32_t start = ESP.getCycleCount();
    rlhabc::encrypt_block(M, params, n, block_index, add_variant, diff_variant, out);
    enc_cyc += ESP.getCycleCount() - start;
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

    uint8_t plain[9] = {0x12,0x34,0x56,0x78,0x9A,0xBC,0xDE,0xF0,0x11};
    std::vector<mat_t> blocks;
    bytes_to_blocks(plain, 9, &blocks);
    mat_t M = blocks[0];
    mat_t enc;

    Serial.println("\n=== Single encryption ===");

    noInterrupts();
    uint32_t t0 = ESP.getCycleCount();
    encrypt_block_timed(M, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc);
    uint32_t cycles = ESP.getCycleCount() - t0;
    interrupts();

    float us = cycles / (float)ESP.getCpuFreqMHz();

    Serial.printf("Encryption: %lu cycles > %.2f µs\n", (unsigned long)cycles, us);
    Serial.printf("Per byte:   %.2f µs/byte > %.1f bytes/sec\n", us / 9.0, (9.0 * 1000000.0) / us);

    Serial.println("\nEncrypted (hex):");
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Serial.printf("%04llX ", (unsigned long long)enc[i][j]);
        }
        Serial.println();
    }

    Serial.println("\n=== Test completed ===");
}

void setup() {
    Serial.begin(115200);
    while (!Serial) delay(10);
    delay(2000);
    Serial.println("\n=== RLHABC encryption latency benchmark ===");
    run_test();
}

void loop() {
    delay(10000);
}
