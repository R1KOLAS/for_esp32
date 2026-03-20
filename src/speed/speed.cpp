// ===================== RLHABC latency test - single block enc/dec (avg over 5000) =====================

#include <Arduino.h>
#include <esp_log.h>
#include <esp_system.h>
#include <esp_task_wdt.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>

#include <rlhabc.h>

#define TAG "RLHABC"

using namespace rlhabc;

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
    mat_t dec;

    // RLHABC is much heavier than SIMON; keep interrupt-disabled window short to avoid WDT.
    const uint32_t PER_CHUNK = 5;
    const uint32_t CHUNKS = 1000;
    const uint32_t TOTAL_ITER = CHUNKS * PER_CHUNK;
    const uint32_t DATA_SIZE = 9;

    // Single encryption timing
    Serial.println("=== Measuring single encryption ===");
    noInterrupts();
    uint32_t start_cycles = ESP.getCycleCount();
    rlhabc::encrypt_block(M, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc);
    uint32_t enc_cycles_single = ESP.getCycleCount() - start_cycles;
    interrupts();
    float enc_time_us_single = enc_cycles_single / (float)ESP.getCpuFreqMHz();
    Serial.print("CPU Frequency: ");
    Serial.print(ESP.getCpuFreqMHz());
    Serial.println(" MHz");
    Serial.print("Cycles for 1 encryption: ");
    Serial.println(enc_cycles_single);
    Serial.print("Time for 1 encryption: ");
    Serial.print(enc_time_us_single, 4);
    Serial.println(" us");

    // Single decryption timing
    Serial.println("=== Measuring single decryption ===");
    noInterrupts();
    start_cycles = ESP.getCycleCount();
    rlhabc::decrypt_block(enc, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);
    uint32_t dec_cycles_single = ESP.getCycleCount() - start_cycles;
    interrupts();
    float dec_time_us_single = dec_cycles_single / (float)ESP.getCpuFreqMHz();
    Serial.print("Cycles for 1 decryption: ");
    Serial.println(dec_cycles_single);
    Serial.print("Time for 1 decryption: ");
    Serial.print(dec_time_us_single, 4);
    Serial.println(" us");

    // Encrypt avg timing (chunked to avoid WDT)
    uint64_t enc_cycles = 0;
    for (uint32_t c = 0; c < CHUNKS; ++c) {
        noInterrupts();
        uint32_t t0 = ESP.getCycleCount();
        for (uint32_t i = 0; i < PER_CHUNK; ++i) {
            rlhabc::encrypt_block(M, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc);
        }
        uint32_t t1 = ESP.getCycleCount();
        interrupts();
        enc_cycles += static_cast<uint32_t>(t1 - t0);

        yield();
        esp_task_wdt_reset();
        delay(1);
    }

    double enc_us_total = static_cast<double>(enc_cycles) / static_cast<double>(ESP.getCpuFreqMHz());
    double enc_us_avg = enc_us_total / static_cast<double>(TOTAL_ITER);
    Serial.printf("Encrypt total: %llu cycles -> %.2f us\n", (unsigned long long)enc_cycles, enc_us_total);
    Serial.printf("Encrypt avg:   %.4f us/blk\n", enc_us_avg);
    Serial.println("=== Encryption ===");
    Serial.print(enc_us_total / (TOTAL_ITER * DATA_SIZE), 4);
    Serial.println(" us/byte");
    Serial.print((DATA_SIZE * TOTAL_ITER) / (enc_us_total / 1000000.0), 4);
    Serial.println(" bytes/s");

    // Ensure we have a valid ciphertext for decrypt loop
    rlhabc::encrypt_block(M, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc);

    // Decrypt avg timing (chunked to avoid WDT)
    uint64_t dec_cycles = 0;
    for (uint32_t c = 0; c < CHUNKS; ++c) {
        noInterrupts();
        uint32_t t0 = ESP.getCycleCount();
        for (uint32_t i = 0; i < PER_CHUNK; ++i) {
            rlhabc::decrypt_block(enc, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);
        }
        uint32_t t1 = ESP.getCycleCount();
        interrupts();
        dec_cycles += static_cast<uint32_t>(t1 - t0);

        yield();
        esp_task_wdt_reset();
        delay(1);
    }

    double dec_us_total = static_cast<double>(dec_cycles) / static_cast<double>(ESP.getCpuFreqMHz());
    double dec_us_avg = dec_us_total / static_cast<double>(TOTAL_ITER);
    Serial.printf("Decrypt total: %llu cycles -> %.2f us\n", (unsigned long long)dec_cycles, dec_us_total);
    Serial.printf("Decrypt avg:   %.4f us/blk\n", dec_us_avg);
    Serial.println("=== Decryption ===");
    Serial.print(dec_us_total / (TOTAL_ITER * DATA_SIZE), 4);
    Serial.println(" us/byte");
    Serial.print((DATA_SIZE * TOTAL_ITER) / (dec_us_total / 1000000.0), 4);
    Serial.println(" bytes/s");

    Serial.println("\n=== Test completed ===");
}

void setup() {
    Serial.begin(115200);
    while (!Serial) delay(10);
    delay(2000);
    Serial.println("\n=== RLHABC single-block enc/dec avg(5000) ====");
    run_test();
}

void loop() {
    delay(10000);
}
