#include "common.h"

#include <esp_heap_caps.h>
#include <mbedtls/sha256.h>

using namespace power_test;

namespace {
rlhabc::RoundParams params;
uint32_t* ciphertext = nullptr;
bool ready = false;

void report_digest() {
    uint8_t digest[32];
    mbedtls_sha256_ret(reinterpret_cast<const unsigned char*>(ciphertext), ciphertext_bytes, digest, 0);
    Serial.print(" sha256=");
    for (uint8_t byte : digest) Serial.printf("%02x", byte);
    Serial.println();
}
}  // namespace

void setup() {
    Serial.begin(115200);
    delay(200);
    pinMode(trigger_pin, INPUT);
    if (!make_params(params)) {
        Serial.println("RLHABC_POWER error=round_parameters");
        return;
    }
    ciphertext = static_cast<uint32_t*>(heap_caps_malloc(ciphertext_bytes, MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT));
    if (!ciphertext) {
        Serial.println("RLHABC_POWER error=psram_allocation");
        return;
    }
    ready = true;
    Serial.printf("RLHABC_POWER ready phase=encrypt variant=%d formula=%s rounds=%d weights=%d waiting=GPIO%u rising edge\n",
                  diff_variant, diffusion_name(), rounds, weight_count, trigger_pin);
}

void loop() {
    if (!ready) {
        delay(1000);
        return;
    }
    wait_for_rising_edge(trigger_pin);
    Serial.println("signal RISE -> start encrypt");
    const uint32_t started = millis();
    for (int i = 0; i < weight_count; ++i) {
        const rlhabc::mat_t plain = pack_weight(WEIGHTS_Q[i]);
        rlhabc::mat_t encrypted;
        rlhabc::encrypt_block(plain, params, modulus, i, add_variant, diff_variant, encrypted);
        const size_t base = static_cast<size_t>(i) * cells_per_block;
        for (size_t cell = 0; cell < cells_per_block; ++cell) {
            ciphertext[base + cell] = static_cast<uint32_t>(encrypted[cell / 3][cell % 3]);
        }
        if ((i & 63) == 0) yield();
    }
    const uint32_t duration_ms = millis() - started;
    Serial.printf("Timing: enc=%lu ms | variant=%d | rounds=%d | weights=%d",
                  static_cast<unsigned long>(duration_ms), diff_variant, rounds, weight_count);
    report_digest();
}
