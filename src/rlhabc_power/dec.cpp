#include "common.h"

#include <esp_heap_caps.h>

using namespace power_test;

extern "C" const uint8_t rlhabc_power_ciphertext_start[];
extern "C" const uint8_t rlhabc_power_ciphertext_end[];

namespace {
rlhabc::RoundParams params;
uint32_t* restored = nullptr;
bool ready = false;

void report_errors() {
    size_t errors = 0;
    for (int i = 0; i < weight_count; ++i) {
        if (restored[i] != static_cast<uint32_t>(WEIGHTS_Q[i])) ++errors;
    }
    Serial.printf(" errors=%u\n", static_cast<unsigned>(errors));
}
}  // namespace

void setup() {
    Serial.begin(115200);
    delay(200);
    pinMode(trigger_pin, INPUT);
    const size_t embedded_bytes = reinterpret_cast<uintptr_t>(rlhabc_power_ciphertext_end) -
                                  reinterpret_cast<uintptr_t>(rlhabc_power_ciphertext_start);
    if (embedded_bytes != ciphertext_bytes) {
        Serial.printf("RLHABC_POWER error=ciphertext_size actual=%u expected=%u\n",
                      static_cast<unsigned>(embedded_bytes), static_cast<unsigned>(ciphertext_bytes));
        return;
    }
    if (!make_params(params)) {
        Serial.println("RLHABC_POWER error=round_parameters");
        return;
    }
    restored = static_cast<uint32_t*>(heap_caps_malloc(static_cast<size_t>(weight_count) * sizeof(uint32_t),
                                                        MALLOC_CAP_SPIRAM | MALLOC_CAP_8BIT));
    if (!restored) {
        Serial.println("RLHABC_POWER error=psram_allocation");
        return;
    }
    ready = true;
    Serial.printf("RLHABC_POWER ready phase=decrypt variant=%d formula=%s rounds=%d weights=%d waiting=GPIO%u rising edge\n",
                  diff_variant, diffusion_name(), rounds, weight_count, trigger_pin);
}

void loop() {
    if (!ready) {
        delay(1000);
        return;
    }
    wait_for_rising_edge(trigger_pin);
    Serial.println("signal RISE -> start decrypt");
    const uint32_t started = millis();
    for (int i = 0; i < weight_count; ++i) {
        rlhabc::mat_t encrypted;
        const uint8_t* bytes = rlhabc_power_ciphertext_start + static_cast<size_t>(i) * 36;
        for (size_t cell = 0; cell < cells_per_block; ++cell) {
            encrypted[cell / 3][cell % 3] = read_le32(bytes + cell * sizeof(uint32_t));
        }
        rlhabc::mat_t plain;
        rlhabc::decrypt_block(encrypted, params, modulus, i, add_variant, diff_variant, plain);
        restored[i] = unpack_weight_bits(plain);
        if ((i & 63) == 0) yield();
    }
    const uint32_t duration_ms = millis() - started;
    Serial.printf("Timing: dec=%lu ms | variant=%d | rounds=%d | weights=%d",
                  static_cast<unsigned long>(duration_ms), diff_variant, rounds, weight_count);
    report_errors();
}
