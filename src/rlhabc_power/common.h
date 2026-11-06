#pragma once

#include <Arduino.h>
#include <cstdint>
#include <cstring>
#include <rlhabc.h>

#include "../main/weights_q.h"

#ifndef RLHABC_POWER_DIFF_VARIANT
#error "Set RLHABC_POWER_DIFF_VARIANT to 1, 3, or 4"
#endif
#if RLHABC_POWER_DIFF_VARIANT != 1 && RLHABC_POWER_DIFF_VARIANT != 3 && RLHABC_POWER_DIFF_VARIANT != 4
#error "Invalid diffusion variant"
#endif
#if defined(RLHABC_BENCH_DIFF_VARIANT) && RLHABC_BENCH_DIFF_VARIANT != RLHABC_POWER_DIFF_VARIANT
#error "Firmware and library must use the same diffusion variant"
#endif
#ifndef RLHABC_POWER_ROUNDS
#define RLHABC_POWER_ROUNDS 2
#endif
#if RLHABC_POWER_ROUNDS < 2 || RLHABC_POWER_ROUNDS > 4
#error "Set RLHABC_POWER_ROUNDS to 2, 3, or 4"
#endif

namespace power_test {

constexpr size_t cells_per_block = 9;
constexpr int weight_count = WEIGHTS_COUNT / 2;
constexpr int rounds = RLHABC_POWER_ROUNDS;
constexpr int add_variant = 1;
constexpr int diff_variant = RLHABC_POWER_DIFF_VARIANT;
constexpr uint8_t trigger_pin = 2;
constexpr int64_t modulus = 65537LL * 65521LL;
constexpr size_t ciphertext_bytes = static_cast<size_t>(weight_count) * cells_per_block * sizeof(uint32_t);
static_assert(modulus <= UINT32_MAX, "Ciphertext cells must fit in uint32_t");
static_assert(WEIGHTS_COUNT % 2 == 0, "The power benchmark uses exactly half of the weights");

inline void wait_for_rising_edge(uint8_t pin) {
    int last = digitalRead(pin);
    while (true) {
        const int current = digitalRead(pin);
        if (current == HIGH && last == LOW) return;
        last = current;
        delay(1);
    }
}

inline const char* diffusion_name() {
    switch (diff_variant) {
        case 1: return "DM^-1*M*DM";
        case 3: return "M*DM";
        default: return "PSumK";
    }
}

inline bool make_params(rlhabc::RoundParams& params) {
    uint8_t secret_key[32];
    uint8_t nonce[16];
    memset(secret_key, 0x01, sizeof(secret_key));
    memset(nonce, 0x02, sizeof(nonce));
    return rlhabc::generate_round_params(secret_key, sizeof(secret_key), nonce, sizeof(nonce),
                                         rounds, modulus, add_variant, diff_variant, &params);
}

inline rlhabc::mat_t pack_weight(int32_t weight) {
    rlhabc::mat_t block = {{{0}}};
    const uint32_t bits = static_cast<uint32_t>(weight);
    block[0][0] = bits & 0xFF;
    block[0][1] = (bits >> 8) & 0xFF;
    block[0][2] = (bits >> 16) & 0xFF;
    block[1][0] = (bits >> 24) & 0xFF;
    return block;
}

inline uint32_t unpack_weight_bits(const rlhabc::mat_t& block) {
    return static_cast<uint32_t>(block[0][0] & 0xFF) |
           (static_cast<uint32_t>(block[0][1] & 0xFF) << 8) |
           (static_cast<uint32_t>(block[0][2] & 0xFF) << 16) |
           (static_cast<uint32_t>(block[1][0] & 0xFF) << 24);
}

inline uint32_t read_le32(const uint8_t* p) {
    return static_cast<uint32_t>(p[0]) |
           (static_cast<uint32_t>(p[1]) << 8) |
           (static_cast<uint32_t>(p[2]) << 16) |
           (static_cast<uint32_t>(p[3]) << 24);
}

}  // namespace power_test
