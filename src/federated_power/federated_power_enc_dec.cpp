#include <Arduino.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include <limits>

#include <rlhabc.h>
#include <mbedtls/sha256.h>

#include "../main/weights_q.h"

using namespace rlhabc;

static const uint8_t KEY96[12] = {
    0x72, 0x13, 0x25, 0x4B, 0x46, 0x7B, 0x23, 0x18,
    0xE1, 0xE7, 0x25, 0x3F
};

static RLHABC g_cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};
static RoundParams g_params_w;
static bool g_params_ready = false;

static uint32_t g_encrypt_ms = 0;
static uint32_t g_decrypt_ms = 0;
static uint32_t g_total_ms = 0;

constexpr size_t RLHABC_BLOCK_BYTES = 9 * 4;

/* ------------------- Helpers ------------------- */
static inline void write_u32_be(uint8_t* p, uint32_t v) {
    p[0] = (uint8_t)(v >> 24);
    p[1] = (uint8_t)(v >> 16);
    p[2] = (uint8_t)(v >> 8);
    p[3] = (uint8_t)(v);
}

static inline uint32_t read_u32_be(const uint8_t* p) {
    return ((uint32_t)p[0] << 24) |
           ((uint32_t)p[1] << 16) |
           ((uint32_t)p[2] << 8)  |
           (uint32_t)p[3];
}

static void apply_carry(const std::vector<int64_t>& digits, size_t offset, size_t width, std::vector<uint8_t>& out) {
    out.assign(width, 0);
    int64_t carry = 0;
    for (size_t i = 0; i < width; ++i) {
        int64_t total = digits[offset + i] + carry;
        out[i] = static_cast<uint8_t>(total & 0xFF);
        carry = total >> 8;
    }
    // For fixed-width signed integers, discard any final carry (two's complement wrap).
}

static int64_t int_from_le_bytes_signed(const uint8_t* bytes, size_t width) {
    uint64_t u = 0;
    for (size_t i = 0; i < width; ++i)
        u |= static_cast<uint64_t>(bytes[i]) << (8 * i);
    if (width < 8 && (u & (1ULL << (width * 8 - 1))))
        u |= ~((1ULL << (width * 8)) - 1);
    return static_cast<int64_t>(u);
}

static void wait_for_rising_edge(uint8_t pin) {
    int last = digitalRead(pin);
    while (true) {
        int cur = digitalRead(pin);
        if (cur == HIGH && last == LOW) {
            return;
        }
        last = cur;
        delay(1);
    }
}

static void sha256_buf(const uint8_t* in, size_t len, uint8_t out[32]) {
    mbedtls_sha256_context ctx;
    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    if (in && len) mbedtls_sha256_update_ret(&ctx, in, len);
    mbedtls_sha256_finish_ret(&ctx, out);
    mbedtls_sha256_free(&ctx);
}

static void derive_rlhabc_keys(const uint8_t key96[12], uint8_t sk[32], uint8_t nonce[16]) {
    uint8_t h1[32];
    sha256_buf(key96, 12, h1);
    memcpy(sk, h1, 32);

    uint8_t tmp[32 + 5];
    memcpy(tmp, key96, 12);
    memcpy(tmp + 12, "nonce", 5);
    uint8_t h2[32];
    sha256_buf(tmp, 17, h2);
    memcpy(nonce, h2, 16);
}

static bool update_params_from_key() {
    uint8_t sk[32];
    uint8_t nonce[16];
    derive_rlhabc_keys(KEY96, sk, nonce);
    RoundParams params_base;
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               g_cipher.nr, g_cipher.N, g_cipher.add_variant, g_cipher.diff_variant, &params_base)) {
        Serial.println("gen params failed");
        g_params_ready = false;
        return false;
    }

    uint32_t seed = ((uint32_t)sk[0] << 24) |
                    ((uint32_t)sk[1] << 16) |
                    ((uint32_t)sk[2] << 8)  |
                    ((uint32_t)sk[3]);
    XorShift32 rng(seed ? seed : 1);
    auto iv_weights = rand_iv_list(g_cipher.nr, g_cipher.N, rng);

    g_params_w = params_base; g_params_w.IV = iv_weights;

    g_params_ready = true;
    return true;
}

/* ------------------- RLHABC payload format ------------------- */
// Body: weight blocks only, each block is 9 * u32 (big-endian).

static bool build_encrypted_payload(const RLHABC& cipher, std::vector<uint8_t>& out, uint32_t& block_count) {
    const size_t per_block = RLHABC_BLOCK_BYTES;
    block_count = static_cast<uint32_t>(WEIGHTS_COUNT);
    out.assign((size_t)block_count * per_block, 0);

    auto pack_weight = [](int32_t val) -> mat_t {
        mat_t m = {{{0}}};
        uint32_t u = static_cast<uint32_t>(val);
        m[0][0] = u & 0xFF;
        m[0][1] = (u >> 8) & 0xFF;
        m[0][2] = (u >> 16) & 0xFF;
        m[1][0] = (u >> 24) & 0xFF;
        return m;
    };

    size_t pos = 0;
    // Все веса шифруются одинаковыми параметрами, block_index = i.
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        mat_t block = pack_weight(WEIGHTS_Q[i]);
        mat_t enc;
        encrypt_block(block, g_params_w, cipher.N, i, cipher.add_variant, cipher.diff_variant, enc);
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                uint32_t v = (uint32_t)modn(enc[r][c], cipher.N);
                write_u32_be(out.data() + pos, v);
                pos += 4;
            }
        }
        if ((i % 16) == 0) yield();
    }
    return true;
}

static bool decrypt_payload(const RoundParams& params,
                            const RLHABC& cipher, const uint8_t* data, size_t len, size_t blocks_count) {
    if (!data || len < RLHABC_BLOCK_BYTES) return false;
    if (len != blocks_count * RLHABC_BLOCK_BYTES) {
        Serial.println("RX: ciphertext length mismatch");
        return false;
    }
    std::vector<mat_t> dec_blocks;
    dec_blocks.resize(blocks_count);

    size_t pos = 0;
    for (size_t i = 0; i < blocks_count; ++i) {
        mat_t enc = {{{0}}};
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                enc[r][c] = (int64_t)read_u32_be(data + pos);
                pos += 4;
            }
        }
        decrypt_block(enc, params, cipher.N, static_cast<int>(i), cipher.add_variant, cipher.diff_variant, dec_blocks[i]);
        if ((i % 16) == 0) yield();
    }

    if (blocks_count != (size_t)WEIGHTS_COUNT) {
        Serial.printf("RX: block count mismatch (rx=%u expected=%u)\n",
                      (unsigned)blocks_count, (unsigned)WEIGHTS_COUNT);
    }

    size_t count = std::min(blocks_count, (size_t)WEIGHTS_COUNT);
    int printed = 0;
    size_t overflow_count = 0;
    std::vector<int64_t> digits;
    digits.reserve(9);
    std::vector<uint8_t> raw;
    for (size_t i = 0; i < count && printed < 10; ++i) {
        digits.clear();
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                digits.push_back(dec_blocks[i][r][c]);
            }
        }
        apply_carry(digits, 0, 4, raw);
        int64_t iv = int_from_le_bytes_signed(raw.data(), 4);
        int32_t restored = static_cast<int32_t>(iv);
        bool overflow = false;
        int64_t expected64 = 0;
        if (i < (size_t)WEIGHTS_COUNT) {
            expected64 = (int64_t)WEIGHTS_Q[i];
            overflow = (expected64 < (int64_t)std::numeric_limits<int32_t>::min()) ||
                       (expected64 > (int64_t)std::numeric_limits<int32_t>::max());
        }
        Serial.printf("[%04u] restored=%ld\n", (unsigned)i, (long)restored);
        if (overflow) {
            overflow_count++;
            Serial.printf("  OVERFLOW int32: expected=%lld (orig=%ld)\n",
                          (long long)expected64, (long)WEIGHTS_Q[i]);
        }
        printed++;
    }

    // If overflows exist beyond first printed blocks, scan remaining to report them.
    for (size_t i = printed; i < count; ++i) {
        int64_t expected64 = (int64_t)WEIGHTS_Q[i];
        bool overflow = (expected64 < (int64_t)std::numeric_limits<int32_t>::min()) ||
                        (expected64 > (int64_t)std::numeric_limits<int32_t>::max());
        if (overflow) {
            overflow_count++;
            Serial.printf("OVERFLOW int32 at block %u: expected=%lld (orig=%ld)\n",
                          (unsigned)i, (long long)expected64, (long)WEIGHTS_Q[i]);
        }
    }

    if (overflow_count > 0) {
        Serial.printf("INT32 overflow blocks: %u\n", (unsigned)overflow_count);
    }
    Serial.println("RX: weights decrypted");
    return true;
}

void setup() {
    Serial.begin(115200);
    delay(200);

    pinMode(2, INPUT);

    update_params_from_key();
    while (!g_params_ready) {
        delay(10);
    }
}

void loop() {
    // Wait for start pulse on pin 2.
    wait_for_rising_edge(2);
    Serial.println("signal RISE -> start encrypt");

    std::vector<uint8_t> payload;
    uint32_t block_count = 0;
    uint32_t total_start = millis();
    uint32_t enc_start = millis();
    build_encrypted_payload(g_cipher, payload, block_count);
    g_encrypt_ms = millis() - enc_start;

    // Wait for next pulse to start decryption.
    wait_for_rising_edge(2);
    Serial.println("signal RISE -> start decrypt");

    uint32_t dec_start = millis();
    decrypt_payload(g_params_w, g_cipher, payload.data(), payload.size(), block_count);
    g_decrypt_ms = millis() - dec_start;

    g_total_ms = millis() - total_start;
    Serial.printf("Timing: enc=%lu ms | dec=%lu ms | total(enc->wait->dec)=%lu ms\n",
                  (unsigned long)g_encrypt_ms,
                  (unsigned long)g_decrypt_ms,
                  (unsigned long)g_total_ms);
}
