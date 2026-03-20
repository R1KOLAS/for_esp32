// PRESENT-80 Encrypt+Decrypt (signal-driven)

#include <Arduino.h>
#include <cstdint>
#include <vector>

#include "../main/weights_q.h"

/* -------------------- PRESENT-80 -------------------- */

static const uint8_t SBOX[16] = {
    0xC, 0x5, 0x6, 0xB,
    0x9, 0x0, 0xA, 0xD,
    0x3, 0xE, 0xF, 0x8,
    0x4, 0x7, 0x1, 0x2
};

static const uint8_t SBOX_INV[16] = {
    0x5, 0xE, 0xF, 0x8,
    0xC, 0x1, 0x2, 0xD,
    0xB, 0x4, 0x6, 0x3,
    0x0, 0x7, 0x9, 0xA
};

uint64_t round_keys[32];

// 80-bit key schedule: key[0..9]
void present80_key_schedule(const uint8_t *key) {
    uint64_t k_hi = 0;
    uint16_t k_lo = 0;

    for (int i = 0; i < 8; i++) {
        k_hi = (k_hi << 8) | key[i];
    }
    k_lo = ((uint16_t)key[8] << 8) | key[9];

    for (int i = 0; i < 32; i++) {
        round_keys[i] = k_hi;

        uint64_t temp_hi = k_hi;
        uint16_t temp_lo = k_lo;

        k_hi = (temp_hi >> 19) | ((uint64_t)temp_lo << 45) | ((uint64_t)(temp_hi & 0x07) << 61);
        k_lo = (uint16_t)(temp_hi >> 3) & 0xFFFF;

        uint8_t s = (k_hi >> 60) & 0xF;
        k_hi = (k_hi & 0x0FFFFFFFFFFFFFFFULL) | ((uint64_t)SBOX[s] << 60);

        uint8_t counter = (i + 1) & 0x1F;
        k_hi ^= ((uint64_t)(counter >> 1) & 0x0F);
        k_lo ^= (uint16_t)((counter & 0x01) << 15);
    }
}

// Bit permutation
uint64_t present_pbox(uint64_t s) {
    uint64_t t = 0;
    for (int i = 0; i < 64; i++) {
        int pos = (16 * i) % 63;
        if (i == 63) pos = 63;
        t |= ((s >> i) & 1ULL) << pos;
    }
    return t;
}

// Inverse bit permutation
uint64_t present_pbox_inv(uint64_t s) {
    uint64_t t = 0;
    for (int i = 0; i < 64; i++) {
        int pos = (i == 63) ? 63 : (16 * i) % 63;
        t |= ((s >> pos) & 1ULL) << i;
    }
    return t;
}

// Encrypt one block
IRAM_ATTR uint64_t present80_encrypt(uint64_t block) {
    uint64_t state = block;

    for (int i = 0; i < 31; i++) {
        state ^= round_keys[i];

        uint64_t tmp = 0;
        for (int n = 0; n < 16; n++) {
            tmp |= (uint64_t)SBOX[(state >> (n * 4)) & 0xF] << (n * 4);
        }

        state = present_pbox(tmp);
    }

    state ^= round_keys[31];
    return state;
}

// Decrypt one block
IRAM_ATTR uint64_t present80_decrypt(uint64_t block) {
    uint64_t state = block ^ round_keys[31];

    for (int r = 30; r >= 0; r--) {
        state = present_pbox_inv(state);

        uint64_t tmp = 0;
        for (int n = 0; n < 16; n++) {
            tmp |= (uint64_t)SBOX_INV[(state >> (n * 4)) & 0xF] << (n * 4);
        }

        state = tmp ^ round_keys[r];
    }

    return state;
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

static const uint8_t KEY[10] = {0};
static std::vector<uint8_t> g_plain_bytes;
static std::vector<uint8_t> g_dec_bytes;
static std::vector<uint64_t> g_ciphertexts;
static bool g_has_ct = false;
static size_t g_plain_len = 0;
static size_t g_block_count = 0;

static inline void append_le32(std::vector<uint8_t>& out, int32_t v) {
    uint32_t u = (uint32_t)v;
    out.push_back((uint8_t)(u & 0xFF));
    out.push_back((uint8_t)((u >> 8) & 0xFF));
    out.push_back((uint8_t)((u >> 16) & 0xFF));
    out.push_back((uint8_t)((u >> 24) & 0xFF));
}

static inline int32_t read_le32(const uint8_t* p) {
    uint32_t u = (uint32_t)p[0] |
                 ((uint32_t)p[1] << 8) |
                 ((uint32_t)p[2] << 16) |
                 ((uint32_t)p[3] << 24);
    return (int32_t)u;
}

void setup() {
    Serial.begin(115200);
    delay(200);
    pinMode(2, INPUT);

    present80_key_schedule(KEY);
    Serial.println("PRESENT-80 ENC+DEC ready. Waiting for signal...");
}

void loop() {
    wait_for_rising_edge(2);
    Serial.println("signal RISE -> start encrypt");

    if (g_plain_bytes.empty()) {
        g_plain_bytes.reserve((size_t)WEIGHTS_COUNT * 4);
        for (int i = 0; i < WEIGHTS_COUNT; ++i) {
            append_le32(g_plain_bytes, WEIGHTS_Q[i]);
        }
        g_plain_len = g_plain_bytes.size();
        g_block_count = (g_plain_len + 7) / 8;
    }
    if (g_ciphertexts.size() != g_block_count) {
        g_ciphertexts.assign(g_block_count, 0);
    }
    uint32_t total_start = millis();
    uint32_t enc_start = millis();
    for (size_t i = 0; i < g_block_count; ++i) {
        uint64_t block = 0;
        size_t base = i * 8;
        for (size_t j = 0; j < 8; ++j) {
            size_t idx = base + j;
            uint8_t b = (idx < g_plain_len) ? g_plain_bytes[idx] : 0;
            block = (block << 8) | b;
        }
        g_ciphertexts[i] = present80_encrypt(block);
        if ((i % 256) == 0) yield();
    }
    uint32_t enc_ms = millis() - enc_start;
    g_has_ct = true;

    Serial.printf("Encrypted %u blocks in %lu ms\n",
                  (unsigned)g_block_count, (unsigned long)enc_ms);

    wait_for_rising_edge(2);
    Serial.println("signal RISE -> start decrypt");

    if (!g_has_ct) {
        Serial.println("No ciphertext yet");
        return;
    }

    if (g_dec_bytes.size() != g_plain_len) {
        g_dec_bytes.assign(g_plain_len, 0);
    }
    uint32_t dec_start = millis();
    for (size_t i = 0; i < g_block_count; ++i) {
        uint64_t dec = present80_decrypt(g_ciphertexts[i]);
        size_t base = i * 8;
        for (int j = 7; j >= 0; --j) {
            size_t idx = base + (size_t)(7 - j);
            if (idx < g_plain_len) {
                g_dec_bytes[idx] = (uint8_t)((dec >> (j * 8)) & 0xFF);
            }
        }
        if ((i % 256) == 0) yield();
    }
    int printed = 0;
    for (int i = 0; i < WEIGHTS_COUNT && printed < 10; ++i) {
        int32_t restored = read_le32(&g_dec_bytes[(size_t)i * 4]);
        Serial.printf("[%04d] restored=%ld\n", i, (long)restored);
        printed++;
    }
    uint32_t dec_ms = millis() - dec_start;
    uint32_t total_ms = millis() - total_start;

    Serial.printf("Timing: enc=%lu ms | dec=%lu ms | total(enc->wait->dec)=%lu ms\n",
                  (unsigned long)enc_ms, (unsigned long)dec_ms, (unsigned long)total_ms);
}
