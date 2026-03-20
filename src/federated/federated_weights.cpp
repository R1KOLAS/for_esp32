#include <Arduino.h>
#include <WiFi.h>
#include <esp_system.h>
#include "esp_heap_caps.h"
#include <cstdint>
#include <cstring>
#include <vector>
#include <limits>

#include <auth_ecdh.h>
#include <rlhabc.h>
#include <mbedtls/sha256.h>

#include "../main/weights_q.h"

#define TAG "FED_RLHABC"

using namespace rlhabc;

/* ------------------- WiFi / TCP config ------------------- */
constexpr const char* SSID = "";
constexpr const char* PASS = "";
constexpr const char* SERVER_IP = "192.168.4.1";
constexpr uint16_t PORT = 1883;

static const uint8_t MASTER_KEY[] = {
    0x72, 0x13, 0x25, 0x4B, 0x46, 0x7B, 0x23, 0x18,
    0xE1, 0xE7, 0x25, 0x3F, 0x3B, 0x8B, 0x02, 0xAE,
    0xC5, 0x56, 0xFF, 0x9D, 0xAC, 0xBB, 0x73, 0x96,
    0x30, 0xE7, 0x5C, 0x66, 0x7B, 0x1F, 0x32, 0x24
};
constexpr size_t MASTER_KEY_LEN = sizeof(MASTER_KEY);

constexpr uint8_t REKEY_REQUEST = 0x10;
constexpr uint8_t APP_DATA = 0x20;
constexpr uint32_t HS_RETRY_MS = 1000;
constexpr uint32_t HS_TIMEOUT_MS = 5000;

/* ------------------- TCP session / auth ------------------- */
WiFiClient net;
static AuthEcdhConfig g_auth_cfg = {};
static uint8_t g_key96[12];
static uint8_t g_device_id[8];
static bool g_key_ready = false;
static uint32_t g_last_hs_try_ms = 0;

static RLHABC g_cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};
static RoundParams g_params_w;
static RoundParams g_params_c;
static RoundParams g_params_sum;
static bool g_params_ready = false;
static uint8_t g_mac_key[32];

static bool g_sent_once = false;
static bool g_waiting_global = false;
static uint32_t g_last_send_ms = 0;
static uint32_t g_tx_seq = 0;
static uint32_t g_pending_seq = 0;
constexpr uint32_t SEND_PERIOD_MS = 15000;
constexpr uint32_t RESEND_TIMEOUT_MS = 60000;

static bool g_roundtrip_active = false;
static uint32_t g_roundtrip_start_ms = 0;
static uint32_t g_encrypt_ms = 0;
static uint32_t g_decrypt_ms = 0;
static size_t g_last_ct_len = 0;

constexpr size_t RLHABC_BLOCK_BYTES = 9 * 4;
constexpr size_t APP_HDR_LEN = 8 + 4 + 4; // device_id(8) + seq(u32) + block_count(u32)
constexpr size_t APP_MAC_LEN = 32;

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

static bool read_exact(WiFiClient& c, uint8_t* dst, size_t n, uint32_t timeout_ms) {
    size_t got = 0;
    uint32_t t0 = millis();
    while (got < n && (millis() - t0) < timeout_ms) {
        int a = c.available();
        if (a > 0) {
            int r = c.read(dst + got, (int)min((size_t)a, n - got));
            if (r > 0) got += (size_t)r;
        } else {
            yield();
        }
    }
    return got == n;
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

static void derive_mac_key(const uint8_t key96[12], uint8_t out[32]) {
    uint8_t tmp[12 + 3];
    memcpy(tmp, key96, 12);
    memcpy(tmp + 12, "mac", 3);
    sha256_buf(tmp, sizeof(tmp), out);
}

static void hmac_sha256_2(const uint8_t* key, size_t key_len,
                          const uint8_t* msg1, size_t len1,
                          const uint8_t* msg2, size_t len2,
                          uint8_t out[32]) {
    uint8_t k0[64];
    memset(k0, 0, sizeof(k0));
    if (key_len > 64) {
        sha256_buf(key, key_len, k0);
        key_len = 32;
    } else {
        memcpy(k0, key, key_len);
    }

    uint8_t ipad[64], opad[64];
    for (size_t i = 0; i < 64; ++i) {
        ipad[i] = k0[i] ^ 0x36;
        opad[i] = k0[i] ^ 0x5c;
    }

    uint8_t inner[32];
    mbedtls_sha256_context ctx;
    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    mbedtls_sha256_update_ret(&ctx, ipad, 64);
    if (msg1 && len1) mbedtls_sha256_update_ret(&ctx, msg1, len1);
    if (msg2 && len2) mbedtls_sha256_update_ret(&ctx, msg2, len2);
    mbedtls_sha256_finish_ret(&ctx, inner);
    mbedtls_sha256_free(&ctx);

    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    mbedtls_sha256_update_ret(&ctx, opad, 64);
    mbedtls_sha256_update_ret(&ctx, inner, 32);
    mbedtls_sha256_finish_ret(&ctx, out);
    mbedtls_sha256_free(&ctx);
}

static bool update_params_from_session() {
    uint8_t sk[32];
    uint8_t nonce[16];
    derive_rlhabc_keys(g_key96, sk, nonce);
    derive_mac_key(g_key96, g_mac_key);
    RoundParams params_base;
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               g_cipher.nr, g_cipher.N, g_cipher.add_variant, g_cipher.diff_variant, &params_base)) {
        Serial.println("gen params failed");
        g_params_ready = false;
        return false;
    }

    // Один IV-набор для всех весов. Для суммы (C + C) нужен IV_sum = IV + IV (mod N).
    uint32_t seed = ((uint32_t)sk[0] << 24) |
                    ((uint32_t)sk[1] << 16) |
                    ((uint32_t)sk[2] << 8)  |
                    ((uint32_t)sk[3]);
    XorShift32 rng(seed ? seed : 1);
    auto iv_weights = rand_iv_list(g_cipher.nr, g_cipher.N, rng);

    auto iv_sum = iv_weights;
    for (int r = 0; r < g_cipher.nr + 1; ++r) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                iv_sum[r][i][j] = modn(iv_weights[r][i][j] + iv_weights[r][i][j], g_cipher.N);
            }
        }
    }

    g_params_w = params_base; g_params_w.IV = iv_weights;
    g_params_sum = params_base; g_params_sum.IV = iv_sum;
    g_params_c = g_params_w;

    g_params_ready = true;
    return true;
}

static bool connect_session() {
    if (net.connected()) return true;
    net.stop();
    return net.connect(SERVER_IP, PORT);
}

static bool run_handshake() {
    if (!connect_session()) {
        Serial.println("[HS] TCP connect failed");
        g_key_ready = false;
        return false;
    }

    g_auth_cfg.client = &net;
    AuthEcdhError err = auth_ecdh_handshake(&g_auth_cfg, g_key96, g_device_id);
    if (err != AUTH_ECDH_OK) {
        Serial.printf("[HS] FAILED: %s\n", auth_ecdh_error_str(err));
        g_key_ready = false;
        return false;
    }

    g_key_ready = true;
    Serial.printf("[HS] device_id:%02X %02X %02X %02X %02X %02X %02X %02X\n",
                  g_device_id[0], g_device_id[1], g_device_id[2], g_device_id[3],
                  g_device_id[4], g_device_id[5], g_device_id[6], g_device_id[7]);
    Serial.println("[HS] DONE");
    update_params_from_session();
    return true;
}

static bool ensure_session() {
    if (net.connected() && g_key_ready) return true;
    uint32_t now = millis();
    if (now - g_last_hs_try_ms < HS_RETRY_MS) return false;
    g_last_hs_try_ms = now;
    return run_handshake();
}

/* ------------------- RLHABC payload format ------------------- */
// Header: device_id(8) | seq(u32 BE) | block_count(u32 BE)
// Body: weight blocks only, each block is 9 * u32 (big-endian).
// The server doubles each block (C + C) element-wise.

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
            expected64 = 2LL * (int64_t)WEIGHTS_Q[i];
            overflow = (expected64 < (int64_t)std::numeric_limits<int32_t>::min()) ||
                       (expected64 > (int64_t)std::numeric_limits<int32_t>::max());
        }
        Serial.printf("[%04u] restored=%ld\n", (unsigned)i, (long)restored);
        if (overflow) {
            overflow_count++;
            Serial.printf("  OVERFLOW int32: expected=%lld (2*orig=%ld)\n",
                          (long long)expected64, (long)WEIGHTS_Q[i]);
        }
        printed++;
    }

    // If overflows exist beyond first printed blocks, scan remaining to report them.
    for (size_t i = printed; i < count; ++i) {
        int64_t expected64 = 2LL * (int64_t)WEIGHTS_Q[i];
        bool overflow = (expected64 < (int64_t)std::numeric_limits<int32_t>::min()) ||
                        (expected64 > (int64_t)std::numeric_limits<int32_t>::max());
        if (overflow) {
            overflow_count++;
            Serial.printf("OVERFLOW int32 at block %u: expected=%lld (2*orig=%ld)\n",
                          (unsigned)i, (long long)expected64, (long)WEIGHTS_Q[i]);
        }
    }

    if (overflow_count > 0) {
        Serial.printf("INT32 overflow blocks: %u\n", (unsigned)overflow_count);
    }
    Serial.println("RX: weights decrypted (each block doubled by server)");
    return true;
}

static bool send_payload(const uint8_t* data, size_t len, uint32_t block_count, uint32_t seq) {
    if (!ensure_session()) return false;
    uint8_t type = APP_DATA;
    uint8_t len_be[4];
    uint8_t mac[APP_MAC_LEN];

    std::vector<uint8_t> hdr(APP_HDR_LEN);
    memcpy(hdr.data(), g_device_id, 8);
    write_u32_be(hdr.data() + 8, seq);
    write_u32_be(hdr.data() + 12, block_count);

    hmac_sha256_2(g_mac_key, sizeof(g_mac_key), hdr.data(), hdr.size(), data, len, mac);

    write_u32_be(len_be, (uint32_t)(hdr.size() + len + sizeof(mac)));

    size_t w1 = net.write(&type, 1);
    size_t w2 = net.write(len_be, 4);
    size_t w3 = net.write(hdr.data(), hdr.size());
    size_t w4 = net.write(data, len);
    size_t w5 = net.write(mac, sizeof(mac));

    if (w1 != 1 || w2 != 4 || w3 != hdr.size() || w4 != len || w5 != sizeof(mac)) {
        Serial.println("TX failed");
        return false;
    }
    Serial.printf("TX: sent %u bytes (seq=%u)\n", (unsigned)(hdr.size() + len + sizeof(mac)), (unsigned)seq);
    return true;
}

/* ------------------- RX state machine ------------------- */
enum RxState : uint8_t { RX_WAIT_TYPE = 0, RX_WAIT_LEN, RX_WAIT_PAYLOAD };

static RxState g_rx_state = RX_WAIT_TYPE;
static uint8_t g_rx_len_buf[4];
static uint8_t g_rx_len_pos = 0;
static uint32_t g_rx_payload_len = 0;
static uint8_t* g_rx_payload = nullptr;
static uint32_t g_rx_payload_pos = 0;

constexpr uint32_t RX_MAX = 1024 * 1024;

static void reset_rx_state() {
    if (g_rx_payload) {
        heap_caps_free(g_rx_payload);
        g_rx_payload = nullptr;
    }
    g_rx_state = RX_WAIT_TYPE;
    g_rx_len_pos = 0;
    g_rx_payload_len = 0;
    g_rx_payload_pos = 0;
}

static void rx_pump() {
    while (net.connected() && net.available() > 0) {
        int b = net.read();
        if (b < 0) return;
        uint8_t byte = (uint8_t)b;

        switch (g_rx_state) {
            case RX_WAIT_TYPE:
                if (byte == REKEY_REQUEST) {
                    Serial.println("[HS] REKEY_REQUEST");
                    g_key_ready = false;
                    run_handshake();
                    reset_rx_state();
                    return;
                }
                if (byte == APP_DATA) {
                    g_rx_state = RX_WAIT_LEN;
                    g_rx_len_pos = 0;
                } else {
                    Serial.printf("RX unknown type: 0x%02X\n", byte);
                }
                break;

            case RX_WAIT_LEN:
                g_rx_len_buf[g_rx_len_pos++] = byte;
                if (g_rx_len_pos == 4) {
                    g_rx_payload_len = read_u32_be(g_rx_len_buf);
                    if (g_rx_payload_len == 0 || g_rx_payload_len > RX_MAX) {
                        Serial.printf("RX bad length: %u\n", (unsigned)g_rx_payload_len);
                        net.stop();
                        reset_rx_state();
                        return;
                    }
                    g_rx_payload_pos = 0;
                    g_rx_payload = (uint8_t*)heap_caps_malloc(g_rx_payload_len, MALLOC_CAP_SPIRAM);
                    if (!g_rx_payload) {
                        Serial.println("RX payload malloc failed");
                    }
                    g_rx_state = RX_WAIT_PAYLOAD;
                }
                break;

            case RX_WAIT_PAYLOAD:
                if (g_rx_payload && g_rx_payload_pos < g_rx_payload_len) {
                    g_rx_payload[g_rx_payload_pos] = byte;
                }
                g_rx_payload_pos++;
                if (g_rx_payload_pos >= g_rx_payload_len) {
                    if (g_rx_payload) {
                        if (g_rx_payload_len < 32) {
                            Serial.println("RX: payload too short for HMAC");
                            heap_caps_free(g_rx_payload);
                            g_rx_payload = nullptr;
                            g_rx_state = RX_WAIT_TYPE;
                            return;
                        }
                        if (g_rx_payload_len < (APP_HDR_LEN + APP_MAC_LEN)) {
                            Serial.println("RX: payload too short for header+HMAC");
                            heap_caps_free(g_rx_payload);
                            g_rx_payload = nullptr;
                            g_rx_state = RX_WAIT_TYPE;
                            return;
                        }

                        uint8_t* hdr = g_rx_payload;
                        uint32_t rx_seq = read_u32_be(hdr + 8);
                        uint32_t rx_block_count = read_u32_be(hdr + 12);
                        if (memcmp(hdr, g_device_id, 8) != 0) {
                            Serial.println("RX: device_id mismatch");
                            heap_caps_free(g_rx_payload);
                            g_rx_payload = nullptr;
                            g_rx_state = RX_WAIT_TYPE;
                            return;
                        }
                        if (rx_block_count == 0 || rx_block_count > (uint32_t)WEIGHTS_COUNT) {
                            Serial.println("RX: bad block_count");
                            heap_caps_free(g_rx_payload);
                            g_rx_payload = nullptr;
                            g_rx_state = RX_WAIT_TYPE;
                            return;
                        }

                        size_t ct_len = g_rx_payload_len - APP_HDR_LEN - APP_MAC_LEN;
                        g_last_ct_len = ct_len;
                        uint8_t* ct = g_rx_payload + APP_HDR_LEN;
                        uint8_t* rx_mac = g_rx_payload + APP_HDR_LEN + ct_len;
                        uint8_t calc_mac[APP_MAC_LEN];
                        hmac_sha256_2(g_mac_key, sizeof(g_mac_key), hdr, APP_HDR_LEN, ct, ct_len, calc_mac);
                        if (memcmp(calc_mac, rx_mac, 32) != 0) {
                            Serial.println("RX: HMAC mismatch");
                            heap_caps_free(g_rx_payload);
                            g_rx_payload = nullptr;
                            g_rx_state = RX_WAIT_TYPE;
                            return;
                        }

                        if (g_waiting_global && rx_seq != g_pending_seq) {
                            Serial.printf("RX: unexpected seq (got=%u ожидаем=%u)\n",
                                          (unsigned)rx_seq, (unsigned)g_pending_seq);
                        }
                        uint32_t dec_start = millis();
                        bool ok = decrypt_payload(g_params_sum, g_cipher, ct, ct_len, rx_block_count);
                        g_decrypt_ms = millis() - dec_start;
                        if (ok) {
                            g_waiting_global = false;
                            if (g_roundtrip_active) {
                                uint32_t total_ms = millis() - g_roundtrip_start_ms;
                                double payload_bytes = (double)(APP_HDR_LEN + g_last_ct_len + APP_MAC_LEN);
                                double throughput_kbps = (total_ms > 0)
                                    ? (payload_bytes * 1000.0 / (double)total_ms) / 1024.0
                                    : 0.0;
                                Serial.printf("Timing: encrypt=%lu ms | decrypt=%lu ms | total(enc->rx->dec)=%lu ms | throughput=%.2f KB/s\n",
                                              (unsigned long)g_encrypt_ms, (unsigned long)g_decrypt_ms,
                                              (unsigned long)total_ms, throughput_kbps);
                                g_roundtrip_active = false;
                            }
                        }
                        heap_caps_free(g_rx_payload);
                        g_rx_payload = nullptr;
                    }
                    g_rx_state = RX_WAIT_TYPE;
                }
                break;
        }
    }
}

void setup() {
    Serial.begin(115200);
    delay(200);

    WiFi.begin(SSID, PASS);
    while (WiFi.status() != WL_CONNECTED) { Serial.print('.'); delay(400); }
    Serial.println("\nWi-Fi OK");

    g_auth_cfg.server_ip = SERVER_IP;
    g_auth_cfg.port = PORT;
    g_auth_cfg.master_key = MASTER_KEY;
    g_auth_cfg.master_key_len = MASTER_KEY_LEN;
    g_auth_cfg.io_timeout_ms = HS_TIMEOUT_MS;
    g_auth_cfg.device_id = nullptr;
    g_auth_cfg.client = &net;

    run_handshake();
}

void loop() {
    if (!ensure_session() || !g_params_ready) {
        delay(10);
        return;
    }

    rx_pump();

    unsigned long now = millis();
    if (!g_sent_once && !g_waiting_global && (now - g_last_send_ms >= SEND_PERIOD_MS)) {
        std::vector<uint8_t> payload;
        uint32_t block_count = 0;
        pinMode(2, INPUT);
        while (digitalRead(2) == LOW) { delay(1); }
        g_roundtrip_start_ms = millis();
        g_roundtrip_active = true;
        uint32_t enc_start = millis();
        build_encrypted_payload(g_cipher, payload, block_count);
        g_encrypt_ms = millis() - enc_start;

        uint32_t seq = ++g_tx_seq;
        g_pending_seq = seq;
        bool sent = send_payload(payload.data(), payload.size(), block_count, seq);
        g_last_send_ms = now;
        if (sent) {
            g_waiting_global = true;
            g_sent_once = true;
        } else {
            g_roundtrip_active = false;
        }
    }

    delay(5);
}
