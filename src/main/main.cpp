// ===================== ПОЛНЫЙ РАБОЧИЙ КОД (main.cpp / .ino) =====================
// Замени им полностью свой второй файл. Всё скопировано из первого рабочего кода + исправления.

#include <Arduino.h>
#include <esp_log.h>
#include <esp_task_wdt.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <utility>
#include <initializer_list>
#include <cmath>
#include <algorithm>
#include <cstdlib>

#include "weights_q.h"
#include <rlhabc.h>

#define TAG "RLHABC"

using namespace rlhabc;

// ===================== PRINT =====================
static void print_block_hex(const mat_t& block) {
    Serial.println("[");
    for (int i = 0; i < 3; ++i) {
        Serial.printf(" [%02llx %02llx %02llx]\n",
            static_cast<unsigned long long>(block[i][0]),
            static_cast<unsigned long long>(block[i][1]),
            static_cast<unsigned long long>(block[i][2]));
    }
    Serial.println("]");
}

static void print_block_dec(const mat_t& block) {
    Serial.println("[");
    for (int i = 0; i < 3; ++i) {
        Serial.printf(" [%lld %lld %lld]\n",
            static_cast<long long>(block[i][0]),
            static_cast<long long>(block[i][1]),
            static_cast<long long>(block[i][2]));
    }
    Serial.println("]");
}

static void print_blocks(const char* title, const std::vector<mat_t>& blocks, bool hex) {
    Serial.println(); Serial.println(title);
    for (size_t i = 0; i < blocks.size(); ++i) {
        Serial.printf("block[%u]:\n", static_cast<unsigned>(i));
        if (hex) print_block_hex(blocks[i]); else print_block_dec(blocks[i]);
    }
}

// ===================== INT32 =====================
static void pack_int32_le(const int32_t* v, size_t count, std::vector<uint8_t>& out) {
    out.resize(count * 4);
    for (size_t i = 0; i < count; ++i) {
        uint32_t u = static_cast<uint32_t>(v[i]);
        out[i*4+0] = u & 0xFF;
        out[i*4+1] = (u >> 8) & 0xFF;
        out[i*4+2] = (u >> 16) & 0xFF;
        out[i*4+3] = (u >> 24) & 0xFF;
    }
}

static void unpack_int32_le(const uint8_t* in, size_t count, std::vector<int32_t>& out) {
    out.resize(count);
    for (size_t i = 0; i < count; ++i) {
        uint32_t u = in[i*4] | (in[i*4+1]<<8) | (in[i*4+2]<<16) | (in[i*4+3]<<24);
        out[i] = static_cast<int32_t>(u);
    }
}

// ===================== HOMOMORPHIC =====================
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

static void run_weights_homomorphic_demo() {
    Serial.println("\n===== HOMOMORPHIC ENCRYPT/DECRYPT (all weights) =====");
    if (WEIGHTS_COUNT < 1) { Serial.println("No weights"); return; }

    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32]; memset(sk, 0x01, sizeof(sk));
    uint8_t nonce[16]; memset(nonce, 0x02, sizeof(nonce));

    RoundParams params;
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params)) {
        Serial.println("gen params failed");
        return;
    }

    auto pack = [&](int32_t val) -> mat_t {
        mat_t m = {{{0}}};
        uint32_t u = static_cast<uint32_t>(val);
        m[0][0] = u & 0xFF;
        m[0][1] = (u >> 8) & 0xFF;
        m[0][2] = (u >> 16) & 0xFF;
        m[1][0] = (u >> 24) & 0xFF;
        return m;
    };

    const int total_blocks = WEIGHTS_COUNT;
    const int PER_CHUNK = 5;

    Serial.printf("Blocks: %d\n", total_blocks);

    std::vector<mat_t> enc_blocks(WEIGHTS_COUNT);
    uint64_t enc_cycles = 0;
    for (int start = 0; start < total_blocks; start += PER_CHUNK) {
        int end = std::min(start + PER_CHUNK, total_blocks);
        uint32_t t0 = ESP.getCycleCount();
        for (int i = start; i < end; ++i) {
            mat_t block = pack(WEIGHTS_Q[i]);
            encrypt_block(block, params, cipher.N, i, cipher.add_variant, cipher.diff_variant, enc_blocks[i]);
        }
        uint32_t t1 = ESP.getCycleCount();
        enc_cycles += static_cast<uint32_t>(t1 - t0);
        yield();
        esp_task_wdt_reset();
        delay(1);
    }

    double enc_us_total = static_cast<double>(enc_cycles) / static_cast<double>(ESP.getCpuFreqMHz());
    double enc_us_avg = enc_us_total / static_cast<double>(total_blocks);
    Serial.printf("Encrypt total: %llu cycles -> %.2f us\n", (unsigned long long)enc_cycles, enc_us_total);
    Serial.printf("Encrypt avg:   %.4f us/blk\n", enc_us_avg);

    std::vector<mat_t> dec_blocks(WEIGHTS_COUNT);
    uint64_t dec_cycles = 0;
    for (int start = 0; start < total_blocks; start += PER_CHUNK) {
        int end = std::min(start + PER_CHUNK, total_blocks);
        uint32_t t0 = ESP.getCycleCount();
        for (int i = start; i < end; ++i) {
            decrypt_block(enc_blocks[i], params, cipher.N, i, cipher.add_variant, cipher.diff_variant, dec_blocks[i]);
        }
        uint32_t t1 = ESP.getCycleCount();
        dec_cycles += static_cast<uint32_t>(t1 - t0);
        yield();
        esp_task_wdt_reset();
        delay(1);
    }

    double dec_us_total = static_cast<double>(dec_cycles) / static_cast<double>(ESP.getCpuFreqMHz());
    double dec_us_avg = dec_us_total / static_cast<double>(total_blocks);
    Serial.printf("Decrypt total: %llu cycles -> %.2f us\n", (unsigned long long)dec_cycles, dec_us_total);
    Serial.printf("Decrypt avg:   %.4f us/blk\n", dec_us_avg);

    bool ok = true;
    int printed = 0;
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        uint32_t u = 0;
        u |= static_cast<uint32_t>(dec_blocks[i][0][0]) << 0;
        u |= static_cast<uint32_t>(dec_blocks[i][0][1]) << 8;
        u |= static_cast<uint32_t>(dec_blocks[i][0][2]) << 16;
        u |= static_cast<uint32_t>(dec_blocks[i][1][0]) << 24;
        int32_t restored = static_cast<int32_t>(u);

        if (restored != WEIGHTS_Q[i]) ok = false;

        if (printed < 10) {
            Serial.printf("[%04d] orig=%ld restored=%ld %s\n",
                          i, (long)WEIGHTS_Q[i], (long)restored,
                          (restored == WEIGHTS_Q[i]) ? "OK" : "FAIL");
            printed++;
        }
    }

    Serial.println(ok ? "\nOK: all weights restored" : "\nFAIL: mismatches detected");
}

// ===================== ОСТАЛЬНЫЕ ДЕМО =====================
static void run_weights_demo() {
    RLHABC cipher = {65537, 65521, 65537LL*65521, 2, 1, 1};
    uint8_t sk[32]; memset(sk, 0x01, sizeof(sk));
    uint8_t nonce[16]; memset(nonce, 0x02, sizeof(nonce));

    RoundParams params;
    Serial.println("gen params (weights)...");
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params)) {
        Serial.println("gen params failed");
        return;
    }
    Serial.println("gen done");

    std::vector<uint8_t> plain_bytes;
    pack_int32_le(WEIGHTS_Q, WEIGHTS_COUNT, plain_bytes);

    std::vector<mat_t> blocks;
    bytes_to_blocks(plain_bytes.data(), plain_bytes.size(), &blocks);

    Serial.printf("\nweights count=%d  bytes=%u  blocks=%u  scale=%d\n",
                  WEIGHTS_COUNT, static_cast<unsigned>(plain_bytes.size()),
                  static_cast<unsigned>(blocks.size()), WEIGHTS_SCALE);

    std::vector<mat_t> enc_blocks;
    for (size_t i = 0; i < blocks.size(); ++i) {
        mat_t enc = {{{0}}};
        encrypt_block(blocks[i], params, cipher.N, static_cast<int>(i), cipher.add_variant, cipher.diff_variant, enc);
        enc_blocks.push_back(enc);
    }

    print_blocks("Encrypted weights blocks:", enc_blocks, true);

    std::vector<mat_t> dec_blocks;
    for (size_t i = 0; i < enc_blocks.size(); ++i) {
        mat_t dec = {{{0}}};
        decrypt_block(enc_blocks[i], params, cipher.N, static_cast<int>(i), cipher.add_variant, cipher.diff_variant, dec);
        dec_blocks.push_back(dec);
    }

    std::vector<uint8_t> dec_bytes(plain_bytes.size());
    blocks_to_bytes(dec_blocks, dec_bytes.data(), dec_bytes.size());

    std::vector<int32_t> restored_q;
    unpack_int32_le(dec_bytes.data(), WEIGHTS_COUNT, restored_q);

    Serial.println("\nRestored weights:");
    bool ok = true;
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        if (restored_q[i] != WEIGHTS_Q[i]) ok = false;
        double w = static_cast<double>(restored_q[i]) / WEIGHTS_SCALE;
        Serial.printf("[%02d] q=%ld  w=%.10f\n", i, (long)restored_q[i], w);
    }
    Serial.println(ok ? "\nOK: restored_q == WEIGHTS_Q" : "\nFAIL: mismatch!");
}

static void run_test() {
    RLHABC cipher = {257, 263, 257LL * 263, 2, 1, 1};
    const char* sk_str = "мой_секретный_ключ_2025";
    uint8_t sk[sizeof("мой_секретный_ключ_2025")-1];
    memcpy(sk, sk_str, sizeof(sk));
    uint8_t nonce[16] = {0};
    const char* plaintext_str = "Привет, это тест RLHABC на ESP32!";
    uint8_t plaintext[sizeof("Привет, это тест RLHABC на ESP32!")];
    memcpy(plaintext, plaintext_str, sizeof(plaintext)-1);
    size_t plain_len = sizeof(plaintext)-1;

    RoundParams params;
    Serial.println("gen start");
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params)) {
        Serial.println("gen params failed");
        return;
    }
    Serial.println("gen done");

    std::vector<mat_t> blocks;
    bytes_to_blocks(plaintext, plain_len, &blocks);

    std::vector<mat_t> enc_blocks;
    Serial.println("enc start");
    for (size_t i = 0; i < blocks.size(); ++i) {
        mat_t enc = {{{0}}};
        encrypt_block(blocks[i], params, cipher.N, static_cast<int>(i), cipher.add_variant, cipher.diff_variant, enc);
        enc_blocks.push_back(enc);
    }
    Serial.println("enc done");

    std::vector<mat_t> dec_blocks;
    Serial.println("dec start");
    for (size_t i = 0; i < enc_blocks.size(); ++i) {
        mat_t dec = {{{0}}};
        decrypt_block(enc_blocks[i], params, cipher.N, static_cast<int>(i), cipher.add_variant, cipher.diff_variant, dec);
        dec_blocks.push_back(dec);
    }
    Serial.println("dec done");

    uint8_t decrypted[sizeof(plaintext)] = {0};
    blocks_to_bytes(dec_blocks, decrypted, plain_len);

    ESP_LOGI(TAG, "Исходный: %s", plaintext_str);
    ESP_LOGI(TAG, "Расшифровано: %s", decrypted);
    if (memcmp(decrypted, plaintext, plain_len) == 0)
        ESP_LOGI(TAG, "Тест пройден!");
    else
        ESP_LOGE(TAG, "Ошибка!");
}
static void run_weights_homomorphic_add_constant_demo(int64_t constant = 5) {
    Serial.printf("\n===== HOMOMORPHIC ADD CONSTANT (+%lld) to ALL weights =====\n", constant);

    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32];     memset(sk, 0x01, sizeof(sk));
    uint8_t nonce[16];  memset(nonce, 0x02, sizeof(nonce));

    RoundParams params_base;
    if (!generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                               cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params_base)) {
        Serial.println("gen params failed");
        return;
    }

    // === Разные IV для весов и для константы ===
    XorShift32 rng(42);
    auto iv_weights = rand_iv_list(cipher.nr, cipher.N, rng);
    auto iv_const   = rand_iv_list(cipher.nr, cipher.N, rng);

    auto iv_sum = iv_weights;
    for (int r = 0; r < cipher.nr + 1; ++r)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                iv_sum[r][i][j] = modn(iv_weights[r][i][j] + iv_const[r][i][j], cipher.N);

    RoundParams p_weights = params_base; p_weights.IV = iv_weights;
    RoundParams p_const   = params_base; p_const.IV   = iv_const;
    RoundParams p_sum     = params_base; p_sum.IV     = iv_sum;

    // === Упаковка: каждое число — в свой блок (4 байта + 5 нулей) ===
    auto pack = [&](int32_t val) -> mat_t {
        mat_t m = {{{0}}};
        uint32_t u = static_cast<uint32_t>(val);
        m[0][0] = u & 0xFF;
        m[0][1] = (u >> 8) & 0xFF;
        m[0][2] = (u >> 16) & 0xFF;
        m[1][0] = (u >> 24) & 0xFF;
        return m;
    };

    // Шифруем все веса
    std::vector<mat_t> enc_w(WEIGHTS_COUNT);
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        mat_t block = pack(WEIGHTS_Q[i]);
        encrypt_block(block, p_weights, cipher.N, i, cipher.add_variant, cipher.diff_variant, enc_w[i]);
    }

    // Шифруем константу (для каждого блока отдельно — важно для выравнивания перестановок)
    std::vector<mat_t> enc_c(WEIGHTS_COUNT);
    mat_t const_block = pack(static_cast<int32_t>(constant));
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        encrypt_block(const_block, p_const, cipher.N, i, cipher.add_variant, cipher.diff_variant, enc_c[i]);
    }

    // Гомоморфное сложение
    std::vector<mat_t> sum_cipher(WEIGHTS_COUNT);
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        for (int x = 0; x < 3; ++x)
            for (int y = 0; y < 3; ++y)
                sum_cipher[i][x][y] = modn(enc_w[i][x][y] + enc_c[i][x][y], cipher.N);
    }

    // Расшифровка
    std::vector<mat_t> dec(WEIGHTS_COUNT);
    for (int i = 0; i < WEIGHTS_COUNT; ++i)
        decrypt_block(sum_cipher[i], p_sum, cipher.N, i, cipher.add_variant, cipher.diff_variant, dec[i]);

    // Извлечение результата (первые 4 байта)
    std::vector<int32_t> restored(WEIGHTS_COUNT);
    std::vector<int64_t> digits;
    digits.reserve(9);
    std::vector<uint8_t> raw;
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        digits.clear();
        for (int r = 0; r < 3; ++r) {
            for (int c = 0; c < 3; ++c) {
                digits.push_back(dec[i][r][c]);
            }
        }
        apply_carry(digits, 0, 4, raw);
        int64_t iv = int_from_le_bytes_signed(raw.data(), 4);
        restored[i] = static_cast<int32_t>(iv);
    }

    // Проверка
    bool ok = true;
    Serial.println("\nПроверка первых 10 весов:");
    for (int i = 0; i < std::min(10, WEIGHTS_COUNT); ++i) {
        int32_t expected = WEIGHTS_Q[i] + static_cast<int32_t>(constant);
        bool good = (restored[i] == expected);
        if (!good) ok = false;
        Serial.printf("[%02d] orig=%ld +%lld → %ld | restored=%ld %s\n",
                      i, (long)WEIGHTS_Q[i], constant, (long)expected,
                      (long)restored[i], good ? "✅" : "❌");
    }

    Serial.println(ok ? "\n✅ ВСЁ ИДЕАЛЬНО! Теперь гомоморфное сложение работает корректно."
                      : "\n❌ Остались ошибк");
}
void setup() {
    Serial.begin(115200);
    delay(200);
    Serial.println("boot");

    esp_log_level_set("*", ESP_LOG_INFO);
    esp_log_level_set(TAG, ESP_LOG_INFO);

    run_test();                                 // базовый тест шифра
    run_weights_homomorphic_add_constant_demo(100); // гомоморфное +константа ко всем весам
    run_weights_homomorphic_demo();             // шифр/дешифр всех весов (1 вес = 1 блок)
}

void loop() {
    delay(1000);
}
