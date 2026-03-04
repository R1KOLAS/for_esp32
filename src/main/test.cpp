// ===================== ПОЛНЫЙ РАБОЧИЙ КОД (main.cpp / .ino) =====================
// Замени им полностью свой второй файл. Всё скопировано из первого рабочего кода + исправления.

#include <Arduino.h>
#include <esp_log.h>
#include <mbedtls/sha256.h>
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

#define TAG "RLHABC"

using mat_t = std::array<std::array<int64_t, 3>, 3>;
using perm_t = std::array<int64_t, 9>;
using mat_list_t = std::vector<mat_t>;
using perm_list_t = std::vector<perm_t>;

struct RoundParams {
    mat_list_t RK;
    mat_list_t IV;
    perm_list_t PI_perm;
    std::vector<std::vector<mat_t>> DM;
};

struct RLHABC {
    int64_t p, q, N;
    int nr, add_variant, diff_variant;
};

// ===================== MATH =====================
int64_t gcd(int64_t a, int64_t b) {
    a = std::abs(a); b = std::abs(b);
    while (b != 0) { int64_t t = b; b = a % b; a = t; }
    return a;
}

static inline int64_t modn(int64_t a, int64_t n) {
    int64_t r = a % n; if (r < 0) r += n; return r;
}

// БЕЗОПАСНЫЙ mul_mod — работает на ESP32 без __int128
static inline int64_t mul_mod(int64_t a, int64_t b, int64_t n) {
    a = modn(a, n); b = modn(b, n);
    int64_t res = 0;
    while (b > 0) {
        if (b & 1) res = modn(res + a, n);
        a = modn(a * 2, n);
        b >>= 1;
    }
    return res;
}

int64_t egcd(int64_t a, int64_t b, int64_t* x, int64_t* y) {
    if (a == 0) { *x = 0; *y = 1; return b; }
    int64_t x1, y1;
    int64_t g = egcd(b % a, a, &x1, &y1);
    *x = y1 - (b / a) * x1; *y = x1;
    return g;
}

int64_t modinv(int64_t a, int64_t n) {
    a = modn(a, n);
    int64_t x, y;
    if (egcd(a, n, &x, &y) != 1) return -1;
    return modn(x, n);
}

// ===================== MATRIX OPS =====================
void matmul_mod(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            int64_t s = 0;
            for (int k = 0; k < 3; ++k)
                s = modn(s + mul_mod(A[i][k], B[k][j], n), n);
            out[i][j] = s;
        }
    }
}

int64_t det_3x3_mod(const mat_t& A, int64_t n) {
    int64_t a = A[0][0], b = A[0][1], c = A[0][2];
    int64_t d = A[1][0], e = A[1][1], f = A[1][2];
    int64_t g = A[2][0], h = A[2][1], i_var = A[2][2];
    int64_t term1 = mul_mod(a, modn(mul_mod(e, i_var, n) - mul_mod(f, h, n), n), n);
    int64_t term2 = mul_mod(b, modn(mul_mod(d, i_var, n) - mul_mod(f, g, n), n), n);
    int64_t term3 = mul_mod(c, modn(mul_mod(d, h, n) - mul_mod(e, g, n), n), n);
    return modn(term1 - term2 + term3, n);
}

void inv_3x3_mod(const mat_t& A, mat_t& out, int64_t n) {
    int64_t a = A[0][0], b = A[0][1], c = A[0][2];
    int64_t d = A[1][0], e = A[1][1], f = A[1][2];
    int64_t g = A[2][0], h = A[2][1], i_var = A[2][2];

    int64_t c00 = modn(mul_mod(e, i_var, n) - mul_mod(f, h, n), n);
    int64_t c01 = modn(-(mul_mod(d, i_var, n) - mul_mod(f, g, n)), n);
    int64_t c02 = modn(mul_mod(d, h, n) - mul_mod(e, g, n), n);
    int64_t c10 = modn(-(mul_mod(b, i_var, n) - mul_mod(c, h, n)), n);
    int64_t c11 = modn(mul_mod(a, i_var, n) - mul_mod(c, g, n), n);
    int64_t c12 = modn(-(mul_mod(a, h, n) - mul_mod(b, g, n)), n);
    int64_t c20 = modn(mul_mod(b, f, n) - mul_mod(c, e, n), n);
    int64_t c21 = modn(-(mul_mod(a, f, n) - mul_mod(c, d, n)), n);
    int64_t c22 = modn(mul_mod(a, e, n) - mul_mod(b, d, n), n);

    int64_t det = modn(mul_mod(a, c00, n) + mul_mod(b, c01, n) + mul_mod(c, c02, n), n);
    int64_t det_inv = modinv(det, n);

    mat_t adj;
    adj[0] = {c00, c10, c20};
    adj[1] = {c01, c11, c21};
    adj[2] = {c02, c12, c22};

    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            out[i][j] = modn(mul_mod(adj[i][j], det_inv, n), n);
}

bool is_invertible_mod(const mat_t& A, int64_t n) {
    return gcd(det_3x3_mod(A, n), n) == 1;
}

bool is_elemwise_invertible(const mat_t& RK, int64_t n) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (gcd(RK[i][j], n) != 1) return false;
    return true;
}

void elemwise_mul_add(const mat_t& A, const mat_t& B, const mat_t& C, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n) + C[i][j], n);
}

void elemwise_sub_mul(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n), n);
}

void elemwise_inv(const mat_t& RK, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            out[i][j] = modinv(RK[i][j], n);
}

void cross(const std::array<int64_t, 3>& u, const std::array<int64_t, 3>& v, std::array<int64_t, 3>& out, int64_t n) {
    int64_t u1 = u[0], u2 = u[1], u3 = u[2];
    int64_t v1 = v[0], v2 = v[1], v3 = v[2];
    out[0] = modn(mul_mod(u2, v3, n) - mul_mod(u3, v2, n), n);
    out[1] = modn(mul_mod(v1, u3, n) - mul_mod(u1, v3, n), n);
    out[2] = modn(mul_mod(u1, v2, n) - mul_mod(u2, v1, n), n);
}

void add_round_key(mat_t& M, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    if (variant == 1) elemwise_mul_add(M, RK, IV, M, n);
    else if (variant == 2) elemwise_mul_add(RK, IV, M, M, n);
    else if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t, 3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t, 3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t, 3> cross_val;
            cross(rk_col, iv_col, cross_val, n);
            for (int i = 0; i < 3; ++i)
                M[i][j] = modn(cross_val[i] + M[i][j], n);
        }
    }
}

void inv_add_round_key(mat_t& C, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    if (variant == 1) {
        mat_t rk_inv; elemwise_inv(RK, rk_inv, n);
        mat_t temp;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                temp[i][j] = modn(C[i][j] - IV[i][j], n);
        elemwise_sub_mul(temp, rk_inv, C, n);
    } else if (variant == 2) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                C[i][j] = modn(C[i][j] - mul_mod(RK[i][j], IV[i][j], n), n);
    } else if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t, 3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t, 3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t, 3> cross_val;
            cross(rk_col, iv_col, cross_val, n);
            for (int i = 0; i < 3; ++i)
                C[i][j] = modn(C[i][j] - cross_val[i], n);
        }
    }
}

void permute(const mat_t& M, const perm_t& pi, mat_t& out) {
    std::array<int64_t, 9> v;
    for (int i = 0, k = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j, ++k) v[k] = M[i][j];
    for (int i = 0, k = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j, ++k) out[i][j] = v[pi[k]];
}

void inv_permute(const mat_t& C, const perm_t& pi, mat_t& out) {
    perm_t pi_inv;
    for (int i = 0; i < 9; ++i) pi_inv[pi[i]] = i;
    std::array<int64_t, 9> v;
    for (int i = 0, k = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j, ++k) v[k] = C[i][j];
    for (int i = 0, k = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j, ++k) out[i][j] = v[pi_inv[k]];
}

void diffuse(const mat_t& M, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
    if (variant == 1) {
        mat_t tmp; matmul_mod(DM_pack[1], M, tmp, n);
        matmul_mod(tmp, DM_pack[0], out, n);
    } else if (variant == 2) {
        mat_t tmp, tmp_t;
        matmul_mod(DM_pack[0], M, tmp, n);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) tmp_t[i][j] = tmp[j][i];
        matmul_mod(tmp_t, DM_pack[2], out, n);
    }
}

void inv_diffuse(const mat_t& C, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
    if (variant == 1) {
        mat_t tmp; matmul_mod(DM_pack[0], C, tmp, n);
        matmul_mod(tmp, DM_pack[1], out, n);
    } else if (variant == 2) {
        mat_t tmp, tmp_t;
        matmul_mod(C, DM_pack[3], tmp, n);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) tmp_t[i][j] = tmp[j][i];
        matmul_mod(DM_pack[1], tmp_t, out, n);
    }
}

// ===================== SHA + PRG =====================
static void sha256_parts(std::initializer_list<std::pair<const uint8_t*, size_t>> parts, uint8_t out[32]) {
    mbedtls_sha256_context ctx;
    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    for (const auto& part : parts) {
        if (part.first && part.second > 0)
            mbedtls_sha256_update_ret(&ctx, part.first, part.second);
    }
    mbedtls_sha256_finish_ret(&ctx, out);
    mbedtls_sha256_free(&ctx);
}

static size_t word_bytes_from_n(int64_t n) {
    uint64_t v = static_cast<uint64_t>(n);
    int bits = 0;
    while (v) { bits++; v >>= 1; }
    if (bits == 0) bits = 1;
    return static_cast<size_t>((bits + 7) / 8);
}

class BytePRG {
public:
    BytePRG(const uint8_t* seed_bytes, size_t seed_len)
        : seed(seed_bytes, seed_bytes + seed_len), counter(1), offset(0) {}
    void get_bytes(uint8_t* out, size_t length) {
        if (length == 0) return;
        ensure(length);
        memcpy(out, buffer.data() + offset, length);
        offset += length;
        if (offset >= buffer.size()) { buffer.clear(); offset = 0; }
        else if (offset > 4096 && offset * 2 > buffer.size()) {
            buffer.erase(buffer.begin(), buffer.begin() + offset);
            offset = 0;
        }
    }
private:
    std::vector<uint8_t> seed;
    std::vector<uint8_t> t;
    uint32_t counter;
    std::vector<uint8_t> buffer;
    size_t offset;
    void ensure(size_t length) {
        while (buffer.size() - offset < length) next_block();
    }
    void next_block() {
        uint8_t counter_bytes[4] = { static_cast<uint8_t>(counter>>24), static_cast<uint8_t>(counter>>16),
                                     static_cast<uint8_t>(counter>>8),  static_cast<uint8_t>(counter) };
        uint8_t digest[32];
        sha256_parts({{t.data(), t.size()}, {seed.data(), seed.size()}, {counter_bytes, 4}}, digest);
        counter++;
        t.assign(digest, digest + 32);
        buffer.insert(buffer.end(), t.begin(), t.end());
    }
};

static std::vector<uint8_t> expand(const uint8_t* seed, size_t seed_len, size_t length) {
    std::vector<uint8_t> out(length);
    BytePRG prg(seed, seed_len);
    if (length > 0) prg.get_bytes(out.data(), length);
    return out;
}

struct DkParts {
    std::array<uint8_t, 3> k_pi;
    std::array<uint8_t, 7> k_dm;
    std::array<uint8_t, 7> k_rk;
    std::array<uint8_t, 8> k_iv;
};

static DkParts derive_dk_parts(const uint8_t seed[32]) {
    DkParts parts{};
    std::vector<uint8_t> dk = expand(seed, 32, 24);
    memcpy(parts.k_pi.data(), dk.data(), 3);
    memcpy(parts.k_dm.data(), dk.data() + 3, 7);
    memcpy(parts.k_rk.data(), dk.data() + 10, 7);

    const uint8_t label_iv[] = {'I', 'V'};
    uint8_t seed_iv[32];
    sha256_parts({{seed, 32}, {label_iv, 2}}, seed_iv);
    std::vector<uint8_t> iv_bytes = expand(seed_iv, 32, 8);
    memcpy(parts.k_iv.data(), iv_bytes.data(), 8);
    return parts;
}

static void matrix_from_prg(BytePRG& prg, int64_t n, size_t word_bytes, mat_t& out) {
    const size_t total = 9 * word_bytes;
    std::vector<uint8_t> raw(total);
    prg.get_bytes(raw.data(), total);
    for (int idx = 0; idx < 9; ++idx) {
        uint64_t val = 0;
        size_t base = idx * word_bytes;
        for (size_t j = 0; j < word_bytes; ++j)
            val = (val << 8) | raw[base + j];
        out[idx / 3][idx % 3] = static_cast<int64_t>(val % static_cast<uint64_t>(n));
    }
}

static void make_permutation(BytePRG& prg, perm_t& out) {
    uint8_t ks[9];
    prg.get_bytes(ks, 9);
    std::array<int64_t, 9> idx = {0,1,2,3,4,5,6,7,8};
    int pos = 0;
    for (int i = 8; i >= 1; --i) {
        int j = ks[pos % 9] % (i + 1);
        std::swap(idx[i], idx[j]);
        pos++;
    }
    out = idx;
}

static BytePRG prg_for_label(const uint8_t seed[32], const uint8_t* key_part, size_t key_len, const uint8_t* label, size_t label_len) {
    uint8_t digest[32];
    sha256_parts({{key_part, key_len}, {seed, 32}, {label, label_len}}, digest);
    return BytePRG(digest, 32);
}

void generate_round_params(const uint8_t* SK, size_t sk_len, const uint8_t* nonce, size_t nonce_len,
                           int nr, int64_t N, int add_variant, int diff_variant, RoundParams* params) {
    uint8_t seed[32];
    sha256_parts({{SK, sk_len}, {nonce, nonce_len}}, seed);
    DkParts parts = derive_dk_parts(seed);

    BytePRG prg_pi = prg_for_label(seed, parts.k_pi.data(), 3, reinterpret_cast<const uint8_t*>("PI"), 2);
    BytePRG prg_dm = prg_for_label(seed, parts.k_dm.data(), 7, reinterpret_cast<const uint8_t*>("DM"), 2);
    BytePRG prg_rk = prg_for_label(seed, parts.k_rk.data(), 7, reinterpret_cast<const uint8_t*>("RK"), 2);
    BytePRG prg_iv = prg_for_label(seed, parts.k_iv.data(), 8, reinterpret_cast<const uint8_t*>("IV"), 2);

    size_t word_bytes = word_bytes_from_n(N);

    params->RK.clear(); params->IV.clear(); params->PI_perm.clear(); params->DM.clear();
    params->RK.reserve(nr + 1); params->IV.reserve(nr + 1);
    params->PI_perm.reserve(nr); params->DM.reserve(nr);

    for (int r = 0; r < nr; ++r) {
        perm_t pi; make_permutation(prg_pi, pi);
        params->PI_perm.push_back(pi);
    }

    for (int r = 0; r < nr; ++r) {
        bool ok = false;
        if (diff_variant == 1) {
            for (int tries = 0; tries < 10000; ++tries) {
                mat_t dm; matrix_from_prg(prg_dm, N, word_bytes, dm);
                if (is_invertible_mod(dm, N)) {
                    mat_t dm_inv; inv_3x3_mod(dm, dm_inv, N);
                    params->DM.push_back({dm, dm_inv});
                    ok = true; break;
                }
                if ((tries & 0x3F) == 0) yield();
            }
        } else if (diff_variant == 2) {
            for (int tries = 0; tries < 10000; ++tries) {
                mat_t dm1, dm2;
                matrix_from_prg(prg_dm, N, word_bytes, dm1);
                if (!is_invertible_mod(dm1, N)) { if ((tries & 0x3F)==0) yield(); continue; }
                matrix_from_prg(prg_dm, N, word_bytes, dm2);
                if (!is_invertible_mod(dm2, N)) { if ((tries & 0x3F)==0) yield(); continue; }
                mat_t dm1_inv, dm2_inv;
                inv_3x3_mod(dm1, dm1_inv, N);
                inv_3x3_mod(dm2, dm2_inv, N);
                params->DM.push_back({dm1, dm1_inv, dm2, dm2_inv});
                ok = true; break;
            }
        }
        if (!ok) { ESP_LOGE(TAG, "DM generation failed"); return; }
    }

    for (int r = 0; r < nr + 1; ++r) {
        bool ok = false;
        for (int tries = 0; tries < 10000; ++tries) {
            mat_t rk; matrix_from_prg(prg_rk, N, word_bytes, rk);
            if (add_variant == 1 && !is_elemwise_invertible(rk, N)) { if ((tries & 0x3F)==0) yield(); continue; }
            params->RK.push_back(rk);
            ok = true; break;
        }
        if (!ok) { ESP_LOGE(TAG, "RK generation failed"); return; }
    }

    for (int r = 0; r < nr + 1; ++r) {
        mat_t iv; matrix_from_prg(prg_iv, N, word_bytes, iv);
        params->IV.push_back(iv);
    }
}

// ===================== BLOCKS =====================
void bytes_to_blocks(const uint8_t* plaintext, size_t len, std::vector<mat_t>* blocks) {
    for (size_t i = 0; i < len; i += 9) {
        mat_t block = {{{0}}};
        size_t chunk = std::min<size_t>(9, len - i);
        for (size_t k = 0; k < chunk; ++k)
            block[k / 3][k % 3] = plaintext[i + k];
        blocks->push_back(block);
    }
}

void blocks_to_bytes(const std::vector<mat_t>& blocks, uint8_t* out, size_t original_len) {
    size_t pos = 0;
    for (const auto& block : blocks) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                if (pos < original_len)
                    out[pos++] = static_cast<uint8_t>(block[i][j] & 0xFF);
    }
}

// ===================== CIPHER =====================
void encrypt_block(const mat_t& M, const RoundParams& params, int64_t n, int block_index, int add_variant, int diff_variant, mat_t& out) {
    out = M;
    add_round_key(out, params.RK[0], params.IV[0], n, add_variant);
    for (int r = 1; r <= static_cast<int>(params.PI_perm.size()); ++r) {
        int idx = (block_index + r) % static_cast<int>(params.PI_perm.size());
        mat_t temp;
        permute(out, params.PI_perm[idx], temp);
        diffuse(temp, params.DM[idx], out, n, diff_variant);
        add_round_key(out, params.RK[idx], params.IV[idx], n, add_variant);
    }
}

void decrypt_block(const mat_t& C, const RoundParams& params, int64_t n, int block_index, int add_variant, int diff_variant, mat_t& out) {
    out = C;
    for (int r = static_cast<int>(params.PI_perm.size()); r >= 1; --r) {
        int idx = (block_index + r) % static_cast<int>(params.PI_perm.size());
        inv_add_round_key(out, params.RK[idx], params.IV[idx], n, add_variant);
        mat_t temp;
        inv_diffuse(out, params.DM[idx], temp, n, diff_variant);
        inv_permute(temp, params.PI_perm[idx], out);
    }
    inv_add_round_key(out, params.RK[0], params.IV[0], n, add_variant);
}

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
class XorShift32 {
public:
    explicit XorShift32(uint32_t seed) : state(seed ? seed : 0x9e3779b9u) {}
    uint32_t next_u32() {
        uint32_t x = state;
        x ^= x << 13; x ^= x >> 17; x ^= x << 5;
        state = x; return x;
    }
private:
    uint32_t state;
};

static std::vector<mat_t> rand_iv_list(int nr, int64_t n, XorShift32& rng) {
    std::vector<mat_t> out(nr + 1);
    for (int r = 0; r < nr + 1; ++r)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                out[r][i][j] = static_cast<int64_t>(rng.next_u32() % static_cast<uint32_t>(n));
    return out;
}

static bool apply_carry(const std::vector<int64_t>& digits, size_t offset, size_t width, std::vector<uint8_t>& out) {
    out.assign(width, 0);
    int64_t carry = 0;
    for (size_t i = 0; i < width; ++i) {
        int64_t total = digits[offset + i] + carry;
        out[i] = static_cast<uint8_t>(total & 0xFF);
        carry = total >> 8;
    }
    return carry == 0;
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
    Serial.println("\n===== HOMOMORPHIC SUM (first 2 weights) =====");
    if (WEIGHTS_COUNT < 2) { Serial.println("Not enough weights"); return; }

    int32_t w0 = WEIGHTS_Q[0];
    int32_t w1 = WEIGHTS_Q[1];
    Serial.printf("w0 = %ld\nw1 = %ld\n", (long)w0, (long)w1);

    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32]; memset(sk, 0x01, sizeof(sk));
    uint8_t nonce[16]; memset(nonce, 0x02, sizeof(nonce));

    RoundParams params_base;
    generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce), cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params_base);

    XorShift32 rng(42);
    auto iv1 = rand_iv_list(cipher.nr, cipher.N, rng);
    auto iv2 = rand_iv_list(cipher.nr, cipher.N, rng);

    auto iv_sum = iv1;
    for (int r = 0; r < cipher.nr + 1; ++r)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                iv_sum[r][i][j] = modn(iv1[r][i][j] + iv2[r][i][j], cipher.N);

    RoundParams p1 = params_base; p1.IV = iv1;
    RoundParams p2 = params_base; p2.IV = iv2;
    RoundParams psum = params_base; psum.IV = iv_sum;

    std::vector<uint8_t> bytes0, bytes1;
    pack_int32_le(&w0, 1, bytes0);
    pack_int32_le(&w1, 1, bytes1);

    std::vector<mat_t> b0, b1;
    bytes_to_blocks(bytes0.data(), bytes0.size(), &b0);
    bytes_to_blocks(bytes1.data(), bytes1.size(), &b1);

    mat_t enc0 = {{{0}}}; mat_t enc1 = {{{0}}};
    encrypt_block(b0[0], p1, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc0);
    encrypt_block(b1[0], p2, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc1);

    Serial.println("Encrypted block0:");
    print_block_hex(enc0);
    Serial.println("Encrypted block1:");
    print_block_hex(enc1);

    mat_t sum_cipher = {{{0}}};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            sum_cipher[i][j] = modn(enc0[i][j] + enc1[i][j], cipher.N);

    Serial.println("Encrypted SUM:");
    print_block_dec(sum_cipher);

    mat_t dec_sum = {{{0}}};
    decrypt_block(sum_cipher, psum, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec_sum);

    Serial.println("Decrypted SUM block:");
    print_block_dec(dec_sum);

    std::vector<int64_t> digits(9);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            digits[i*3 + j] = dec_sum[i][j];

    std::vector<uint8_t> sum_bytes;
    apply_carry(digits, 0, 4, sum_bytes);

    int64_t recovered = int_from_le_bytes_signed(sum_bytes.data(), 4);
    long expected = (long)w0 + (long)w1;

    Serial.printf("Expected sum: %ld\n", expected);
    Serial.printf("Recovered sum: %ld\n", recovered);
    Serial.println(expected == recovered ? "✅ SUCCESS!" : "❌ FAIL");
}

// ===================== ОСТАЛЬНЫЕ ДЕМО =====================
static void run_weights_demo() {
    RLHABC cipher = {65537, 65521, 65537LL*65521, 2, 1, 1};
    uint8_t sk[32]; memset(sk, 0x01, sizeof(sk));
    uint8_t nonce[16]; memset(nonce, 0x02, sizeof(nonce));

    RoundParams params;
    Serial.println("gen params (weights)...");
    generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce), cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params);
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
    generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce), cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params);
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
    generate_round_params(sk, sizeof(sk), nonce, sizeof(nonce),
                          cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params_base);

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
    for (int i = 0; i < WEIGHTS_COUNT; ++i) {
        uint32_t u = 0;
        u |= static_cast<uint32_t>(dec[i][0][0]) << 0;
        u |= static_cast<uint32_t>(dec[i][0][1]) << 8;
        u |= static_cast<uint32_t>(dec[i][0][2]) << 16;
        u |= static_cast<uint32_t>(dec[i][1][0]) << 24;
        restored[i] = static_cast<int32_t>(u);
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
                      : "\n❌ Остались ошибки");
}
void setup() {
    Serial.begin(115200);
    delay(200);
    Serial.println("boot");

    esp_log_level_set("*", ESP_LOG_INFO);
    esp_log_level_set(TAG, ESP_LOG_INFO);

    run_test();
    run_weights_homomorphic_add_constant_demo();
    // run_weights_demo();
    run_weights_homomorphic_demo();
}

void loop() {
    delay(1000);
}