#include "rlhabc.h"

#include <Arduino.h>
#include <mbedtls/sha256.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <initializer_list>
#include <utility>

namespace rlhabc {

int64_t gcd(int64_t a, int64_t b) {
    a = std::abs(a);
    b = std::abs(b);
    while (b != 0) {
        int64_t t = b;
        b = a % b;
        a = t;
    }
    return a;
}

int64_t modn(int64_t a, int64_t n) {
    int64_t r = a % n;
    if (r < 0) r += n;
    return r;
}

int64_t mul_mod(int64_t a, int64_t b, int64_t n) {
    a = modn(a, n);
    b = modn(b, n);
    int64_t res = 0;
    while (b > 0) {
        if (b & 1) res = modn(res + a, n);
        a = modn(a * 2, n);
        b >>= 1;
    }
    return res;
}

static int64_t egcd(int64_t a, int64_t b, int64_t* x, int64_t* y) {
    if (a == 0) {
        *x = 0;
        *y = 1;
        return b;
    }
    int64_t x1, y1;
    int64_t g = egcd(b % a, a, &x1, &y1);
    *x = y1 - (b / a) * x1;
    *y = x1;
    return g;
}

int64_t modinv(int64_t a, int64_t n) {
    a = modn(a, n);
    int64_t x, y;
    if (egcd(a, n, &x, &y) != 1) return -1;
    return modn(x, n);
}

static void matmul_mod(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            int64_t s = 0;
            for (int k = 0; k < 3; ++k) {
                s = modn(s + mul_mod(A[i][k], B[k][j], n), n);
            }
            out[i][j] = s;
        }
    }
}

static int64_t det_3x3_mod(const mat_t& A, int64_t n) {
    int64_t a = A[0][0], b = A[0][1], c = A[0][2];
    int64_t d = A[1][0], e = A[1][1], f = A[1][2];
    int64_t g = A[2][0], h = A[2][1], i_var = A[2][2];
    int64_t term1 = mul_mod(a, modn(mul_mod(e, i_var, n) - mul_mod(f, h, n), n), n);
    int64_t term2 = mul_mod(b, modn(mul_mod(d, i_var, n) - mul_mod(f, g, n), n), n);
    int64_t term3 = mul_mod(c, modn(mul_mod(d, h, n) - mul_mod(e, g, n), n), n);
    return modn(term1 - term2 + term3, n);
}

static void inv_3x3_mod(const mat_t& A, mat_t& out, int64_t n) {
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

    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i][j] = modn(mul_mod(adj[i][j], det_inv, n), n);
        }
    }
}

bool is_invertible_mod(const mat_t& A, int64_t n) {
    return gcd(det_3x3_mod(A, n), n) == 1;
}

bool is_elemwise_invertible(const mat_t& RK, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            if (gcd(RK[i][j], n) != 1) return false;
        }
    }
    return true;
}

static void elemwise_mul_add(const mat_t& A, const mat_t& B, const mat_t& C, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n) + C[i][j], n);
        }
    }
}

static void elemwise_sub_mul(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n), n);
        }
    }
}

static void elemwise_inv(const mat_t& RK, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            out[i][j] = modinv(RK[i][j], n);
        }
    }
}

static void cross(const std::array<int64_t, 3>& u, const std::array<int64_t, 3>& v,
                  std::array<int64_t, 3>& out, int64_t n) {
    int64_t u1 = u[0], u2 = u[1], u3 = u[2];
    int64_t v1 = v[0], v2 = v[1], v3 = v[2];
    out[0] = modn(mul_mod(u2, v3, n) - mul_mod(u3, v2, n), n);
    out[1] = modn(mul_mod(v1, u3, n) - mul_mod(u1, v3, n), n);
    out[2] = modn(mul_mod(u1, v2, n) - mul_mod(u2, v1, n), n);
}

static void add_round_key(mat_t& M, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 1
    if (variant == 1) {
        elemwise_mul_add(M, RK, IV, M, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 2
    if (variant == 2) {
        elemwise_mul_add(RK, IV, M, M, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 3
    if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t, 3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t, 3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t, 3> cross_val;
            cross(rk_col, iv_col, cross_val, n);
            for (int i = 0; i < 3; ++i) {
                M[i][j] = modn(cross_val[i] + M[i][j], n);
            }
        }
        return;
    }
#endif
}

static void inv_add_round_key(mat_t& C, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 1
    if (variant == 1) {
        mat_t rk_inv;
        elemwise_inv(RK, rk_inv, n);
        mat_t temp;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                temp[i][j] = modn(C[i][j] - IV[i][j], n);
            }
        }
        elemwise_sub_mul(temp, rk_inv, C, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 2
    if (variant == 2) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                C[i][j] = modn(C[i][j] - mul_mod(RK[i][j], IV[i][j], n), n);
            }
        }
        return;
    }
#endif
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 3
    if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t, 3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t, 3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t, 3> cross_val;
            cross(rk_col, iv_col, cross_val, n);
            for (int i = 0; i < 3; ++i) {
                C[i][j] = modn(C[i][j] - cross_val[i], n);
            }
        }
        return;
    }
#endif
}

static void permute(const mat_t& M, const perm_t& pi, mat_t& out) {
    std::array<int64_t, 9> v;
    for (int i = 0, k = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j, ++k) {
            v[k] = M[i][j];
        }
    }
    for (int i = 0, k = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j, ++k) {
            out[i][j] = v[pi[k]];
        }
    }
}

static void inv_permute(const mat_t& C, const perm_t& pi, mat_t& out) {
    perm_t pi_inv;
    for (int i = 0; i < 9; ++i) pi_inv[pi[i]] = i;
    std::array<int64_t, 9> v;
    for (int i = 0, k = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j, ++k) {
            v[k] = C[i][j];
        }
    }
    for (int i = 0, k = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j, ++k) {
            out[i][j] = v[pi_inv[k]];
        }
    }
}

static int64_t flat_get(const mat_t& values, int index) {
    return values[index / 3][index % 3];
}

static void psumk_passes(const mat_t& input, const mat_t& alpha, const mat_t& beta,
                         mat_t& out, int64_t n, bool inverse) {
    std::array<int64_t, 9> values;
    for (int k = 0; k < 9; ++k) values[k] = flat_get(input, k);

    if (inverse) {
        for (int k = 0; k < 8; ++k) {
            values[k] = modn(values[k] - mul_mod(flat_get(beta, k), values[k + 1], n), n);
        }
        for (int k = 8; k > 0; --k) {
            values[k] = modn(values[k] - mul_mod(flat_get(alpha, k - 1), values[k - 1], n), n);
        }
    } else {
        for (int k = 1; k < 9; ++k) {
            values[k] = modn(values[k] + mul_mod(flat_get(alpha, k - 1), values[k - 1], n), n);
        }
        for (int k = 7; k >= 0; --k) {
            values[k] = modn(values[k] + mul_mod(flat_get(beta, k), values[k + 1], n), n);
        }
    }

    for (int k = 0; k < 9; ++k) out[k / 3][k % 3] = values[k];
}

static void diffuse(const mat_t& M, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 1
    if (variant == 1) {
        mat_t tmp;
        matmul_mod(DM_pack[1], M, tmp, n);
        matmul_mod(tmp, DM_pack[0], out, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 3
    if (variant == 3) {
        matmul_mod(M, DM_pack[0], out, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 4
    if (variant == 4) {
        psumk_passes(M, DM_pack[0], DM_pack[1], out, n, false);
        return;
    }
#endif
    out = M;
}

static void inv_diffuse(const mat_t& C, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 1
    if (variant == 1) {
        mat_t tmp;
        matmul_mod(DM_pack[0], C, tmp, n);
        matmul_mod(tmp, DM_pack[1], out, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 3
    if (variant == 3) {
        matmul_mod(C, DM_pack[1], out, n);
        return;
    }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 4
    if (variant == 4) {
        psumk_passes(C, DM_pack[0], DM_pack[1], out, n, true);
        return;
    }
#endif
    out = C;
}

static void sha256_parts(std::initializer_list<std::pair<const uint8_t*, size_t>> parts, uint8_t out[32]) {
    mbedtls_sha256_context ctx;
    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    for (const auto& part : parts) {
        if (part.first && part.second > 0) {
            mbedtls_sha256_update_ret(&ctx, part.first, part.second);
        }
    }
    mbedtls_sha256_finish_ret(&ctx, out);
    mbedtls_sha256_free(&ctx);
}

static size_t word_bytes_from_n(int64_t n) {
    uint64_t v = static_cast<uint64_t>(n);
    int bits = 0;
    while (v) {
        bits++;
        v >>= 1;
    }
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
        if (offset >= buffer.size()) {
            buffer.clear();
            offset = 0;
        } else if (offset > 4096 && offset * 2 > buffer.size()) {
            buffer.erase(buffer.begin(), buffer.begin() + static_cast<std::vector<uint8_t>::difference_type>(offset));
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
        while (buffer.size() - offset < length) {
            next_block();
        }
    }

    void next_block() {
        uint8_t counter_bytes[4] = {
            static_cast<uint8_t>(counter >> 24),
            static_cast<uint8_t>(counter >> 16),
            static_cast<uint8_t>(counter >> 8),
            static_cast<uint8_t>(counter)
        };
        uint8_t digest[32];
        sha256_parts({{t.data(), t.size()}, {seed.data(), seed.size()}, {counter_bytes, sizeof(counter_bytes)}}, digest);
        counter++;
        t.assign(digest, digest + sizeof(digest));
        buffer.insert(buffer.end(), t.begin(), t.end());
    }
};

static std::vector<uint8_t> expand(const uint8_t* seed, size_t seed_len, size_t length) {
    std::vector<uint8_t> out(length);
    BytePRG prg(seed, seed_len);
    if (length > 0) {
        prg.get_bytes(out.data(), length);
    }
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
    prg.get_bytes(raw.data(), raw.size());
    for (int idx = 0; idx < 9; ++idx) {
        uint64_t val = 0;
        size_t base = static_cast<size_t>(idx) * word_bytes;
        for (size_t j = 0; j < word_bytes; ++j) {
            val = (val << 8) | raw[base + j];
        }
        out[idx / 3][idx % 3] = static_cast<int64_t>(val % static_cast<uint64_t>(n));
    }
}

static void psumk_coefficients_from_prg(BytePRG& prg, mat_t& alpha, mat_t& beta) {
    uint8_t raw[32];
    prg.get_bytes(raw, sizeof(raw));
    alpha = {{{0}}};
    beta = {{{0}}};
    for (int index = 0; index < 16; ++index) {
        int64_t value = static_cast<int64_t>(
            (static_cast<uint16_t>(raw[index * 2]) << 8) | raw[index * 2 + 1]
        ) | 1;
        mat_t& target = index < 8 ? alpha : beta;
        int position = index < 8 ? index : index - 8;
        target[position / 3][position % 3] = value;
    }
}

static void make_permutation(BytePRG& prg, perm_t& out) {
    uint8_t ks[9];
    prg.get_bytes(ks, sizeof(ks));
    std::array<int64_t, 9> idx = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    int pos = 0;
    for (int i = 8; i >= 1; --i) {
        int j = static_cast<int>(ks[pos % 9]) % (i + 1);
        std::swap(idx[i], idx[j]);
        pos++;
    }
    out = idx;
}

static BytePRG prg_for_label(const uint8_t seed[32], const uint8_t* key_part, size_t key_len,
                             const uint8_t* label, size_t label_len) {
    uint8_t digest[32];
    sha256_parts({{key_part, key_len}, {seed, 32}, {label, label_len}}, digest);
    return BytePRG(digest, 32);
}

bool generate_round_params(const uint8_t* SK, size_t sk_len, const uint8_t* nonce, size_t nonce_len,
                           int nr, int64_t N, int add_variant, int diff_variant, RoundParams* params) {
    if (!params || nr <= 0 || N <= 1) return false;

    uint8_t seed[32];
    sha256_parts({{SK, sk_len}, {nonce, nonce_len}}, seed);
    DkParts parts = derive_dk_parts(seed);

    BytePRG prg_pi = prg_for_label(seed, parts.k_pi.data(), 3, reinterpret_cast<const uint8_t*>("PI"), 2);
    BytePRG prg_dm = prg_for_label(seed, parts.k_dm.data(), 7, reinterpret_cast<const uint8_t*>("DM"), 2);
    BytePRG prg_rk = prg_for_label(seed, parts.k_rk.data(), 7, reinterpret_cast<const uint8_t*>("RK"), 2);
    BytePRG prg_iv = prg_for_label(seed, parts.k_iv.data(), 8, reinterpret_cast<const uint8_t*>("IV"), 2);

    size_t word_bytes = word_bytes_from_n(N);

    params->RK.clear();
    params->IV.clear();
    params->PI_perm.clear();
    params->DM.clear();

    params->RK.reserve(nr + 1);
    params->IV.reserve(nr + 1);
    params->PI_perm.reserve(nr);
    params->DM.reserve(nr);

    for (int r = 0; r < nr; ++r) {
        perm_t pi;
        make_permutation(prg_pi, pi);
        params->PI_perm.push_back(pi);
    }

    for (int r = 0; r < nr; ++r) {
        bool ok = false;
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 1
        if (diff_variant == 1) {
            for (int tries = 0; tries < 10000; ++tries) {
                mat_t dm;
                matrix_from_prg(prg_dm, N, word_bytes, dm);
                if (is_invertible_mod(dm, N)) {
                    mat_t dm_inv;
                    inv_3x3_mod(dm, dm_inv, N);
                    params->DM.push_back({dm, dm_inv});
                    ok = true;
                    break;
                }
                if ((tries & 0x3F) == 0) {
                    yield();
                }
            }
        }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 3
        if (diff_variant == 3) {
            for (int tries = 0; tries < 10000; ++tries) {
                mat_t dm;
                matrix_from_prg(prg_dm, N, word_bytes, dm);
                if (is_invertible_mod(dm, N)) {
                    mat_t dm_inv;
                    inv_3x3_mod(dm, dm_inv, N);
                    params->DM.push_back({dm, dm_inv});
                    ok = true;
                    break;
                }
                if ((tries & 0x3F) == 0) yield();
            }
        }
#endif
#if !defined(RLHABC_BENCH_DIFF_VARIANT) || RLHABC_BENCH_DIFF_VARIANT == 4
        if (diff_variant == 4) {
            mat_t alpha;
            mat_t beta;
            psumk_coefficients_from_prg(prg_dm, alpha, beta);
            params->DM.push_back({alpha, beta});
            ok = true;
        }
#endif
        if (!ok) return false;
    }

    for (int r = 0; r < nr + 1; ++r) {
        bool ok = false;
        for (int tries = 0; tries < 10000; ++tries) {
            mat_t rk;
            matrix_from_prg(prg_rk, N, word_bytes, rk);
#if !defined(RLHABC_BENCH_ADD_VARIANT) || RLHABC_BENCH_ADD_VARIANT == 1
            if (add_variant == 1 && !is_elemwise_invertible(rk, N)) {
                if ((tries & 0x3F) == 0) yield();
                continue;
            }
#endif
            params->RK.push_back(rk);
            ok = true;
            break;
        }
        if (!ok) return false;
    }

    for (int r = 0; r < nr + 1; ++r) {
        mat_t iv;
        matrix_from_prg(prg_iv, N, word_bytes, iv);
        params->IV.push_back(iv);
    }

    return true;
}

void bytes_to_blocks(const uint8_t* plaintext, size_t len, std::vector<mat_t>* blocks) {
    for (size_t i = 0; i < len; i += 9) {
        mat_t block = {{{0}}};
        size_t chunk = std::min(static_cast<size_t>(9), len - i);
        for (size_t k = 0; k < chunk; ++k) {
            block[k / 3][k % 3] = plaintext[i + k];
        }
        blocks->push_back(block);
    }
}

void blocks_to_bytes(const std::vector<mat_t>& blocks, uint8_t* out, size_t original_len) {
    size_t pos = 0;
    for (const auto& block : blocks) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                if (pos < original_len) {
                    out[pos++] = static_cast<uint8_t>(block[i][j] & 0xFF);
                }
            }
        }
    }
}

void encrypt_block(const mat_t& M, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out) {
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

void decrypt_block(const mat_t& C, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out) {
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

XorShift32::XorShift32(uint32_t seed) : state(seed ? seed : 0x9e3779b9u) {}

uint32_t XorShift32::next_u32() {
    uint32_t x = state;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    state = x;
    return x;
}

std::vector<mat_t> rand_iv_list(int nr, int64_t n, XorShift32& rng) {
    std::vector<mat_t> out;
    out.resize(nr + 1);
    for (int r = 0; r < nr + 1; ++r) {
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                out[r][i][j] = static_cast<int64_t>(rng.next_u32() % static_cast<uint32_t>(n));
            }
        }
    }
    return out;
}

}  // namespace rlhabc
