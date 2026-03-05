// ===================== RLHABC HOMOMORPHIC latency test – 9 байт, 5000 итераций =====================
// Полный рабочий код – копируй и компилируй

#include <Arduino.h>
#include <esp_log.h>
#include <mbedtls/sha256.h>
#include <esp_task_wdt.h>  // для надёжного сброса WDT
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <utility>
#include <initializer_list>
#include <cmath>
#include <algorithm>
#include <esp_system.h>

#define TAG "RLHABC"

using mat_t = std::array<std::array<int64_t, 3>, 3>;
using perm_t = std::array<int64_t, 9>;
using mat_list_t = std::vector<mat_t>;
using perm_list_t = std::vector<perm_t>;

// Глобальные счётчики (ОБЪЯВЛЕНЫ ТОЛЬКО ЗДЕСЬ!)
volatile uint32_t enc_cyc1 = 0;
volatile uint32_t enc_cyc2 = 0;
volatile uint32_t hom_add_cyc = 0;
volatile uint32_t dec_cyc = 0;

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

// --------------------- math utils ---------------------
int64_t gcd(int64_t a, int64_t b) {
    a = std::abs(a); b = std::abs(b);
    while (b) { int64_t t = b; b = a % b; a = t; }
    return a;
}

static inline int64_t modn(int64_t a, int64_t n) {
    int64_t r = a % n;
    return (r < 0) ? r + n : r;
}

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

// --------------------- matrix ops ---------------------
void matmul_mod(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            int64_t s = 0;
            for (int k = 0; k < 3; ++k)
                s = modn(s + mul_mod(A[i][k], B[k][j], n), n);
            out[i][j] = s;
        }
}

int64_t det_3x3_mod(const mat_t& A, int64_t n) {
    int64_t a = A[0][0], b = A[0][1], c = A[0][2];
    int64_t d = A[1][0], e = A[1][1], f = A[1][2];
    int64_t g = A[2][0], h = A[2][1], i = A[2][2];
    int64_t t1 = mul_mod(a, modn(mul_mod(e,i,n) - mul_mod(f,h,n), n), n);
    int64_t t2 = mul_mod(b, modn(mul_mod(d,i,n) - mul_mod(f,g,n), n), n);
    int64_t t3 = mul_mod(c, modn(mul_mod(d,h,n) - mul_mod(e,g,n), n), n);
    return modn(t1 - t2 + t3, n);
}

void inv_3x3_mod(const mat_t& A, mat_t& out, int64_t n) {
    int64_t a=A[0][0],b=A[0][1],c=A[0][2],d=A[1][0],e=A[1][1],f=A[1][2],g=A[2][0],h=A[2][1],i=A[2][2];
    int64_t c00 = modn(mul_mod(e,i,n) - mul_mod(f,h,n), n);
    int64_t c01 = modn(-(mul_mod(d,i,n) - mul_mod(f,g,n)), n);
    int64_t c02 = modn(mul_mod(d,h,n) - mul_mod(e,g,n), n);
    int64_t c10 = modn(-(mul_mod(b,i,n) - mul_mod(c,h,n)), n);
    int64_t c11 = modn(mul_mod(a,i,n) - mul_mod(c,g,n), n);
    int64_t c12 = modn(-(mul_mod(a,h,n) - mul_mod(b,g,n)), n);
    int64_t c20 = modn(mul_mod(b,f,n) - mul_mod(c,e,n), n);
    int64_t c21 = modn(-(mul_mod(a,f,n) - mul_mod(c,d,n)), n);
    int64_t c22 = modn(mul_mod(a,e,n) - mul_mod(b,d,n), n);

    int64_t det = modn(mul_mod(a,c00,n) + mul_mod(b,c01,n) + mul_mod(c,c02,n), n);
    int64_t det_inv = modinv(det, n);

    out[0] = {c00, c10, c20};
    out[1] = {c01, c11, c21};
    out[2] = {c02, c12, c22};

    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out[i][j] = modn(mul_mod(out[i][j], det_inv, n), n);
}

bool is_invertible_mod(const mat_t& A, int64_t n) {
    return gcd(det_3x3_mod(A, n), n) == 1;
}

bool is_elemwise_invertible(const mat_t& RK, int64_t n) {
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            if (gcd(RK[i][j], n) != 1) return false;
    return true;
}

void elemwise_mul_add(const mat_t& A, const mat_t& B, const mat_t& C, mat_t& out, int64_t n) {
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n) + C[i][j], n);
}

void elemwise_sub_mul(const mat_t& A, const mat_t& B, mat_t& out, int64_t n) {
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out[i][j] = modn(mul_mod(A[i][j], B[i][j], n), n);
}

void elemwise_inv(const mat_t& RK, mat_t& out, int64_t n) {
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out[i][j] = modinv(RK[i][j], n);
}

void cross(const std::array<int64_t,3>& u, const std::array<int64_t,3>& v, std::array<int64_t,3>& out, int64_t n) {
    out[0] = modn(mul_mod(u[1],v[2],n) - mul_mod(u[2],v[1],n), n);
    out[1] = modn(mul_mod(v[0],u[2],n) - mul_mod(u[0],v[2],n), n);
    out[2] = modn(mul_mod(u[0],v[1],n) - mul_mod(u[1],v[0],n), n);
}

void add_round_key(mat_t& M, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    if (variant == 1) {
        elemwise_mul_add(M, RK, IV, M, n);
    } else if (variant == 2) {
        elemwise_mul_add(RK, IV, M, M, n);
    } else if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t,3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t,3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t,3> cr;
            cross(rk_col, iv_col, cr, n);
            for (int i = 0; i < 3; ++i)
                M[i][j] = modn(cr[i] + M[i][j], n);
        }
    }
}

void inv_add_round_key(mat_t& C, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    if (variant == 1) {
        mat_t rk_inv;
        elemwise_inv(RK, rk_inv, n);
        mat_t temp;
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j)
                temp[i][j] = modn(C[i][j] - IV[i][j], n);
        elemwise_sub_mul(temp, rk_inv, C, n);
    } else if (variant == 2) {
        for (int i=0; i<3; ++i)
            for (int j=0; j<3; ++j)
                C[i][j] = modn(C[i][j] - mul_mod(RK[i][j], IV[i][j], n), n);
    } else if (variant == 3) {
        for (int j = 0; j < 3; ++j) {
            std::array<int64_t,3> rk_col = {RK[0][j], RK[1][j], RK[2][j]};
            std::array<int64_t,3> iv_col = {IV[0][j], IV[1][j], IV[2][j]};
            std::array<int64_t,3> cr;
            cross(rk_col, iv_col, cr, n);
            for (int i = 0; i < 3; ++i)
                C[i][j] = modn(C[i][j] - cr[i], n);
        }
    }
}

void permute(const mat_t& M, const perm_t& pi, mat_t& out) {
    std::array<int64_t,9> v;
    int k = 0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) v[k++] = M[i][j];
    k = 0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) out[i][j] = v[pi[k++]];
}

void inv_permute(const mat_t& C, const perm_t& pi, mat_t& out) {
    perm_t pi_inv;
    for (int i=0; i<9; ++i) pi_inv[pi[i]] = i;
    std::array<int64_t,9> v;
    int k = 0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) v[k++] = C[i][j];
    k = 0;
    for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) out[i][j] = v[pi_inv[k++]];
}

void diffuse(const mat_t& M, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
    if (variant == 1) {
        mat_t tmp;
        matmul_mod(DM_pack[1], M, tmp, n);
        matmul_mod(tmp, DM_pack[0], out, n);
    } else if (variant == 2) {
        mat_t tmp, tmp_t;
        matmul_mod(DM_pack[0], M, tmp, n);
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) tmp_t[i][j] = tmp[j][i];
        matmul_mod(tmp_t, DM_pack[2], out, n);
    }
}

void inv_diffuse(const mat_t& C, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
    if (variant == 1) {
        mat_t tmp;
        matmul_mod(DM_pack[0], C, tmp, n);
        matmul_mod(tmp, DM_pack[1], out, n);
    } else if (variant == 2) {
        mat_t tmp, tmp_t;
        matmul_mod(C, DM_pack[3], tmp, n);
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) tmp_t[i][j] = tmp[j][i];
        matmul_mod(DM_pack[1], tmp_t, out, n);
    }
}

// --------------------- SHA & PRG ---------------------
static void sha256_parts(std::initializer_list<std::pair<const uint8_t*, size_t>> parts, uint8_t out[32]) {
    mbedtls_sha256_context ctx;
    mbedtls_sha256_init(&ctx);
    mbedtls_sha256_starts_ret(&ctx, 0);
    for (auto& p : parts) if (p.first && p.second) mbedtls_sha256_update_ret(&ctx, p.first, p.second);
    mbedtls_sha256_finish_ret(&ctx, out);
    mbedtls_sha256_free(&ctx);
}

static size_t word_bytes_from_n(int64_t n) {
    uint64_t v = (uint64_t)n; int bits = 0;
    while (v) { bits++; v >>= 1; }
    if (!bits) bits = 1;
    return (bits + 7) / 8;
}

class BytePRG {
public:
    BytePRG(const uint8_t* seed_bytes, size_t len) : seed(seed_bytes, seed_bytes + len), counter(1), offset(0) {}
    void get_bytes(uint8_t* out, size_t len) {
        if (!len) return;
        while (buffer.size() - offset < len) next_block();
        memcpy(out, buffer.data() + offset, len);
        offset += len;
    }
private:
    std::vector<uint8_t> seed, t, buffer;
    uint32_t counter = 1;
    size_t offset = 0;
    void next_block() {
        uint8_t cb[4] = {(uint8_t)(counter>>24), (uint8_t)(counter>>16), (uint8_t)(counter>>8), (uint8_t)counter};
        uint8_t digest[32];
        sha256_parts({{t.data(), t.size()}, {seed.data(), seed.size()}, {cb, 4}}, digest);
        counter++;
        t.assign(digest, digest+32);
        buffer.insert(buffer.end(), t.begin(), t.end());
    }
};

static std::vector<uint8_t> expand(const uint8_t* seed, size_t slen, size_t len) {
    std::vector<uint8_t> out(len);
    BytePRG prg(seed, slen);
    prg.get_bytes(out.data(), len);
    return out;
}

struct DkParts {
    std::array<uint8_t,3> k_pi;
    std::array<uint8_t,7> k_dm, k_rk;
    std::array<uint8_t,8> k_iv;
};

static DkParts derive_dk_parts(const uint8_t seed[32]) {
    DkParts p;
    auto dk = expand(seed, 32, 24);
    memcpy(p.k_pi.data(), dk.data(), 3);
    memcpy(p.k_dm.data(), dk.data()+3, 7);
    memcpy(p.k_rk.data(), dk.data()+10, 7);
    uint8_t siv[32], lbl[] = {'I','V'};
    sha256_parts({{seed,32}, {lbl,sizeof(lbl)}}, siv);
    auto ivb = expand(siv, 32, 8);
    memcpy(p.k_iv.data(), ivb.data(), 8);
    return p;
}

static void matrix_from_prg(BytePRG& prg, int64_t n, size_t wb, mat_t& out) {
    std::vector<uint8_t> raw(9 * wb);
    prg.get_bytes(raw.data(), raw.size());
    for (int idx=0; idx<9; ++idx) {
        uint64_t val = 0;
        size_t base = idx * wb;
        for (size_t j=0; j<wb; ++j) val = (val << 8) | raw[base + j];
        out[idx/3][idx%3] = val % (uint64_t)n;
    }
}

static void make_permutation(BytePRG& prg, perm_t& out) {
    uint8_t ks[9]; prg.get_bytes(ks, 9);
    std::array<int64_t,9> idx; for (int i=0;i<9;++i) idx[i]=i;
    int pos=0;
    for (int i=8; i>=1; --i) {
        int j = ks[pos++ % 9] % (i+1);
        std::swap(idx[i], idx[j]);
    }
    out = idx;
}

static BytePRG prg_for_label(const uint8_t seed[32], const uint8_t* kp, size_t klen, const uint8_t* lbl, size_t llen) {
    uint8_t d[32];
    sha256_parts({{kp,klen}, {seed,32}, {lbl,llen}}, d);
    return BytePRG(d, 32);
}

// --------------------- key schedule ---------------------
void generate_round_params(const uint8_t* SK, size_t sklen, const uint8_t* nonce, size_t nlen,
                           int nr, int64_t N, int addv, int diffv, RoundParams* params) {
    uint8_t seed[32];
    sha256_parts({{SK,sklen}, {nonce,nlen}}, seed);
    auto parts = derive_dk_parts(seed);

    BytePRG prg_pi = prg_for_label(seed, parts.k_pi.data(), 3, (const uint8_t*)"PI", 2);
    BytePRG prg_dm = prg_for_label(seed, parts.k_dm.data(), 7, (const uint8_t*)"DM", 2);
    BytePRG prg_rk = prg_for_label(seed, parts.k_rk.data(), 7, (const uint8_t*)"RK", 2);
    BytePRG prg_iv = prg_for_label(seed, parts.k_iv.data(), 8, (const uint8_t*)"IV", 2);

    size_t wb = word_bytes_from_n(N);

    params->RK.clear(); params->IV.clear(); params->PI_perm.clear(); params->DM.clear();
    params->RK.reserve(nr+1); params->IV.reserve(nr+1);
    params->PI_perm.reserve(nr); params->DM.reserve(nr);

    for (int r=0; r<nr; ++r) {
        perm_t pi; make_permutation(prg_pi, pi);
        params->PI_perm.push_back(pi);
    }

    for (int r=0; r<nr; ++r) {
        bool ok = false;
        if (diffv == 1) {
            for (int t=0; t<10000; ++t) {
                mat_t dm; matrix_from_prg(prg_dm, N, wb, dm);
                if (is_invertible_mod(dm, N)) {
                    mat_t dmi; inv_3x3_mod(dm, dmi, N);
                    params->DM.push_back({dm, dmi});
                    ok = true; break;
                }
                if ((t & 63) == 0) yield();
            }
        } else if (diffv == 2) {
            // ... (если нужно, реализуй, но для теста variant=1)
        }
        if (!ok) ESP_LOGE(TAG, "Failed to generate DM");
    }

    for (int r=0; r<=nr; ++r) {
        bool ok = false;
        for (int t=0; t<10000; ++t) {
            mat_t rk; matrix_from_prg(prg_rk, N, wb, rk);
            if (addv == 1 && !is_elemwise_invertible(rk, N)) continue;
            params->RK.push_back(rk);
            ok = true; break;
        }
        if (!ok) ESP_LOGE(TAG, "Failed to generate RK");
    }

    for (int r=0; r<=nr; ++r) {
        mat_t iv; matrix_from_prg(prg_iv, N, wb, iv);
        params->IV.push_back(iv);
    }
}

// --------------------- packing ---------------------
void bytes_to_blocks(const uint8_t* in, size_t len, std::vector<mat_t>* blocks) {
    for (size_t i = 0; i < len; i += 9) {
        mat_t b = {{{0}}};
        size_t cl = std::min<size_t>(9, len - i);
        for (size_t k = 0; k < cl; ++k)
            b[k/3][k%3] = in[i + k];
        blocks->push_back(b);
    }
}

// --------------------- XorShift32 for rand IV ---------------------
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

// --------------------- encrypt / decrypt with timing ---------------------
void encrypt_block(const mat_t& M, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out) {
    uint32_t start = ESP.getCycleCount();
    out = M;
    add_round_key(out, params.RK[0], params.IV[0], n, add_variant);
    for (int r = 1; r <= (int)params.PI_perm.size(); ++r) {
        int idx = (block_index + r) % (int)params.PI_perm.size();
        mat_t temp;
        permute(out, params.PI_perm[idx], temp);
        diffuse(temp, params.DM[idx], out, n, diff_variant);
        add_round_key(out, params.RK[idx], params.IV[idx], n, add_variant);
    }
    enc_cyc1 += ESP.getCycleCount() - start;  // Исправил на enc_cyc1 для первого шифрования
}

void decrypt_block(const mat_t& C, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out) {
    uint32_t start = ESP.getCycleCount();
    out = C;
    for (int r = (int)params.PI_perm.size(); r >= 1; --r) {
        int idx = (block_index + r) % (int)params.PI_perm.size();
        inv_add_round_key(out, params.RK[idx], params.IV[idx], n, add_variant);
        mat_t temp;
        inv_diffuse(out, params.DM[idx], temp, n, diff_variant);
        inv_permute(temp, params.PI_perm[idx], out);
    }
    inv_add_round_key(out, params.RK[0], params.IV[0], n, add_variant);
    dec_cyc += ESP.getCycleCount() - start;
}

// --------------------- Гомоморфное сложение с таймингом ---------------------
void homomorphic_add(const mat_t& enc1, const mat_t& enc2, int64_t n, mat_t& out) {
    uint32_t start = ESP.getCycleCount();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            out[i][j] = modn(enc1[i][j] + enc2[i][j], n);
    hom_add_cyc += ESP.getCycleCount() - start;
}

// --------------------- тест ---------------------
static void run_test() {
    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32];   memset(sk,   0xAA, 32);
    uint8_t nonce[16]; memset(nonce, 0xBB, 16);

    RoundParams params_base;
    Serial.println("Generating round keys...");
    generate_round_params(sk, 32, nonce, 16, cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params_base);
    Serial.println("Keys ready.");

    uint8_t plain1[9] = {0x12,0x34,0x56,0x78,0x9A,0xBC,0xDE,0xF0,0x11};
    uint8_t plain2[9] = {0xAA,0xBB,0xCC,0xDD,0xEE,0xFF,0x11,0x22,0x33};
    std::vector<mat_t> blocks1, blocks2;
    bytes_to_blocks(plain1, 9, &blocks1);
    bytes_to_blocks(plain2, 9, &blocks2);
    mat_t M1 = blocks1[0];
    mat_t M2 = blocks2[0];

    XorShift32 rng(42);
    auto iv1 = rand_iv_list(cipher.nr, cipher.N, rng);
    auto iv2 = rand_iv_list(cipher.nr, cipher.N, rng);

    auto iv_sum = iv1;
    for (int r = 0; r < cipher.nr + 1; ++r)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                iv_sum[r][i][j] = modn(iv1[r][i][j] + iv2[r][i][j], cipher.N);

    RoundParams params1 = params_base; params1.IV = iv1;
    RoundParams params2 = params_base; params2.IV = iv2;
    RoundParams params_sum = params_base; params_sum.IV = iv_sum;

    // Проверка один раз
    mat_t enc1, enc2, sum_cipher, dec;
    encrypt_block(M1, params1, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc1);
    encrypt_block(M2, params2, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc2);
    homomorphic_add(enc1, enc2, cipher.N, sum_cipher);
    decrypt_block(sum_cipher, params_sum, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);

    bool correct = true;
    for (int i=0; i<3; i++)
        for (int j=0; j<3; j++)
            if (modn(M1[i][j] + M2[i][j], cipher.N) != dec[i][j]) correct = false;
    Serial.println(correct ? "OK: homomorphic decrypt == sum plaintext" : "FAIL: mismatch!");

    // === Одна операция ===
    Serial.println("\n=== Single homomorphic add ===");
    noInterrupts();
    uint32_t t0 = ESP.getCycleCount();
    homomorphic_add(enc1, enc2, cipher.N, sum_cipher);
    uint32_t add1 = ESP.getCycleCount() - t0;
    interrupts();
    Serial.printf("1 add: %lu cycles → %.4f µs\n", (unsigned long)add1, add1 / (float)ESP.getCpuFreqMHz());

    // === 5000 enc ===
    const size_t CHUNKS = 50;
    const size_t PER_CHUNK = 100;
    const size_t TOTAL_ITER = CHUNKS * PER_CHUNK;

    Serial.println("\n=== 5000 encryptions (1) ====");
    enc_cyc1 = 0;
    noInterrupts();
    t0 = ESP.getCycleCount();
    for (size_t c = 0; c < CHUNKS; c++) {
        for (size_t i = 0; i < PER_CHUNK; i++) {
            encrypt_block(M1, params1, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc1);
        }
        interrupts(); 
        yield(); 
        esp_task_wdt_reset();  // дополнительный сброс WDT
        delay(1); // Дополнительная пауза для стабильности
        noInterrupts();
    }
    uint32_t total_enc1 = ESP.getCycleCount() - t0;
    interrupts();

    float tus_enc1 = total_enc1 / (float)ESP.getCpuFreqMHz();
    Serial.printf("Total enc1: %lu cycles → %.2f µs\n", (unsigned long)total_enc1, tus_enc1);
    Serial.printf("Avg enc1:   %.4f µs/blk\n", tus_enc1 / TOTAL_ITER);

    Serial.println("\n=== 5000 encryptions (2) ====");
    enc_cyc2 = 0;
    noInterrupts();
    t0 = ESP.getCycleCount();
    for (size_t c = 0; c < CHUNKS; c++) {
        for (size_t i = 0; i < PER_CHUNK; i++) {
            encrypt_block(M2, params2, cipher.N, 0, cipher.add_variant, cipher.diff_variant, enc2);
        }
        interrupts(); 
        yield(); 
        esp_task_wdt_reset();  // дополнительный сброс WDT
        delay(1); // Дополнительная пауза для стабильности
        noInterrupts();
    }
    uint32_t total_enc2 = ESP.getCycleCount() - t0;
    interrupts();

    float tus_enc2 = total_enc2 / (float)ESP.getCpuFreqMHz();
    Serial.printf("Total enc2: %lu cycles → %.2f µs\n", (unsigned long)total_enc2, tus_enc2);
    Serial.printf("Avg enc2:   %.4f µs/blk\n", tus_enc2 / TOTAL_ITER);

    // === 5000 homomorphic adds ===
    Serial.println("\n=== 5000 homomorphic adds ====");
    hom_add_cyc = 0;
    noInterrupts();
    t0 = ESP.getCycleCount();
    for (size_t c = 0; c < CHUNKS; c++) {
        for (size_t i = 0; i < PER_CHUNK; i++) {
            homomorphic_add(enc1, enc2, cipher.N, sum_cipher);
        }
        interrupts(); 
        yield(); 
        esp_task_wdt_reset();  // дополнительный сброс WDT
        delay(1); // Дополнительная пауза для стабильности
        noInterrupts();
    }
    uint32_t total_add = ESP.getCycleCount() - t0;
    interrupts();

    float tus_add = total_add / (float)ESP.getCpuFreqMHz();
    Serial.printf("Total add: %lu cycles → %.2f µs\n", (unsigned long)total_add, tus_add);
    Serial.printf("Avg add:   %.4f µs/blk\n", tus_add / TOTAL_ITER);

    // === 5000 dec ===
    Serial.println("\n=== 5000 decryptions (sum) ====");
    dec_cyc = 0;
    noInterrupts();
    t0 = ESP.getCycleCount();
    for (size_t c = 0; c < CHUNKS; c++) {
        for (size_t i = 0; i < PER_CHUNK; i++) {
            decrypt_block(sum_cipher, params_sum, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);
        }
        interrupts(); 
        yield(); 
        esp_task_wdt_reset();  // дополнительный сброс WDT
        delay(1); // Дополнительная пауза для стабильности
        noInterrupts();
    }
    uint32_t total_dec = ESP.getCycleCount() - t0;
    interrupts();

    float tus_dec = total_dec / (float)ESP.getCpuFreqMHz();
    Serial.printf("Total dec: %lu cycles → %.2f µs\n", (unsigned long)total_dec, tus_dec);
    Serial.printf("Avg dec:   %.4f µs/blk\n", tus_dec / TOTAL_ITER);

    // Throughput
    Serial.println("\n=== Throughput (9 bytes) ====");
    Serial.printf("ENC1: %.4f µs/byte | %.1f bytes/sec\n",
                  tus_enc1 / (TOTAL_ITER * 9.0),
                  (TOTAL_ITER * 9.0) / (tus_enc1 / 1000000.0));
    Serial.printf("ENC2: %.4f µs/byte | %.1f bytes/sec\n",
                  tus_enc2 / (TOTAL_ITER * 9.0),
                  (TOTAL_ITER * 9.0) / (tus_enc2 / 1000000.0));
    Serial.printf("HOM ADD: %.4f µs/byte | %.1f bytes/sec\n",
                  tus_add / (TOTAL_ITER * 9.0),
                  (TOTAL_ITER * 9.0) / (tus_add / 1000000.0));
    Serial.printf("DEC: %.4f µs/byte | %.1f bytes/sec\n",
                  tus_dec / (TOTAL_ITER * 9.0),
                  (TOTAL_ITER * 9.0) / (tus_dec / 1000000.0));

    Serial.println("\n=== Test completed ===");
}

void setup() {
    Serial.begin(115200);
    while (!Serial) delay(10);
    delay(2000);
    Serial.println("\n=== RLHABC HOMOMORPHIC 9-byte latency benchmark ====");
    run_test();
}

void loop() {
    delay(10000);
}