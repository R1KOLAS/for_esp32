// ===================== RLHABC decryption latency test – 9 байт =====================

#include <Arduino.h>
#include <esp_log.h>
#include <mbedtls/sha256.h>
#include <esp_task_wdt.h>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <utility>
#include <initializer_list>
#include <esp_system.h>

#define TAG "RLHABC"

using mat_t = std::array<std::array<int64_t, 3>, 3>;
using perm_t = std::array<int64_t, 9>;
using mat_list_t = std::vector<mat_t>;
using perm_list_t = std::vector<perm_t>;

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
#if defined(__SIZEOF_INT128__)
    __int128 prod = (__int128)modn(a, n) * (__int128)modn(b, n);
    return modn((int64_t)(prod % (__int128)n), n);
#else
    uint64_t ua = modn(a, n), ub = modn(b, n), un = n;
    return (int64_t)((ua * ub) % un);
#endif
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

void elemwise_inv(const mat_t& RK, mat_t& out, int64_t n) {
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            out[i][j] = modinv(RK[i][j], n);
}

void add_round_key(mat_t& M, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    // Только вариант 1
    elemwise_mul_add(M, RK, IV, M, n);
}

void inv_add_round_key(mat_t& C, const mat_t& RK, const mat_t& IV, int64_t n, int variant) {
    // Только вариант 1
    mat_t rk_inv;
    elemwise_inv(RK, rk_inv, n);
    mat_t temp;
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            temp[i][j] = modn(C[i][j] - IV[i][j], n);
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j)
            C[i][j] = modn(mul_mod(temp[i][j], rk_inv[i][j], n), n);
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
    // Только вариант 1
    mat_t tmp;
    matmul_mod(DM_pack[1], M, tmp, n);
    matmul_mod(tmp, DM_pack[0], out, n);
}

void inv_diffuse(const mat_t& C, const std::vector<mat_t>& DM_pack, mat_t& out, int64_t n, int variant) {
    // Только вариант 1
    mat_t tmp;
    matmul_mod(DM_pack[0], C, tmp, n);
    matmul_mod(tmp, DM_pack[1], out, n);
}

// --------------------- SHA & PRG ---------------------
// (оставляем без изменений, так как нужна генерация ключей)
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
    params->RK.reserve(nr+1); params->IV.reserve(nr+1); params->PI_perm.reserve(nr); params->DM.reserve(nr);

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

// --------------------- decrypt with timing ---------------------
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

// --------------------- тест ---------------------
static void run_test() {
    RLHABC cipher = {65537, 65521, 65537LL * 65521, 2, 1, 1};

    uint8_t sk[32];   memset(sk,   0xAA, 32);
    uint8_t nonce[16]; memset(nonce, 0xBB, 16);

    RoundParams params;
    Serial.println("Generating round keys...");
    generate_round_params(sk, 32, nonce, 16, cipher.nr, cipher.N, cipher.add_variant, cipher.diff_variant, &params);
    Serial.println("Keys ready.");

    // Входной зашифрованный блок (твой hex)
    mat_t C = {{
        {0x5CF70C68, 0x5A315CF,  0x55E1719C},
        {0xDCAE453F, 0x696AA8A9, 0xC72EADFD},
        {0xB09E3983, 0x71293429, 0xDD1ED7C2}
    }};

    mat_t dec;

    Serial.println("\n=== Single decryption ===");

    noInterrupts();
    uint32_t t0 = ESP.getCycleCount();
    decrypt_block(C, params, cipher.N, 0, cipher.add_variant, cipher.diff_variant, dec);
    uint32_t cycles = ESP.getCycleCount() - t0;
    interrupts();

    float us = cycles / (float)ESP.getCpuFreqMHz();

    Serial.printf("Decryption: %lu cycles → %.2f µs\n", (unsigned long)cycles, us);
    Serial.printf("Per byte:   %.2f µs/byte → %.1f bytes/sec\n", us / 9.0, (9.0 * 1000000.0) / us);

    Serial.println("\nDecrypted (hex):");
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            Serial.printf("%02llX ", (unsigned long long)dec[i][j] & 0xFF);
        }
        Serial.println();
    }

    Serial.println("\n=== Test completed ===");
}

void setup() {
    Serial.begin(115200);
    while (!Serial) delay(10);
    delay(2000);
    Serial.println("\n=== RLHABC decryption latency benchmark ===");
    run_test();
}

void loop() {
    delay(10000);
}