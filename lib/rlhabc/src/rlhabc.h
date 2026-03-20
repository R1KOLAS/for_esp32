#pragma once

#include <cstddef>
#include <cstdint>
#include <array>
#include <vector>

namespace rlhabc {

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
    int64_t p;
    int64_t q;
    int64_t N;
    int nr;
    int add_variant;
    int diff_variant;
};

int64_t gcd(int64_t a, int64_t b);
int64_t modn(int64_t a, int64_t n);
int64_t mul_mod(int64_t a, int64_t b, int64_t n);
int64_t modinv(int64_t a, int64_t n);

bool is_invertible_mod(const mat_t& A, int64_t n);
bool is_elemwise_invertible(const mat_t& RK, int64_t n);

bool generate_round_params(const uint8_t* SK, size_t sk_len,
                           const uint8_t* nonce, size_t nonce_len,
                           int nr, int64_t N, int add_variant, int diff_variant,
                           RoundParams* params);

void bytes_to_blocks(const uint8_t* plaintext, size_t len, std::vector<mat_t>* blocks);
void blocks_to_bytes(const std::vector<mat_t>& blocks, uint8_t* out, size_t original_len);

void encrypt_block(const mat_t& M, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out);
void decrypt_block(const mat_t& C, const RoundParams& params, int64_t n,
                   int block_index, int add_variant, int diff_variant, mat_t& out);

class XorShift32 {
public:
    explicit XorShift32(uint32_t seed);
    uint32_t next_u32();
private:
    uint32_t state;
};

std::vector<mat_t> rand_iv_list(int nr, int64_t n, XorShift32& rng);

}  // namespace rlhabc
