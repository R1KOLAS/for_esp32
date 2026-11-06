#ifndef RLHABC_POWER_ROUNDS
#define RLHABC_POWER_ROUNDS 2
#endif

#if RLHABC_POWER_ROUNDS == 2 && RLHABC_POWER_DIFF_VARIANT == 1
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v1.bin"
#elif RLHABC_POWER_ROUNDS == 2 && RLHABC_POWER_DIFF_VARIANT == 3
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v3.bin"
#elif RLHABC_POWER_ROUNDS == 2 && RLHABC_POWER_DIFF_VARIANT == 4
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v4.bin"
#elif RLHABC_POWER_ROUNDS == 3 && RLHABC_POWER_DIFF_VARIANT == 1
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v1_r3.bin"
#elif RLHABC_POWER_ROUNDS == 3 && RLHABC_POWER_DIFF_VARIANT == 3
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v3_r3.bin"
#elif RLHABC_POWER_ROUNDS == 3 && RLHABC_POWER_DIFF_VARIANT == 4
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v4_r3.bin"
#elif RLHABC_POWER_ROUNDS == 4 && RLHABC_POWER_DIFF_VARIANT == 1
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v1_r4.bin"
#elif RLHABC_POWER_ROUNDS == 4 && RLHABC_POWER_DIFF_VARIANT == 3
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v3_r4.bin"
#elif RLHABC_POWER_ROUNDS == 4 && RLHABC_POWER_DIFF_VARIANT == 4
#define CIPHER_FILE "src/rlhabc_power/data/ciphertext_v4_r4.bin"
#else
#error "Invalid diffusion variant or round count"
#endif

.section .rodata
.balign 4
.global rlhabc_power_ciphertext_start
rlhabc_power_ciphertext_start:
.incbin CIPHER_FILE
.global rlhabc_power_ciphertext_end
rlhabc_power_ciphertext_end:
