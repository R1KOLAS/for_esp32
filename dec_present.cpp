// Decryption Sketch

#include <Arduino.h>
#include <cstdint>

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

/* Генерация раундовых ключей (80 бит) */
void present80_key_schedule(const uint8_t *key) {
    // Загружаем 80-битный ключ: key[0..9] (10 байт)
    uint64_t k_hi = 0;
    uint16_t k_lo = 0;
    
    // k_hi содержит биты [79:16]
    for (int i = 0; i < 8; i++) {
        k_hi = (k_hi << 8) | key[i];
    }
    // k_lo содержит биты [15:0]
    k_lo = ((uint16_t)key[8] << 8) | key[9];
    
    for (int i = 0; i < 32; i++) {
        // Извлекаем раундовый ключ (биты [79:16])
        round_keys[i] = k_hi;
        
        // 1. Циклический сдвиг влево на 61 бит (эквивалентно сдвигу вправо на 19)
        // Для 80-битного регистра: [k_hi(64 bits) | k_lo(16 bits)]
        uint64_t temp_hi = k_hi;
        uint16_t temp_lo = k_lo;
        
        k_hi = (temp_hi >> 19) | ((uint64_t)temp_lo << 45) | ((uint64_t)(temp_hi & 0x07) << 61);
        k_lo = (uint16_t)(temp_hi >> 3) & 0xFFFF;
        
        // 2. S-box на старшие 4 бита (биты [79:76])
        uint8_t s = (k_hi >> 60) & 0xF;
        k_hi = (k_hi & 0x0FFFFFFFFFFFFFFFULL) | ((uint64_t)SBOX[s] << 60);
        
        // 3. XOR раундового номера в биты [19:15] 80-битного ключа
        uint8_t counter = (i + 1) & 0x1F;
        k_hi ^= ((uint64_t)(counter >> 1) & 0x0F);
        k_lo ^= (uint16_t)((counter & 0x01) << 15);
    }
}

/* Обратная перестановка битов */
uint64_t present_pbox_inv(uint64_t s) {
    uint64_t t = 0;
    for (int i = 0; i < 64; i++) {
        int pos = (i == 63) ? 63 : (16 * i) % 63;
        t |= ((s >> pos) & 1ULL) << i;
    }
    return t;
}

/* Дешифрование блока */
IRAM_ATTR uint64_t present80_decrypt(uint64_t block) {
    uint64_t state = block ^ round_keys[31];
    
    for (int r = 30; r >= 0; r--) {
        // Обратный P-box
        state = present_pbox_inv(state);
        
        // Обратный S-box слой
        uint64_t tmp = 0;
        for (int n = 0; n < 16; n++) {
            tmp |= (uint64_t)SBOX_INV[(state >> (n * 4)) & 0xF] << (n * 4);
        }
        
        // AddRoundKey (обратный)
        state = tmp ^ round_keys[r];
    }
    
    return state;
}

void setup() {
    Serial.begin(115200);
    delay(10000); // Задержка 10 секунд для инициализации Serial
    pinMode(2, INPUT); // Вход для сигнала от DIO ELVIS II++
    uint8_t key[10] = {0x00, 0x00, 0x00, 0x00, 0x00, 
                       0x00, 0x00, 0x00, 0x00, 0x00};

    Serial.println("=== Starting PRESENT-80 Decryption test ===");
    present80_key_schedule(key);
    uint64_t pt = 0x6f7220676e696c63; // plaintext (используем для дешифрования, как указано)
    size_t data_size = sizeof(pt); // размер в байтах
    uint32_t data_bits = data_size * 8; // размер в битах

    Serial.print("Input for decryption (PT as placeholder) = 0x");
    Serial.println(pt, HEX);
    Serial.print("Data size: ");
    Serial.print(data_size);
    Serial.print(" bytes (");
    Serial.print(data_bits);
    Serial.println(" bits)");

    // Измерение времени одной итерации дешифрования
    Serial.println("=== Measuring single decryption ===");
    volatile uint64_t dec = 0;
    noInterrupts();
    uint32_t start_cycles = ESP.getCycleCount();
    dec = present80_decrypt(pt);
    uint32_t dec_cycles = ESP.getCycleCount() - start_cycles;
    interrupts();
    float dec_time_us = dec_cycles / (float)ESP.getCpuFreqMHz();

    Serial.print("Decrypted text (DEC) = 0x");
    Serial.println(dec, HEX);
    Serial.print("CPU Frequency: ");
    Serial.print(ESP.getCpuFreqMHz());
    Serial.println(" MHz");
    Serial.print("Cycles for 1 decryption: ");
    Serial.println(dec_cycles);
    Serial.print("Time for 1 decryption: ");
    Serial.print(dec_time_us, 4);
    Serial.println(" microseconds");
}

void loop() {
    Serial.println("Waiting for signal on pin 2...");
    while (digitalRead(2) == LOW) { delay(1); } // Ждать сигнала HIGH
    Serial.println("Signal received, starting 5000 decryptions...");

    // Измерение времени 5000 итераций дешифрования (ESP.getCycleCount)
    Serial.println("\n=== Measuring 5000 decryptions (ESP.getCycleCount) ===");
    volatile uint64_t dummy = 0;
    volatile uint64_t dec = 0;
    uint64_t pt = 0x6f7220676e696c63;
    const size_t CHUNKS = 20;
    const size_t PER_CHUNK = 250;
    noInterrupts();
    uint32_t start_cycles = ESP.getCycleCount();
    for (size_t chunk = 0; chunk < CHUNKS; chunk++) {
        for (size_t i = 0; i < PER_CHUNK; i++) {
            dec = present80_decrypt(pt);
            dummy += dec;
        }
        interrupts();  // Временно включаем прерывания
        yield();       // Сбрасываем WDT
        noInterrupts();  // Отключаем снова
    }
    uint32_t dec_cycles = ESP.getCycleCount() - start_cycles;
    interrupts();
    float dec_time_us = dec_cycles / (float)ESP.getCpuFreqMHz();
    const size_t ITERATIONS = CHUNKS * PER_CHUNK;
    size_t data_size = sizeof(pt);

    Serial.println();  // Переход на новую строку после точек
    Serial.print("Total cycles for 5000 decryptions: ");
    Serial.println(dec_cycles);
    Serial.print("Total time for 5000 decryptions: ");
    Serial.print(dec_time_us, 4);
    Serial.println(" microseconds");
    Serial.print("Average time per decryption: ");
    Serial.print(dec_time_us / ITERATIONS, 4);
    Serial.println(" microseconds");

    Serial.println("=== Decryption ===");
    Serial.print(dec_time_us / (ITERATIONS * data_size), 4);
    Serial.println(" mc/byte");
    Serial.print((data_size * ITERATIONS) / (dec_time_us / 1000000), 4);
    Serial.println(" bytes/c");

}