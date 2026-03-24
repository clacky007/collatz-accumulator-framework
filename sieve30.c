/*
 * sieve30.c — Collatz smallest-counterexample sieve (C, 128-bit exact arithmetic)
 *
 * Companion to:
 *     "The Collatz Conjecture via the Accumulator Framework"
 *     by Christopher T.M. Clack, February 2026
 *
 * For each K from 3 to 30, enumerates all odd residues mod 2^K and tracks
 * the accumulator A_j = sum(c_i - a_i * log2(3)) through grind-collapse
 * cycles. A residue survives if A_j <= 0 at every resolvable step.
 *
 * Uses __uint128_t for the numerator computation to get exact 2-adic
 * valuations, even when cycles consume all available bits.
 *
 * Cross-validated against sieve_definitive.py for K = 3..22 (identical
 * results).
 *
 * Requirements: GCC with __uint128_t support (standard on Linux/macOS).
 *
 * Compile:
 *     gcc -O3 -march=native -o sieve30 sieve30.c -lm
 *
 * Run:
 *     ./sieve30
 *
 * Runtime: ~5 seconds to K=30 on modern hardware.
 */

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

/* Precomputed powers of 3 (fits in uint64 for a <= 40) */
static uint64_t pow3[41];
static uint64_t p_a[41];   /* 3^a - 2^a */

static void init_tables(void) {
    pow3[0] = 1;
    for (int a = 1; a <= 40; a++)
        pow3[a] = pow3[a-1] * 3ULL;
    for (int a = 0; a <= 40; a++)
        p_a[a] = pow3[a] - (1ULL << a);
}

static inline int trailing_ones_64(uint64_t n) {
    /* Count trailing 1-bits: ~n has trailing 0s where n has 1s */
    uint64_t m = ~n;
    if (m == 0) return 64;
    return __builtin_ctzll(m);
}

/* Count trailing zeros of a 128-bit value */
static inline int ctz128(__uint128_t x) {
    if (x == 0) return 128;
    uint64_t lo = (uint64_t)x;
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = (uint64_t)(x >> 64);
    return 64 + __builtin_ctzll(hi);
}

int main(void) {
    init_tables();

    const double LOG2_3 = log2(3.0);

    printf("# Collatz Smallest-Counterexample Sieve\n");
    printf("# 128-bit exact arithmetic\n");
    printf("#\n");
    printf("# %2s  %12s  %12s  %12s  %8s  %s\n",
           "K", "survivors", "total_odd", "density", "log2", "time");
    printf("# %s\n", "------------------------------------------------------------");
    fflush(stdout);

    for (int K = 3; K <= 30; K++) {
        clock_t t0 = clock();
        uint64_t total_odd = 1ULL << (K - 1);
        uint64_t survivors = 0;

        for (uint64_t n0 = 1; n0 < (1ULL << K); n0 += 2) {
            uint64_t current = n0;
            int bits_remaining = K;
            double accum = 0.0;
            int eliminated = 0;

            while (1) {
                int a0 = trailing_ones_64(current);

                /* Need at least a0+2 bits to resolve cycle type */
                if (a0 + 2 > bits_remaining)
                    break;

                /* Exact numerator via 128-bit arithmetic */
                __uint128_t num = (__uint128_t)pow3[a0] * current + p_a[a0];

                /* Exact 2-adic valuation */
                int c = ctz128(num);

                /* Update accumulator */
                double X = (double)c - (double)a0 * LOG2_3;
                accum += X;

                if (accum > 1e-12) {
                    eliminated = 1;
                    break;
                }

                /* Consumed all available bits? */
                if (c >= bits_remaining)
                    break;

                bits_remaining -= c;
                if (bits_remaining < 3)
                    break;

                /* Next iterate mod 2^bits_remaining */
                __uint128_t next_full = num >> c;
                current = (uint64_t)next_full & ((1ULL << bits_remaining) - 1);

                if ((current & 1) == 0)
                    break;
            }

            if (!eliminated)
                survivors++;
        }

        double density = (double)survivors / (double)total_odd;
        double log_dens = log2(density);
        double elapsed = (double)(clock() - t0) / CLOCKS_PER_SEC;

        printf("  %2d  %12lu  %12lu  %12.8f  %8.4f  (%.1fs)\n",
               K, (unsigned long)survivors, (unsigned long)total_odd,
               density, log_dens, elapsed);
        fflush(stdout);
    }

    return 0;
}
