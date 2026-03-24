/*
 * carry_mixing.c
 *
 * Investigates the carry-chain mixing mechanism for the Collatz conjecture.
 *
 * Tests:
 * 1. Equidistribution of n_J mod 2^L along individual orbits
 * 2. Correlation between successive cycle types (a_j, a_{j+1})
 * 3. Cesaro convergence of cycle-type frequencies to 2^{-c}
 * 4. Carry contamination: how deep does the carry from one cycle reach?
 * 5. Affine multiplier analysis: 3^{S_a} mod 2^M progression
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;
static const double LOG2_3 = 1.5849625007211562;

static inline int ctz128(u128 x) {
    uint64_t lo = (uint64_t)x;
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = (uint64_t)(x >> 64);
    if (hi != 0) return 64 + __builtin_ctzll(hi);
    return 128;
}

static inline int trailing_ones_128(u128 n) { return ctz128(n + 1); }
static inline int bit_length_128(u128 n) {
    if (n == 0) return 0;
    uint64_t hi = (uint64_t)(n >> 64);
    if (hi != 0) return 128 - __builtin_clzll(hi);
    return 64 - __builtin_clzll((uint64_t)n);
}

static u128 syracuse_cycle_128(u128 n, int *a_out, int *c_out) {
    int a = trailing_ones_128(n);
    *a_out = a;
    u128 x = n;
    int total_c = 0;
    for (int i = 0; i < a; i++) {
        u128 lim = ((u128)1 << 126);
        if (x > lim / 3) { *c_out = 0; return 0; }
        u128 y = 3 * x + 1;
        int v = ctz128(y);
        total_c += v;
        x = y >> v;
    }
    *c_out = total_c;
    return x;
}

/* ================================================================
 * TEST 1: Equidistribution of n_J mod 2^L
 *
 * For a given starting integer n0, run the orbit for many cycles
 * and track n_J mod 2^L for L = 2, 4, 6, 8.
 * Compare to uniform distribution via chi-squared.
 * ================================================================ */

typedef struct {
    int L;
    int num_classes;  /* 2^{L-1} odd residues */
    uint64_t *counts;
    uint64_t total;
} EquidistTest;

static void equidist_init(EquidistTest *t, int L) {
    t->L = L;
    t->num_classes = 1 << (L - 1);  /* odd residues mod 2^L */
    t->counts = calloc(t->num_classes, sizeof(uint64_t));
    t->total = 0;
}

static void equidist_add(EquidistTest *t, u128 n) {
    /* n is odd; map to index among odd residues mod 2^L */
    uint64_t r = (uint64_t)(n & (((u128)1 << t->L) - 1));
    /* odd residues: 1, 3, 5, ..., 2^L - 1 -> indices 0, 1, 2, ... */
    int idx = (int)(r >> 1);  /* r = 2*idx + 1 */
    if (idx < t->num_classes) {
        t->counts[idx]++;
        t->total++;
    }
}

static double equidist_chi2(EquidistTest *t) {
    double expected = (double)t->total / t->num_classes;
    double chi2 = 0;
    for (int i = 0; i < t->num_classes; i++) {
        double d = t->counts[i] - expected;
        chi2 += d * d / expected;
    }
    return chi2;
}

/* Reduced chi2 = chi2 / dof where dof = num_classes - 1 */
static double equidist_reduced_chi2(EquidistTest *t) {
    return equidist_chi2(t) / (t->num_classes - 1);
}

static void equidist_free(EquidistTest *t) { free(t->counts); }

/* ================================================================
 * TEST 2: Cycle-type correlation
 *
 * Track pairs (a_j, a_{j+1}) and compute the correlation
 * coefficient. Independence predicts zero correlation.
 * ================================================================ */

typedef struct {
    double sum_a;
    double sum_a_next;
    double sum_a_sq;
    double sum_a_next_sq;
    double sum_a_a_next;
    uint64_t count;
    /* also track (a_j, a_{j+2}) for lag-2 correlation */
    double sum_a_lag2;
    double sum_a_sq_lag2;
    double sum_a_a_lag2;
    uint64_t count_lag2;
} CorrelTest;

static void correl_init(CorrelTest *t) { memset(t, 0, sizeof(CorrelTest)); }

/* ================================================================
 * TEST 3: Cesaro convergence of margin
 *
 * Track running average of X_j = c_j - a_j * log2(3)
 * and see how it converges to E[X] = 0.830
 * ================================================================ */

typedef struct {
    double cumul_X;
    int J;
    /* snapshot at specific J values */
    double avg_at_10, avg_at_50, avg_at_100, avg_at_500, avg_at_1000;
} CesaroTest;

/* ================================================================
 * TEST 4: Carry contamination depth
 *
 * After one cycle with parameters (a, c), how many bits of the
 * output are "contaminated" by the carry from the input's known bits?
 *
 * Measure: for two inputs n1, n2 that agree on the lowest K bits
 * but differ above, how many low-order bits of S(n1) and S(n2) agree?
 * ================================================================ */

static void carry_contamination_test(void) {
    printf("================================================================\n");
    printf("CARRY CONTAMINATION DEPTH\n");
    printf("================================================================\n\n");
    
    /* For various a values, take two numbers that agree on lowest K bits
     * but differ at bit K, and check how many low bits of the outputs agree */
    
    printf("Bits of agreement in output for inputs differing at bit K:\n");
    printf("  a  | K=c+2 | K=c+4 | K=c+6 | K=c+8 | K=c+10 | K=c+12\n");
    printf("-----|-------|-------|-------|-------|--------|-------\n");
    
    for (int a_test = 1; a_test <= 10; a_test++) {
        printf("  %2d |", a_test);
        
        /* Find an integer with trailing 1-run exactly a_test */
        /* Pattern: a_test ones followed by a zero: (2^a_test - 1) */
        u128 base = ((u128)1 << a_test) - 1; /* lowest a_test bits = 1, bit a_test = 0 */
        /* Make sure bit a_test is 0: base has bits 0..a_test-1 = 1, bit a_test = 0 already */
        /* Need base to be odd and have trailing 1-run exactly a_test */
        /* base = 2^a_test - 1, e.g. a=3: base = 7 = 111_2. trailing_ones = 3. OK. */
        /* But we need bit a_test to be 0: base = 0...0_0_111...1 */
        /* base = (2^a_test - 1) already has this if a_test < bit_length. Let's add a 1 bit above: */
        /* Make it a definite number: base | (1 << (a_test + 1)) */
        /* e.g. a=3: 10111 = 23. trailing_ones = 3. OK. */
        base = ((u128)1 << (a_test + 1)) | (((u128)1 << a_test) - 1);
        
        int a0, c0;
        u128 test = syracuse_cycle_128(base, &a0, &c0);
        if (a0 != a_test || test == 0) {
            printf(" skip (a mismatch)\n");
            continue;
        }
        
        /* Now try differing at various positions above c0 */
        for (int delta_k = 2; delta_k <= 12; delta_k += 2) {
            int K = c0 + delta_k;
            
            /* n1 = base (with some pattern in high bits) */
            /* n2 = base XOR (1 << K) -- flip bit K */
            u128 n1 = base | ((u128)1 << (K + 5)); /* ensure enough high bits */
            u128 n2 = n1 ^ ((u128)1 << K);
            
            /* Both should have same cycle type since they agree on low c0+1 bits */
            int a1, c1, a2, c2;
            u128 s1 = syracuse_cycle_128(n1, &a1, &c1);
            u128 s2 = syracuse_cycle_128(n2, &a2, &c2);
            
            if (s1 == 0 || s2 == 0 || a1 != a2 || c1 != c2) {
                printf("  err |");
                continue;
            }
            
            /* Count agreeing low bits */
            u128 diff = s1 ^ s2;
            int agree = 0;
            if (diff == 0) {
                agree = 128;
            } else {
                agree = ctz128(diff);
            }
            
            /* The "useful" agreement is agree - 0 (since output is odd, bit 0 always agrees) */
            /* Report agreement relative to expected K - c (bits that "should" agree) */
            printf(" %5d |", agree);
        }
        printf("\n");
    }
    printf("\n");
    printf("Note: If bit K of input flips bit K-c of output, agreement = K-c.\n");
    printf("Extra agreement beyond K-c indicates carry contamination still present.\n");
    printf("Less agreement means carry MIXING is destroying the signal.\n\n");
}

/* ================================================================
 * MAIN ORBIT ANALYSIS
 * ================================================================ */

static void analyse_orbit(u128 n0, int max_cycles, const char *label) {
    printf("\n================================================================\n");
    printf("ORBIT ANALYSIS: %s (B=%d)\n", label, bit_length_128(n0));
    printf("================================================================\n");
    
    /* Equidistribution tests */
    EquidistTest eq[4];
    int Lvals[] = {4, 6, 8, 10};
    for (int i = 0; i < 4; i++) equidist_init(&eq[i], Lvals[i]);
    
    /* Correlation test */
    int prev_a = -1, prev_prev_a = -1;
    double sum_a = 0, sum_a2 = 0;
    double sum_a_next = 0, sum_ab = 0;
    uint64_t npairs = 0;
    double sum_ab_lag2 = 0;
    uint64_t npairs_lag2 = 0;
    
    /* Cesaro test */
    double cumul_X = 0;
    double cumul_a = 0;
    int total_cycles = 0;
    
    /* Cycle-type frequency test */
    uint64_t a_freq[32] = {0};
    uint64_t c_freq[64] = {0};
    
    /* V-value distribution */
    uint64_t v_freq[32] = {0};
    
    /* Track running Cesaro average */
    double snapshots_J[] = {10, 50, 100, 200, 500, 1000, 2000, 5000};
    int nsnapshots = 8;
    int snap_idx = 0;
    
    printf("\nCesaro convergence of mean margin (E[X] = 0.830):\n");
    printf("    J  | avg(X)  | avg(a) | avg(c) | avg(v)\n");
    printf("-------|---------|--------|--------|-------\n");
    
    u128 n = n0;
    double cumul_c_dbl = 0;
    double cumul_v_dbl = 0;
    
    for (int j = 0; j < max_cycles && n > 1; j++) {
        int a, c;
        u128 next = syracuse_cycle_128(n, &a, &c);
        if (next == 0) break;
        
        int v = c - (a - 1);
        double X = (double)c - (double)a * LOG2_3;
        
        /* Equidistribution: record n mod 2^L */
        for (int i = 0; i < 4; i++) equidist_add(&eq[i], n);
        
        /* Cycle-type frequencies */
        if (a < 32) a_freq[a]++;
        if (c < 64) c_freq[c]++;
        if (v < 32) v_freq[v]++;
        
        /* Correlation */
        if (prev_a >= 0) {
            sum_a += prev_a;
            sum_a_next += a;
            sum_a2 += prev_a * prev_a;
            sum_ab += prev_a * a;
            npairs++;
        }
        if (prev_prev_a >= 0) {
            sum_ab_lag2 += prev_prev_a * a;
            npairs_lag2++;
        }
        
        /* Cesaro */
        cumul_X += X;
        cumul_a += a;
        cumul_c_dbl += c;
        cumul_v_dbl += v;
        total_cycles = j + 1;
        
        /* Snapshots */
        if (snap_idx < nsnapshots && total_cycles >= (int)snapshots_J[snap_idx]) {
            printf(" %5d | %+7.4f | %6.3f | %6.3f | %5.3f\n",
                   total_cycles,
                   cumul_X / total_cycles,
                   cumul_a / total_cycles,
                   cumul_c_dbl / total_cycles,
                   cumul_v_dbl / total_cycles);
            snap_idx++;
        }
        
        prev_prev_a = prev_a;
        prev_a = a;
        n = next;
    }
    
    /* Final Cesaro */
    if (total_cycles > 0) {
        printf(" %5d | %+7.4f | %6.3f | %6.3f | %5.3f  [final]\n",
               total_cycles,
               cumul_X / total_cycles,
               cumul_a / total_cycles,
               cumul_c_dbl / total_cycles,
               cumul_v_dbl / total_cycles);
    }
    
    /* Equidistribution results */
    printf("\nEquidistribution mod 2^L (reduced chi2; expect ~1.0 if uniform):\n");
    for (int i = 0; i < 4; i++) {
        if (eq[i].total > 100) {
            printf("  L=%2d: reduced_chi2 = %8.4f  (classes=%d, samples=%llu)\n",
                   Lvals[i], equidist_reduced_chi2(&eq[i]),
                   eq[i].num_classes,
                   (unsigned long long)eq[i].total);
        }
    }
    
    /* Correlation results */
    if (npairs > 10) {
        double mean_a = sum_a / npairs;
        double mean_b = sum_a_next / npairs;
        double var_a = sum_a2 / npairs - mean_a * mean_a;
        double cov_ab = sum_ab / npairs - mean_a * mean_b;
        double corr = (var_a > 0) ? cov_ab / var_a : 0;  /* simplified: assume var(a) = var(a_next) */
        
        printf("\nLag-1 correlation of trailing 1-run a_j:\n");
        printf("  corr(a_j, a_{j+1}) = %+.6f  (expect 0 under independence)\n", corr);
        printf("  significance: |corr| * sqrt(N) = %.2f  (>2 is significant)\n",
               fabs(corr) * sqrt((double)npairs));
    }
    if (npairs_lag2 > 10) {
        double mean_a2 = sum_a / npairs;  /* approximate */
        double cov_lag2 = sum_ab_lag2 / npairs_lag2 - mean_a2 * mean_a2;
        double var_a2 = sum_a2 / npairs - mean_a2 * mean_a2;
        double corr2 = (var_a2 > 0) ? cov_lag2 / var_a2 : 0;
        printf("  corr(a_j, a_{j+2}) = %+.6f  (lag-2)\n", corr2);
    }
    
    /* Cycle-type frequency comparison */
    printf("\nTrailing 1-run frequency (Cesaro, J=%d):\n", total_cycles);
    printf("   a | observed | iid 2^{-a} | ratio\n");
    printf("-----|----------|------------|------\n");
    for (int a = 1; a <= 15 && a_freq[a] > 0; a++) {
        double obs = (double)a_freq[a] / total_cycles;
        double iid = pow(0.5, a);
        printf("  %2d | %8.6f | %10.6f | %.4f\n", a, obs, iid, obs / iid);
    }
    
    printf("\nCollapse parameter v frequency:\n");
    printf("   v | observed | iid 2^{-v} | ratio\n");
    printf("-----|----------|------------|------\n");
    for (int v = 2; v <= 12 && v_freq[v] > 0; v++) {
        double obs = (double)v_freq[v] / total_cycles;
        double iid = pow(0.5, v);
        printf("  %2d | %8.6f | %10.6f | %.4f\n", v, obs, iid, obs / iid);
    }
    
    for (int i = 0; i < 4; i++) equidist_free(&eq[i]);
}

/* ================================================================
 * BATCH ANALYSIS: Many orbits, aggregate statistics
 * ================================================================ */

static void batch_equidist_test(int B, int ncycles_per_orbit, uint64_t num_orbits) {
    printf("\n================================================================\n");
    printf("BATCH EQUIDISTRIBUTION: B=%d, %d cycles/orbit, %llu orbits\n",
           B, ncycles_per_orbit, (unsigned long long)num_orbits);
    printf("================================================================\n");
    
    /* For each orbit, compute reduced chi2 for mod 2^6, and collect distribution */
    double chi2_sum = 0;
    double chi2_max = 0;
    int chi2_above_2 = 0;  /* count of orbits with reduced chi2 > 2 */
    int chi2_above_3 = 0;
    
    /* Also track aggregate correlation */
    double total_corr = 0;
    int valid_corrs = 0;
    
    uint64_t rng = 0xCAFE1234 ^ (uint64_t)B;
    uint64_t lo = (uint64_t)1 << (B - 1);
    
    for (uint64_t orbit = 0; orbit < num_orbits; orbit++) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        uint64_t r = rng >> (64 - (B - 2));
        u128 n0 = (u128)(lo + 2 * r + 1);
        
        EquidistTest eq;
        equidist_init(&eq, 6);  /* mod 2^6 = 64, 32 odd classes */
        
        u128 n = n0;
        int prev_a = -1;
        double sa = 0, sb = 0, sa2 = 0, sab = 0;
        int np = 0;
        
        for (int j = 0; j < ncycles_per_orbit && n > 1; j++) {
            int a, c;
            u128 next = syracuse_cycle_128(n, &a, &c);
            if (next == 0) break;
            
            equidist_add(&eq, n);
            
            if (prev_a >= 0) {
                sa += prev_a; sb += a;
                sa2 += prev_a * prev_a;
                sab += prev_a * a;
                np++;
            }
            prev_a = a;
            n = next;
        }
        
        if (eq.total >= 50) {
            double rc2 = equidist_reduced_chi2(&eq);
            chi2_sum += rc2;
            if (rc2 > chi2_max) chi2_max = rc2;
            if (rc2 > 2.0) chi2_above_2++;
            if (rc2 > 3.0) chi2_above_3++;
        }
        
        if (np >= 10) {
            double ma = sa / np;
            double va = sa2 / np - ma * ma;
            double mb = sb / np;
            double cov = sab / np - ma * mb;
            if (va > 0.01) {
                total_corr += cov / va;
                valid_corrs++;
            }
        }
        
        equidist_free(&eq);
    }
    
    printf("  Reduced chi2 (mod 2^6, %d odd classes):\n", 32);
    printf("    mean = %.4f  (expect ~1.0)\n", chi2_sum / num_orbits);
    printf("    max  = %.4f\n", chi2_max);
    printf("    P(chi2 > 2) = %.4f  (expect ~0.001)\n",
           (double)chi2_above_2 / num_orbits);
    printf("    P(chi2 > 3) = %.4f\n",
           (double)chi2_above_3 / num_orbits);
    
    if (valid_corrs > 0) {
        printf("  Mean lag-1 correlation: %.6f  (expect 0)\n",
               total_corr / valid_corrs);
    }
}

/* ================================================================
 * AFFINE MULTIPLIER ANALYSIS
 *
 * The iterate after J cycles is n_J = (3^{S_a} * n0 + Q_J) / 2^{S_c}.
 * Modulo 2^L, the key quantity is 3^{S_a} mod 2^L.
 * How does this sequence behave?
 * ================================================================ */

static void affine_multiplier_analysis(void) {
    printf("\n================================================================\n");
    printf("AFFINE MULTIPLIER: 3^k mod 2^L\n");
    printf("================================================================\n\n");
    
    /* The multiplicative group mod 2^L has order 2^{L-2} for L >= 3 */
    /* 3 is a generator (primitive root) of this group */
    /* So 3^k cycles through all 2^{L-2} odd residues {1, 3, 5, ..., 2^L-1} */
    /* with period 2^{L-2} */
    
    for (int L = 4; L <= 12; L += 2) {
        uint64_t mod = (uint64_t)1 << L;
        uint64_t order = (uint64_t)1 << (L - 2);
        
        /* Verify 3 is a generator */
        uint64_t x = 1;
        int period = 0;
        do {
            x = (3 * x) % mod;
            period++;
        } while (x != 1 && period < (int)(2 * order));
        
        printf("  L=%2d: group order = %llu, period of 3 = %d, "
               "generator = %s\n",
               L, (unsigned long long)order, period,
               (period == (int)order) ? "YES" : "NO");
    }
    
    printf("\n");
    printf("Key insight: 3 is a primitive root mod 2^L for all L >= 3.\n");
    printf("So 3^{S_a} mod 2^L visits every odd residue exactly once\n");
    printf("in each period of 2^{L-2} steps.\n\n");
    
    printf("For the orbit, S_a increases by a_j at each step.\n");
    printf("If the a_j values are varied enough, 3^{S_a} mod 2^L\n");
    printf("will equidistribute among odd residues.\n\n");
    
    /* Check: for a specific orbit, how does 3^{S_a(J)} mod 2^L behave? */
    /* Use the B=29 champion orbit */
    u128 n0 = 319804831;
    u128 n = n0;
    
    printf("3^{S_a} mod 2^8 along champion orbit (B=29):\n");
    uint64_t S_a = 0;
    uint64_t pow3_mod256 = 1;
    int resid_count[256] = {0};
    
    for (int j = 0; j < 200 && n > 1; j++) {
        int a, c;
        u128 next = syracuse_cycle_128(n, &a, &c);
        if (next == 0) break;
        
        S_a += a;
        /* update 3^{S_a} mod 256 */
        for (int i = 0; i < a; i++)
            pow3_mod256 = (pow3_mod256 * 3) % 256;
        
        resid_count[pow3_mod256]++;
        
        if (j < 20) {
            printf("  J=%2d: a=%2d, S_a=%3llu, 3^{S_a} mod 256 = %3llu\n",
                   j, a, (unsigned long long)S_a,
                   (unsigned long long)pow3_mod256);
        }
        
        n = next;
    }
    
    /* Check equidistribution of 3^{S_a} mod 256 among odd residues */
    int odd_classes = 128;
    int total_samples = 0;
    double chi2 = 0;
    for (int r = 1; r < 256; r += 2) {
        total_samples += resid_count[r];
    }
    if (total_samples > 0) {
        double expected = (double)total_samples / odd_classes;
        for (int r = 1; r < 256; r += 2) {
            double d = resid_count[r] - expected;
            chi2 += d * d / expected;
        }
        printf("  ... 3^{S_a} mod 256 chi2 = %.2f (dof=%d, reduced=%.3f)\n",
               chi2, odd_classes - 1, chi2 / (odd_classes - 1));
    }
}

/* ================================================================
 * THE KEY THEORETICAL TEST:
 *
 * Bit window independence.
 * 
 * n_J mod 2^L depends on bits of n0 at positions ~S_c(J) to ~S_c(J)+L.
 * If these "windows" are independent, orbit mixing follows.
 *
 * Test: for two integers that agree on all bits EXCEPT a window
 * at depth S_c(J), do their orbits diverge at step J?
 * ================================================================ */

static void bit_window_test(int B) {
    printf("\n================================================================\n");
    printf("BIT WINDOW INDEPENDENCE TEST (B=%d)\n", B);
    printf("================================================================\n\n");
    
    /* Take a base integer, then flip bit at position K for various K.
     * Track how many cycles until the orbits diverge in cycle type. */
    
    uint64_t base_lo = ((uint64_t)1 << (B - 1)) + 1;  /* smallest B-bit odd */
    
    /* Use a few different base integers */
    uint64_t bases[] = {base_lo, base_lo + 1000, base_lo + 100000, 
                        base_lo + 10000000, ((uint64_t)1 << B) - 1};
    int nbases = 5;
    
    printf("For each base integer and each flipped bit position K:\n");
    printf("Report which cycle J first sees a different cycle type.\n\n");
    
    for (int bi = 0; bi < nbases; bi++) {
        u128 base = (u128)(bases[bi] | 1);  /* ensure odd */
        printf("Base n = %llu (B=%d):\n", (unsigned long long)(uint64_t)base, B);
        printf("  flip_bit |");
        
        /* Track S_c for the base orbit */
        u128 n_base = base;
        int base_a[200], base_c[200];
        int base_Sc[200];
        int nsteps = 0;
        int running_Sc = 0;
        
        for (int j = 0; j < 100 && n_base > 1; j++) {
            int a, c;
            u128 next = syracuse_cycle_128(n_base, &a, &c);
            if (next == 0) break;
            base_a[j] = a;
            base_c[j] = c;
            running_Sc += c;
            base_Sc[j] = running_Sc;
            nsteps++;
            n_base = next;
        }
        
        /* For bit positions at approximately S_c(J) for J = 1, 3, 5, 7 */
        for (int target_J = 1; target_J <= 9 && target_J < nsteps; target_J += 2) {
            int flip_pos = base_Sc[target_J - 1]; /* flip at depth ~S_c(target_J) */
            if (flip_pos >= B) continue;
            
            u128 modified = base ^ ((u128)1 << flip_pos);
            modified |= 1;  /* keep odd */
            
            /* Run modified orbit and find first divergence */
            u128 n_mod = modified;
            u128 n_orig = base;
            int first_diff = -1;
            
            for (int j = 0; j < nsteps; j++) {
                int a_m, c_m, a_o, c_o;
                u128 next_m = syracuse_cycle_128(n_mod, &a_m, &c_m);
                u128 next_o = syracuse_cycle_128(n_orig, &a_o, &c_o);
                if (next_m == 0 || next_o == 0) break;
                
                if (a_m != a_o || c_m != c_o) {
                    first_diff = j;
                    break;
                }
                n_mod = next_m;
                n_orig = next_o;
            }
            
            printf(" K=%d->J=%d |", flip_pos, first_diff);
        }
        printf("\n");
    }
    
    printf("\nExpected: flipping bit at position S_c(J) should first affect cycle ~J.\n");
    printf("If first_diff = J (or J-1), the bit windows are cleanly separated.\n");
    printf("If first_diff < J, carry contamination reaches backward.\n");
    printf("If first_diff > J, the bit isn't read until later.\n");
}

/* ================================================================
 * LONG ORBIT ANALYSIS FOR SPECIFIC INTEGERS
 * ================================================================ */

static void long_orbit_cesaro(u128 n0, int max_J, const char *label) {
    printf("\n================================================================\n");
    printf("LONG CESARO: %s, max %d cycles\n", label, max_J);
    printf("================================================================\n");
    
    u128 n = n0;
    double cumX = 0;
    int J = 0;
    
    /* Track how the Cesaro average oscillates */
    double min_avg = 1e10, max_avg = -1e10;
    int J_at_min = 0, J_at_max = 0;
    
    /* Track running average at powers of 2 */
    int next_pow2 = 1;
    
    printf("    J | avg(X_j) | min_avg | max_avg | current_X\n");
    printf("------|----------|---------|---------|----------\n");
    
    for (J = 0; J < max_J && n > 1; J++) {
        int a, c;
        u128 next = syracuse_cycle_128(n, &a, &c);
        if (next == 0) break;
        
        double X = (double)c - (double)a * LOG2_3;
        cumX += X;
        double avg = cumX / (J + 1);
        
        if (avg < min_avg) { min_avg = avg; J_at_min = J + 1; }
        if (avg > max_avg) { max_avg = avg; J_at_max = J + 1; }
        
        if (J + 1 == next_pow2 || J + 1 == 3 * next_pow2 / 2) {
            printf(" %5d | %+8.5f | %+7.4f | %+7.4f | %+7.4f\n",
                   J + 1, avg, min_avg, max_avg, X);
            if (J + 1 == next_pow2) next_pow2 *= 2;
        }
        
        n = next;
    }
    
    printf(" %5d | %+8.5f | %+7.4f | %+7.4f |  [final]\n",
           J, cumX / J, min_avg, max_avg);
    printf("  Min average: %+.5f at J=%d\n", min_avg, J_at_min);
    printf("  Max average: %+.5f at J=%d\n", max_avg, J_at_max);
    printf("  E[X] = 0.83007 (theoretical)\n");
}

int main() {
    clock_t start = clock();
    
    printf("================================================================\n");
    printf("CARRY-CHAIN MIXING INVESTIGATION\n");
    printf("================================================================\n");
    
    /* 1. Carry contamination */
    carry_contamination_test();
    
    /* 2. Affine multiplier */
    affine_multiplier_analysis();
    
    /* 3. Individual orbit analysis - the B=29 champion */
    analyse_orbit((u128)319804831ULL, 5000, "B=29 champion (n=319804831)");
    
    /* 4. A "normal-looking" large integer */
    analyse_orbit((u128)123456789012345ULL | 1, 5000, "Random-looking 47-bit");
    
    /* 5. Worst case: lots of 1-bits */
    analyse_orbit(((u128)1 << 40) - 1, 5000, "2^40 - 1 (all ones, 40 bits)");
    
    /* 6. Long Cesaro convergence */
    long_orbit_cesaro((u128)319804831ULL, 50000, "B=29 champion");
    long_orbit_cesaro(((u128)1 << 40) - 1, 50000, "2^40 - 1");
    long_orbit_cesaro((u128)27ULL, 50000, "n=27 (classic slow orbit)");
    
    /* 7. Batch equidistribution */
    batch_equidist_test(20, 500, 100000);
    batch_equidist_test(30, 500, 100000);
    batch_equidist_test(40, 500, 50000);
    
    /* 8. Bit window test */
    bit_window_test(30);
    
    printf("\nTotal time: %.1f seconds\n",
           (double)(clock() - start) / CLOCKS_PER_SEC);
    
    return 0;
}
