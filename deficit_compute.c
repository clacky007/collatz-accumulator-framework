/*
 * deficit_v2.c - Fixed overflow handling with __int128
 * Computes D*(B) and related statistics
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

typedef unsigned __int128 u128;

static const double LOG2_3 = 1.5849625007211562;

static inline int ctz64(uint64_t x) {
    if (x == 0) return 64;
    return __builtin_ctzll(x);
}

static inline int ctz128(u128 x) {
    uint64_t lo = (uint64_t)x;
    if (lo != 0) return __builtin_ctzll(lo);
    uint64_t hi = (uint64_t)(x >> 64);
    if (hi != 0) return 64 + __builtin_ctzll(hi);
    return 128;
}

static inline int trailing_ones_128(u128 n) {
    return ctz128(n + 1);
}

static inline int bit_length_128(u128 n) {
    if (n == 0) return 0;
    uint64_t hi = (uint64_t)(n >> 64);
    if (hi != 0) return 128 - __builtin_clzll(hi);
    return 64 - __builtin_clzll((uint64_t)n);
}

/*
 * Syracuse cycle using 128-bit arithmetic.
 * Returns 0 on overflow (> 128 bits).
 */
static u128 syracuse_cycle_128(u128 n, int *a_out, int *c_out) {
    int a = trailing_ones_128(n);
    *a_out = a;
    
    u128 x = n;
    int total_c = 0;
    
    for (int i = 0; i < a; i++) {
        /* Check overflow: 3*x + 1 must fit in 128 bits */
        u128 max128 = ((u128)1 << 127) - 1; /* conservative */
        if (x > max128 / 3) {
            *c_out = 0;
            return 0;
        }
        u128 y = 3 * x + 1;
        int v = ctz128(y);
        total_c += v;
        x = y >> v;
    }
    
    *c_out = total_c;
    return x;
}

typedef struct {
    double max_deficit;
    int stuck_cycles;
    int max_a;
    int max_gap;
    int heavy3, heavy5;
    int total_cycles;
} OrbitInfo;

static void compute_orbit_128(u128 n0, OrbitInfo *info) {
    memset(info, 0, sizeof(OrbitInfo));
    
    double accum = 0.0;
    double min_accum = 0.0;
    u128 n = n0;
    int cycles = 0;
    int gap = 0;
    int max_gap = 0;
    
    while (n > 1 && cycles < 5000) {
        int a, c;
        u128 next = syracuse_cycle_128(n, &a, &c);
        
        if (next == 0) {
            info->max_deficit = -min_accum;
            info->stuck_cycles = cycles;
            info->total_cycles = cycles;
            return;
        }
        
        double X = (double)c - (double)a * LOG2_3;
        accum += X;
        cycles++;
        
        if (a >= 3) info->heavy3++;
        if (a >= 5) info->heavy5++;
        if (a > info->max_a) info->max_a = a;
        
        if (X < 0) {
            gap++;
            if (gap > max_gap) max_gap = gap;
        } else {
            gap = 0;
        }
        
        if (accum < min_accum) min_accum = accum;
        
        /* Stop once accumulator is positive - orbit has descended */
        if (accum > 0) break;
        
        n = next;
    }
    
    info->max_deficit = -min_accum;
    info->stuck_cycles = cycles;
    info->max_gap = max_gap;
    info->total_cycles = cycles;
}

/* Wrapper for 64-bit inputs */
static void compute_orbit_64(uint64_t n0, OrbitInfo *info) {
    compute_orbit_128((u128)n0, info);
}

typedef struct {
    int B;
    double D_star;
    uint64_t champion;
    int champion_stuck;
    int champion_max_a;
    uint64_t count;
    double avg_deficit;
    int max_gap;
    int exact; /* 1 if exhaustive, 0 if sampled */
    /* deficit distribution */
    int deficit_hist[50]; /* count of integers with deficit in [i, i+1) */
} BStats;

static void compute_D_star_exact(int B, BStats *stats) {
    memset(stats, 0, sizeof(BStats));
    stats->B = B;
    stats->exact = 1;
    
    uint64_t lo = (uint64_t)1 << (B - 1);
    uint64_t hi = (uint64_t)1 << B;
    
    double total_def = 0;
    uint64_t checked = 0;
    
    for (uint64_t n = lo + 1; n < hi; n += 2) {
        OrbitInfo info;
        compute_orbit_64(n, &info);
        checked++;
        total_def += info.max_deficit;
        
        int bin = (int)info.max_deficit;
        if (bin >= 0 && bin < 50) stats->deficit_hist[bin]++;
        
        if (info.max_gap > stats->max_gap) stats->max_gap = info.max_gap;
        
        if (info.max_deficit > stats->D_star) {
            stats->D_star = info.max_deficit;
            stats->champion = n;
            stats->champion_stuck = info.stuck_cycles;
            stats->champion_max_a = info.max_a;
        }
    }
    
    stats->count = checked;
    stats->avg_deficit = total_def / checked;
}

static void compute_D_star_sampled(int B, uint64_t nsamples, BStats *stats) {
    memset(stats, 0, sizeof(BStats));
    stats->B = B;
    stats->exact = 0;
    
    uint64_t lo = (uint64_t)1 << (B - 1);
    double total_def = 0;
    
    uint64_t rng = 0xdeadbeef12345678ULL ^ ((uint64_t)B * 1000003ULL);
    
    for (uint64_t i = 0; i < nsamples; i++) {
        rng = rng * 6364136223846793005ULL + 1442695040888963407ULL;
        uint64_t r = rng >> (64 - (B - 2));
        uint64_t n = lo + 2 * r + 1;
        if (n >= ((uint64_t)1 << B)) n -= 2;
        
        OrbitInfo info;
        compute_orbit_64(n, &info);
        stats->count++;
        total_def += info.max_deficit;
        
        int bin = (int)info.max_deficit;
        if (bin >= 0 && bin < 50) stats->deficit_hist[bin]++;
        
        if (info.max_gap > stats->max_gap) stats->max_gap = info.max_gap;
        
        if (info.max_deficit > stats->D_star) {
            stats->D_star = info.max_deficit;
            stats->champion = n;
            stats->champion_stuck = info.stuck_cycles;
            stats->champion_max_a = info.max_a;
        }
    }
    
    stats->avg_deficit = total_def / nsamples;
}

/* Detailed champion analysis with 128-bit */
static void analyse_champion(uint64_t n0_64) {
    u128 n0 = (u128)n0_64;
    printf("\n=== Champion orbit: n=%llu (B=%d) ===\n",
           (unsigned long long)n0_64, bit_length_128(n0));
    
    u128 n = n0;
    double accum = 0;
    double min_accum = 0;
    
    printf(" Cyc |  BL | a  | v  | c  |    X     |  Accum   | Deficit\n");
    printf("-----|-----|----|----|----|---------|---------|---------\n");
    
    for (int cycle = 0; cycle < 200 && n > 1; cycle++) {
        int a, c;
        int bl = bit_length_128(n);
        u128 next = syracuse_cycle_128(n, &a, &c);
        if (next == 0) { printf("  [overflow]\n"); break; }
        
        int v = c - (a - 1);
        double X = (double)c - (double)a * LOG2_3;
        accum += X;
        if (accum < min_accum) min_accum = accum;
        
        printf(" %3d | %3d | %2d | %2d | %2d | %+7.4f | %+8.4f | %7.4f\n",
               cycle, bl, a, v, c, X, accum, -min_accum);
        
        if (accum > 0) {
            printf("  ** Descended at cycle %d **\n", cycle + 1);
            break;
        }
        n = next;
    }
}

/* Heavy-cycle enrichment ratio analysis */
static void enrichment_analysis(int B) {
    uint64_t lo = (uint64_t)1 << (B - 1);
    uint64_t hi = (uint64_t)1 << B;
    
    /* For all integers and for stuck-only */
    uint64_t all_a_hist[32] = {0};
    uint64_t stuck_a_hist[32] = {0};
    uint64_t all_cycles = 0, stuck_cycles_total = 0;
    
    for (uint64_t n = lo + 1; n < hi; n += 2) {
        u128 x = (u128)n;
        double accum = 0;
        int stuck = 1;
        
        for (int cyc = 0; cyc < 200 && x > 1; cyc++) {
            int a, c;
            u128 next = syracuse_cycle_128(x, &a, &c);
            if (next == 0) break;
            
            double X = (double)c - (double)a * LOG2_3;
            
            if (a < 32) all_a_hist[a]++;
            all_cycles++;
            
            if (stuck && accum <= 0) {
                if (a < 32) stuck_a_hist[a]++;
                stuck_cycles_total++;
            }
            
            accum += X;
            if (accum > 0) stuck = 0;
            
            x = next;
        }
    }
    
    printf("\nEnrichment analysis B=%d:\n", B);
    printf("  a | all_freq  | stuck_freq | enrichment | iid_pred\n");
    printf("----|-----------|------------|------------|--------\n");
    for (int a = 1; a <= 15 && all_a_hist[a] > 0; a++) {
        double f_all = (double)all_a_hist[a] / all_cycles;
        double f_stuck = (stuck_cycles_total > 0) ? 
            (double)stuck_a_hist[a] / stuck_cycles_total : 0;
        double iid = pow(0.5, a);
        double enrich = (f_all > 0) ? f_stuck / f_all : 0;
        printf("  %2d | %.7f | %.7f | %10.4f | %.7f\n",
               a, f_all, f_stuck, enrich, iid);
    }
}

int main() {
    clock_t start = clock();
    
    printf("================================================================\n");
    printf("D*(B) Computation v2 - 128-bit arithmetic, overflow-safe\n");
    printf("================================================================\n\n");
    
    BStats all[80];
    int num = 0;
    
    /* Exact enumeration */
    printf("--- Exact enumeration ---\n");
    for (int B = 3; B <= 30; B++) {
        compute_D_star_exact(B, &all[num]);
        
        printf("B=%2d | D*=%8.4f | champ=%llu | stuck=%d | max_a=%d | "
               "avg=%.4f | gap=%d | %c\n",
               B, all[num].D_star, (unsigned long long)all[num].champion,
               all[num].champion_stuck, all[num].champion_max_a,
               all[num].avg_deficit, all[num].max_gap,
               all[num].exact ? 'E' : 'S');
        fflush(stdout);
        num++;
        
        double elapsed = (double)(clock() - start) / CLOCKS_PER_SEC;
        if (elapsed > 300 && B >= 28) {
            printf("  [time limit, switching to sampling at B=%d]\n", B+1);
            break;
        }
    }
    
    /* Sampled for larger B */
    printf("\n--- Sampled estimates (lower bounds on D*) ---\n");
    int Bstart = all[num-1].B + 1;
    for (int B = Bstart; B <= 62; B++) {
        uint64_t ns = 50000000ULL; /* 50M samples */
        if (B > 45) ns = 20000000ULL;
        if (B > 55) ns = 10000000ULL;
        
        compute_D_star_sampled(B, ns, &all[num]);
        
        printf("B=%2d | D*>=%7.4f | champ=%llu | stuck=%d | max_a=%d | "
               "avg=%.4f | gap=%d | S(%lluM)\n",
               B, all[num].D_star, (unsigned long long)all[num].champion,
               all[num].champion_stuck, all[num].champion_max_a,
               all[num].avg_deficit, all[num].max_gap,
               (unsigned long long)(ns/1000000));
        fflush(stdout);
        num++;
        
        double elapsed = (double)(clock() - start) / CLOCKS_PER_SEC;
        if (elapsed > 480) {
            printf("  [total time limit]\n");
            break;
        }
    }
    
    /* Summary table */
    printf("\n================================================================\n");
    printf("SUMMARY TABLE\n");
    printf("================================================================\n");
    printf("  B  | D*(B)   | D*/B   | D*/sqrtB | D*/lnB  | avg_def | gap | type\n");
    printf("-----|---------|--------|----------|---------|---------|-----|-----\n");
    for (int i = 0; i < num; i++) {
        int B = all[i].B;
        double D = all[i].D_star;
        if (D > 1e9) continue; /* skip overflow */
        printf(" %3d | %7.3f | %6.4f | %8.4f | %7.4f | %7.4f | %3d | %s\n",
               B, D, D/B, D/sqrt(B), D/log(B),
               all[i].avg_deficit, all[i].max_gap,
               all[i].exact ? "exact" : "samp");
    }
    
    /* Growth rate analysis - exact values only, B >= 10 */
    printf("\n================================================================\n");
    printf("GROWTH RATE ANALYSIS (exact values only, B >= 10)\n");
    printf("================================================================\n");
    
    double Bv[50], Dv[50];
    int nex = 0;
    for (int i = 0; i < num; i++) {
        if (all[i].exact && all[i].B >= 10 && all[i].D_star < 1e9) {
            Bv[nex] = all[i].B;
            Dv[nex] = all[i].D_star;
            nex++;
        }
    }
    
    if (nex >= 5) {
        /* Log-log regression */
        double sx=0,sy=0,sxy=0,sxx=0;
        for (int i = 0; i < nex; i++) {
            double x = log(Bv[i]), y = log(Dv[i]);
            sx += x; sy += y; sxy += x*y; sxx += x*x;
        }
        double alpha = (nex*sxy - sx*sy)/(nex*sxx - sx*sx);
        double lnC = (sy - alpha*sx)/nex;
        printf("  Power law: D*(B) ~ %.4f * B^{%.4f}\n", exp(lnC), alpha);
        
        /* Separate fits for B >= 15 only (skip noisy small values) */
        sx=sy=sxy=sxx=0; int n2=0;
        for (int i = 0; i < nex; i++) {
            if (Bv[i] >= 15) {
                double x = log(Bv[i]), y = log(Dv[i]);
                sx += x; sy += y; sxy += x*y; sxx += x*x;
                n2++;
            }
        }
        if (n2 >= 3) {
            double a2 = (n2*sxy - sx*sy)/(n2*sxx - sx*sx);
            double c2 = (sy - a2*sx)/n2;
            printf("  Power law (B>=15): D*(B) ~ %.4f * B^{%.4f}\n", exp(c2), a2);
        }
        
        /* Running D-star / B ratio */
        printf("\n  Running D*/B for exact values:\n");
        for (int i = 0; i < nex; i++) {
            printf("    B=%2.0f: D*=%7.4f, D*/B=%.4f, D*/sqrt(B)=%.4f\n",
                   Bv[i], Dv[i], Dv[i]/Bv[i], Dv[i]/sqrt(Bv[i]));
        }
    }
    
    /* Analyse top champions */
    printf("\n================================================================\n");
    printf("CHAMPION ORBIT ANALYSIS\n");
    printf("================================================================\n");
    
    /* Find the overall champion from exact runs */
    double best_D = 0;
    uint64_t best_n = 0;
    for (int i = 0; i < num; i++) {
        if (all[i].exact && all[i].D_star > best_D && all[i].D_star < 1e9) {
            best_D = all[i].D_star;
            best_n = all[i].champion;
        }
    }
    if (best_n) analyse_champion(best_n);
    
    /* Also analyse the B=23 champion (large jump in D*) */
    for (int i = 0; i < num; i++) {
        if (all[i].B == 23 && all[i].exact) {
            analyse_champion(all[i].champion);
        }
    }
    
    /* Enrichment analysis */
    printf("\n================================================================\n");
    printf("HEAVY-CYCLE ENRICHMENT IN STUCK ORBITS\n");
    printf("================================================================\n");
    
    for (int B = 18; B <= 24; B += 3) {
        enrichment_analysis(B);
    }
    
    /* Deficit distribution for selected B */
    printf("\n================================================================\n");
    printf("DEFICIT DISTRIBUTION\n");
    printf("================================================================\n");
    for (int i = 0; i < num; i++) {
        if (all[i].exact && (all[i].B == 20 || all[i].B == 25 || all[i].B == 28)) {
            printf("\nB=%d deficit distribution (integers with deficit in [k, k+1)):\n", 
                   all[i].B);
            uint64_t total = all[i].count;
            uint64_t cumul = 0;
            for (int k = 0; k < 30 && all[i].deficit_hist[k] > 0; k++) {
                cumul += all[i].deficit_hist[k];
                printf("  [%2d,%2d): %8d = %.6f  cumul=%.6f\n",
                       k, k+1, all[i].deficit_hist[k],
                       (double)all[i].deficit_hist[k]/total,
                       (double)cumul/total);
            }
        }
    }
    
    printf("\nTotal time: %.1f seconds\n",
           (double)(clock() - start) / CLOCKS_PER_SEC);
    
    return 0;
}
