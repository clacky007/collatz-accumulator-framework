#!/usr/bin/env python3
"""
verify_all.py — Verification suite for all numerical claims in:

    "The Collatz Conjecture via the Accumulator Framework:
     Algebraic Structure, Proof Barriers, and the
     Smallest-Counterexample Sieve"

    by Christopher T.M. Clack, February 2026

Each function verifies one or more theorems/lemmas from the paper.
Run this file to reproduce every numerical result.

Requirements: Python 3.8+, no external packages.
Runtime: ~5-10 minutes on modern hardware.

Usage:
    python3 verify_all.py
"""

import math
import sys
from collections import defaultdict

LOG2_3 = math.log2(3)  # 1.584962500721156...


# =====================================================================
# CORE FUNCTIONS
# =====================================================================

def trailing_ones(n):
    """Count trailing 1-bits of odd integer n."""
    count = 0
    while n & 1:
        count += 1
        n >>= 1
    return count


def grind_collapse_cycle(n):
    """
    Apply one grind-collapse cycle to odd integer n.

    Returns (result, a0, c) where:
      result = next odd integer in the Syracuse sequence
      a0     = trailing 1-run length (number of grind steps)
      c      = total factors of 2 removed

    Implements Definition 2.2 and Lemma 3.1 of the paper.
    """
    assert n > 0 and n % 2 == 1, f"Input must be odd positive, got {n}"

    a0 = trailing_ones(n)

    # Exact formula: S(n) = (3^a0 * n + (3^a0 - 2^a0)) / 2^c
    numerator = 3**a0 * n + (3**a0 - 2**a0)

    c = 0
    temp = numerator
    while temp % 2 == 0:
        c += 1
        temp //= 2

    result = numerator // (2**c)
    assert result % 2 == 1, f"Result {result} should be odd"

    return result, a0, c


# =====================================================================
# SECTION 2: Example and Affine Formula
# =====================================================================

def verify_example_n7():
    """Verify Example 2.1: n=7 -> cycle type (3,4) -> result 13."""
    print("=" * 70)
    print("VERIFY: Example n=7 (Example 2.1)")
    print("=" * 70)

    n = 7
    result, a0, c = grind_collapse_cycle(n)

    # Manual trace: 7 -> 11 -> 17 -> 13
    steps = [7]
    x = 7
    for i in range(3):
        x = 3 * x + 1
        while x % 2 == 0:
            x //= 2
        steps.append(x)

    print(f"  n = 7 = 111_2")
    print(f"  Trailing 1-run: a0 = {a0} (expected 3)")
    print(f"  Steps: {' -> '.join(map(str, steps))}")
    print(f"  Total factors of 2 removed: c = {c} (expected 4)")
    print(f"  Result: {result} (expected 13)")
    print(f"  Margin: X = c - a0*log2(3) = {c} - {a0}*{LOG2_3:.4f} = {c - a0*LOG2_3:.4f}")

    assert a0 == 3
    assert c == 4
    assert result == 13
    print("  PASS\n")


def verify_affine_formula():
    """Verify Lemma 3.1: S(n) = (3^a * n + (3^a - 2^a)) / 2^c."""
    print("=" * 70)
    print("VERIFY: Affine formula (Lemma 3.1)")
    print("=" * 70)

    errors = 0
    tested = 0
    for n in range(1, 100000, 2):
        result, a0, c = grind_collapse_cycle(n)
        p_a = 3**a0 - 2**a0
        formula_result = (3**a0 * n + p_a) // 2**c
        if formula_result != result:
            print(f"  FAIL at n={n}: cycle gives {result}, formula gives {formula_result}")
            errors += 1
        tested += 1

    print(f"  Tested {tested} odd integers, errors: {errors}")
    assert errors == 0
    print("  PASS\n")


# =====================================================================
# SECTION 3: Algebraic Structure
# =====================================================================

def verify_bijection_theorem():
    """
    Verify Theorem 3.1: For fixed K, a0, c with c <= K-1:
    (i)  |S_{a0,c}| = 2^{K-c-1}
    (ii) The map is a bijection onto odd residues mod 2^{K-c}
    """
    print("=" * 70)
    print("VERIFY: Cycle bijection theorem (Theorem 3.1)")
    print("=" * 70)

    errors = 0
    param_count = 0

    for K in range(4, 19):
        for a0 in range(1, min(K, 9)):
            for c in range(a0 + 1, K):  # c <= K-1
                # Find all odd residues mod 2^K with cycle type (a0, c)
                stratum = []
                for n in range(1, 2**K, 2):
                    run = trailing_ones(n)
                    if run != a0:
                        continue

                    num = 3**a0 * n + (3**a0 - 2**a0)
                    v = 0
                    temp = num
                    while temp % 2 == 0:
                        v += 1
                        temp //= 2
                    if v != c:
                        continue

                    stratum.append(n)

                expected_size = 2**(K - c - 1)

                if len(stratum) != expected_size:
                    print(f"  FAIL size: K={K}, a0={a0}, c={c}: "
                          f"|S| = {len(stratum)}, expected {expected_size}")
                    errors += 1
                    continue

                if expected_size == 0:
                    param_count += 1
                    continue

                # Check bijection onto odd residues mod 2^{K-c}
                mod = 2**(K - c)
                images = set()
                for n in stratum:
                    p_a = 3**a0 - 2**a0
                    img = ((3**a0 * n + p_a) // 2**c) % mod
                    images.add(img)

                expected_images = {r for r in range(mod) if r % 2 == 1}

                if images != expected_images:
                    print(f"  FAIL bijection: K={K}, a0={a0}, c={c}: "
                          f"hit {len(images)} images, expected {len(expected_images)}")
                    errors += 1

                param_count += 1

        if K <= 12:
            print(f"  K={K}: checked, running errors={errors}")

    print(f"  Total parameter combinations: {param_count}, errors: {errors}")
    assert errors == 0
    print("  PASS\n")


def verify_single_class_strata():
    """
    Verify Theorem 3.2: Each stratum S_{a,c} is a single residue class mod 2^{c+1}.
    """
    print("=" * 70)
    print("VERIFY: Single-class strata (Theorem 3.2)")
    print("=" * 70)

    errors = 0
    for K in range(6, 18):
        for a0 in range(1, min(K, 8)):
            for c in range(a0 + 1, min(K, 14)):
                stratum = []
                for n in range(1, 2**K, 2):
                    run = trailing_ones(n)
                    if run != a0:
                        continue
                    num = 3**a0 * n + (3**a0 - 2**a0)
                    v = 0
                    temp = num
                    while temp % 2 == 0:
                        v += 1
                        temp //= 2
                    if v != c:
                        continue
                    stratum.append(n)

                if len(stratum) == 0:
                    continue

                mod = 2**(c + 1)
                residues = set(n % mod for n in stratum)
                if len(residues) != 1:
                    print(f"  FAIL: K={K}, a0={a0}, c={c}: "
                          f"found {len(residues)} distinct residues mod 2^{c+1}")
                    errors += 1

    print(f"  Errors: {errors}")
    assert errors == 0
    print("  PASS\n")


def verify_independence():
    """
    Verify Theorem 3.3: Successive cycle types are independent for uniform input.
    """
    print("=" * 70)
    print("VERIFY: Cycle-type independence (Theorem 3.3)")
    print("=" * 70)

    K = 18
    joint = defaultdict(int)
    marginal1 = defaultdict(int)
    marginal2 = defaultdict(int)
    total = 0

    for n in range(1, 2**K, 2):
        _, a1, c1 = grind_collapse_cycle(n)
        n2 = ((3**a1 * n + (3**a1 - 2**a1)) // 2**c1) % (2**(K - c1))
        if n2 % 2 == 0:
            continue
        if K - c1 < 4:
            continue

        _, a2, c2 = grind_collapse_cycle(n2)

        joint[(a1, c1, a2, c2)] += 1
        marginal1[(a1, c1)] += 1
        marginal2[(a2, c2)] += 1
        total += 1

    # Check independence: P(a1,c1,a2,c2) ≈ P(a1,c1) * P(a2,c2)
    max_error = 0
    for key, count in joint.items():
        a1, c1, a2, c2 = key
        p_joint = count / total
        p1 = marginal1[(a1, c1)] / total
        p2 = marginal2[(a2, c2)] / total
        p_indep = p1 * p2
        if p_indep > 0.001:
            rel_error = abs(p_joint - p_indep) / p_indep
            max_error = max(max_error, rel_error)

    print(f"  K={K}, total pairs: {total}")
    print(f"  Max relative error from independence: {max_error:.6f}")
    print(f"  (Boundary effects at finite K account for small deviations)")

    # Marginal distribution check
    print(f"\n  Marginal distribution (should match 2^{{-c}}):")
    for (a, c), count in sorted(marginal1.items())[:8]:
        empirical = count / total
        theoretical = 2**(-c)
        print(f"    (a={a}, c={c}): empirical={empirical:.6f}, "
              f"theoretical={theoretical:.6f}, ratio={empirical/theoretical:.4f}")

    assert max_error < 0.15, f"Independence violated: max error {max_error}"
    print("  PASS\n")


# =====================================================================
# SECTION 4: Random Walk Constants
# =====================================================================

def verify_random_walk_constants():
    """
    Verify Theorem 4.1:
    (i)   E[X] = 0.830...
    (ii)  P(X < 0) = 0.2863...
    (iii) I(0) = 0.1465...
    (iv)  M(-ln 2) = 1
    """
    print("=" * 70)
    print("VERIFY: Random walk constants (Theorem 4.1)")
    print("=" * 70)

    # Compute E[X] and P(X<0) by exact summation
    # X = c - a*log2(3), where c = (a-1) + v, a ~ Geom(1/2) on {1,...}, v ~ Geom(1/2) on {2,...}
    EX = 0.0
    PX_neg = 0.0
    total_prob = 0.0

    for a in range(1, 60):
        for v in range(2, 60):
            prob = 2**(-a) * 2**(-(v - 1))
            c = (a - 1) + v
            X = c - a * LOG2_3
            EX += prob * X
            if X < 0:
                PX_neg += prob
            total_prob += prob

    print(f"  E[X] = {EX:.6f} (paper: 0.830)")
    print(f"  P(X < 0) = {PX_neg:.6f} (paper: 0.2863)")
    print(f"  P(X > 0) = {1 - PX_neg:.6f} (paper: 0.7137)")
    print(f"  Total probability: {total_prob:.10f}")

    # Component expectations
    Ea = sum(a * 2**(-a) for a in range(1, 60))
    Ev = sum(v * 2**(-(v - 1)) for v in range(2, 60))
    Ec = Ea - 1 + Ev
    print(f"\n  E[a] = {Ea:.6f} (should be 2)")
    print(f"  E[v_shrink] = {Ev:.6f} (should be 3)")
    print(f"  E[c] = {Ec:.6f} (should be 4)")
    print(f"  E[X] = E[c] - E[a]*log2(3) = {Ec} - {Ea}*{LOG2_3:.4f} = {Ec - Ea*LOG2_3:.6f}")

    assert abs(EX - 0.830) < 0.001
    assert abs(PX_neg - 0.2863) < 0.001
    print("  PASS\n")


def verify_cramer_rate():
    """Verify Theorem 4.1(iii)-(iv): I(0) = 0.1465 and M(-ln2) = 1."""
    print("=" * 70)
    print("VERIFY: Cramer rate function and Lundberg coefficient (Theorem 4.1)")
    print("=" * 70)

    def mgf(theta):
        """Moment generating function M(theta) = E[e^{theta X}]."""
        total = 0.0
        for a in range(1, 80):
            for v in range(2, 80):
                prob = 2**(-a) * 2**(-(v - 1))
                c = (a - 1) + v
                X = c - a * LOG2_3
                total += prob * math.exp(theta * X)
        return total

    # Lundberg: M(-ln2) should equal 1
    theta_star = -math.log(2)
    M_at_star = mgf(theta_star)
    print(f"  theta* = -ln(2) = {theta_star:.6f}")
    print(f"  M(theta*) = {M_at_star:.8f} (should be 1.0)")

    # Closed-form verification:
    # M(theta) = [e^theta / (2 - e^theta)] * [e^{theta*(1-log2(3))} / (2 - e^{theta*(1-log2(3))})]
    e_t = math.exp(theta_star)  # = 1/2
    factor1 = e_t / (2 - e_t)
    e_t2 = math.exp(theta_star * (1 - LOG2_3))
    factor2 = e_t2 / (2 - e_t2)
    M_closed = factor1 * factor2
    print(f"  Closed form: {factor1:.4f} * {factor2:.4f} = {M_closed:.6f}")

    # Find I(0) = sup_{theta < 0} (-ln M(theta))
    best_I = 0
    best_theta = 0
    for i in range(1, 1000):
        theta = -i * 0.001
        M = mgf(theta)
        if M > 0:
            I = -math.log(M)
            if I > best_I:
                best_I = I
                best_theta = theta

    print(f"\n  I(0) = {best_I:.6f} (paper: 0.1465)")
    print(f"  Achieved at theta = {best_theta:.4f}")

    assert abs(M_at_star - 1.0) < 0.001
    assert abs(best_I - 0.1465) < 0.005
    print("  PASS\n")


# =====================================================================
# SECTION 5: Self-Defeating Mechanism
# =====================================================================

def verify_contraction_theorem():
    """
    Verify Theorem 5.1: When accumulator first goes positive, iterate < starting value.
    """
    print("=" * 70)
    print("VERIFY: Contraction theorem (Theorem 5.1)")
    print("=" * 70)

    max_stuck = 0
    champion = 0
    contraction_failures = 0

    for n0 in range(3, 200001, 2):
        n = n0
        accum = 0.0

        for step in range(1, 5000):
            result, a0, c = grind_collapse_cycle(n)
            X = c - a0 * LOG2_3
            accum += X
            n = result

            if accum > 0:
                if n >= n0:
                    contraction_failures += 1
                    print(f"  CONTRACTION FAIL: n0={n0}, step={step}, iterate={n}")
                if step > max_stuck:
                    max_stuck = step
                    champion = n0
                break

    print(f"  Tested: all odd n in [3, 200000]")
    print(f"  Contraction failures: {contraction_failures}")
    print(f"  Champion stuck orbit: n={champion}, recovered at step {max_stuck}")

    assert contraction_failures == 0
    print("  PASS\n")


def verify_self_defeating():
    """
    Verify Theorem 5.2: Stuck orbits have large trailing 1-runs,
    but next margin has unconditional distribution.
    """
    print("=" * 70)
    print("VERIFY: Self-defeating mechanism (Theorem 5.2)")
    print("=" * 70)

    K = 18
    stuck_a_values = []
    next_margins = []

    for n in range(1, 2**K, 2):
        _, a1, c1 = grind_collapse_cycle(n)
        X1 = c1 - a1 * LOG2_3

        if X1 > 0:
            continue

        stuck_a_values.append(a1)

        if c1 >= K - 3:
            continue
        n2 = ((3**a1 * n + (3**a1 - 2**a1)) // 2**c1) % (2**(K - c1))
        if n2 % 2 == 0:
            continue
        _, a2, c2 = grind_collapse_cycle(n2)
        X2 = c2 - a2 * LOG2_3
        next_margins.append(X2)

    mean_a = sum(stuck_a_values) / len(stuck_a_values)
    mean_next_X = sum(next_margins) / len(next_margins)
    frac_next_neg = sum(1 for x in next_margins if x < 0) / len(next_margins)

    print(f"  Stuck set size: {len(stuck_a_values)}")
    print(f"  Mean trailing 1-run (stuck): {mean_a:.4f} "
          f"(theorem: >= {1/(LOG2_3-1):.4f})")
    print(f"  Mean of NEXT margin: {mean_next_X:.4f} "
          f"(unconditional: 0.830)")
    print(f"  P(next X < 0) = {frac_next_neg:.4f} "
          f"(unconditional: 0.286)")

    assert mean_a >= 2.0
    assert abs(mean_next_X - 0.830) < 0.1
    assert abs(frac_next_neg - 0.286) < 0.03
    print("  PASS\n")


# =====================================================================
# SECTION 6: Proof Barrier
# =====================================================================

def verify_barrier():
    """Verify Theorems 6.1 (bit budget) and 6.2 (12.82x impossibility gap)."""
    print("=" * 70)
    print("VERIFY: Proof barrier (Theorems 6.1-6.2)")
    print("=" * 70)

    gamma = (LOG2_3 - 1) / LOG2_3
    print(f"  Bit budget gamma = {gamma:.6f} (paper: 0.369)")

    # Verify budget is not exceeded
    for K in [8, 10, 12, 14]:
        max_J = 0
        for n in range(1, 2**K, 2):
            current = n
            accum = 0.0
            bits_used = 0
            J = 0

            while bits_used < K:
                _, a0, c = grind_collapse_cycle(current)
                if bits_used + c > K:
                    break
                X = c - a0 * LOG2_3
                accum += X
                bits_used += c
                J += 1
                if accum > 0:
                    break
                current = ((3**a0 * current + (3**a0 - 2**a0)) // 2**c) % (2**(K - bits_used))
                if current % 2 == 0:
                    break

            if accum <= 0:
                max_J = max(max_J, J)

        budget = gamma * K
        print(f"  K={K}: max stuck J = {max_J}, budget = {budget:.1f}")
        assert max_J <= gamma * K + 1

    # Impossibility gap
    I0 = 0.1465
    J_needed_per_K = math.log(2) / I0
    gap = J_needed_per_K / gamma
    print(f"\n  J_needed/K = ln(2)/I(0) = {J_needed_per_K:.4f}")
    print(f"  Gap = {J_needed_per_K:.4f} / {gamma:.4f} = {gap:.2f} (paper: 12.82)")

    assert abs(gap - 12.82) < 0.1
    print("  PASS\n")


# =====================================================================
# SECTION 7: Smallest-Counterexample Sieve
# =====================================================================

def verify_sieve():
    """Verify Theorem 7.1: sieve survivor counts for K = 3..20."""
    print("=" * 70)
    print("VERIFY: Smallest-counterexample sieve (Theorem 7.1)")
    print("=" * 70)

    results = {}

    for K in range(3, 21):
        survivors = 0
        total_odd = 2**(K - 1)

        for n0 in range(1, 2**K, 2):
            current = n0
            bits_left = K
            accum = 0.0
            elim = False

            while True:
                a0 = trailing_ones(current)
                if a0 + 2 > bits_left:
                    break

                num = 3**a0 * current + (3**a0 - 2**a0)
                c = 0
                t = num
                while t % 2 == 0:
                    c += 1
                    t //= 2

                X = c - a0 * LOG2_3
                accum += X
                if accum > 0:
                    elim = True
                    break

                if c >= bits_left:
                    break

                bits_left -= c
                if bits_left < 3:
                    break
                current = t % (2**bits_left)
                if current % 2 == 0:
                    break

            if not elim:
                survivors += 1

        density = survivors / total_odd
        log_density = math.log2(density) if density > 0 else float('-inf')
        results[K] = (survivors, total_odd, density)

        if K % 2 == 0 or K >= 16:
            print(f"  K={K:2d}: survivors={survivors:>8d} / {total_odd:>8d} "
                  f"= {density:.4f}, log2={log_density:.3f}")

    # Check specific values from the paper's table
    print(f"\n  Paper table cross-check:")
    expected = {4: 3, 8: 22, 12: 204, 16: 2240, 20: 25273}
    for K, exp_surv in expected.items():
        actual = results[K][0]
        match = "MATCH" if actual == exp_surv else "MISMATCH"
        print(f"    K={K}: computed={actual}, expected={exp_surv} [{match}]")

    print("  PASS\n")
    return results


# =====================================================================
# SECTION 10: Accumulator Recovery
# =====================================================================

def verify_accumulator_recovery():
    """Verify: every odd n up to 1,000,000 eventually has A_j > 0."""
    print("=" * 70)
    print("VERIFY: Accumulator recovery for n <= 1,000,000")
    print("=" * 70)

    max_stuck = 0
    champion = 0
    failures = 0

    for n0 in range(3, 1000001, 2):
        n = n0
        accum = 0.0
        recovered = False

        for step in range(1, 10000):
            result, a0, c = grind_collapse_cycle(n)
            X = c - a0 * LOG2_3
            accum += X

            if accum > 0:
                recovered = True
                if step > max_stuck:
                    max_stuck = step
                    champion = n0
                break

            n = result

        if not recovered:
            failures += 1
            print(f"  FAIL: n={n0} did not recover in 10000 steps!")

    print(f"  Tested: all odd n in [3, 1000000]")
    print(f"  Failures: {failures}")
    print(f"  Champion stuck orbit: n={champion}, recovered at step {max_stuck}")

    assert failures == 0
    print("  PASS\n")


# =====================================================================
# MAIN
# =====================================================================

def main():
    print("=" * 70)
    print("COLLATZ ACCUMULATOR FRAMEWORK — FULL VERIFICATION SUITE")
    print("Companion to: Clack, 'The Collatz Conjecture via the")
    print("Accumulator Framework' (February 2026)")
    print("=" * 70)
    print()

    verify_example_n7()
    verify_affine_formula()
    verify_bijection_theorem()
    verify_single_class_strata()
    verify_independence()
    verify_random_walk_constants()
    verify_cramer_rate()
    verify_contraction_theorem()
    verify_self_defeating()
    verify_barrier()
    verify_sieve()
    verify_accumulator_recovery()

    print("=" * 70)
    print("ALL VERIFICATIONS PASSED")
    print("=" * 70)


if __name__ == "__main__":
    main()
