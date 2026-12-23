"""Benchmark tables for dyckbounce-lab.  Run: python3 -m benchmarks.bench"""

import time
from collections import defaultdict
from fractions import Fraction

from dyckbounce.core import (
    CANDIDATE_LABELS,
    area_bounce,
    catalan,
    classes_by_ab,
    dp_counts,
    dyck_paths,
    enum_counts,
    hamming,
    is_symmetric,
    label_audit,
    lex_involution,
    moments,
    partition_numbers,
    refinement_asymmetry,
    stat_peaks,
    stat_returns,
    stat_valleys,
)


def table1_census():
    print("== 1. Census by DP counting: symmetry far beyond enumeration ==")
    print(f"{'n':>3} {'Catalan':>16} {'classes':>8} {'max class':>12} "
          f"{'singletons':>10} {'diag classes':>12} {'sym':>5} {'sec':>6}")
    for n in [4, 6, 8, 10, 12, 14, 15, 16, 18, 20, 22, 24]:
        t = time.time()
        counts = dp_counts(n)
        dt = time.time() - t
        diag = [c for (a, b), c in counts.items() if a == b]
        print(f"{n:>3} {sum(counts.values()):>16} {len(counts):>8} "
              f"{max(counts.values()):>12} "
              f"{sum(1 for c in counts.values() if c == 1):>10} "
              f"{len(diag):>12} {str(is_symmetric(counts)):>5} {dt:>6.2f}")


def table2_moments():
    print("\n== 2. Exact moments (Fraction): mean, variance, correlation ==")
    print(f"{'n':>3} {'mean A':>12} {'mean/n^1.5':>10} {'var A':>12} "
          f"{'cov/var':>9} {'mean/C(n,2)':>11}")
    for n in range(3, 19):
        mean_a, _, var_a, _, cov = moments(dp_counts(n))
        c = n * (n - 1) // 2
        print(f"{n:>3} {float(mean_a):>12.4f} {float(mean_a) / n ** 1.5:>10.4f} "
              f"{float(var_a):>12.4f} {float(cov / var_a):>9.4f} "
              f"{float(mean_a) / c:>11.4f}")


def table3_partition_budget():
    print("\n== 3. Partition budget: class (C-2m, m) size vs p(m) ==")
    p = partition_numbers(80)
    for n in [10, 12, 16, 20]:
        counts = dp_counts(n)
        c = n * (n - 1) // 2
        print(f"n={n} C={c} (tight while m <= n-3 = {n - 3})")
        for m in range(0, n + 4):
            size = counts[(c - 2 * m, m)]
            print(f"  m={m:>2} class={size:>8} p(m)={p[m]:>8} "
                  f"ratio={size / p[m]:.4f} deficit={p[m] - size}")


def table4_support():
    print("\n== 4. Support shape: boundary A+B=C, B-range per A, min A given B ==")
    for n in [8, 12, 16, 20]:
        counts = dp_counts(n)
        c = n * (n - 1) // 2
        boundary = sum(counts[(a, c - a)] for a in range(c + 1))
        by_a = defaultdict(list)
        min_a_by_b = {}
        for (a, b) in counts:
            by_a[a].append(b)
            min_a_by_b[b] = min(min_a_by_b.get(b, 10 ** 9), a)
        gaps = sum(1 for bs in by_a.values()
                   if len(bs) != max(bs) - min(bs) + 1)
        print(f"n={n}: A values {len(by_a)}/{c + 1}, A with B-gaps {gaps}, "
              f"paths on A+B=C: {boundary} (one per A)")
        print(f"   min A given B=0..10: "
              f"{[min_a_by_b[b] for b in range(11)]}")


def table5_labels():
    print("\n== 5. Candidate direct labels: collisions / image-set matches ==")
    for n in [8, 9, 10]:
        print(f"n={n}")
        for name, fn in CANDIDATE_LABELS.items():
            collisions, total, matched, pairs = label_audit(n, fn)
            print(f"  {name:<24} collisions {collisions:>6}/{total:<6} "
                  f"image matches {matched}/{pairs} class pairs")


def table6_refinements():
    print("\n== 6. Refinements that break the symmetry ==")
    for n in [7, 8, 9]:
        for name, stat in [("peaks", stat_peaks), ("valleys", stat_valleys),
                           ("returns", stat_returns)]:
            bad, cells = refinement_asymmetry(n, stat)
            print(f"n={n} {name:<8} asymmetric cells {bad}/{cells}")


def table7_lex_involution():
    print("\n== 7. Lexicographic involution: how far it moves paths ==")
    for n in [6, 7, 8, 9, 10]:
        mapping = lex_involution(n)
        heights_of = {w: y for w, y in dyck_paths(n)}
        dists, fixed = [], 0
        for word, image in mapping.items():
            a, b = area_bounce(heights_of[word])
            if a < b:
                dists.append(hamming(word, image))
            elif a == b:
                fixed += 1
        counts = dp_counts(n)
        diag_odd = sum(1 for (a, b), c in counts.items()
                       if a == b and c % 2 == 1)
        print(f"n={n}: mean Hamming {sum(dists) / len(dists):.3f} of {2 * n}, "
              f"max {max(dists)}, diagonal paths fixed {fixed}, "
              f"odd diagonal classes {diag_odd}")


def table8_crosscheck():
    print("\n== 8. Cross-checks: enumeration vs DP, independent marginal DPs ==")
    from dyckbounce.core import area_marginal, area_only_counts, bounce_marginal, bounce_only_counts
    for n in range(4, 13):
        t = time.time()
        enum = enum_counts(n)
        t_enum = time.time() - t
        t = time.time()
        dp = dp_counts(n)
        t_dp = time.time() - t
        ok = (area_marginal(dp) == area_only_counts(n)
              and bounce_marginal(dp) == bounce_only_counts(n))
        print(f"n={n}: enum {t_enum:.2f}s dp {t_dp:.3f}s equal={enum == dp} "
              f"marginal DPs match={ok} Catalan={catalan(n)}")


if __name__ == "__main__":
    start = time.time()
    table1_census()
    table2_moments()
    table3_partition_budget()
    table4_support()
    table5_labels()
    table6_refinements()
    table7_lex_involution()
    table8_crosscheck()
    print(f"\ntotal {time.time() - start:.1f}s")
