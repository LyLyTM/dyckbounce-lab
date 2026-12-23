"""Exact small-scale laboratory for the area/bounce symmetry of Dyck paths.

Model (explicit reconstruction; only the abstract of arXiv:2612.37690 was
read, so the proposed labelling procedure of that paper is NOT reproduced):

A Dyck path of semilength n goes from (0, 0) to (n, n) with north steps
(0, 1) and east steps (1, 0), staying weakly above the diagonal y = x.
It is encoded by the east-step heights Y = (Y_0, ..., Y_{n-1}), where Y_x
is the height at which the east step in column x is taken.

* area   A = sum_x (Y_x - x - 1): full squares between path and diagonal.
* bounce B: the bounce path starts at (0, 0); from a diagonal point
  (d, d) it goes north to (d, Y_d) and then east to (Y_d, Y_d).  The
  diagonal points d_1 < d_2 < ... < d_k = n give bounce blocks
  s_j = d_j - d_{j-1}, and B = sum_{d_j < n} (n - d_j).

Both statistics lie in [0, C(n, 2)] and A + B <= C(n, 2), so
m = C(n, 2) - A - B >= 0 is the size of the partition lambda(P) in the
abstract.  The (q, t)-Catalan symmetry is the statement that the joint
counts D_n[A][B] satisfy D_n[A][B] = D_n[B][A].
"""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb


def dyck_paths(n):
    """Yield (word, Y) for every Dyck path of semilength n.

    word is a tuple of 1 (north) / 0 (east); Y is the tuple of east-step
    heights.  Enumeration is exponential; use dp_counts for large n.
    """
    word, heights = [], []

    def rec(x, y):
        if x == n and y == n:
            yield tuple(word), tuple(heights)
            return
        if y < n:
            word.append(1)
            yield from rec(x, y + 1)
            word.pop()
        if x < n and y > x:
            word.append(0)
            heights.append(y)
            yield from rec(x + 1, y)
            heights.pop()
            word.pop()

    yield from rec(0, 0)


def area(heights):
    return sum(y - x - 1 for x, y in enumerate(heights))


def bounce_blocks(heights):
    n = len(heights)
    blocks, d = [], 0
    while d < n:
        nd = heights[d]
        blocks.append(nd - d)
        d = nd
    return tuple(blocks)


def bounce(heights):
    n = len(heights)
    d, total = 0, 0
    while d < n:
        d = heights[d]
        if d < n:
            total += n - d
    return total


def area_bounce(heights):
    return area(heights), bounce(heights)


def catalan(n):
    return comb(2 * n, n) // (n + 1)


def dp_counts(n):
    """Exact joint counts D[(A, B)] by DP over (x, y, d, A, B).

    d is the x-coordinate of the next bounce diagonal point still to be
    resolved: taking the east step in column x == d fixes the next
    diagonal point at Y_d = y and adds n - y to the bounce (if y < n).
    This counts paths without enumerating them and reaches n = 24+
    easily, far beyond the Catalan-number enumeration.
    """
    cur = {(0, 0, 0, 0, 0): 1}
    for _ in range(2 * n):
        nxt = defaultdict(int)
        for (x, y, d, a, b), c in cur.items():
            if y < n:
                nxt[(x, y + 1, d, a, b)] += c
            if x < n and y > x:
                a2, d2, b2 = a + (y - x - 1), d, b
                if x == d:
                    d2 = y
                    if y < n:
                        b2 = b + (n - y)
                nxt[(x + 1, y, d2, a2, b2)] += c
        cur = nxt
    counts = Counter()
    for (_, _, _, a, b), c in cur.items():
        counts[(a, b)] += c
    return counts


def enum_counts(n):
    counts = Counter()
    for _, heights in dyck_paths(n):
        counts[area_bounce(heights)] += 1
    return counts


def is_symmetric(counts):
    return all(counts[(a, b)] == counts[(b, a)] for a, b in counts)


def partition_numbers(limit):
    """p[0..limit] by the coin-change recurrence."""
    p = [0] * (limit + 1)
    p[0] = 1
    for k in range(1, limit + 1):
        for s in range(k, limit + 1):
            p[s] += p[s - k]
    return p


def moments(counts):
    """Exact mean/variance/covariance of (area, bounce) as Fractions."""
    total = sum(counts.values())
    mean_a = Fraction(sum(a * c for (a, _), c in counts.items()), total)
    mean_b = Fraction(sum(b * c for (_, b), c in counts.items()), total)
    var_a = Fraction(sum(a * a * c for (a, _), c in counts.items()), total) - mean_a ** 2
    var_b = Fraction(sum(b * b * c for (_, b), c in counts.items()), total) - mean_b ** 2
    cov = Fraction(sum(a * b * c for (a, b), c in counts.items()), total) - mean_a * mean_b
    return mean_a, mean_b, var_a, var_b, cov


def area_only_counts(n):
    """Area marginal by an independent DP over (x, y, A) only."""
    cur = {(0, 0, 0): 1}
    for _ in range(2 * n):
        nxt = defaultdict(int)
        for (x, y, a), c in cur.items():
            if y < n:
                nxt[(x, y + 1, a)] += c
            if x < n and y > x:
                nxt[(x + 1, y, a + y - x - 1)] += c
        cur = nxt
    out = Counter()
    for (_, _, a), c in cur.items():
        out[a] += c
    return out


def bounce_only_counts(n):
    """Bounce marginal by an independent DP over (x, y, d, B) only."""
    cur = {(0, 0, 0, 0): 1}
    for _ in range(2 * n):
        nxt = defaultdict(int)
        for (x, y, d, b), c in cur.items():
            if y < n:
                nxt[(x, y + 1, d, b)] += c
            if x < n and y > x:
                d2, b2 = d, b
                if x == d:
                    d2 = y
                    if y < n:
                        b2 = b + (n - y)
                nxt[(x + 1, y, d2, b2)] += c
        cur = nxt
    out = Counter()
    for (_, _, _, b), c in cur.items():
        out[b] += c
    return out


def area_marginal(counts):
    marginal = Counter()
    for (a, _), c in counts.items():
        marginal[a] += c
    return marginal


def bounce_marginal(counts):
    marginal = Counter()
    for (_, b), c in counts.items():
        marginal[b] += c
    return marginal


def classes_by_ab(n):
    """Map (A, B) -> list of (word, heights), by enumeration."""
    classes = defaultdict(list)
    for word, heights in dyck_paths(n):
        classes[area_bounce(heights)].append((word, heights))
    return classes


# --- Candidate direct labels lambda(P) -------------------------------------
# The abstract asks whether lambda(P) can be determined directly from P.
# Each candidate below is a function of the single path; a usable label
# must (i) be injective inside every (A, B) class and (ii) have the same
# image set on the (A, B) and (B, A) classes.

def label_sorted_area_seq(word, heights):
    return tuple(sorted((y - x - 1 for x, y in enumerate(heights)), reverse=True))


def label_bounce_blocks(word, heights):
    return bounce_blocks(heights)


def label_bounce_blocks_sorted(word, heights):
    return tuple(sorted(bounce_blocks(heights), reverse=True))


def label_peak_heights(word, heights):
    n = len(heights)
    peaks = [heights[x] for x in range(n) if x == 0 or heights[x] > heights[x - 1]]
    return tuple(sorted(peaks, reverse=True))


def label_sorted_heights(word, heights):
    return tuple(sorted(heights, reverse=True))


def label_height_gaps_sorted(word, heights):
    gaps = [heights[0]] + [heights[x] - heights[x - 1] for x in range(1, len(heights))]
    return tuple(sorted(gaps, reverse=True))


CANDIDATE_LABELS = {
    "sorted_area_seq": label_sorted_area_seq,
    "bounce_blocks": label_bounce_blocks,
    "bounce_blocks_sorted": label_bounce_blocks_sorted,
    "peak_heights": label_peak_heights,
    "sorted_heights": label_sorted_heights,
    "height_gaps_sorted": label_height_gaps_sorted,
}


def label_audit(n, label_fn):
    """(collisions, total paths, image-matching class pairs, class pairs)."""
    classes = classes_by_ab(n)
    collisions = total = 0
    images = {}
    for key, members in classes.items():
        labels = [label_fn(w, y) for w, y in members]
        images[key] = set(labels)
        collisions += len(members) - len(set(labels))
        total += len(members)
    pairs = matched = 0
    for (a, b) in classes:
        if a < b:
            pairs += 1
            if images[(a, b)] == images[(b, a)]:
                matched += 1
    return collisions, total, matched, pairs


def refinement_asymmetry(n, stat_fn):
    """Cells (A, B, stat) whose count differs from the mirrored cell."""
    refined = Counter()
    for word, heights in dyck_paths(n):
        a, b = area_bounce(heights)
        refined[(a, b, stat_fn(word, heights))] += 1
    bad = sum(1 for (a, b, s), c in refined.items() if refined[(b, a, s)] != c)
    return bad, len(refined)


def stat_peaks(word, heights):
    return sum(1 for i in range(len(word) - 1) if word[i] == 1 and word[i + 1] == 0)


def stat_valleys(word, heights):
    return sum(1 for i in range(len(word) - 1) if word[i] == 0 and word[i + 1] == 1)


def stat_returns(word, heights):
    return sum(1 for x, y in enumerate(heights) if y == x + 1)


def lex_involution(n):
    """Canonical involution: pair k-th lexicographic word of class (A, B)
    with k-th of class (B, A); diagonal classes (A = B) map to themselves.

    Returns dict word -> word.  Existence needs only the symmetry of the
    counts; this is the cheapest explicit involution, not a natural one.
    """
    classes = classes_by_ab(n)
    mapping = {}
    for (a, b), members in classes.items():
        words = sorted(w for w, _ in members)
        if a == b:
            for w in words:
                mapping[w] = w
        elif a < b:
            mirror = sorted(w for w, _ in classes[(b, a)])
            for u, v in zip(words, mirror):
                mapping[u] = v
                mapping[v] = u
    return mapping


def hamming(u, v):
    return sum(x != y for x, y in zip(u, v))
