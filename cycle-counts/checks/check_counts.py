"""Exact raw count tests for the denominator split. Python 3.10+, stdlib.

See equation (1) on page 2 of the paper for the five residue classes
and the distinctness rule. We count words once in a rectangular
dynamic program and compute H directly, without the determinant, logarithm,
counting polynomial, or any congruence as an input. All integers are exact.
"""

from fractions import Fraction
from itertools import product
from math import comb


def distributions(points):
    """Recover every requested (zero count, one count) in one sweep.

    Each new letter acts on the final residue of its prefix. The inverse
    maps modulo five are 2t and 4t+3, giving the two summands below. At
    the origin retain the one empty word ending at zero.
    """
    last = max(j for i, j in points)
    row = [(1, 0, 0, 0, 0)] + [(0, 0, 0, 0, 0)] * last
    saved = {}
    targets = {}
    for i, j in points:
        targets.setdefault(i, []).append(j)
    for i in range(max(targets) + 1):
        u, v, w, x, y = 0, 0, 0, 0, 0
        for j in range(last + 1):
            a, b, c, d, e = row[j]
            u, v, w, x, y = a+x, c+w, e+v, b+u, d+y
            row[j] = u, v, w, x, y
        for j in targets.get(i, []):
            saved[i, j] = row[j]
    return saved


def cycle_count(counts):
    """Count distinct V words and quotient by four cyclic permutations."""
    total = 0
    # t0 + 3*t1 + 4*t2 + 2*t3 = 0 modulo five determines t3.
    for i, j, k in product(range(5), repeat=3):
        l = -3*(i+3*j+4*k) % 5
        total += (counts[i] * (counts[j] - (i == j))
                  * (counts[k] - (i == k) - (j == k))
                  * (counts[l] - (i == l) - (j == l) - (k == l)))
    assert total % 4 == 0
    return total // 4


def digit(value, exponent):
    """Check the valuation bound and return the digit at that power of 5."""
    scaled = Fraction(value, 5**exponent)
    assert scaled.denominator % 5, ("insufficient divisibility", exponent)
    return scaled.numerator * pow(scaled.denominator, -1, 5) % 5


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    seeds = {(a, b): (4 if (a, b) in {(2, 1), (2, 3), (2, 5)} else 3)
             for a in range(1, 13) for b in range(1, 26) if (a+2*b) % 4 == 0}
    points = {(a*5**r, b*5**r) for (a, b), last in seeds.items()
              for r in range(last + 1)}
    table = distributions(points)
    checks_v = checks_w = 0
    h_by_level = {1: [0]*5, 2: [0]*5}
    signs = {"positive": 0, "negative": 0, "mixed": 0}
    for (a, b), last in sorted(seeds.items()):
        V, W, H, positive = [], [], [], []
        for r in range(last + 1):
            s = 5**r
            dist = table[a*s, b*s]
            total = comb((a+b)*s, b*s)
            assert sum(dist) == total and dist[2] == dist[3] == dist[4]
            V.append(dist[2] - dist[1])
            W.append(Fraction(total - dist[0], (a+b)*s))
            H.append(cycle_count(dist))
            if r:
                X, Y = 3**(b*s+1), 2**((a+b)*s+2)
                assert (X-7*Y) % 25 == 0 and X != Y
                positive.append(Y > X)
        if (a, b) == (2, 3):
            assert [x % 3125 for x in H[1:4]] == [141, 516, 1766]
        d, B, v = a//2, comb(a+b, b), V[0]
        t = digit(V[1] - v, 1)
        Q = (a+b)*v
        predicted = (v*(B*B-2*B-B*v+v*v)*t
                     + Q*d*B*B*(B+1) + Q*Q*B*(B+1)) % 5
        for r in range(1, last):
            vd = digit(V[r+1]-V[r], 2*r+1)
            wd = digit(W[r+1]-W[r], r+1)
            assert vd == t, ("V", a, b, r, vd, t)
            assert wd == d*v % 5, ("W", a, b, r, wd, d*v % 5)
            checks_v += 1
            checks_w += 1
            if r+2 <= last:
                hd = digit(H[r+2]-6*H[r+1]+5*H[r], 2*r+2)
                assert hd == predicted, ("H", a, b, r, hd, predicted)
                h_by_level[r][hd] += 1
                flags = positive[r-1:r+2]
                sign = "positive" if all(flags) else ("mixed" if any(flags) else "negative")
                signs[sign] += 1
                if r == 2:
                    print(f"r=2, seed {(a,b)}, {sign}, digits (V,W,H) = {(vd,wd,hd)}")
    assert all(h_by_level[1]) and signs["positive"] and signs["negative"]
    print(f"{len(seeds)} seeds, {len(points)} exact word distributions.")
    print(f"V and W increments checked from r=1 onward: {checks_v} and {checks_w}.")
    for r, counts in h_by_level.items():
        print(f"r={r}, {sum(counts)} raw H comparisons, digit frequencies 0..4: {counts}")
    print("Raw H comparisons by sign of the three cycle families:", signs)
    print("All exact checks passed. These finite tests do not prove the all-scale formulas.")


if __name__ == "__main__":
    main()
