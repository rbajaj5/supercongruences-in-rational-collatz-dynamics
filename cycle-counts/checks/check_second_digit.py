"""Exact checks for BlockDigits.md. No recurrence is used to generate counts."""

from fractions import Fraction
from math import comb

from check_coefficients import binomial_table, value
from check_counts import cycle_count, distributions


def components(a, b, r, counts):
    n = 5**r
    B = comb((a + b) * n, b * n)
    assert sum(counts) == B and counts[2] == counts[3] == counts[4]
    V = counts[2] - counts[1]
    Q, rem = divmod(B - counts[0], n)
    assert not rem
    return B, V, Q, cycle_count(counts)


def quotient(x, e):
    q, rem = divmod(x, 5**e)
    assert not rem
    return q % 25


def mod25(x):
    return x.numerator * pow(x.denominator, -1, 25) % 25


def predict(rows):
    """Read B,V,Q at level 1; t at 1 and w at 2."""
    B, V, Q, _ = (Fraction(v % 25) for v in rows[1])
    t = quotient(rows[2][1] - rows[1][1], 3)
    w = quotient(rows[3][2] - rows[2][2], 3)
    av = (
        B**2 * V
        + 3 * B * V**2 / 2
        + 3 * B * V
        + 41 * V**3 / 16
        + 15 * V**2 / 2
        + 15 * V
    )
    lq = (
        -4 * B**3 + 16 * B**2 - 5 * B * V**2 / 4 - 20 * B - 5 * V**3 / 8 - 15 * V**2 / 4
    )
    m = Q**2 * (3 * B**2 / 2 - 7 * B / 2 + 5 * V**2 / 32 + Fraction(5, 2))
    return mod25((4 * av * t - lq * w - 4 * m) / 4)


def eta(rows, r):
    x, y, z = [row[3] for row in rows[r : r + 3]]
    return quotient(z - 6 * y + 5 * x, 2 * r + 2)


def count_from_coefficients(a, b, n, mod, choose):
    # Use U=[X^D y^Y](1-y^2)/P and V=[X^D y^Y]Xy/P.
    # Geometric expansion of U has 2k+1 in the negative binomial power.
    D, Y = a * n // 2, b * n
    B = choose((a + b) * n, Y)
    V = value(D, Y, 1, mod, choose)
    U = 0
    for j in range(max(0, (D - Y) // 2), D // 2 + 1):
        h = (Y - D) // 2 + j
        U += choose(D - j, j) * choose(2 * (D - j) + h, h)
    U = (-1) ** D * U % mod
    c, rem = divmod((B - U + V) % mod, 5)
    assert not rem
    # The modulus is odd. Evaluate the integer polynomial R, not a
    # quotient of four representatives whose rotation symmetry was lost.
    R = (
        B**4
        - 6 * B**3
        + 15 * B**2
        - 30 * B
        - 4 * B * (2 * U**2 + U * V + 2 * V**2)
        + 4 * sum(U**j * V ** (4 - j) for j in range(5))
        - 16 * U**3
        - 12 * U**2 * V
        + 12 * U * V**2
        + 16 * V**3
        + 40 * U**2
        + 20 * U * V
        + 40 * V**2
    )
    assert R % 5 == 0
    h = (R // 5) * pow(4, -1, mod // 5) % (mod // 5)
    assert h == cycle_count((c + U, c - V, c, c, c)) % (mod // 5)
    return h


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    seeds = [(2 * d, b) for d in range(1, 5) for b in range(1, 7) if (d + b) % 2 == 0]
    points = [(a * 5**r, b * 5**r) for a, b in seeds for r in range(5)]
    table = distributions(points)
    top = 7
    depth = 2 * top + 1
    choose = binomial_table(5, depth, 3 * 5**top)
    modulus = 5**depth
    for a, b in seeds:
        rows = [components(a, b, r, table[a * 5**r, b * 5**r]) for r in range(5)]
        assert eta(rows, 2) == predict(rows), (a, b)
        assert (
            len({quotient(rows[r + 1][1] - rows[r][1], 2 * r + 1) for r in (1, 2, 3)})
            == 1
        )
        assert len({quotient(rows[r + 1][2] - rows[r][2], r + 1) for r in (2, 3)}) == 1
        h = [count_from_coefficients(a, b, 5**r, modulus, choose) for r in range(6)]
        assert [row[3] % (modulus // 5) for row in rows] == h[:5]
        assert quotient(h[5] - 6 * h[4] + 5 * h[3], 8) == predict(rows)
        if (a, b) == (2, 1):
            assert (eta(rows, 1), predict(rows)) == (0, 20)
    print(
        f"Direct five-state counts: {len(seeds)} seeds, {len(points)} levels; all second digits agree."
    )
    print("Coefficient counts: 60 cross-checks and 12 further comparisons at r=3.")
    h = [count_from_coefficients(2, 1, 5**r, modulus, choose) for r in range(top + 1)]
    digits = [
        quotient(h[r + 2] - 6 * h[r + 1] + 5 * h[r], 2 * r + 2)
        for r in range(1, top - 1)
    ]
    assert digits == [0] + [20] * (top - 3)
    print(f"Seed (2,1), eta_r modulo 25, r=1..{top - 2}: {digits}")


if __name__ == "__main__":
    main()
