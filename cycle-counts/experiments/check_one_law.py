"""Independent coefficient checks for OneLaw.md. Python 3.10+, stdlib."""

import sys
from collections import defaultdict
from functools import cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "checks"))
from check_coefficients import binomial_table

# In X=x^2 and y. Q=P(X^5,y^5)+5R.
R = {(6, 2): 2, (5, 5): -5, (4, 8): 3, (3, 11): 1, (2, 14): 1, (2, 4): -1}
P = {(0, 0): 1, (0, 2): -2, (0, 4): 1, (1, 1): -4, (2, 0): -1}


def determinant(m, x, y):
    """Bareiss elimination at a grid point."""
    a = [[int(i == j) for j in range(m)] for i in range(m)]
    inv = pow(2, -1, m)
    for j in range(m):
        a[inv * j % m][j] -= x
        a[inv * (3 * j + 1) % m][j] -= y
    den = sign = 1
    for k in range(m - 1):
        pivot = next((i for i in range(k, m) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[pivot], a[k] = a[k], a[pivot]
            sign = -sign
        for i in range(k + 1, m):
            for j in range(k + 1, m):
                a[i][j], rem = divmod(a[k][k] * a[i][j] - a[i][k] * a[k][j], den)
                assert not rem
        den = a[k][k]
    return sign * a[-1][-1]


def ev(poly, X, y):
    return sum(c * X**a * y**b for (a, b), c in poly.items())


def check_grid():
    # Total degree <=25 on each side; use a full Cartesian grid.
    for x in range(-12, 14):
        for y in range(-12, 14):
            d = (1 - x - y) * (ev(P, x * x, y) + 5 * x * x * y)
            assert determinant(5, x, y) == d
            q = ev(P, x**10, y**5) + 5 * ev(R, x * x, y)
            assert determinant(25, x, y) == d * q
    print("Determinants: 5 and 25 states, 26 x 26 exact grid.")


def projected(depth):
    """Return all significant layers of log(1+5R/P(X^5,y^5))/25."""
    u = {(0, 0): 1}
    for j in range(1, 2 * depth + 6):
        v = defaultdict(int)
        for (a, b), c in u.items():
            for (h, k), w in R.items():
                v[a + h, b + k] += c * w
        u = {key: c for key, c in v.items() if c}
        layer = {(a // 5, b // 5): c for (a, b), c in u.items() if a % 5 == b % 5 == 0}
        if j == 1:
            assert layer == {(1, 1): -5}
        if j == 2:
            assert layer == {(2, 2): 37, (1, 5): 2, (1, 3): -2}
        assert all(
            a > 0 and b > 0 and (a + b) % 2 == 0 and 2 * a + b < 4 * j for a, b in layer
        )
        # Keep terms before stripping a possible factor of five in j.
        unit = j
        order = j - 2
        while unit % 5 == 0:
            unit //= 5
            order -= 1
        if order < depth:
            yield j, layer, unit, order
        if j >= depth + 4 and j - 2 - (j - 1) // 4 >= depth:
            break


def run(top):
    depth = 2 * (top - 2) + 2
    # Binomial evaluation at the precision required for (B_r-B_(r-1))/5^r.
    choose = binomial_table(5, depth + top, 5 ** (top + 1))
    mod = 5**depth
    terms = list(projected(depth))

    @cache
    def coefficient(j, a, b, n):
        # [X^(n-a) y^(3n-b)] P^(-j), by the binomial theorem.
        d = n - a
        h = 3 * n - b
        if d < 0 or h < 0 or (h - d) % 2:
            return 0
        power = 4 ** (d % 2)
        acc = 0
        for k in range(d // 2, max(0, (d - h) // 2) - 1, -1):
            size = d - k
            s = (h - d) // 2 + k
            acc += (
                power
                * choose(j + size - 1, size)
                * choose(size, k)
                * choose(2 * (j + size) + s - 1, s)
            )
            power = power * 16 % mod
        return acc % mod

    counts = []
    print(f"Modulo 5^{depth - 2}: r, E_r, W_(r-1), J_(r-1), binomial term")
    for r in range(1, top + 1):
        n = 5 ** (r - 1)

        J = W = 0
        for j, layer, unit, order in terms:
            weight = (-1) ** (j + 1) * pow(unit, -1, mod)
            if order + 1 < depth:
                W += weight * 5 ** (order + 1) * coefficient(j, j, j, n)
            if j == 1:
                J -= coefficient(1, 1, 1, n)
            else:
                J += (
                    weight
                    * 5**order
                    * sum(c * coefficient(j, a, b, n) for (a, b), c in layer.items())
                )
        D, rem = divmod(choose(25 * n, 10 * n) - choose(5 * n, 2 * n), 5 * n)
        assert not rem
        assert D % 5 ** min(2 * r + 2, depth) == 0
        # 25 E_r = 4 D - 20 W_r - 5 W_(r-1) + 25 J_(r-1).
        # W at the last level is needed too: evaluate it independently below.
        counts.append((D, W % mod, J % mod))

    n = 5**top
    # W_top modulo 5^depth: reuse the same coefficient evaluator at new n.
    Wtop = (
        sum(
            (-1) ** (j + 1)
            * pow(unit, -1, mod)
            * 5 ** (order + 1)
            * coefficient(j, j, j, n)
            for j, _, unit, order in terms
            if order + 1 < depth
        )
        % mod
    )
    values = []
    for r, (D, W, J) in enumerate(counts, 1):
        next_w = counts[r][1] if r < top else Wtop
        correction, rem = divmod(4 * D - 20 * next_w - 5 * W, 25)
        assert not rem
        e = (J + correction) % (mod // 25)
        values.append(e)
        print(r, e, W % (mod // 25), J % (mod // 25), D % (mod // 25))
    assert [v % 3125 for v in values[:4]] == [1703, 2546, 726, 2626]

    def digit(diff, valuation):
        unit, rem = divmod(diff, 5**valuation)
        assert not rem
        return unit % 5

    def diff(seq, r):
        a, b, c = seq[r - 1 : r + 2]
        return c - 6 * b + 5 * a

    b, w, j = zip(*counts)
    for r in range(1, top - 1):
        assert diff(b, r) % 5 ** (2 * r + 2) == 0
        assert diff(w[1:] + (Wtop,), r) % 5 ** (2 * r + 1) == 0
        extra = digit(diff(j, r), 2 * r - 1)
        repeat = digit(diff(w, r), 2 * r)
        result = digit(diff(values, r), 2 * r - 1)
        assert (extra, repeat, result) == (4, 1, 3)
        print(f"r = {r} valuation {2 * r - 1} digit {extra} - {repeat} = {result}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_grid()
    run(6)
