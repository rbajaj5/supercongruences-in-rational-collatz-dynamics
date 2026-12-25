"""Exact counts for the paper Supercongruences in rational Collatz dynamics.

Python >= 3.10, standard library only. Intended for small, exact examples.
Run python3 cycles.py --help for the command-line interface.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
from decimal import Decimal
from math import comb, gcd, isqrt, prod


def vp(n: int, p: int) -> int:
    """Valuation of a nonzero integer."""
    if not n or p < 2:
        raise ValueError("vp requires nonzero n and p >= 2")
    j = 0
    while n % p == 0:
        j += 1
        n //= p
    return j


def divide(n: int, d: int) -> int:
    q, r = divmod(n, d)
    if r:
        raise ArithmeticError("Nonintegral quotient")
    return q


def determinant(matrix: list[list[int]]) -> int:
    """Fraction-free Bareiss elimination with row pivoting."""
    a = [row[:] for row in matrix]
    sign = previous = 1
    for i in range(len(a) - 1):
        if a[i][i] == 0:
            pivot = next((k for k in range(i + 1, len(a)) if a[k][i]), None)
            if pivot is None:
                return 0
            a[i], a[pivot] = a[pivot], a[i]
            sign = -sign
        for k in range(i + 1, len(a)):
            for j in range(i + 1, len(a)):
                a[k][j] = divide(a[i][i]*a[k][j] - a[k][i]*a[i][j], previous)
        previous = a[i][i]
    return sign * a[-1][-1]


@dataclass(frozen=True)
class Family:
    p: int
    h: int
    r: int
    a: int
    b: int

    def __post_init__(self):
        p = self.p
        if p < 5 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            raise ValueError("p must be prime and at least 5")
        if min(self.h, self.r, self.a, self.b) < 1:
            raise ValueError("h, r, a, b must be positive")
        M = self.M
        group, x = set(), 1
        while x not in group:
            group.add(x)
            x = 3*x % M
        m = len(group)
        if m % 2 or pow(3, m, M*p) == 1:
            raise ValueError("Require even order m and v_p(3^m - 1) = h")
        inv2 = pow(2, -1, M)
        free = frozenset(((x-1)*inv2) % M for x in group)
        covered = set(free)
        for x in free:
            y = 2*x % M
            while y not in covered:
                covered.add(y)
                y = 2*y % M
        if len(covered) != M:
            raise ValueError("Some doubling orbit misses the free vertices")
        object.__setattr__(self, "free", free)
        object.__setattr__(self, "even", tuple(x*inv2 % M for x in range(M)))
        object.__setattr__(self, "odd", tuple((3*x+1)*inv2 % M for x in range(M)))
        if 2*max(self.a, self.b) <= self.L:
            raise ValueError("No majority vertex")
        if pow(2, self.L, M) != pow(3, self.K, M):
            raise ValueError("Return congruence fails")
        if 2**self.n <= 3**self.kmax:
            raise ValueError("Top weight does not give a positive cycle")

    @property
    def M(self): return self.p**self.h

    @property
    def m(self): return len(self.free)

    @property
    def s(self): return self.p**self.r

    @property
    def L(self): return self.M + self.a + self.b - 2

    @property
    def K(self): return self.b - 1 + self.m

    @property
    def n(self): return self.L * self.s

    @property
    def kmax(self): return self.K*self.s - self.m

    @property
    def critical(self): return 2**self.n < 3**(self.kmax + 1)

    @property
    def epsilon(self):
        inv = sum(x > y for i, x in enumerate(self.even) for y in self.even[i+1:])
        return (-1)**(1 + inv)

    def rows(self, scale: int, t: int):
        if not 0 < t < scale:
            raise ValueError("t must lie strictly between 0 and the scale")
        visits = [self.a*scale] + [scale]*(self.M-2) + [self.b*scale]
        odd = [t if i in self.free else 0 for i in range(self.M)]
        odd[-1] += (self.b - 1)*scale
        return visits, odd

    def rooted(self, scale: int, t: int) -> int:
        """All words rooted at 1, including powers. No congruences used."""
        visits, odd = self.rows(scale, t)
        lap = [[0]*self.M for _ in visits]
        for i, (v, o) in enumerate(zip(visits, odd)):
            lap[i][i] = v
            lap[i][self.even[i]] -= v-o
            lap[i][self.odd[i]] -= o
        if any(map(sum, zip(*lap))):
            raise ArithmeticError("Unbalanced flows")
        cofactor = [row[:1] + row[2:] for i, row in enumerate(lap) if i != 1]
        trees = determinant(cofactor)
        lists = prod(comb(v, o) for v, o in zip(visits, odd))
        return divide(trees * lists * scale, prod(visits))

    def count(self, t: int) -> int:
        w = self.rooted(self.s, t)
        if t % self.p == 0:
            w -= self.rooted(self.s//self.p, t//self.p)
        return divide(w, self.s)

    def strata(self) -> list[int]:
        out = [0]*self.r
        for t in range(1, self.s):
            out[vp(t, self.p)] += self.count(t)
        return out

    def witness(self, t: int) -> str:
        """Construct a primitive word using last exits toward 1, including for p | t."""
        visits, odd = self.rows(self.s, t)
        # A breadth-first search on reversed edges chooses the last outgoing bit.
        incoming = [[] for _ in visits]
        for x, o in enumerate(odd):
            incoming[self.even[x]].append((x, '0'))
            if o:
                incoming[self.odd[x]].append((x, '1'))
        last = {1: None}
        queue = [1]
        for y in queue:
            for x, bit in incoming[y]:
                if x not in last:
                    last[x] = bit
                    queue.append(x)
        if len(last) != self.M:
            raise ArithmeticError("No directed tree")
        lists = []
        for x, (v, o) in enumerate(zip(visits, odd)):
            # At root 1 read all ones then all zeros. Each other row ends in last[x].
            row = ['1']*o + ['0']*(v-o)
            if last[x] == '1':
                row[0], row[-1] = row[-1], row[0]
            lists.append(row[::-1])
        bits, x = [], 1
        while lists[x]:
            bit = lists[x].pop()
            bits.append(bit)
            x = self.odd[x] if bit == '1' else self.even[x]
        if x != 1 or len(bits) != self.n:
            raise ArithmeticError("Invalid circuit")
        return ''.join(bits)

    def verify_word(self, word: str, t: int) -> tuple[int, int]:
        """Check the marking and actual rational orbit. Return N and D before reduction."""
        expected, counts = self.rows(self.s, t)
        if len(word) != self.n or set(word) != {'0', '1'} or word in (word+word)[1:-1]:
            raise ValueError("Not a primitive binary word of the required length")
        x, numerator = 1, 0
        visits, odd = [0]*self.M, [0]*self.M
        for i, bit in enumerate(word):
            visits[x] += 1
            if bit == '1':
                if x not in self.free:
                    raise ValueError("Forbidden edge")
                numerator = 3*numerator + (1 << i)
                odd[x] += 1
                x = self.odd[x]
            else:
                x = self.even[x]
        if x != 1 or visits != expected or odd != counts:
            raise ValueError("Invalid marked walk")
        D = (1 << self.n) - 3**sum(odd)
        if numerator % self.M or vp(D, self.p) != self.h+vp(t, self.p):
            raise ValueError("Local divisibility fails")
        g = gcd(numerator, D)
        start, q = numerator//g, D//g
        z = start
        for bit in word:
            if z % 2 != int(bit):
                raise ArithmeticError("Actual parity disagrees")
            z = (3*z+q)//2 if z % 2 else z//2
        if z != start:
            raise ArithmeticError("No rational return")
        return numerator, D


def decimal_text(value: int) -> str:
    """Print computed integers exactly without altering Python's input limits."""
    return format(Decimal(value), 'f')


def main():
    parser = argparse.ArgumentParser(description="Count marked rational Collatz cycles.")
    for key, default, meaning in [
        ("p", 5, "prime, at least 5"),
        ("h", 1, "graph exponent, modulus M = p^h"),
        ("r", 1, "scale exponent, s = p^r"),
        ("a", 10, "visits to residue 0 divided by s"),
        ("b", 16, "visits to residue -1 divided by s"),
    ]:
        parser.add_argument("--"+key, type=int, default=default,
                            help=f"{meaning} (default {default})")
    parser.add_argument("--weights", action="store_true", help="Print the individual counts")
    parser.add_argument("--word", type=int, metavar="T", help="Construct and verify a word at t=T")
    args = parser.parse_args()
    try:
        fam = Family(args.p, args.h, args.r, args.a, args.b)
        print(f"M={fam.M} m={fam.m} n={fam.n} kmax={fam.kmax} critical={fam.critical}")
        if args.word is not None:
            word = fam.witness(args.word)
            N, D = fam.verify_word(word, args.word)
            print(word)
            print("N=" + decimal_text(N))
            print("D=" + decimal_text(D))
            print("q=" + decimal_text(D//gcd(N, D)))
            return
        totals = [0]*fam.r
        if args.weights:
            print("t  k  primitive_cycles")
        for t in range(1, fam.s):
            c = fam.count(t)
            totals[vp(t, fam.p)] += c
            if args.weights:
                print(t, (fam.b-1)*fam.s + fam.m*t, decimal_text(c))
        print("j  v_p(D)  v_p(count)  lower_bound  leading_digit")
        for j, total in enumerate(totals):
            bound = 2*fam.r if j == 0 else 3*fam.r-j-1
            print(j, fam.h+j, vp(total, fam.p), bound, (total//fam.p**bound) % fam.p)
        print("v_p(total) =", vp(sum(totals), fam.p))
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
