"""Reproduce the examples and compare with direct walk counts."""
from math import gcd
import unittest

from cycles import Family, vp
from tests.walk_dp import rooted_counts, _literal


def standard(p, h, r):
    M = p**h
    m, x = 1, 3
    while x != 1:
        m += 1
        x = 3*x % M
    phi = M - M//p
    return Family(p, h, r, 1 + 5*phi + m - M, 1 + 8*phi - m)


class TestCycles(unittest.TestCase):
    def check_family(self, f):
        p, s = f.p, f.s
        counts = f.strata()
        self.assertGreaterEqual(vp(sum(counts), p), 2*f.r)
        for j, total in enumerate(counts):
            self.assertGreater(total, 0)
            self.assertGreaterEqual(vp(total, p), 2*f.r if not j else 3*f.r-j-1)
        if f.n > 12000:
            return  # Avoid quadratic-time orbit replay on the very long examples.
        for t in sorted({1, s-1, *[p**j for j in range(1, f.r)]}):
            k = (f.b-1)*s + f.m*t
            word = f.witness(t)
            self.assertEqual(word.count('1'), k)
            N, D = f.verify_word(word, t)
            self.assertEqual(vp(D, p), f.h + vp(t, p))
            self.assertEqual(N % f.M, 0)
            if t % p:
                self.assertNotEqual((D//gcd(N, D)) % p, 0)
                self.assertEqual((t*f.count(t)-f.epsilon) % p, 0)

    def test_period_145(self):
        f = Family(5, 1, 1, 10, 16)
        self.assertTrue(f.critical)
        self.assertEqual((f.n, f.kmax), (145, 91))
        self.assertEqual([f.count(t) for t in range(1, 5)],
                         [316316, 1811628, 743232, 18424])
        self.assertEqual(f.strata(), [2889600])
        self.check_family(f)

    def test_direct_walk_dp(self):
        for a, b, s in [(8, 1, 5), (10, 16, 5), (22, 26, 5), (22, 26, 25)]:
            with self.subTest(a=a, b=b, scale=s):
                f = Family(5, 1, 1 if s == 5 else 2, a, b)
                # Roots 1 and 2 occur equally often on every primitive base word.
                counts = rooted_counts(a, b, s)
                self.assertEqual(counts, {t: f.rooted(s, t) for t in range(1, s)})
                if s == 5:
                    self.assertEqual(counts, _literal(a, b, s))
                lower = rooted_counts(a, b, s//5)
                for t, num in counts.items():
                    repeated = lower[t//5] if t % 5 == 0 else 0
                    self.assertEqual(s*f.count(t), num-repeated)

    def test_sharpness_and_adjacent_levels(self):
        previous = {}
        for r in range(1, 5):
            f = Family(5, 1, r, 22, 26)
            totals, adjacent = [0]*r, {}
            for t in range(1, f.s):
                j = vp(t, 5)
                w = f.rooted(f.s, t)
                d = r-j
                adjacent[d] = adjacent.get(d, 0) + w
                c = f.count(t)
                self.assertGreater(c, 0)
                totals[j] += c
                if j == 0:
                    self.assertEqual(t*c % 5, 1)
            for j, total in enumerate(totals):
                d = r-j
                bound = 2*r if j == 0 else 3*r-j-1
                digit = (1 if r == 1 else 2) if not j else 4
                self.assertEqual((total % 5**(bound+1)), digit*5**bound)
                difference = adjacent[d] - previous.get(d, 0)
                self.assertEqual(difference, f.s*total)
                self.assertEqual(vp(difference, 5), r + bound)
            self.assertEqual(sum(totals) % 5**(2*r+1), 5**(2*r))
            previous = adjacent

    def test_family_and_critical_endpoints(self):
        for params in [(5,1,1),(5,1,2),(5,1,3),(5,2,1),(5,2,2),(5,3,1),
                       (7,1,2),(7,2,1),(17,1,2),(19,1,1),(29,1,1),
                       (31,1,1),(41,1,1),(61,1,1),(5,1,4)]:
            with self.subTest(params=params):
                self.check_family(standard(*params))
        for f in (Family(5, 2, 1, 80, 135), Family(5, 2, 2, 148, 243),
                  Family(5, 1, 1, 402, 686), Family(5, 1, 2, 3702, 6326)):
            self.assertTrue(f.critical)
            self.check_family(f)
        self.assertEqual(standard(41, 1, 1).m, 8)
        self.assertEqual(standard(61, 1, 1).m, 10)

    def test_bad_inputs(self):
        for params in [(3,1,1,10,16), (9,1,1,10,16), (5,1,1,1,1),
                       (5,1,1,7,1), (5,1,1,1,22), (13,1,1,10,16)]:
            with self.assertRaises(ValueError):
                Family(*params)
        f = Family(5, 1, 1, 10, 16)
        for t in [0, f.s]:
            with self.assertRaises(ValueError):
                f.count(t)
        with self.assertRaises(ValueError):
            f.verify_word("1"*f.n, 1)


if __name__ == "__main__":
    unittest.main()
