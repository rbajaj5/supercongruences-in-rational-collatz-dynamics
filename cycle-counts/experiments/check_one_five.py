"""Exactly one factor of five cancels. Standard library, assertions required.

At level r, count words with 2*5**r zeros and 3*5**r ones. Distinguish
the rooted count from the primitive cycle count up to rotation.
"""
from collections import Counter
from math import comb


def outcomes(last):
    """Yield the 25 counts of final displacements T_w(0) modulo 25.

    Append either 0 or 1. To end at residue t, the previous residue
    must have been 2*t or (2*t-1)/3, respectively.
    """
    inverse = [(2*t % 25, (2*t-1)*17 % 25) for t in range(25)]
    empty = (0,)*25
    row = [(1,) + (0,)*24] + [empty]*(3*5**last)
    scale = 1
    for zeros in range(2*5**last + 1):
        left = empty
        for ones, above in enumerate(row):
            # Seed the grid at the empty word.
            if not (zeros or ones):
                left = above
            else:
                left = tuple(above[i] + left[j] for i, j in inverse)
            row[ones] = left
            if (zeros, ones) == (2*scale, 3*scale):
                assert sum(left) == comb(5*scale, 3*scale)
                yield left
                scale *= 5


def halves(length):
    """Direct enumeration by weight and unnormalized numerator."""
    counts = Counter()
    for bits in range(1 << length):
        ones = numerator = 0
        for j in range(length):
            if (bits >> j) & 1:
                ones += 1
                numerator = 3*numerator + (1 << j)
        counts[ones, numerator % 25] += 1
    return counts


def split_check():
    """Reconstruct all 25 residues by concatenating words of lengths 12 and 13."""
    counts = [0]*25
    right = halves(13)
    for (k, x), m in halves(12).items():
        for y in range(25):
            numerator = 3**(15-k)*x + (1 << 12)*y
            counts[numerator * pow(2, -25, 25) % 25] += m * right[15-k, y]
    return tuple(counts)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    previous_units = 0
    counts = []
    for r, dist in enumerate(outcomes(4)):
        # Every imprimitive word is a fifth power. Its numerator has
        # valuation exactly one iff its fifth root has unit numerator.
        raw = sum(dist[5::5])
        count, remainder = divmod(raw - previous_units, 5**(r+1))
        assert remainder == 0 and count >= 0
        if r == 1:
            assert dist == split_check()
            assert (raw, previous_units, count) == (511335, 10, 20453)
            full = (sum(dist) - sum(dist[::5])) // 25
            none = dist[0] // 25  # All ten repetitions lost exactly one five.
            assert (full, none) == (105182, 5115)
            assert 25 * (full + count + none) + 10 == comb(25, 15)
            print("Period 25:", raw, "rooted,", previous_units, "repeated,", count, "cycles.")
            print("Cycles retaining two, one, or zero factors of five:", full, count, none)
        counts.append(count)
        previous_units = sum(dist) - sum(dist[::5])
    residues = [n % 3125 for n in counts]
    assert residues == [0, 1703, 2546, 726, 2626]
    print("Primitive counts modulo 3125, r = 0 through 4:", residues)
    for r, expected in [(1, 215), (2, 1625)]:
        d = counts[r+2] - 6*counts[r+1] + 5*counts[r]
        assert d % 3125 == expected
        print(f"r = {r}, three-level difference modulo 3125 = {expected}")


if __name__ == "__main__":
    main()
