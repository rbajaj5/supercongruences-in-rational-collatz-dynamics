"""Independent rooted word counts for the five-state graph.

Only standard-library integers are used. No tree cofactors, binomial
coefficients, primality assumptions or repetition removal enter this count.
"""

from collections import defaultdict


def _edges():
    # Shortcut map on residues modulo 5, with 2 forced even.
    inv2 = pow(2, -1, 5)
    return tuple(tuple(((3**e * x + e) * inv2 % 5, e)
                       for e in range(1 if x == 2 else 2))
                 for x in range(5))


def _runs(visits, max_runs):
    """ways[k] counts expansions of k ordered runs into exactly visits steps."""
    prior = [1] + [0] * visits
    ways = [prior[-1]]
    for _ in range(max_runs):
        # Append one run of arbitrary positive length by prefix summation.
        current = [0]
        for i in range(visits):
            current.append(current[-1] + prior[i])
        ways.append(current[-1])
        prior = current
    return ways


def rooted_counts(a, b, s):
    """Map t to exact counts rooted at 2, retaining all powers of shorter words.

    States 0 through 4 are visited (a*s, s, s, s, b*s) times.
    The weight of a word in cell t is (b-1)*s + 4*t.
    Endpoint visits do not count twice. Empty boundary cells are omitted.
    """
    if min(a, b, s) < 1:
        raise ValueError("a, b and s must be positive integers")
    exits = tuple(tuple((y, e) for y, e in row if x != y)
                  for x, row in enumerate(_edges()))
    # Removing self-loops leaves a single departure per run at 0 or 4.
    # Each such run is entered from 3, so there can be at most s of each.
    run0 = _runs(a * s, s)
    run4 = _runs(b * s, s)
    counts = defaultdict(int)
    # State = current residue, five departure counts, and non-loop odd count.
    layer = {(2, (0, 0, 0, 0, 0), 0): 1}
    while layer:
        following = defaultdict(int)
        for (x, visits, odd), ways in layer.items():
            if visits[x] == s:
                if x == 2 and visits[1] == visits[3] == s:
                    wt = odd + b * s - visits[4]  # Only the loops at 4 are odd.
                    t, rem = divmod(wt - (b - 1) * s, 4)
                    assert rem == 0
                    add = ways * run0[visits[0]] * run4[visits[4]]
                    if add:
                        assert 0 < t < s
                        counts[t] += add
                continue
            new_visits = visits[:x] + (visits[x] + 1,) + visits[x+1:]
            for y, e in exits[x]:
                following[y, new_visits, odd + e] += ways
        layer = following
    return dict(sorted(counts.items()))


def _literal(a, b, s):
    """Reference on small inputs. Follow every actual step including loops."""
    edges = _edges()
    budget = (a*s, s, s, s, b*s)
    layer = {(2, budget, 0): 1}
    for _ in range(sum(budget)):
        following = defaultdict(int)
        for (x, remaining, odd), ways in layer.items():
            if remaining[x] == 0:
                continue
            left = remaining[:x] + (remaining[x] - 1,) + remaining[x+1:]
            for y, e in edges[x]:
                following[y, left, odd + e] += ways
        layer = following
    result = {}
    for (x, left, odd), ways in layer.items():
        if x == 2:
            assert sum(left) == 0
            t, rem = divmod(odd - (b-1)*s, 4)
            assert rem == 0
            result[t] = ways
    return result


def self_test():
    for args in [(1, 1, 1), (2, 3, 3), (7, 1, 5), (8, 1, 5), (10, 16, 5)]:
        assert rooted_counts(*args) == _literal(*args)
    assert rooted_counts(10, 16, 5) == {
        1: 1581580, 2: 9058140, 3: 3716160, 4: 92120,
    }
    for a, b in [(10, 16), (22, 26), (7, 1), (8, 1)]:
        print(a, b, 5, rooted_counts(a, b, 5))
    large = rooted_counts(22, 26, 25)
    small = rooted_counts(22, 26, 5)
    assert len(large) == 24
    for t in range(1, 25):
        copies = small[t//5] if t % 5 == 0 else 0
        assert large[t] > copies and (large[t] - copies) % 25 == 0
    print("22 26 25, t=5, rooted count", large[5])


if __name__ == "__main__":
    self_test()
