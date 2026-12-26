"""Exact modular tests for X*y/((1-y^2)^2+c*X*y-X^2).

Python 3.9+ standard library. Run with assertions enabled. A coefficient
recurrence checks the binomial expansion separately at small indices.
The Teichmueller parameter c is the unique (p-1)st root lifting -4.
For each prime and seed, n=p^r and V_r = [X^(d*n) y^(b*n)] F.
We test divisibility of V_(r+1)-eps*V_r by p^(2r+1). The digit
is the quotient modulo p. Its candidate period h is 1 for p=1 mod 4,
2 for p=3 mod 4. The tests check divisibility, period dividing h, and
the nonvanishing of some digits in both prime classes. For each prime,
1 <= d,b <= size with d+b even, 0 <= r < high. The first 50 by 50
coefficients are checked by direct expansion at the same precision.
All tests are finite, with no assertion of proof outside those ranges.
"""
from math import comb


def lift(p, depth):
    mod = p**depth
    c = -4
    for _ in range(depth):
        c = pow(c, p, mod)
    assert (c+4) % p == 0 and pow(c, p-1, mod) == 1
    return c


def binomial_table(p, depth, limit):
    """Strip all p factors before inverting factorial units."""
    mod = p**depth
    factors = [1]*(limit+1)
    vals = [0]*(limit+1)
    u = [1]*(limit+1)
    for i in range(1, limit+1):
        v, a = vals[i-1], i
        while a % p == 0:
            a //= p
            v += 1
        factors[i] = a
        vals[i] = v
        u[i] = u[i-1]*a % mod
    inv = [1]*(limit+1)
    inv[-1] = pow(u[-1], -1, mod)
    for i in range(limit, 0, -1):
        inv[i-1] = inv[i]*factors[i] % mod
    assert inv[0] == 1
    pp = [p**i for i in range(depth)]

    def choose(n,k):
        v = vals[n]-vals[k]-vals[n-k]
        return 0 if v >= depth else u[n]*inv[k]*inv[n-k]*pp[v] % mod

    for i in range(64):
        for j in range(i+1):
            assert choose(i,j) == comb(i,j)%mod
    return choose


def value(D, B, c, mod, choose):
    """The j quadratic terms leave D-1-2j linear terms and y^(2h)."""
    if min(D,B) < 1 or (D+B)%2:
        return 0
    result = 0
    weight = pow(-c, (D-1)%2, mod)
    step = c*c % mod
    for j in range((D-1)//2, max(0,(D-B)//2)-1, -1):
        h = (B-D)//2+j
        result += weight*choose(D-1-j,j)*choose(2*D-2*j+h-1,h)
        weight = weight*step % mod
    return result % mod


def direct(p,c,mod,choose,size):
    """Multiply the unknown series by its denominator and solve by rows."""
    a = [[0]*(size+1) for _ in range(size+1)]
    for i in range(1,size+1):
        for j in range(1,size+1):
            v = int(i == j == 1) - c*a[i-1][j-1]
            if i >= 2:
                v += a[i-2][j]
            if j >= 2:
                v += 2*a[i][j-2]
            if j >= 4:
                v -= a[i][j-4]
            a[i][j] = v % mod
            assert value(i,j,c,mod,choose) == a[i][j], (p,i,j)
    return a


def test(p, high, size):
    eps = (-1)**((p-1)//2)
    # The last digit requires exactly 2*high powers of p.
    depth = 2*high
    c = lift(p,depth)
    mod = p**depth
    # Both upper binomial indices are at most 2*size*p**high.
    choose = binomial_table(p,depth,2*size*p**high)
    small = direct(p,c,mod,choose,50)
    if p == 7:
        # A direct check distinguishing period two from alternating sign.
        assert [small[n][n] % 7**4 for n in (1,7,49)] == [1,419,1296]
    period = 1 if eps == 1 else 2
    seeds = sharp = changed = 0
    for d in range(1,size+1):
        for b in range(1,size+1):
            if (d+b)%2:
                continue
            seeds += 1
            seq = [value(d*p**r,b*p**r,c,mod,choose) for r in range(high+1)]
            digits = []
            for r,(u,v) in enumerate(zip(seq,seq[1:])):
                t = v-eps*u
                q, rem = divmod(t,p**(2*r+1))
                assert rem == 0, (p,d,b,r,t)
                digits.append(q%p)
                sharp += (q%p != 0)
                if r >= period:
                    assert digits[r] == digits[r-period], (p,d,b,r,digits)
            if d == b == 1:
                example = digits
            changed += (digits[1] != digits[0])
    assert sharp and (changed > 0) == (period == 2)
    print(f"{p:2d} {eps:+2d} {size:4d} {high:4d} {seeds:5d} {sharp:5d} {changed:7d}   {example}")
    return seeds, seeds*high, seeds*(high-period), sharp


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required.")
    cases = [(5,5,10), (7,5,8), (11,4,8), (13,4,8), (17,3,10),
             (19,3,10), (23,3,6), (29,3,4), (31,3,4)]
    print("sharp counts nonzero digits. changed counts seeds with distinct first two digits.")
    print(" p  e size high seeds sharp changed   digits for d=b=1")
    rows = [test(*case) for case in cases]
    seeds, pairs, checks, sharp = map(sum, zip(*rows))
    print(f"{len(cases)*50**2} direct coefficients and {seeds} prime/seed combinations checked.")
    print(f"{pairs} divisibility tests ({sharp} exact valuations), {checks} digit comparisons passed.")
    print("Direct at p=7, d=b=1: V0,V1,V2 = 1,419,1296 mod 2401. Digits 4,5 are not opposite.")
