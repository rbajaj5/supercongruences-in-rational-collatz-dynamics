"""Unrestricted counts. Direct primitive necklaces, half-word sums, digit tests."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd
from collections import Counter
from check_counts import distributions, digit


def mu(k):
    m = 1
    for j in range(2,k+1):
        if k%j==0:
            k //= j
            m *= -1
            if k%j == 0:
                return 0
    return m


def aa(a,b):
    return range(1,gcd(a,b)+1)


def count_small(a,b):
    D = 2**(a+b)-3**b
    assert D%5 == 0
    Q = abs(D)
    while Q%5==0:
        Q//=5
    full = abs(D)//Q
    s = 0
    for bits in combinations(range(a+b),b):
        word = ['0']*(a+b)
        num = 0
        for j in bits:
            word[j] = '1'
            num = 3*num+(1<<j)
        w = ''.join(word)
        if (w+w).find(w,1)!=len(w):
            continue
        if (abs(D)//gcd(D,num))%full==0:
            s += 1
    assert s%(a+b)==0
    return s//(a+b)


def half(length):
    out = Counter()
    for u in range(1<<length):
        k = N = 0
        for i in range(length):
            if (u>>i)&1:
                k += 1
                N = 3*N + 2**i
        out[k,N%5]+=1
    return out


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    seeds=[(a,b) for a in range(2,17,2) for b in range(1,19)
           if not (a+2*b)%4 and a+b<=18]
    pts={(a*5**r,b*5**r) for a,b in seeds for r in range(4)}
    table=distributions(pts)
    def W(a,b):
        v=table[a,b]
        return Fraction(sum(v[1:]),a+b)
    def full(a,b,r):
        return sum(Fraction(mu(k),k)*W(a//k*5**r,b//k*5**r)
                   for k in aa(a,b)
                   if a%k==b%k==0 and k%5 and ((a+2*b)//k)%4==0)
    def delta(a,b):
        v,w=table[a,b],table[5*a,5*b]
        return digit(w[2]-w[1]-v[2]+v[1],1)
    digits = Counter()
    for a,b in seeds:
        assert full(a,b,0) == count_small(a,b)
        z = [W(a*5**r,b*5**r) for r in range(4)]
        f = [full(a,b,r) for r in range(4)]
        assert all(v.denominator==1 for v in f)
        if gcd(a,b)==1:
            assert f==z
        t=delta(a,b)
        actual=sum(Fraction(mu(k),k)*delta(a//k,b//k) for k in aa(a,b)
                   if a%k==b%k==0 and k%5 and ((a+2*b)//k)%4==0)
        for r in range(2):
            assert digit(z[r+2]-6*z[r+1]+5*z[r],2*r+2)==(-3*t)%5
            u=digit(f[r+2]-6*f[r+1]+5*f[r],2*r+2)
            assert u==digit(-actual/2,0)
            digits[u]+=1
        if (a,b)==(2,3):
            assert z[0]==2 and z[1]==105182 and z[2]%3125==232
            print("W0, W1, W2 modulo 3125:", int(z[0]),int(z[1])%3125,int(z[2])%3125)
    print(len(seeds),"small primitive counts verified using unreduced numerators and gcd.")
    print(sum(digits.values()),"primitive digit checks including noncoprime seeds:", sorted(digits.items()))
    # Split 25 letters into halves. This counts all 3,268,760 words in aggregate.
    right=half(13)
    N=T=0
    for (k,x),c in half(12).items():
        for y in range(5):
            n=c*right[15-k,y]
            T+=n
            if (3**(15-k)*x+2**12*y)%5:
                N+=n
    assert T==comb(25,15) and N==25*105182
    print("25-bit words:",T,"nonzero numerator mod 5:",N,"classes:",N//25)


if __name__=="__main__":
    check()
