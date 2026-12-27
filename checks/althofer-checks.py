"""Exact consistency checks for the analytic note; standard-library Python 3.9+.
This is a finite test, not a proof of absorption. No files or network used.
"""
from fractions import Fraction as F
from math import factorial, comb

def odd(x):
    return x // (x & -x)

def children(x):
    low, high = 3*x-1, 3*x+1
    if low % 4 == 0:
        low, high = high, low
    return low // 2, odd(high), (high & -high).bit_length()-1

def index(x):
    s = 1 if x % 4 == 1 else -1
    a = ((x-s) & (s-x)).bit_length()-1
    return s, a, (x-s) >> a

def check_constants():
    assert 2**15849 < 3**10000 and 3**200 < 2**317 and 10**3 < 2**10
    assert sum(F(27,4)**i/factorial(i) for i in range(18)) > 800
    assert F(849,10000)*F(2,3)*1022 > F(10,3)+F(317,200)*(32+F(2,3))+F(21,10)*F(1024,800)
    assert F(19,32)*F(1584,1000) > F(15,16)
    assert 4**12*15**50 > 3**12*16**50
    # A negative exponent of 3 is interpreted as an inverse modulo 2^k.
    for K in [23,128,512,1024,2048,4096]:
        from math import isqrt
        m0 = ((2*(K-2) - isqrt(9*K)) + 2)//3
        mod = 1 << (K+2)
        for sign,base in [(1,1),(-1,5)]:
            u = base*pow(3, -m0, mod) % mod
            for j in range((K-1)//2, K):
                z = pow(3, j, mod)*u % mod
                assert (sign+z) % 8 in (2,4,6)
                if j >= m0:
                    assert z == base*pow(3,j-m0,mod) % mod
                    for r in (0,1):
                        assert odd(sign+(z<<r)) % (1<<K) == odd(sign+(base*3**(j-m0)<<r)) % (1<<K)
    print('Exact constants and sample obstructing residues: OK')

def check_boundary():
    # Check the lifting used to reset the two boundary values, for small K.
    count = 0
    for K in range(3,12):
        M = 1 << K
        C = {1,M-1}
        adjacent = {1 + M//2, M//2 - 1}
        for n in range(3,8*M,2):
            if n % M in C:
                continue
            lo, hi, b = children(n)
            if lo % M in C:
                assert b >= K+1
                target = M//2+1 if hi % M in C else hi % M
                u = (target-(hi << (b-K)))*pow(3,-1,M) % M
                nn = n + M*u
            elif hi % M in C:
                nn = n + (1 << (K+b-1))
            else:
                continue
            x,y,newb = children(nn)
            assert newb <= b
            for old, new in [(lo,x),(hi,y)]:
                assert (new % M in adjacent) if old % M in C else (new % M == old % M)
            count += 1
    print('Boundary lifts checked:', count)

def check_exits():
    # All first exit words for moderate exponents, with the actual signed map.
    def visit(n, x, j, S, s, a, u, wt):
        if S >= a-1:
            r = a-S
            Y = s + (3**j*u << r)
            assert x == odd(Y)
            assert wt == F(3**j, 2**S)
            return 1
        lo, hi, b = children(x)
        return (visit(n, lo, j+1, S+1, s,a,u, wt*F(3,2))
                + visit(n, hi, j+1, S+2, s,a,u, wt*F(3,4)))
    count = 0
    for s in (-1,1):
        for a in range(2,17):
            for u in (1,3,5,7,13):
                n = s + (u << a)
                assert index(n) == (s,a,u)
                count += visit(n,n,0,0,s,a,u,F(1))
    print('Exit formula and likelihood ratio, paths checked:', count)

def check_post():
    # Directly count each possible exponent word under the 2/3 auxiliary law.
    # Multiplying its mass by 2^D gives the same value for all words of a
    # fixed length. This independently checks the composition calculation.
    for h in range(1,13):
        paid = {}
        def branch(x, remaining, word, mass):
            if remaining == 0:
                paid[word] = paid.get(word, F(0)) + mass
                return
            lo,hi,b = children(x)
            branch(lo,remaining-1,word+(1,),mass/3)
            if b <= remaining:
                branch(hi,remaining-b,word+(b,),mass*F(2,3)*(1 << (b-2)))
        for x in range(1,1<<(h+1),2):
            branch(x,h,(),F(1,1<<h))
        assert len(paid) == (1 << (h-1))
        assert all(p == F(1,3**len(word)) for word,p in paid.items())
        assert sum(paid.values()) == F(1,3)*F(4,3)**(h-1)
        for start in range(1,16,2):
            images=set()
            for z in range(start,1<<(h+4),16):
                for i in range(3):
                    z=children(z)[0]
                images.add(z % (1 << (h+1)))
            assert images == set(range(1,1<<(h+1),2))
    print('Binary residue bijections and all exponent words of sums 1..12: OK')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    check_constants()
    check_boundary()
    check_exits()
    check_post()
