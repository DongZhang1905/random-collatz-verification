"""Exact arithmetic checks for sections 4, 7, 10 and 11 of Note VII.
Use python althofer-VII-check.py without -O. Finite checks only.
"""
from fractions import Fraction
from itertools import product
from collections import defaultdict

def offset(word, signs):
    d = a = 0
    for k, e in zip(word, signs):
        a = (a << k) + e * 3 ** d
        d += 1
    return a, sum(word)

def odd(z):
    return z // (z & -z)

def step(n, signs):
    word = []
    for e in signs:
        z = 3*n + e
        k = (z & -z).bit_length()-1
        n = z >> k
        word.append(k)
    return n, tuple(reversed(word))

def inject():
    done = 0
    for n in range(1,6):
        for signs in product((-1,1),repeat=n):
            seen = {}
            for w in product(range(1,5),repeat=n):
                a,b = offset(w, signs)
                f = Fraction(a,2**b)
                assert f not in seen and a%2
                seen[f] = w
                assert f == sum(Fraction(e*3**i, 1<<sum(w[:i+1])) for i,e in enumerate(signs))
                done += 1
    return done

def endpoints():
    done = 0
    for l in range(3):
        for past in product((-1,1),repeat=l):
            for old in product(range(1,3),repeat=l):
                a0,b0 = offset(old,past)
                mod0 = 3**l
                low = a0*pow(2,-b0,mod0)%mod0
                for t,z in ((9,1),(11,17),(10,2**97+7)):
                    length = mod0 << (t-b0)
                    u,v = length*z,length*(z+1)
                    for m in (1,2,3):
                        for signs in product((-1,1),repeat=m):
                            groups = defaultdict(list)
                            for x in range(u|1,v,2):
                                if x%mod0 == low:
                                    y,w = step(x,signs)
                                    groups[w].append(y)
                            for word,ys in groups.items():
                                a,b = offset(word,signs[::-1])
                                mod = 3**(l+m)
                                g = (a+3**m * low)*pow(2,-b,mod)%mod
                                assert all(y%mod == g and y%2 == 1 for y in ys)
                                assert all(y-x==2*mod for x,y in zip(ys,ys[1:]))
                                assert 0 < abs(a) < 2**b * 2*mod
                                assert abs(len(ys)-Fraction(length,2*mod0*2**b)) <= 1
                                st = (3**m*u+a+2**b-1)//2**b
                                en = (3**m*v+a+2**b-1)//2**b
                                first = st+(g+(1-g%2)*mod-st)%(2*mod)
                                assert ys == list(range(first,en,2*mod))
                                done += 1
    return done
if __name__ == "__main__":
    if not __debug__: raise RuntimeError("Enable assertions.")
    print("Offset checks:",inject())
    print("Endpoint progression checks:",endpoints())
