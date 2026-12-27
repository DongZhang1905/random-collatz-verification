"""Supplementary finite consistency tests for the consolidated manuscript.
Rational/integer tests only. None proves a limiting claim. Do not use -O.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb

def arithmetic():
    # c = log_2(3) lies between these fractions (strictly).
    lo, hi = Q(1054,665), Q(24727,15601)
    assert 2**lo.numerator < 3**lo.denominator
    assert 2**hi.numerator > 3**hi.denominator
    delta = hi-Q(3,2)
    assert delta/hi < Q('0.05361')
    assert 1-delta/Q('.171')-delta/hi > Q('.449')
    assert 1-delta/Q('.09')-delta/hi > Q('.00236')
    assert 1-delta/Q('.085') > Q('.00044')
    # Barrier for periodic potential, root K=32^2.
    assert Q('.0849')*Q(2,3)*(1024-2) > Q(10,3)+Q('1.585')*(32+Q(2,3))+Q('2.1')*1024/800
    assert Q('.0849')*Q(2,3)>Q('1.585')/64+Q('2.1')/800
    assert Q(2)*Q(3,4)**7 < Q(2,3)**3
    # rho^2 = (2+sqrt(3))/4 < (2+1.733)/4.
    assert Q(1733,1000)**2 > 3
    assert Q(258,256)**3*Q(3733,4000)<1
    assert 2*Q(258,256)**3/32<Q(1,4)
    assert Q(94,100)*1200>16*15*4

def induced_chain():
    count=0
    for a in range(4,16):
        for s in (-1,1):
            for u in range(1,50,2):
                if (s+(u<<a))%5: continue
                x=(s+(u<<a))//5
                for sign,k,t in [(-s,1,-s),(s,3,s)]:
                    v=3*x+sign
                    assert v&-v == 1<<k
                    assert 5*(v>>k) == t + (3*u<<(a-k))
                    count+=1
    for d in range(2,120):
        for gap in (1,2):
            masses=[]
            for j in range(1,d+1):
                if (d-j)%gap==0 and (d-j)//gap<=j:
                    masses.append(Q(comb(j,(d-j)//gap),1<<j))
            assert sum(masses)<=1
            assert all(y*y>=x*z for x,y,z in zip(masses,masses[1:],masses[2:]))
    print("Exceptional neighborhoods and unimodality:", count, "transitions, 236 sequences.")

def affine():
    count=0
    for t in range(1,8):
        for u in range(1<<t):
            for signs in product((-1,1),repeat=t):
                x=u-(3<<t)
                y,z=x,u
                a=n=0
                for i,e in enumerate(signs):
                    b=y%2
                    assert z%2==b
                    a=a*(1+2*b)+(b*e<<i)
                    n+=b
                    y=((1+2*b)*y+b*e)//2
                    z=((1+2*b)*z+b*e)//2
                assert (y<<t)==3**n*x+a
                assert (z<<t)==3**n*u+a
                assert y==z-3**(n+1)
                count+=1
    print('Affine recurrences and changes of the input high digits:',count)

def exponent():
    # ln(r) = 2 atanh(t), t=(r-1)/(r+1). Bound the positive tail geometrically.
    def bounds(r, m=20):
        t = (r-1)/(r+1)
        assert 0 < t < 1
        s = 2*sum(t**(2*j+1)/(2*j+1) for j in range(m))
        return s, s + 2*t**(2*m+1)/((2*m+1)*(1-t*t))
    a, b = bounds(Q(1001,1000))
    c, d = bounds(Q(2))
    sigma = Q(47,50)
    assert Q("0.9400961316") < sigma+a/(15*d) < sigma+b/(15*c) < Q("0.9400961317")
    # (2^16 y + 1)/3 < 2^15 y holds already at y = 1, with increasing slack.
    assert 3*(1<<15) - (1<<16) > 1
    print("B.3: 0.9400961316 < theta < 0.9400961317 (rational bounds).")

if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions required")
    arithmetic()
    induced_chain()
    affine()
    exponent()
    print('Supplementary checks passed.')
