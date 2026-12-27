"""Exact finite checks for proof note IX. Python 3.9+. Do not use -O."""
from itertools import product
from math import gcd
from fractions import Fraction as F

def v2(x):
    return (x&-x).bit_length()-1

def advance(x,b):
    # x is a positive odd integer or a signed rational with both parts odd.
    h=(x.numerator*x.denominator)%4
    s=1 if h==1 else -1
    eps=s if b==2 else -s
    z=3*x+eps
    if not z:
        assert b==2
        return z, None, eps
    k=v2(z.numerator)
    assert min(k,2)==b
    y=z/(1<<k) if isinstance(x,F) else z>>k
    return y,k,eps

def check(nmax=59,tmax=6):
    wcount=paircount=killcount=0
    for x in range(1,nmax+1,2):
        for t in range(1,tmax+1):
            for word in product((1,2),repeat=t):
                y=x
                d=0
                q=0
                for b in word:
                    y,k,eps=advance(y,b)
                    q=3*q+(eps<<d)
                    d+=k
                assert 3**t*x+q==y<<d
                if y==1: continue
                s=1 if y%4==1 else -1
                a=v2(y-s)
                u=(y-s)>>a
                h=0
                while u%3==0:
                    u//=3
                    h+=1
                j=t-h
                if j<=0: continue
                H=d+a
                w=F((s<<d)-q,3**t)
                assert w==x-F(u<<H,3**j)
                assert w.denominator==3**j and w.numerator%2
                assert gcd(u,6)==1
                wcount+=1
                for fresh in product((1,2),repeat=j):
                    X,W,D=x,w,0
                    for l,b in enumerate(fresh,1):
                        if D<H-1:
                            assert v2((X-W).numerator)==H-D
                        X,k,ep=advance(X,b)
                        W,m,ew=advance(W,b)
                        if D<H-1: assert ep==ew
                        D+=k
                        if D<H-1: assert k==m
                        assert W.denominator==3**(j-l)
                    paircount+=1
                    if not W:
                        assert D>=H-1
                        killcount+=1
    return wcount,paircount,killcount

def numbers():
    assert 2**15849<3**10000 and 3**200<2**317
    assert (F(71,100)/F(2,3))**72*(F(29,100)/F(1,3))**28<=2
    assert 2**6000*F(3,4)**19999<F(2,3)
    assert (F('1.705')-F('1.585'))*F('.779')>F('.093')
    assert F(1,4)-(F('1.72')-F(5,3)+F('.002'))-F(1,3*10**9)>F('.15')
    beta=1-F(1,10**14)
    assert F(19,20)*beta-F('.68')-F('.10')>F('.16')
    assert -F('.68')*(1-beta)+(beta-F('.02')/F('.15'))/10**13>F(5,10**14)
    assert F('.4')/10**10>F(8,10**13)
    # exp(-u) <= 2^(-u). Bound the series in section 12 in blocks.
    ratio=F(1,2**2)
    blocks=3*10**3
    assert 2*10**12*ratio**blocks*((blocks+1)/(1-ratio)+ratio/(1-ratio)**2)<F(1,10**6)
    return True
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    print('Numeric inequalities:',numbers())
    print('Reverse words, paired words, zero hits:',check())
