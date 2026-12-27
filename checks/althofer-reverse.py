"""Exact reverse-transfer certificate for Althoefer's random 3n +/- 1 chain.
Requires Python 3.9+ and NumPy. No network, input data or random sampling.
Run: python althofer-reverse.py
The resulting inequality is a lower bound on a reverse sum, not absorption.
"""
import numpy as np

MOD = 3**12
DEPTH = 16
SCALE = 10**8
PATCH = {5:953508, 7:943506, 11:993794, 43:992911, 55:996579, 59:999964,
         77:999841, 167:999900, 181:999905, 205:999143, 223:999480,
         259:999396, 271:999919, 307:999110, 313:999755, 361:999973,
         403:999794, 421:999828, 457:999873}

def lower(p,q):
    """Return floor(10**8 times (p/q)**(47/50)) using integer arithmetic."""
    assert 0 < p <= 2*q
    a,b = 0,2*SCALE
    left,right = p**47 * SCALE**50, q**47
    while a+1 < b:
        v = (a+b)//2
        if v**50 * right <= left:
            a = v
        else:
            b = v
    assert a**50 * right <= left < (a+1)**50 * right
    return a

def generate():
    # The trial table is computed with integers. Repeatedly use the worst of
    # the three lifts of each input class and renormalize to avoid overflow.
    a = np.full(MOD,10**6,dtype=np.int64)
    a[::3] = 0
    y = np.arange(1,3*MOD,3,dtype=np.int64)
    parents = [(((y<<k) - (-1)**k)//3) % MOD for k in range(1,DEPTH+1)]
    factors = [lower(3,1<<k) for k in range(1,DEPTH+1)]
    for _ in range(40):
        v = np.zeros(MOD,dtype=np.int64)
        for g,i in zip(factors, parents):
            v += g*a[i]
        b = v.reshape(3,-1).min(axis=0)//(2*SCALE)
        assert 0 < b.min() and b.max() < 10**9
        a[1::3] = b*10**6//b.min()
        a[2::3] = a[1::3][::-1]
        assert a.max() < 2*10**7
    return a

def verify(a):
    assert a.dtype == np.int64 and len(a)==MOD
    assert (a[::3] == 0).all() and a[1::3].min() == 10**6
    assert (a[1::3] == a[2::3][::-1]).all() and a.max() <= 15*10**6
    assert all(5<=x<=457 and 940000<=v<=10**6 for x,v in PATCH.items())
    # Full lifts y mod 3**13. For 3|x the coefficient is zero.
    # Each term is < 2*10**8 * 15*10**6, hence all sums and the
    # 2*10019*10**4*a term are well within signed int64.
    worst = 2**62
    for s in (1,-1):
        for j in range(0,MOD,50000):
            yy = s+3*np.arange(j,min(MOD,j+50000),dtype=np.int64)
            numer = np.zeros_like(yy)
            for k in range(1,DEPTH+1):
                xx = ((2**k)*yy - s*((-1)**k))//3
                numer += lower(3,2**k)*a[xx%MOD]
            diff = numer - (2*10019*(SCALE//10000))*a[yy%MOD]
            assert int(diff.min()) >= 0
            worst = min(worst,int(diff.min()))
    # Finite range where changes in the coefficients and +/-1 matter.
    def c(z):
        return int(a[z%MOD])*PATCH.get(z,10**6)
    count = 0
    for y in range(5,1024,2):
        if y%3==0:
            continue
        tot = 0
        for k in range(1,DEPTH+1):
            x = (2**k*y+1)//3
            assert 3*x in (2**k*y-1,2**k*y+1) and x%2==1
            tot += lower(y,x)*c(x)
        assert 1000*tot >= 2*1001*SCALE*c(y), ('small case',y)
        count += 1
    assert 10019*2048*1000 >= 1001*10000*2049
    print('PASS. Large classes:',2*MOD,'minimum integer slack:',worst)
    print('Small inputs:',count,'; certified factor 1001/1000, exponent 47/50.')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions.')
    verify(generate())
