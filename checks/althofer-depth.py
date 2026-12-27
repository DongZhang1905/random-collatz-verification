"""Exact truncated drift certificates for Althoefer Prize 0.
Run python althofer-depth.py with NumPy and checks enabled. No inputs needed.
This checks fixed congruence thresholds. It does not prove absorption.
"""
import numpy as np

K = 23
M = 1 << K
N = M // 4                    # signed odd classes, represented by 1+4*j
UNIT = 20000
COST = 1800                   # 0.09 * UNIT
CAP = K - 3                   # cap b-2 at 20


def generate():
    """Search for a potential by taking minima over lifts of x mod 2**K."""
    def index(a):
        return (np.where(a % 4 == 1, a, -a) // 4) % N

    # Both lifts modulo 2**(K+1). The two possibilities for the low
    # successor are fixed. The high successor is known modulo 2**(K+1-b).
    j = np.arange(2*N, dtype=np.int64)
    low = index(1 + 6*j).reshape(2, N)
    num = 4 + 12*j
    b = np.full_like(j, K-1)
    for e in range(2, K-1):
        b[(num & -num) == (1 << e)] = e
    # For b>=K-1 the high successor's signed class is unrestricted.
    width = 1 << (K-1-b)
    high = (width + index(num >> b) % width).reshape(2, N)
    cost = (b[:N]-2) * (UNIT//2) - COST
    cost[0] += COST
    del j, num, b, width

    h = np.zeros(N, dtype=np.int64)
    tree = np.empty(N, dtype=np.int64)
    for step in range(1, 161):
        # tree[2**s + t] = minimum of h[j] over j == t mod 2**s.
        layer = h
        m = N // 2
        while m:
            layer = np.minimum(layer[:m], layer[m:])
            tree[m:2*m] = layer
            m //= 2
        new = cost + np.minimum(h[low[0]] + tree[high[0]],
                                h[low[1]] + tree[high[1]]) // 2
        new[0] = 0
        h = np.maximum(h,new)
        assert 0 <= h.min() and h.max() < 10**7
    return h


def verify(h):
    """Independent of the search: enumerate (b, high successor y) directly."""
    if not (h.dtype == np.int64 and h.shape == (N,) and h[0] == 0
            and h.min() == 0 and h.max() < 10**7):
        raise ValueError('Bad certificate shape, normalization or range.')
    # 2**317 > 3**200 proves log_2(3) < 317/200 using integers.
    if not (3**200 < 2**317 and UNIT == 20000 and COST == 1800
            and K == 23 and CAP == 20):
        raise ValueError('Unexpected constants.')

    def H(z):
        # z is odd, reduced to [0,M). Reflect 3 (mod 4) to 1 (mod 4).
        rep = np.where((z & 3) == 3, M - z, z)
        return h[(rep - 1) // 4]

    inv3 = pow(3, -1, M)
    checked, tight = 0, 0
    smallest = 10**9
    for b in range(2, K+2):   # b=K+1 also covers every b>K+1
        for offset in range(0, M, 1 << 18):
            y = np.arange(offset+1, offset+(1 << 18), 2, dtype=np.int64)
            # 3*x+1 = 2**b * y and low = (3*x-1)/2.
            x = (((y << b) - 1) % M * inv3) % M
            low = ((y << (b-1)) - 1) % M
            outside = (x != 1) & (x != M-1)
            slack = (20000 * min(b-2, 20) + H(low) + H(y)
                     - 3600 * outside - 2 * H(x))
            if np.any(slack < 0):
                pos = int(np.argmin(slack))
                raise ValueError(('Failed', b, int(y[pos]), int(slack[pos])))
            checked += y.size
            tight += int(np.count_nonzero(slack == 0))
            smallest = min(smallest, int(slack.min()))
    if checked != 96468992:
        raise ValueError('Incomplete check.')
    print('PASS. Classes:', h.size, 'H range:', (int(h.min()), int(h.max())))
    print('Inequalities:', checked, 'tight:', tight, 'minimum slack:', smallest)


def exits(h):
    # Normalize by the sign of the anchor. u is an odd residue mod M.
    u = np.arange(1,M,2,dtype=np.int64)
    def residue(x):
        return np.where(x % 4 == 1,x,-x)//4
    f1 = h[residue(1+2*u) % N]
    # F0: unknown lifts of 1+u beyond K bits, minimized conservatively.
    y = 1+u
    f0 = np.full_like(u, CAP*UNIT)
    low = h
    for d in range(1,CAP):
        low = np.minimum(low[:len(low)//2],low[len(low)//2:])
        mask = ((y & -y) == 1<<d)
        odd = y[mask] >> d
        f0[mask] = d*UNIT + low[residue(odd) % len(low)]
    # Check every minimum by evaluating all H-entries mapped onto each
    # restriction; the positive representatives 1 mod 4 cover both signs.
    r = 1+4*np.arange(N, dtype=np.int64)
    for d in range(1,CAP):
        t = y[(y & -y)==1<<d] >> d
        target = f0[(y & -y)==1<<d] - d*UNIT
        ref = np.full(len(t),10**8,dtype=np.int64)
        idx = (r % (M>>d))//2
        np.minimum.at(ref, idx, h)
        np.minimum.at(ref, len(t)-1-idx, h)
        assert np.array_equal(target,ref)
    assert np.all(f0[(y & -y)>=1<<CAP]==CAP*UNIT)
    assert np.all(f1 == h[np.where((1+2*u)%4==1,1+2*u,-1-2*u) % M//4])
    return f0, f1

def lift(base,threshold,price):
    assert 0 < price <= COST
    prev,cur=base
    idx = (3*np.arange(M//2,dtype=np.int64)+1) % (M//2)
    # For u=2j+1, 3u=2(3j+1)+1. Divide first, then permute.
    critical=[]
    for depth in range(2,threshold):
        prev,cur = cur, ((prev+cur)//2)[idx]-price
        assert -10**7 < cur.min() and cur.max() < 10**7
        if depth >= K:
            critical.append((int(cur.min()),depth))
    print("Threshold",threshold,"cost",price,"minima",sorted(critical)[:3])
    assert min(critical)[0]>=0

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Checks must be enabled.")
    h=generate()
    verify(h)
    table=exits(h)
    lift(table,76,1800)
    lift(table,82,1700)
    print("PASS. Both depths checked.")
