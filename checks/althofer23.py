"""Althoefer Prize 0: an exact finite certificate for modulus 2**23.

Run: python althofer23.py   (Python >=3.9, NumPy).
No input, network, random sampling or floating point arithmetic is used in
the proof checks. Generation and verification enumerate different objects.
The bounds proved are occupation and hitting estimates, not absorption at 1.
"""
import numpy as np

K = 23
M = 1 << K
N = M // 4                    # signed odd classes, represented by 1+4*j
UNIT = 20000
COST = 3420                   # 0.171 * UNIT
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
    for step in range(1, 201):
        # tree[2**s + t] = minimum of h[j] over j == t mod 2**s.
        layer = h
        m = N // 2
        while m:
            layer = np.minimum(layer[:m], layer[m:])
            tree[m:2*m] = layer
            m //= 2
        new = cost + np.minimum(h[low[0]] + tree[high[0]],
                                h[low[1]] + tree[high[1]]) // 2
        if np.all(new >= h):
            print('Generator passes:', step)
            return h - h[0]
        h = new
    raise RuntimeError('No certificate found by the generator.')


def verify(h):
    """Independent of the search: enumerate (b, high successor y) directly."""
    if not (h.dtype == np.int64 and h.shape == (N,) and h[0] == 0
            and h.min() == 0 and h.max() <= 210555):
        raise ValueError('Bad certificate shape, normalization or range.')
    # 2**317 > 3**200 proves log_2(3) < 317/200 using integers.
    if not (3**200 < 2**317 and UNIT == 20000 and COST == 3420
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
                     - 6840 * outside - 2 * H(x))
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
    print('Certified lower density >= 86/171 for X_t = +/-1 (mod 2**23).')


if __name__ == '__main__':
    verify(generate())
