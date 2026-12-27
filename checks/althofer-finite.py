"""Deterministic bounds on finite-time absorption probabilities.
Python >=3.9 and NumPy. No input data, network access, or simulation.
"""
import numpy as np
M=2**23
S=2**62
T=320
def branch(v):
    # Divide out the least nonzero binary place and index odd representatives.
    y=v//(v&-v)
    assert np.all(y%2==1)
    return np.minimum(y//2,M//2).astype(np.int32)
def compute():
    x=np.arange(1,M,2,dtype=np.int64)
    a=branch(3*x-1)
    b=branch(3*x+1)
    # Check both branch arrays with ordinary repeated division.
    for d,arr in ((-1,a),(1,b)):
        y=3*x+d
        while np.any(y%2==0):
            j=np.flatnonzero(y%2==0)
            y[j]//=2
        assert np.array_equal(np.minimum(y//2,M//2),arr)
    del y,x
    # Last entry is the cemetery state for the upper estimate.
    z=np.full(M//2+1,S,dtype=np.uint64)
    z[0]=0
    for step in range(T):
        # Ceiling rounding at every node. 2*S+1 < 2**64.
        z[:-1]=(z[a]+z[b]+1)>>1
    assert z[0]==0 and z[-1]==S and int(z.max())<=S
    for n in (5,99,999,9999,99999,999999):
        j=int(z[:(n+1)//2].argmax())
        v=int(z[j])
        print(n, 2*j+1, v, '/', S, 'ceiling in units of 1e-9:', (v*10**9+S-1)//S,flush=True)
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Do not disable assertions.')
    compute()
