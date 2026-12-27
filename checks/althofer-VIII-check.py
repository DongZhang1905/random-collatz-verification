"""Finite exact checks of Note VIII. Run in Python 3.10+ without -O."""
from itertools import product
from math import comb
from collections import defaultdict

def test_words(limit=10):
    count=hist=0
    for m in range(1,limit+1):
        size=2**m
        rows=defaultdict(list)
        for b in product((0,1),repeat=m):
            n=sum(b)
            H=sum(x*(2*y-1) for x,y in zip(b,b[1:]))
            D=[i+1 for i,v in enumerate(b[::-1]) if v]
            a=[d-t for d,t in zip(D,[0]+D)]
            assert H==2*a.count(1)-n-b[-1]
            rows[n].append(H)
            if n:
                assert (1<<D[-1])*(1<<(m-D[-1]))==size
            for signs in product((-1,1),repeat=n):
                it=iter(signs)
                sig=[next(it) if v else 0 for v in b]
                mul=3**n
                h=sum(e*3**i*(size>>d) for i,(e,d) in enumerate(zip(signs[::-1],D)))
                assert abs(h)*2**n < size*mul
                x=(-h*pow(mul,-1,size))%size+size
                y,z=x,x+size
                for bi,e in zip(b,sig):
                    assert y%2==z%2==bi
                    y=(3**bi*y+e)//2
                    z=(3**bi*z+e)//2
                assert z-y==mul and size*y==mul*x+h and (y*size-h)%mul==0
                count+=1
        for n,row in rows.items():
            assert len(row)==comb(m,n)
            assert m*sum(row)==n*(2*n-m-1)*comb(m,n)
            hist+=1
        assert sum(sum(h*h for h in row) for row in rows.values())*2==(m-1)*size
    return count,hist

def test_signs():
    tests=0
    for m in range(1,10):
        for x in range(1,100):
            a={x:(1,0,0)}
            for i in range(1,m):
                c={}
                for y,(n,h,h2) in a.items():
                    for e in (-1,1):
                        z=(3*y+e)//2 if y%2 else y//2
                        term=(y%2)*(2*(z%2)-1)
                        N,H,H2=c.get(z,(0,0,0))
                        c[z]=N+n,H+h+n*term,H2+h2+2*term*h+n*term*term
                a=c
            assert sum(h for n,h,h2 in a.values())==0
            assert sum(h2 for n,h,h2 in a.values())<=(m-1)*2**(m-1)
            tests+=1
    return tests

def test_binom():
    for m in range(1,513):
        v=[comb(m,j) for j in range(m+1)]
        assert sum(abs(m*(a-b)-2*(2*j-m)*b) for j,(a,b) in enumerate(zip([0]+v,v+[0])))<=12*2**m
    return 512

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Assertions required')
    print("Words with signs and histogram entries:",test_words())
    print("Conditional moment checks:",test_signs())
    print("Binomial differences (finite range):",test_binom())
