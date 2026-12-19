"""Independent exact tests of the spreading, filtering and count steps."""
from itertools import product,combinations
from math import comb,prod
from collections import Counter

def parity(x):return x.bit_count()&1
def dot(x,y):return parity(x&y)
def rank(v):
    S={0}
    for x in v:
        S|={x^y for y in S}
    return len(S).bit_length()-1
def mixed(n):
    # Weighted product law: independent bits with probabilities 1/4 or 3/4.
    w=[3**(n-(x^0x55%(1<<n)).bit_count()) for x in range(1<<n)]
    assert sum(w)==4**n
    return w
def test():
    n=7
    weights=mixed(n)
    totals=Counter()
    for u,v in combinations(range(1,1<<n),2):
        d=min(u.bit_count(),v.bit_count(),(u^v).bit_count())
        count=[0]*4
        for x,w in enumerate(weights):
            count[dot(u,x)+2*dot(v,x)]+=w
        # Full Fourier expansion gives a stronger form of (10).
        assert max(count)*4<=4**n+3*4**n//2**d
        for y in range(4):
            # The exponential moment used in spreading, h=2.
            assert sum(m*(4>>(a^y).bit_count()) for a,m in enumerate(count))*64<=4*4**n*49
        totals[d]+=1
    print('independent row pairs by minimum weight',sorted(totals.items()))
    # Do not replace the minimum over all combinations by the row minimum.
    u,v=127,126
    hist=Counter()
    for x,w in enumerate(weights):hist[dot(u,x),dot(v,x)]+=w
    assert max(hist.values())*4>4**n+3*4**n//2**6

def flags():
    for H in range(1,14):
        # Explicit dropped block tests agree with the pair count.
        for mask in range(1<<H):
            good=[i for i in range(H) if mask>>i&1]
            z=H-len(good)
            drop=sum((mask>>i&1)==0 or (mask>>k&1)==0 for i,k in combinations(range(H),2))
            assert drop==comb(H,2)-comb(len(good),2)<=z*H
    for n in range(1,12):
        # Count the options for a word with marked residual subset two ways.
        assert sum(comb(n,l)*comb(n-l,r)*2**(l+r) for l in range(n+1)
                  for r in range(n-l+1))==5**n
        assert sum(comb(n,r)*2**r*3**(n-r) for r in range(n+1))==5**n
    print('16382 block patterns and all marked counts through 11 sites')
test()
flags()
