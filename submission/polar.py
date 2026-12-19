"""Compare direct stabilizer reduction with a pivot plus residual equations."""
from itertools import product, combinations
from collections import Counter
from random import Random

def dot(x,y):return (x&y).bit_count()&1
def apply(A,v):return sum(dot(x,v)<<i for i,x in enumerate(A))
def sub(A,I,J):return [sum((A[i]>>j&1)<<b for b,j in enumerate(J)) for i in I]
def inv(A):
    n=len(A)
    xs={apply(A,x):x for x in range(1<<n)}
    if len(xs)<1<<n:return None
    return [xs[1<<i] for i in range(n)]
def basis(xs):
    out=[]
    span={0}
    for x in sorted(set(xs)):
        if x not in span:
            out.append(x)
            span|={z^x for z in span}
    return out
def make_graph(n,mask):
    A=[0]*n
    for k,(i,j) in enumerate(combinations(range(n),2)):
        if (mask>>k)&1:
            A[i]|=1<<j; A[j]|=1<<i
    return A
def audit(A,t,word,tab):
    n=len(A)
    S=list(range(t))
    mask=(1<<t)-1
    # 2 denotes the Z axis, 0 the X axis, 1 the Y axis.
    full=set()
    for x in range(1<<n):
        z=apply(A,x)
        if all(((x if c==2 else z^(x*c))>>(i+t))&1==0 for i,c in enumerate(word)):
            full.add((x&mask,z&mask))
    assert len(full)==1<<t
    M=A[:]
    active=[]
    for i,c in enumerate(word,t):
        if c!=2:
            M[i]^=c<<i
            active.append(i)
    for l in range(len(active),-1,-1):
        for J in combinations(active,l):
            P=inv(sub(M,J,J))
            if P is not None:break
        if P is not None:break
    R=[i for i in active if i not in J]; r=len(R)
    Z=S+R
    L=sub(M,Z,J)
    def upd(i):
        return apply(L,apply(P,L[i]))
    H=[x^upd(i) for i,x in enumerate(sub(M,Z,Z))]
    assert all(x>>t==0 for x in H[t:])
    staged={(x,apply(H[:t],x^y<<t)) for x in range(1<<t)
            if apply(H[t:],x)==0 for y in range(1<<r)}
    assert staged==full
    U=basis(x for x,z in full);s=len(U)
    assert t-s<=r and all(apply(H[t:],x)==0 for x in U)
    W=U+[1<<(t+i) for i in range(t-s)]
    # Each forced off-diagonal entry is determined from the output alone.
    lifts=dict(full)
    for i,j in combinations(range(t),2):
        expected=dot(W[i],lifts[W[j]]) if j<s else 0
        assert dot(W[i],apply(H,W[j]))==expected
    tab[r,t-s]+=1

for t,m in [(2,3),(4,3)]:
    n=t+m;tab=Counter()
    rng=Random(3282)
    gs=range(1<<10) if t==2 else [0,(1<<21)-1]+[rng.randrange(1<<21) for _ in range(254)]
    for q in gs:
        A=make_graph(n,q)
        for word in product(range(3),repeat=m):
            audit(A,t,word,tab)
    print(t,sum(tab.values()),sorted(tab.items()))
    assert tab[2,1] and tab[2,2] and tab[1,0]
