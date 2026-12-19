"""Binary rank and conditional-bias audits for the two-character estimate."""
from itertools import product, combinations
from collections import Counter
from math import prod

def rank(rows):
    piv={}
    for v in rows:
        while v:
            i=v.bit_length()
            if i not in piv:
                piv[i]=v
                break
            v^=piv[i]
    return len(piv)

def matrices(n,alt):
    indices=[(i,j) for i in range(n) for j in range(i+alt,n)]
    for v in range(1<<len(indices)):
        A=[0]*n
        for k,(i,j) in enumerate(indices):
            if (v>>k)&1:
                A[i]|=1<<j
                A[j]|=1<<i
        yield tuple(A)

def plus(A,B):
    return tuple(x^y for x,y in zip(A,B))

def pair_rank(A,B):
    return min(rank(A),rank(B),rank(plus(A,B)))

def tensor(K,A):
    d=len(A)
    return tuple(sum(v<<(d*j) for j in range(len(K)) if (k>>j)&1)
                 for k in K for v in A)

def sub(A,J):
    return tuple(sum(((A[i]>>j)&1)<<z for z,j in enumerate(J)) for i in J)

def pencil(n,d):
    S=list(matrices(d,False))
    pairs=[(A,B,pair_rank(A,B)) for A in S for B in S if pair_rank(A,B)]
    tab=Counter()
    for K,L in product(matrices(n,True),repeat=2):
        r=rank(K+L)
        if not r:continue
        J=next(j for j in combinations(range(n),r)
               if rank(sub(K,j)+sub(L,j))==r)
        K1,L1=sub(K,J),sub(L,J)
        M={A:tensor(K1,A) for A in S}
        N={A:tensor(L1,A) for A in S}
        for A,B,h in pairs:
            got=rank(x^y for x,y in zip(M[A],N[B]))
            assert got>=((r+1)//2)*h
            tab[got<r*h]+=1
    assert tab[True]>0
    print("order, block size, tests, full-product rank failures",n,d,sum(tab.values()),tab[True])

def dot(x,y):return (x&y).bit_count()&1
def mv(A,x):return sum(dot(z,x)<<i for i,z in enumerate(A))

def conditioning():
    # One character uses only the first two columns. The third is a translate.
    A=(1,2,4,8)
    B=(3,1,12,4)
    assert pair_rank(A,B)==4
    observed=Counter()
    total=Counter()
    def weight(i,x):
        return prod(3 if ((x>>j)&1)==((i+j)%2) else 1 for j in range(4))
    def label(x):return dot(7,x)+2*dot(13,x)
    # K has edges 01 and 12, L has both edges too; rank two with radical <101>.
    T=plus(A,B)
    for x,y,z in product(range(16),repeat=3):
        c=(label(x),label(y),label(z))
        v=weight(0,x)*weight(1,y)*weight(2,z)
        total[c]+=v
        observed[c]+=v*(-1)**dot(mv(T,x^z),y)
    assert sum(total.values())==4**12
    avg=sum(map(abs,observed.values()))
    # For fixed last column, invert the four-bit Fourier series exactly.
    masses=Counter()
    for z in range(16):
        num=[]
        for f in range(16):
            num.append(sum(weight(0,x)*weight(1,y)*(-1)**(dot(mv(T,x^z),y)^
                        dot(f,label(x)+4*label(y))) for x,y in product(range(16),repeat=2)))
        for e in range(16):
            s=sum((-1)**dot(e,f)*num[f] for f in range(16))
            assert s%16==0 and abs(s//16)<=max(map(abs,num))
            masses[e%4,e//4,label(z)]+=weight(2,z)*(s//16)
    assert dict(masses)==dict(observed)
    assert avg>abs(sum(observed.values()))
    print("joint numerators, l1 vs unsigned conditioning",len(total),avg,abs(sum(observed.values())))

if __name__=="__main__":
    pencil(3,3)
    pencil(4,2)
    conditioning()
