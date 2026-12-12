"""Independent audit, no import from Astra. Direct triple enumeration on normalized rows.
All exponents n=3..8; full differential scan for n<=5. Random general Sidon triples.
"""
from collections import Counter
from itertools import combinations
from math import gcd
from random import Random
import numpy as np

def mul(x,y,N,p):
    z=0
    while y:
        if y&1:z^=x
        y>>=1;x<<=1
        if x&N:x^=p
    return z

def ceildiv(a,b): return -(-a//b)

def scan(n,p):
    N=1<<n
    assert p.bit_length()==n+1
    # Verify x has full multiplicative order: field model certified by full cycle.
    cycle=[1]
    for _ in range(N-2):cycle.append(mul(cycle[-1],2,N,p))
    assert len(set(cycle))==N-1 and mul(cycle[-1],2,N,p)==1
    F=np.ones(N,dtype=np.int64); x=np.arange(N,dtype=np.int64)
    table=np.array([[mul(i,j,N,p) for j in range(N)] for i in range(N)])
    minima=[N]*3; hits=Counter(); exponents=[]
    for d in range(1,N):
        F=table[x,F]
        if len(set(F[::2]^F[1::2]))!=N//2:continue
        if n<=5:
            for a in range(1,N):
                assert len(set(F^F[x^a]))==N//2
        g=gcd(d,N-1);assert g in (1,3); hits[g]+=1;exponents.append(d)
        q=1<<(n//2); L=max(1,ceildiv(N-24,60))
        bound=L if n%2 else min(L,q-1 if n%4==2 else ceildiv(q-1,3))
        H=set(F)-{0}
        for a in (0,1):
            C=np.bincount((F[:,None]^F[None,:]^F[a^x[:,None]^x[None,:]]).ravel(),minlength=N)
            assert C[F[a]]==3*N-2
            for b,c in enumerate(C):
                if b==F[a]:continue
                assert c%6==0 and c//6>=bound
                m=int(c//6);j=0 if a*b else (1 if a==0 else 2)
                minima[j]=min(minima[j],m)
                if j==0:assert m>=L
                elif g==1:assert c==N-2
                elif j==2:assert c==N-2+(2*q if q%3==2 else -2*q)
                elif b in H:assert m>= (q-1 if q%3==2 else ceildiv(q-1,3))
                else:assert 2*c>=N-4
    print(f'n={n}: exponents={sum(hits.values())}, gcd={dict(hits)}, min(off-axis,vertical,horizontal)={minima}',flush=True)
    if n<=4:print('  exponents:',exponents)

def pairs(s):return {x^y for x,y in combinations(s,2)}
def greedy(N,r):
    s=set(); B=set(); pool=list(range(N*N));r.shuffle(pool)
    for x in pool:
        new={x^y for y in s}
        if not (new&B):s.add(x);B.update(new)
        if len(s)==N:return s
    return None

def check_sets(S,N):
    B=list(map(pairs,S));h=N*(N-1)//2;M=N*N
    assert all(len(b)==h for b in B)
    R=[];P=[];K=[];r=[];A=[]
    for i,j in [(0,1),(0,2),(1,2)]:
        R.append(Counter(x^y for x in S[i] for y in S[j]));P.append(sum(R[-1][z] for z in B[i]));K.append(len(B[i]&B[j]));r.append(len(S[i]&S[j]))
        direct=Counter(x^y^z for x in S[i] for y in S[i] for z in S[i])
        A.append(sum(direct[z] for z in S[j]));assert A[-1]==N*r[-1]+2*P[-1]
        assert sum(v*v for v in R[-1].values())==N*N+4*K[-1]
    assert sum(R[0][z]*R[1][z] for z in range(M))==N*r[2]+2*sum(R[2][z] for z in B[0])
    U=[4*(z in B[0])+R[0][z]+R[1][z] for z in range(M)]
    V=[-2*(z in B[0])+3*(z in B[1])+R[2][z] for z in range(M)]
    assert sum(u*u+v*v for u,v in zip(U,V))==29*h+3*N*N+2*N*r[2]+4*(K[1]+K[2]-2*K[0])+8*P[0]+8*P[1]+6*P[2]
    assert 8*P[0]+7*P[1]+6*P[2]+2*N*r[2]>=N*(N-5)//2
    assert 8*A[0]+7*A[1]+6*A[2]>=N*(N-5)+8*N*r[0]+7*N*r[1]+2*N*r[2]

def sets():
    r=Random(127031); count=0
    # Greedy arbitrary sets, not just affine images of APN graphs.
    for N in (8,16):
        pool=[]
        for _ in range(300):
            s=greedy(N,r)
            if s is not None:pool.append(s)
            if len(pool)==24:break
        assert len(pool)>=3
        for k in range(60):
            S=r.sample(pool,3)
            if k%5==0:S[2]=S[1]
            if k%7==0:S[0]=S[1]
            if k%11==0:S[1]=S[2]=S[0]
            check_sets(S,N);count+=1
        print(f'N={N}: {len(pool)} greedily generated sets, 60 triples passed')
    print(f'Total general triples: {count}')

if __name__=='__main__':
    for n,p in [(3,11),(4,19),(5,37),(6,67),(7,131),(8,285)]:scan(n,p)
    sets()
    print('PASS')
