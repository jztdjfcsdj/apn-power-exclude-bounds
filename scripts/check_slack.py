"""Exact integer checks of the R03 slack decomposition, not a proof checker.
Uses only Python's standard library. Includes arbitrary Sidon sets and
synchronized images of cubic APN graphs. No import from the Astra code.
"""
from collections import Counter
from itertools import combinations
from random import Random


def pairs(S):
    return {a ^ b for a, b in combinations(S, 2)}


def cross(A, B):
    return Counter(a ^ b for a in A for b in B)


def check(S, N, sync=False):
    B = [pairs(s) for s in S]
    h = N * (N - 1) // 2
    assert all(len(s) == N for s in S)
    assert all(len(b) == h and 0 not in b for b in B)
    edges = [(0, 1), (0, 2), (1, 2)]
    R = [cross(S[i], S[j]) for i, j in edges]
    p, q, r = [sum(c[z] for z in B[i]) for c, (i, j) in zip(R, edges)]
    k, l, m = [len(B[i] & B[j]) for i, j in edges]
    nr = N * len(S[1] & S[2])
    E = I = J2 = 0
    for z in range(N*N):
        a, b, c = [int(z in bset) for bset in B]
        x, y, w = [count[z] for count in R]
        U, V = 4*a+x+y, -2*a+3*b+w
        e = (U-4)**2-a*(x+y)+(V-1)*(V-2)-2*b*(1-a)
        i = c*(1-a)*(1-b)+(1-c)*a*b
        j2 = a*x*(x-1)+(1-a)*(x-1)*(x-2)
        assert min(e,i,j2) >= 0
        E += e
        I += i
        J2 += j2
    assert E == 7*p+7*q+6*r+2*nr+4*l+4*m-6*k-2*h-N*N+3*N
    assert I == h+k-l-m
    J = 2*k-h+p
    assert J2 == 2*J
    assert E+4*I+J == 8*p+7*q+6*r+2*nr-N*(N-5)//2
    if sync:
        assert len(S[0]&S[1]) == len(S[0]&S[2]) == len(S[1]&S[2]) == 1
        assert p==q==r and k==l==m
        assert E>=4 and E==20*p-2*(h-k)-N*N+5*N
        assert (p//(N-1)-1)%3==0 and p%(N-1)==0
        mu=(p//(N-1)-1)//3
        assert 60*(N-1)*mu>=N*N-25*N+24+2*(h-k)
    return E, I, J


def greedy(N, rng):
    S, B = set(), set()
    pool=list(range(N*N)); rng.shuffle(pool)
    for x in pool:
        new={x^y for y in S}
        if not new&B:
            S.add(x); B.update(new)
            if len(S)==N: return S
    return None


def mul(x,y,N,poly):
    v=0
    while y:
        if y&1: v^=x
        y>>=1; x<<=1
        if x&N: x^=poly
    return v


def run():
    rng=Random(20261213)
    total=0
    for N in (2,4,8,16):
        pool=[]
        for _ in range(500):
            s=greedy(N,rng)
            if s is not None: pool.append(s)
            if len(pool)==24: break
        assert len(pool)>=3
        mins=[float('inf')]*3
        for trial in range(120):
            S=rng.sample(pool,3)
            if trial%5==0: S[1]=S[0]
            if trial%7==0: S[2]=S[1]
            out=check(S,N)
            mins=[min(a,b) for a,b in zip(mins,out)]
            total+=1
        print(f'N={N}: 120 triples; min E,I,J={mins}')
    synced=0
    for N,poly in [(8,11),(16,19),(32,37),(64,67)]:
        F=[mul(mul(x,x,N,poly),x,N,poly) for x in range(N)]
        for b in range(2,N):
            b2=mul(b,b,N,poly)
            S=[{x*N+mul(c,F[x],N,poly) for x in range(N)} for c in (1,b,b2)]
            check(S,N,sync=True); synced+=1
        print(f'N={N}: {N-2} synchronized cubic-graph triples')
    print(f'PASS: {total} arbitrary triples, {synced} synchronized triples')

if __name__=='__main__': run()
