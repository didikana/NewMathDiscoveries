"""Finite checks for array complexes and matrix pencils.

Run without -O. These regression checks do not certify any asymptotic bound.
"""
from itertools import product, combinations
from collections import Counter
from math import prod
from random import Random
rng = Random(1742)

def rank(rows, p):
    base = {}
    for v in rows:
        v = list(v)
        for i in range(len(v)):
            if v[i] % p:
                if i not in base:
                    u = pow(v[i], -1, p)
                    base[i] = [(a*u) % p for a in v]
                    break
                v = [(a-v[i]*b) % p for a,b in zip(v,base[i])]
    return len(base)

def orbit_complex(parts,p):
    # An equivariant array on a single tuple orbit. Enumerate the
    # coordinates with chosen multiplicities in coincident entries.
    d = sum(parts)
    starts = [sum(parts[:i]) for i in range(len(parts))]
    typ = [i for i,m in enumerate(parts) for _ in range(m)]
    bases = [[] for _ in range(d+1)]
    for counts in product(*(range(k+1) for k in parts)):
        if p==2 or max(counts)<=1:
            bases[sum(counts)].append(counts)
    ranks = [0]
    for j in range(d):
        rows = []
        for target in bases[j+1]:
            chosen = tuple(t for i,k in enumerate(target)
                           for t in range(starts[i], starts[i]+k))
            row = [0]*len(bases[j])
            for l in range(j+1):
                source = list(target)
                source[typ[chosen[l]]] -= 1
                row[bases[j].index(tuple(source))] += (-1)**l
            rows.append(row)
        ranks.append(rank(rows,p))
    ranks.append(0)
    return [len(bases[i])-ranks[i]-ranks[i+1] for i in range(d+1)]

def partitions(n,minpart=1):
    if not n: yield ()
    for a in range(minpart,n+1):
        for rest in partitions(n-a,a):
            yield (a,)+rest

def check_arrays():
    tested=0
    for p in (2,3,5,7):
        for d in range(1,10):
            for parts in partitions(d):
                H=orbit_complex(parts,p)
                assert H == [0]*d+[int(p==2 and all(x%2==0 for x in parts))]
                tested+=1
    print("Passed",tested,"tuple-orbit cohomology tests")

def check_pairs():
    # Verify the invariant-word differential by brute force with Koszul signs.
    tested=0
    for p,j,k in product((2,3,5,7),range(4),range(1,10)):
        chain = {}
        for w in product(range(2),repeat=k):
            b=sum(w)
            if p!=2 and sum((j+i)%2 for i in w)>1: continue
            chain.setdefault(b,[]).append(w)
        d={}
        for b,words in chain.items():
            counts=Counter()
            for w in words:
                for i,v in enumerate(w):
                    if v==0:
                        out=w[:i]+(1,)+w[i+1:]
                        counts[out]+=(-1)**(i*j+sum(w[:i]))
            assert all(x%p==0 or u in chain.get(b+1,[]) for u,x in counts.items())
            vals={counts[u]%p for u in chain.get(b+1,[])}
            assert len(vals)<=1
            d[b]=int(bool(vals-{0}))
        H=[k*j+b for b in chain if d[b]+d.get(b-1,0)==0]
        if p==2: expect=[k*(j+1)] if k%2==0 else []
        else: expect=[k*(j+1)-1,k*(j+1)] if j%2==1 and k%p==0 else []
        assert H==expect,(p,j,k,H,expect)
        tested+=1
    print("Passed",tested,"invariant tensor-power differential tests")

def check_pivot():
    # Exhaust all 2^8 pencils with two 2-by-2 slices over F_2.
    subspaces=[[],[(1,0)],[(0,1)],[(1,1)],[(1,0),(0,1)]]
    tested=0
    for coeff in product(range(2),repeat=8):
        A,B=coeff[:4],coeff[4:]
        def mat(u):
            return [(u[0]*a+u[1]*b)%2 for a,b in zip(A,B)]
        def apply(M,w):
            return tuple((M[i]*w[0]+M[i+1]*w[1])%2 for i in (0,2))
        # Detect the 2-minor as a polynomial, even in characteristic two.
        det=lambda M: (M[0]*M[3]-M[1]*M[2])%2
        g=2 if any(det(mat(u)) for u in product(range(2),repeat=2)) else int(any(coeff))
        avg=0
        for u in product(range(2),repeat=2):
            M=mat(u)
            cols=[apply(M,w) for w in subspaces[-1]]
            r=rank(cols,2); avg+=r
            ker=[w for w in product(range(2),repeat=2) if not any(apply(M,w))]
            for t in product(range(2),repeat=2):
                assert rank(cols+[apply(mat(t),w) for w in ker],2)<=g
            tested+=1
        assert avg>=2*g
    print("Passed",tested,"binary matrix pivot tests")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not disable Python assertions")
    check_arrays()
    check_pairs()
    check_pivot()
