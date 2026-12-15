"""Finite checks of identities in the binary argument and related calculations.

Run with python3 verify.py. No packages or network needed.
These test algebraic steps, not the rank estimates or the inductions.
"""
from itertools import product, combinations
from random import Random
from functools import lru_cache
from operator import xor
from functools import reduce

rng = Random(610241)
def parity(it):
    return reduce(xor, it, 0)

def rand_form():
    table={}
    def F(I):
        key=tuple(sorted(I))
        if key not in table:
            table[key]=rng.randrange(2)
        return table[key]
    return F

def cuts(I,r):
    for U in combinations(range(len(I)),r):
        yield tuple(I[i] for i in U), tuple(I[i] for i in range(len(I)) if i not in U)

def shuffle(B,C,I,r):
    return parity(B(X)*C(Y) for X,Y in cuts(I,r))

def square(B,I):
    return parity(B((I[0],)+X)*B(Y) for X,Y in cuts(I[1:],len(I)//2-1))

def check_divided():
    count=0
    for k in range(2,6):
        for r in range(1,k):
            for _ in range(32):
                B,C=rand_form(),rand_form()
                @lru_cache(None)
                def A(I):
                    return shuffle(B,C,I,r)
                def T(s,u,z):
                    return shuffle(lambda X:square(B,(s,)+X),
                                   lambda Y:square(C,Y),(u,)+z,2*r-1)
                s,u,*zs = [rng.randrange(5) for _ in range(2*k)]
                z = tuple(zs)
                rhs = shuffle(lambda X:A((s,)+X),lambda Y:A((u,)+Y),z,k-1)
                assert T(s,u,z)^T(u,s,z)==rhs
                count += 1
    print("Passed",count,"shuffle-product representative checks with repetitions")

def check_rectangles():
    count=0
    for m in range(1,6):
        for _ in range(60):
            U,V=rand_form(),rand_form()
            def J(F,z):
                return parity(F((z[0],)+X)*F((z[m],)+Y)
                              for X,Y in cuts(z[1:m]+z[m+1:],m-1))
            def K(z):
                return parity(U((z[0],)+X)*V(Y) for X,Y in cuts(z[1:],m-1))
            z=tuple(rng.randrange(7) for _ in range(2*m))
            assert K(z)^K(z[m:]+z[:m]) == J(U,z)^J(V,z)^J(lambda X:U(X)^V(X),z)
            count+=1
    print("Passed",count,"half-exchange polarization checks")

def check_carry():
    # Symmetric bilinear maps into the scalar binary field in dimension 3.
    vectors=list(range(8))
    count=0
    for bits in product(range(2),repeat=6):
        M=[[0]*3 for _ in range(3)]
        for (i,j),v in zip(combinations(range(4),2),bits):
            M[i][j-1]=M[j-1][i]=v
        B=[[parity(M[i][j]*((a>>i)&1)*((b>>j)&1)
            for i in range(3) for j in range(3)) for b in vectors] for a in vectors]
        def P(a):
            return parity(M[i][j]*((a>>i)&1)*((a>>j)&1) for i,j in combinations(range(3),2))
        p=list(map(P,vectors))
        for h,s,u in product(vectors,repeat=3):
            assert B[h][h^s^u]^B[h^s][h^u]==B[s][u]
            assert p[h]^p[h^s]^p[h^u]^p[h^s^u]==B[s][u]^B[s&u][s&u]
            count+=1
    print("Passed",count,"exponent-four rectangle and diagonal corrections")

if __name__=="__main__":
    check_divided()
    check_rectangles()
    check_carry()
