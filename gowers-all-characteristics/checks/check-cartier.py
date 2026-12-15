"""Independent finite checks for signs and coefficients in Section 11.
These are structural tests, not a verification of the inverse theorem.
"""
from itertools import combinations, product
from math import factorial, prod, comb

def subsets(n):
    return [I for j in range(n+1) for I in combinations(range(n),j)]

def sign(I):
    pos = sum(i-a for a,i in enumerate(I))
    return (-1)**(pos+comb(len(I),2))

deletions = shuffles = coeffs = mixed = 0
for n in range(1,11):
    for I in subsets(n):
        for j,i in enumerate(I):
            J = I[:j]+I[j+1:]
            # i-j earlier unselected positions in the exterior derivative
            assert sign(I)*(-1)**j == sign(J)*(-1)**(i-j)
            deletions += 1
    for b in range(n+1):
        for I,J in product(subsets(b),subsets(n-b)):
            assert sign(I+tuple(j+b for j in J)) == sign(I)*sign(J)*(-1)**(b*len(J))
            shuffles += 1

# Exact coefficients using integer factorials, independently of the digit formula
for p in (3,5,7,11):
    for t in product(range(6),repeat=3):
        i = next((i for i,u in enumerate(t) if u%p),None)
        if i is None or sum(t)<2: continue
        base = prod(factorial(u) for u in t)
        for m in (p,2*p,p*p):
            a,b = prod(factorial(m*u) for u in t),factorial(m)*base**m
            assert a%b == 0 and (a//b)%p == 0
            coeffs += 1
        # mixed word = one fewer u_i, plus an e_i factor
        m = p-1
        a = prod(factorial(p*u-(j==i)) for j,u in enumerate(t))
        b = factorial(m)*base**m*(base//t[i])
        assert a%b == 0 and (a//b)%p == 0
        mixed += 1
    for q in (1,p,p*p):
        for t in range(1,p+1):
            a,b=factorial(t*q),factorial(t)*factorial(q)**t
            assert a%b == 0 and (a//b)%p != 0
            if t<p: assert (a//b)%p == 1
        for v in range(2*p):
            assert comb(q*v+q,q)%p == (v+1)%p

print(f'Passed {deletions} signed deletion and {shuffles} signed block shuffle tests')
print(f'Passed {coeffs} repeated differential and {mixed} mixed word coefficient tests')

