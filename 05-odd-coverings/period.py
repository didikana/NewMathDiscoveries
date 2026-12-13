"""Exact certificate for the unconditional period bound. Run python3 period.py."""
from fractions import Fraction as F
from functools import lru_cache
from math import prod

LIMIT = 10**14
PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
assert prod(PRIMES) > LIMIT

def cap(p):
    x, e = 1, 0
    while x * p <= LIMIT:
        x *= p
        e += 1
    return e

@lru_cache(None)
def suffix(h, exponents):
    """V(d) for 1 <= d < D, followed by the affine coefficients for d >= D."""
    D = PRIMES[h-1]
    if not exponents:
        return [F(0)] * D, F(0), F(0)
    p, b = PRIMES[h-len(exponents)], exponents[0]
    V, u, v = suffix(h, exponents[1:])
    def value(d):
        return V[d] if d < D else u*d - v
    x = min(F(1), V[1])
    lam = 1-x
    A = F(p**b - 1, (p-1)*p**b)
    k = {3:0, 5:1, 7:2, 11:4, 13:4, 19:8}.get(p)
    delta = k*A if k is not None else F(1, 2)
    assert 0 <= delta <= F(1,2)
    c = 1/(1-delta)
    T = [F(0)] * D
    for d in range(1, D):
        a = A*d
        B = sum((value((e+1)*d)-value(e*d))/p**e for e in range(1,b+1))
        kappa = 1/(1-min(a,delta))
        T[d] = (lam*c*max(0,a-delta)+V[d]+c*B
                -(c-kappa)*min(B,lam/c))
    return T, u+c*A*(u+lam), v+lam*(c-1)

def visit(h, fixed, product):
    global checks, best
    assert product <= LIMIT
    free = PRIMES[len(fixed):h]
    exponents = fixed + tuple(cap(p) for p in free)
    score = suffix(h, exponents)[0][1]
    checks += 1
    if score < 1:
        best = max(best, score)
        return
    if not free:
        raise ArithmeticError((product, fixed, score))
    e = 1
    while product <= LIMIT:
        visit(h, fixed+(e,), product)
        product *= free[0]
        e += 1

for h in range(1, len(PRIMES)):
    checks, best = 0, F(0)
    visit(h, (), prod(PRIMES[:h]))
    print(h, checks, -((-best.numerator*10**6)//best.denominator), flush=True)
