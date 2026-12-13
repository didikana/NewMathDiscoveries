"""Exact arithmetic for Exact density in Pinwheel Scheduling.

Python 3.10+, no dependencies. Run normally with assertions enabled.
check_gate() tests the short gap inequalities in Section 2. The remaining
calculations test the analytic construction on a selection of inputs.
For the unary reduction, the verifier works with exact multiplicities to
avoid allocating the enormous polynomial-size output.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import count, product, combinations_with_replacement
from math import gcd, ceil

B = 30
G = (3, 4)


def density(A):
    return sum((F(n, d) for d, n in Counter(A).items()), F())


def check_gate():
    cycle = (0, 1, 0, 2, 1, 0, 1, 2)
    assert density(G) == F(7, 12)
    for start in range(8):
        for task, deadline in enumerate(G, 1):
            assert task in (cycle * 2)[start:start + deadline]
    assert [i for i, x in enumerate(cycle) if not x] == [8*i//3 for i in range(3)]
    # Enumerate all short patterns with two flanking slots on each side.
    # A span smaller than any of the three claimed bounds is at most 7.
    seen = set()
    for word in product(range(3), repeat=12):
        if any(task not in word[i:i+d] for task, d in enumerate(G, 1)
               for i in range(len(word)-d+1)):
            continue
        free = [i for i in range(2,10) if word[i] == 0]
        for m in (1, 2, 3):
            for i in range(len(free)-m):
                assert free[i+m]-free[i] >= 8*m//3
        if free:
            seen.add(tuple(free))
    assert seen
    print("Gate: all length-12 words checked. The repeating word attains free positions floor(8i/3).")


def bounds(g, j):
    h = g*2**j
    lo = ceil(2*h)
    hi = int(3*h)-1
    assert 3*h == hi+1 and lo <= hi
    return lo, hi


@lru_cache(maxsize=None)
def prefix(c):
    assert isinstance(c, F)
    if c >= 1:
        raise ValueError("target must be strictly below one")
    g, p = (F(8,3), density(G)) if c <= F(22, 25) else (F(1), F())
    y = 1 - g * (c - p)
    lower = upper = F()
    for j in count():
        s = j + 1
        lo, hi = bounds(g, j)
        lower += F(1, 2**s) - g/lo
        upper += F(1, 2**s) - g/hi
        if y >= upper + F(1, 2**s):
            raise ValueError("target below the proven range")
        z = y - F(1, 128*B**4*2**s)
        if s >= 30 and lower < z < upper:
            break
    left = z - lower
    ds = []
    for j in range(s):
        a, b = lo, hi = bounds(g,j)
        def f(d):
            return g/a - g/d
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if f(mid) <= left:
                lo = mid
            else:
                hi = mid - 1
        assert f(lo) <= left
        assert lo == b or f(lo+1) > left
        left -= f(lo)
        ds.append(lo)
    assert ds[-1] < bounds(g, s-1)[1]
    assert 0 <= left < F(1, 4**s)
    q = F(1, 128) + B**4*2**s * left
    assert F(1, 128) <= q < F(9, 1024)
    assert q == B**4*2**s*(y-sum(F(1,2**(j+1))-g/d for j,d in enumerate(ds)))
    return g, s, ds, q


DIGITS = {80*(h-10) + j - 5: (h, j) for h in (9, 10, 11) for j in range(h+1)}
assert {d % B for d in DIGITS} == set(range(B))


def unary_start(A):
    """Compress the three initial dilations from Section 6."""
    n, amax = len(A), max(A)
    b = 30*n*amax + 1
    Dmax = b*amax
    Z = 120*Dmax**3 + 1
    J = 1 + B*((Z//(6*Dmax)-1)//B)
    assert 7*J*Dmax > Z >= 6*J*Dmax and J % B == 1
    P = Z*(Z-2)
    counts = Counter({P: P-1, b*J*P: b-1})
    available = J-1
    for a in A:
        D = b*a
        counts[D*J*P] += 1
        k = 2*(Z//(2*D)+2)
        e = k*D-Z
        h = 2*(k//(2*e))
        x = (k-h*e)//2
        assert 2*D < e <= 4*D and 0 <= x < e <= h <= available
        d1, d2 = J*Z*k*D, J*(Z-2)*k*D
        assert d1//P == J == d2//P
        assert h - J*P*(F(x, d1)+F(h-x, d2)) == F(1,D)
        counts[d1] += x
        counts[d2] += h-x
        available -= h
    counts[J*P] += available
    assert sum(counts.values()) == n + b + J + P - 3
    assert 1-density(counts) == F(1,b*J*P) and gcd(b*J*P, B) == 1
    compressed = counts.copy()
    for factor in (P,J,b):
        assert compressed[factor] >= factor-1
        compressed[factor] -= factor-1
        next_counts = Counter()
        for d, m in compressed.items():
            if m:
                next_counts[d//factor] += m
        compressed = next_counts
    assert compressed == Counter(A)
    assert counts[P] == P-1 and 1-density(counts) == F(1,b*J*P)
    return counts


def exact(A, c, unary=False):
    """Construct and audit an equivalent list of density c in the stated range."""
    assert A and min(A) > 0
    g, s, ds, q = prefix(c)
    initial = unary_start(A) if unary else [31]*30 + [31*a + (1-31*a) % 30 for a in A]
    delta = 1 - density(initial)
    D1 = q.denominator
    while gcd(D1, B) != 1:
        D1 //= gcd(D1, B)
    D0 = q.denominator // D1
    D = D1 * delta.denominator
    assert gcd(D, B) == 1
    k = 4
    while True:
        v = max(0, -((80*D - B**k) // (30*80*D)))
        M = D*(1+30*v)
        assert 80*M >= B**k
        if 30*81*M < 31*B**k:
            break
        k += 1
    r = 2*k
    while B**r % D0 or 2000*abs(delta) >= B**r:
        r += 1
    X = q*B**r - delta
    C = B**k // (80*81)
    assert C*80*81 == B**k and gcd(M, C) == 1 and (X*M).denominator == 1
    N = (-int(X*M)*pow(C, -1, M) - 805*((B**(r-k+1)-1)//(B-1))) % M
    W = F()
    signed = {}
    for ell in range(r-k+1):
        if ell == k:
            assert abs(N) < 3
        if N in DIGITS:
            x = N
        else:
            x = next(d for d in DIGITS if (d-N) % B == 0)
        h, j = DIGITS[x]
        N = (N-x) // B
        signed[r-ell] = (h, j)
        W += (h - F((805+x)*C, M)) * B**ell
    assert N == 0 and 0 <= W < B**(r-k) and (X-W).denominator == 1
    Y = 82*int(X-W)
    assert 0 <= Y < B**r
    out = list(G if g != 1 else ()) + ds
    base = 2**s
    for i in range(1, 5):
        out += [int(g*base*B**i)]*29
    base *= B**4
    for i in range(1, r+1):
        L = base*B**i
        h, j = signed.get(i, (0, 0))
        layer = [L*80*M//B**k]*j + [L*81*M//B**k]*(h-j) + [L]*(11-h)
        digit = (Y // B**(r-i)) % B
        twos, ones = divmod(digit, 2)
        layer += [L*82//80]*twos + [L*82//81]*ones + [L]*(18-twos-ones)
        assert len(layer) == 29 and all(L <= d < L+L//30 for d in layer)
        assert all(d % (3*base//B**4) == 0 for d in layer)
        out.extend(int(g*d) for d in layer)
    base = int(g*base)
    if unary:
        result = Counter(out)
        for d, m in initial.items():
            result[base*B**r*d] += m
        assert density(result) == c
    else:
        out.extend(base*B**r*d for d in initial)
        assert density(out) == c
    # Decode every dilation, so all independent rounded deadlines and
    # membership in the exact inverse image of A are checked directly.
    reduced = out
    divisor = g
    if g != 1:
        assert tuple(reduced[:2]) == G
        reduced = reduced[2:]
    for j in range(s):
        d = reduced[j]
        assert ceil(2*divisor) <= d < 3*divisor
        divisor *= 2
    reduced = reduced[s:]
    assert all((d/divisor).denominator == 1 and (d/divisor) % 3 == 0 for d in reduced)
    # Nested floor divisions equal one floor division by the product.
    pos = 0
    for b in [B]*(r+4) + ([] if unary else [31]):
        assert [d//divisor for d in reduced[pos:pos+b-1]] == [b]*(b-1)
        pos += b-1
        divisor *= b
    if unary:
        assert pos == len(reduced) and divisor == base*B**r
        return result
    assert [d//divisor for d in reduced[pos:]] == list(A)
    return out


def test():
    check_gate()
    inputs = [A for n in (1, 2, 3) for A in combinations_with_replacement(range(1, 5), n)]
    inputs += [(3,4,7,10), (2,3,10**40+1), (4,)*7, (2**80-1,5**28,3**42)]
    targets = [F("0.856695152415292"), F(857,1000), F(6,7), F("0.86844638563034"), F(7,8), F(22,25), F(881,1000),
               F(9,10), F(19,20), F(99,100), F(2**52-1,2**52)]
    for c in targets:
        g, s, _, _ = prefix(c)
        lengths = [len(exact(A, c)) for A in inputs]
        print("c =", c, "g =", g, "s =", s, "cases =", len(lengths),
              "max. output length =", max(lengths))
    print("Exact densities and decoding passed for", len(inputs)*len(targets), "binary instances.")
    unary_inputs = [A for n in range(1,6) for A in combinations_with_replacement(range(1,10), n)]
    for A in unary_inputs:
        unary_start(A)
    print("Unary denominator cancellation and decoding passed for", len(unary_inputs), "instances.")
    examples = [(1,), (2,3,7), (4,4,4,4), (3,4,7,10), (7,11,13,17,19)]
    for A in examples:
        for target in targets:
            exact(A, target, unary=True)
    print("Complete unary construction with exact multiplicities passed for",
          len(examples)*len(targets), "instances.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the checks are active.")
    test()

