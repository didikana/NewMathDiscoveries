"""Local checks for the unary calendar compiler. Python 3.10+, assertions enabled.

Periods and multiplicities are generated exactly. The explicit list of all
copies is far too large to materialize. This does not test the general theorem.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import gcd, lcm, prod

K = 2310
C = (14, 33, 10, 21, 55)
BETA = (0, 0, 5, 1, 1)


def probable_prime(n):
    # Sufficient for the examples (n < 341,550,071,728,321).
    # The tests below can also be checked via trial division if desired.
    assert 2 < n < 341550071728321 and n % 2
    s, d = 0, n - 1
    while d % 2 == 0:
        s, d = s+1, d//2
    for a in (2, 3, 5, 7, 11, 13, 17):
        x = pow(a, d, n)
        if x in (1, n-1):
            continue
        for _ in range(1, s):
            x = (x*x) % n
            if x == n-1:
                break
        else:
            return False
    return True


def prime_source(bound):
    n = bound + 1 + bound % 2
    while True:
        if probable_prime(n):
            yield n
        n += 2


def test_five_cycle():
    for i, j in combinations(range(5), 2):
        adjacent = (j-i) in (1,4)
        g = gcd(C[i], C[j])
        assert (g == 1) == adjacent
        assert ((BETA[j]-BETA[i]) % g == 0) == adjacent
    loads = [sum((x-b) % c == 0 for c, b in zip(C, BETA)) for x in range(K)]
    assert max(loads) == 2 and 2*K - sum(loads) == 4002
    print("Five-cycle test checked over", K, "suffix phases.")


def test_timer():
    for M in range(4, 10):
        for x in permutations(range(1, M)):
            seq = (0,) + x + (0,)
            # There exists an ascension with bound 4 only if this lower bound holds.
            if all(3*(b-a)-1 <= 4 for a, b in zip(seq, seq[1:])):
                assert x == tuple(range(1, M))
        for sides in product(range(2), repeat=M):
            pos = [3*i+1+s for i, s in enumerate(sides)]
            assert all(b-a <= 4 for a,b in zip(pos, pos[1:]+pos[:1]))
    print("Timer permutation and pair choices checked for M = 4 through 9.")


class Audit:
    def __init__(self):
        self.jobs = 0
        self.largest = 0

    def rate(self, count, period):
        assert isinstance(count, int) and isinstance(period, int)
        assert count >= 0 and period > 0
        self.jobs += count
        self.largest = max(self.largest, period)
        return F(count, period)

    def split(self, P, s, primes):
        r = len(primes)
        assert r < s
        used = self.rate(s-r, P*s)
        out = {}
        for u in primes:
            used += self.rate(u-1, P*s*u)
            out[u] = P*s*u
        assert len(out) == r
        assert used + sum(F(1, m) for m in out.values()) == F(1,P)
        return out


def calendar(w, rows, b):
    M = len(rows)
    assert M >= 4 and M % 3
    assert all(M % p == 0 for p in b)
    assert sum(F(1,p) for p in b) == F(sum(map(len,rows)),M)
    L, E = 16*M, 6*M
    W = 3*M + L*(w+1)
    assert 2*E < L
    labels = set(range(1,W+1))
    pairs = []
    row_star = []
    for t, hours in enumerate(rows):
        leader = 3*t+1
        pairs.append((leader, leader+1))
        row_star.append((leader, leader+1))
        for h in hours:
            assert 1 <= h <= w
            m = 3*M + L*h + 6*t
            pairs.append((m,m+1))
            row_star += [(leader,m),(leader,m+1)]
    active = {i for pair in pairs for i in pair}
    assert active <= labels and len(active) == 2*len(pairs)
    for (a,b1), (c,d) in combinations(pairs, 2):
        if max(a,c) > 3*M:
            assert min(abs(i-j) for i in (a,b1) for j in (c,d)) >= 5
    groups = pairs + [(i,) for i in sorted(labels-active)]
    new = prime_source(1000*K*(W+M+1)**2)
    B = next(new)
    V = B*M
    q = {j:next(new) for j in groups}
    private = {i:tuple(next(new) for _ in range(9)) for i in labels}
    R = {i:prod(private[i]) for i in labels}
    edges = [(i,i+1) for i in range(1,W)]
    tests = {}
    at = {(i,x):[] for i in labels for x in 'ADR'}
    for x, es in zip('ADR', (edges,edges,row_star)):
        for i,j in es:
            H = next(new)
            tests[H] = x
            at[i,x].append(H)
            at[j,x].append(H)
    assert len(tests) < 3*W
    assert 5*(6*K+1)*10*W < B
    book = Audit()
    rate = book.rate
    apertures = {}
    leaves = {H:[] for H in tests}
    for i in labels:
        pi,a,d,sA,sD,sR,kA,kD,f = private[i]
        base = rate(2*pi-2,3*pi)
        base += rate(a-1,3*pi*a)+rate(d-1,3*pi*d)
        assert base + F(1,3*pi*a)+F(1,3*pi*d) == F(2,3)
        A = book.split(3*pi*a, sA, at[i,'A']+[kA])
        D = book.split(3*pi*d, sD, at[i,'D']+[f])
        assert rate(M-1, D[f]*M)+F(1,D[f]*M) == F(1,D[f])
        Y = book.split(D[f]*M, sR, at[i,'R']+[kD])
        apertures[i] = (A[kA], Y[kD])
        assert gcd(A[kA],Y[kD]) == 3*pi
        assert gcd(A[kA],3*V) == 3 and gcd(Y[kD],3*V) == 3*M
        for x, z in zip('ADR', (A,D,Y)):
            for H in at[i,x]:
                leaves[H].append(z[H])
    assert rate(W*(V-1),3*V)+F(W,3*V) == F(W,3)
    for H,x in tests.items():
        p,pp = leaves[H]
        D = lcm(p,pp)
        assert gcd(p,pp) == 3*H*(M if x == 'R' else 1)
        assert D*K % B != 0
        used = rate(D//p + D//pp - 2, D)
        used += sum(rate(1,D*c) for c in C)
        used += rate(2*K-sum(K//c for c in C), D*K)
        assert used == F(1,p)+F(1,pp)
    for j in groups:
        N = 3*V*q[j]*prod(R[i] for i in j)
        capacity = F(len(j),3*V)
        taken = F()
        for i in j:
            p = V*q[j]*R[i]
            assert gcd(p,3) == 1
            for t in apertures[i]:
                assert 3*p % t == 0 and N % t == 0
                capacity += F(1,t)
            taken += rate(1,p)
        reservation = F(len(j)-1,3*V)
        count = N*(capacity-taken-reservation)
        assert count.denominator == 1
        assert rate(int(count),N)+taken+reservation == capacity
    assert rate(1,3*B) + sum(rate(1,3*B*p) for p in b) == F(len(pairs),3*V)
    print(f"M={M}, w={w}, W={W}, tests={len(tests)}, pairs={len(pairs)}, "
          f"jobs={len(str(book.jobs))} digits, maximum period={len(str(book.largest))} digits.")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks.")
    test_five_cycle()
    test_timer()
    calendar(1, [[1]]*4, [2,2])
    calendar(3, [[1,3],[2],[1,2,3],[],[2,3]], [1,5,5,5])
    calendar(2, [[1],[1,2]]*4, [1,2])
    print("All symbolic rate and period checks passed.")

