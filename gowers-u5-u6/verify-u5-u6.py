"""Finite algebra checks for inverse-U5-U6.tex, using only Python 3.10+.

Run with python3 verify-u5-u6.py. These small exact computations check
identities in the proof. They do not certify the asymptotic estimates.
"""
from itertools import combinations, permutations, product
from collections import Counter
from functools import lru_cache
from math import prod


def check(condition):
    if not condition:
        raise ArithmeticError("An exact identity failed")


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            j = v.bit_length()
            if j not in pivots:
                pivots[j] = v
                break
            v ^= pivots[j]
    return len(pivots)


def colored_matchings(n, colors):
    # An oriented pair is represented by two ordered slots and its color.
    return sorted({tuple(sorted(((i, j, a), (k, l, b))))
                   for i, j, k, l in permutations(range(n), 4)
                   for a, b in product(range(colors), repeat=2)})


def move(g, configuration):
    return tuple(sorted((g[i], g[j], c) for i, j, c in configuration))


def quartic_cohomology(colors):
    # Compute Z^1 via the adjacent-transposition Coxeter presentation.
    # The formal module has one basis vector for each decorated matching.
    basis = colored_matchings(4, colors)
    pos = {x: i for i, x in enumerate(basis)}
    n = len(basis)
    generators = []
    for i in range(3):
        g = list(range(4))
        g[i], g[i+1] = g[i+1], g[i]
        generators.append([pos[move(g, v)] for v in basis])
    words = [(i, i) for i in range(3)]
    words += [(0, 2)*2, (0, 1)*3, (1, 2)*3]
    equations = []
    for word in words:
        for j in range(n):
            row, cur = 0, j
            for i in word:
                row ^= 1 << (n*i + cur)
                cur = generators[i][cur]
            check(cur == j)
            equations.append(row)
    zdim = 3*n - rank(equations)
    coboundaries = []
    for j in range(n):
        coboundaries.append(sum(((1 << j) ^ (1 << g[j])) << (i*n)
                                for i, g in enumerate(generators)))
    bdim = rank(coboundaries)
    representatives = []
    # Only the last simple transposition can reverse pair order.
    for color in range(colors):
        w = 0
        for j, matching in enumerate(basis):
            if all(c == color and not {2, 3} <= {a, b} for a, b, c in matching):
                w ^= 1 << (2*n+j)
        representatives.append(w)
    for v in coboundaries + representatives:
        check(all((v & equation).bit_count() % 2 == 0 for equation in equations))
    check(rank(coboundaries + representatives) == zdim == bdim + colors)
    print(f"S4, {colors} colors: dim Z1={zdim}, dim B1={bdim}, dim H1={zdim-bdim}")


def quintic_orbits():
    group = list(permutations(range(5)))
    for colors in range(1, 5):
        remaining = set(colored_matchings(5, colors))
        count = Counter()
        while remaining:
            v = min(remaining)
            orbit = {move(g, v) for g in group}
            same = v[0][-1] == v[1][-1]
            check(len(orbit) == (60 if same else 120))
            remaining -= orbit
            count[len(orbit)] += 1
        check(count[60] == colors and count[120] == colors*(colors-1)//2)
        print(f"S5, {colors} colors: {count[60]} exceptional and {count[120]} free orbits")


def odd_prime_actions():
    all_pairs = tuple(combinations(range(5), 2))
    configurations = [(e,) for e in all_pairs]
    configurations += [(e, f) for e, f in combinations(all_pairs, 2)
                       if not (set(e) & set(f))]
    for p in (3, 5):
        cycle = list(range(1, p)) + [0] + list(range(p, 5))
        def step(conf):
            return tuple(sorted(tuple(sorted((cycle[a], cycle[b]))) for a, b in conf))
        left = {v for v in configurations if p == 5 or (3, 4) not in v}
        total = len(left)
        while left:
            v = min(left)
            orbit = set()
            for _ in range(p):
                orbit.add(v)
                v = step(v)
            check(len(orbit) == p and orbit <= left)
            left -= orbit
        print(f"C{p} on five slots: {total} retained configurations, all orbits free")


def ternary():
    # Values of the nonclassical cubic -|x|/9 are represented modulo 9.
    for x, a, b, c in product(range(3), repeat=4):
        value = sum((-1)**(3-sum(w))*(-((x+w[0]*a+w[1]*b+w[2]*c) % 3))
                    for w in product(range(2), repeat=3))
        check((value - 3*a*b*c) % 9 == 0)
    for a, b, c in product(range(3), repeat=3):
        if (a+b+c) % 3 == 0:
            # Apply 1 - cyclic shift to (A,A+B,0).
            check((a, b, c) == (a, ((a+b)-a) % 3, (-a-b) % 3))
    print("F3: all 81 digit-cubic differences and 9 cyclic corrections passed")


def binary_shuffle():
    # Test a basis of all bilinear P and alternating B on three coordinates.
    # Both sides are bilinear in P,B and multilinear in u,v,w,t, but
    # here we test every vector, including all repeated and zero vectors.
    V = range(8)
    def bit(u, i):
        return (u >> i) & 1
    checks = 0
    cuts = [(I, tuple(i for i in range(5) if i not in I))
            for I in combinations(range(5), 3)]
    for i, j in product(range(3), repeat=2):
        def P(u, v):
            return bit(u, i)*bit(v, j)
        @lru_cache(None)
        def C(u, v, w):
            return (P(u, w)*bit(v, i) ^ P(v, u)*bit(w, i) ^ P(w, v)*bit(u, i))
        for s, q in combinations(range(3), 2):
            def B(v, w):
                return bit(v, s)*bit(w, q) ^ bit(v, q)*bit(w, s)
            for u, v, w, t in product(V, repeat=4):
                y = (u, u, v, w, t)
                value = 0
                for (a, b, c), (d, e) in cuts:
                    value ^= C(y[a], y[b], y[c])*B(y[d], y[e])
                expected = P(u, v)*B(w, t) ^ P(u, w)*B(v, t) ^ P(u, t)*B(v, w)
                check(value == expected)
                checks += 1
    print(f"F2: {checks} five-slot shuffle identities passed")


def binary_double_shear():
    # All symmetric quintics on F2^2 and both alternating bilinear forms.
    V = range(4)
    @lru_cache(None)
    def row(args):
        result = 0
        for idx in product(range(2), repeat=5):
            if prod((x >> i) & 1 for x, i in zip(args, idx)):
                result ^= 1 << sum(idx)
        return result
    count = Counter()
    for mask, alt in product(range(64), range(2)):
        def T(*args):
            return (row(args) & mask).bit_count() & 1
        def D(u, v, w, t):
            return T(u, u, v, w, t)
        def A(u, v):
            return alt & ((u & (v >> 1)) ^ (v & (u >> 1)))
        def J(u, v, w):
            return D(u, v, v, w)
        if any(D(u,v,w,t) ^ D(v,u,w,t) ^ (A(u,w)*A(v,t)) ^ (A(u,t)*A(v,w))
               for u,v,w,t in product(V, repeat=4)):
            continue
        count["accepted"] += 1
        for u,v,w in product(V, repeat=3):
            check(J(u,v,w) == J(v,u,w) == J(w,v,u))
        strong = all(J(u,v,u) == J(v,u,v) for u,v in product(V, repeat=2))
        check(strong == (alt == 0))
        count["obstructed"] += int(not strong)
        for a,b in product(V, repeat=2):
            Z = [u for u in V if not A(u,a) and not A(u,b)]
            def rest(u,v,w):
                return D(u,v,b,w) ^ D(v,u,a,w) ^ T(u,a,v,b,w)
            for u,v,w in product(V, repeat=3):
                check(T(u,u^a,v,v^b,w) == J(u,v,w) ^ rest(u,v,w))
            for u,v,w in product(Z, repeat=3):
                check(rest(u,v,w) == rest(v,u,w) == rest(w,v,u))
                check(rest(u,u,v) == rest(v,v,u))
    check(count["obstructed"] > 0)
    print(f"F2^2: {count['accepted']} admissible quintic/alternating pairs, "
          f"{count['obstructed']} detected by the second repetition test")


if __name__ == "__main__":
    for colors in range(1, 5):
        quartic_cohomology(colors)
    quintic_orbits()
    odd_prime_actions()
    ternary()
    binary_shuffle()
    binary_double_shear()
    print("All finite checks passed.")
