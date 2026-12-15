"""Test truncated binary word complexes from Section 10, without any tensor inputs.

Monomials use the divided-power basis (each key records all multiplicities).
d x_{i,j} = gamma_{2^j}(y_i) and d z_i = d y_i = 0.
In the marked proper ideal words of length one are excluded when they
fill the physical support. A spectator outside the support removes this
exclusion. This test does not verify the actual associated graded.
"""
from math import comb
from collections import Counter


def powers_of_two(n):
    q = 1
    while q <= n:
        yield q
        q *= 2


def profile(n, sizes, degrees, normals, spectator):
    """Return all nonzero persistence lengths and count of words."""
    t = len(sizes)
    fields = [(w, a, 0, None) for w, a in zip(sizes, degrees)]
    fields += [(w, w, 0, None) for w in normals]
    for i, (w, a) in enumerate(zip(sizes, degrees)):
        for q in powers_of_two(n // w):
            fields.append((q * w, q * a - 1, q, i))

    def generate(i, remaining, indices):
        if i == len(fields):
            if remaining == 0 and (spectator or sum(indices) >= 2):
                yield tuple(indices)
            return
        w = fields[i][0]
        for a in range(remaining // w + 1):
            yield from generate(i + 1, remaining - w * a, indices + [a])

    words = list(generate(0, n, []))
    words.sort(key=lambda b: (-sum(b), b))
    index = {b: i for i, b in enumerate(words)}
    deg = [sum(c * a for c, (_, a, _, _) in zip(b, fields)) for b in words]

    # Each column and each reduced word is a bitset in the basis.
    columns = []
    for j, b in enumerate(words):
        dx = 0
        for f, (_, _, q, i) in enumerate(fields):
            if not b[f] or not q or not (comb(q + b[i], q) % 2):
                continue
            out = list(b)
            out[f] -= 1
            out[i] += q
            k = index[tuple(out)]
            assert deg[k] == deg[j] + 1
            dx ^= 1 << k
        columns.append(dx)
    for v in columns:
        ddx = 0
        while v:
            k = v.bit_length() - 1
            v ^= 1 << k
            ddx ^= columns[k]
        assert ddx == 0

    # Column reduction in decreasing order of mark count gives the
    # filtration lengths for paired basis elements.
    pivots = {}
    paired = set()
    lengths = Counter()
    for j, v in enumerate(columns):
        while v:
            k = v.bit_length() - 1
            if k in pivots:
                v ^= pivots[k]
            else:
                pivots[k] = v
                assert k not in paired and j not in paired
                paired.update((k, j))
                jump = sum(words[k]) - sum(words[j])
                assert jump >= 0 and (jump + 1) & jump == 0
                lengths[jump] += 1
                break

    survivors = set(range(len(words))) - paired
    expected = set()
    for j, b in enumerate(words):
        # Ordinary normal words.
        if sum(b[t:t + len(normals)]) == sum(b):
            expected.add(j)
        # One isolated divided power on the entire support.
        if not spectator and sum(b) >= 2 and max(b[:t]) == sum(b):
            m = sum(b)
            if m & (m - 1) == 0:
                expected.add(j)
    assert survivors == expected
    return lengths, len(words)


if __name__ == '__main__':
    counts = Counter()
    total = examples = 0
    for sizes, degrees, normals, limit in [
        ((2,), (1,), (), 64),
        ((2, 2), (1, 2), (2,), 32),
        ((2, 3), (1, 2), (2, 3), 30),
        ((2, 2, 4), (2, 1, 3), (2, 4), 24),
    ]:
        for n in range(2, limit + 1):
            for spectator in (False, True):
                jumps, k = profile(n, sizes, degrees, normals, spectator)
                if k:
                    total += k
                    counts.update(jumps)
                    examples += 1
    print("Binary filtered complexes checked:", examples, "over", total, "basis words")
    print("Paired terms by increase in number of marks:", dict(sorted(counts.items())))
