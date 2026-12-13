"""Periodic windows scheduling with migration using at most ceil(W + .97) channels.

Python 3.10+ standard library. Build with schedule = construct([2, 3, 7]).
schedule.at(t) lists the zero-based page indices for time t in channel order,
omitting trailing idle channels. schedule.period is a guaranteed period and
can be very large. No expansion to the full period is needed.

See channels.pdf for the construction and worst-case guarantee. To keep
the final state graph small, this implementation uses Kawamura's fold at 22
and the finite lemma in STOC 2024 (doi:10.1145/3618260.3649757, Lemmas 4–5).
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from heapq import heapify, heappop, heappush
from itertools import count, product
from math import ceil, gcd, isqrt, lcm


def _group(children):
    return children[0] if len(children) == 1 else tuple(children)


def _expand(page, j):
    # Each tuple is served by cycling through its children.
    while type(page) is tuple:
        j, r = divmod(j, len(page))
        page = page[r]
    return page


def _order(page):
    # A number of consecutive visits sufficient to reset all cyclic splits.
    stack = [(page, 1)]
    answer = 1
    while stack:
        node, factor = stack.pop()
        if type(node) is tuple:
            stack.extend((child, factor * len(node)) for child in node)
        else:
            answer = lcm(answer, factor)
    return answer


def _fold(pages, threshold, integer):
    """Reduce the largest two comparable periods, using a unique heap tie."""
    serial = count()
    heap = [(-w, next(serial), page) for w, page in pages]
    heapify(heap)
    while heap and -heap[0][0] > threshold:
        _, _, a = heappop(heap)
        if not heap or -heap[0][0] <= threshold:
            heappush(heap, (-threshold, next(serial), a))
            break
        neg, _, b = heappop(heap)
        period = (-neg // 2) if integer else Fraction(-neg, 2)
        heappush(heap, (-period, next(serial), (a, b)))
    return [(-w, page) for w, _, page in sorted(heap, reverse=True)]


def _reduce(windows):
    bins = defaultdict(list)
    for period, page in _fold(zip(windows, range(len(windows))),
                              10000 * len(windows), True):
        bins[period].append(page)
    limit = max(bins, default=0)
    factor = [0] * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if not factor[p]:
            for d in range(p*p, limit+1, p):
                if not factor[d]:
                    factor[d] = p
    for d in range(limit, 3, -1):
        if d == 5 or not factor[d] or d not in bins:
            continue
        pages = bins[d]
        s = factor[d]
        while len(pages) >= s:
            bins[d // s].append(tuple(pages.pop() for _ in range(s)))
        if d >= 8:
            bins[d-1].extend(bins.pop(d))
    dedicated = []
    for d, pages in bins.items():
        while len(pages) >= d:
            dedicated.append(_group([pages.pop() for _ in range(d)]))
    return dedicated, {d: pages for d, pages in bins.items() if pages}


@cache
def _short_shifts(counts):
    sizes = (2, 3, 4, 6)
    S12 = sum((12 // d)*m for d, m in zip(sizes, counts))
    for shifts in product(*(range(d) if m else (0,) for d, m in zip(sizes, counts))):
        occ = [sum(((t-a+1)*m) % d < m
                   for d, m, a in zip(sizes, counts, shifts)) for t in range(12)]
        if max(occ) > (5*S12 + 48 + 59)//60:
            continue
        if all(12*sum((occ*2)[t:t+r]) - S12*r <= 17
               for t in range(12) for r in (1, 5, 7, 11)):
            return shifts
    raise ArithmeticError("missing short-window pattern")


def _initial(bins, h):
    sizes = (2, 3, 4, 6)
    counts = tuple(len(bins.get(d, ())) for d in sizes)
    shifts = _short_shifts(counts)
    rows = [[] for _ in range(12)]
    for d, m, a in zip(sizes, counts, shifts):
        residues = [t for t in range(d) if ((t-a+1)*m) % d < m]
        for page, r in zip(bins.pop(d, ()), residues, strict=True):
            for t in range(r, 12, d):
                rows[t].append((d, page))
    prefix = [0]
    for row in rows:
        if len(row) > h:
            raise ArithmeticError("short-window overflow")
        prefix.append(prefix[-1] + h-len(row))
    return rows, prefix


def _index(prefix, t):
    q, r = divmod(t, 12)
    return q * prefix[-1] + prefix[r]


@cache
def _quick(periods):
    """Try elementary cyclic and balanced decompositions before graph search."""
    n = len(periods)
    p = periods[0]
    if p >= n:
        return tuple(range(n))
    if p <= 1 or sum(Fraction(1, a) for a in periods) > 1:
        return None
    for m in range(min(p-1, n-1), 0, -1):
        tail = _quick(tuple(a*(p-m)//p for a in periods[m:]))
        if not tail:
            continue
        length = p * (len(tail)//gcd(len(tail), p-m))
        if length > 20000:
            continue
        return tuple((t*m//p) % m if (t+1)*m//p != t*m//p
                     else m + tail[(t-t*m//p) % len(tail)] for t in range(length))
    return None


def _cycle(sizes, counts):
    """Find a cyclic word of groups, serving the oldest page in each group."""
    root = tuple((0,)*m for m in counts)

    def choices(state):
        # Each currently waiting page needs a service by its deadline.
        loads = [0] * (sizes[-1] + 1)
        for p, ages in zip(sizes, state):
            for age in ages:
                for d in range(p-age, len(loads), p):
                    loads[d] += 1
        total = 0
        for d, needed in enumerate(loads):
            total += needed
            if total > d:
                return
        for i in sorted(range(len(sizes)), key=lambda j: sizes[j]-state[j][0]):
            nxt = tuple(tuple(a+1 for a in (ages[1:] if j == i else ages)) +
                        ((0,) if j == i else ()) for j, ages in enumerate(state))
            if all(ages[0] < p for p, ages in zip(sizes, nxt)):
                yield i, nxt

    dead = set()
    stack = [(root, choices(root))]
    active = {root: 0}
    path = []
    while stack:
        state, edges = stack[-1]
        for i, nxt in edges:
            if nxt in dead:
                continue
            if nxt in active:
                return path[active[nxt]:] + [i]
            path.append(i)
            active[nxt] = len(path)
            stack.append((nxt, choices(nxt)))
            break
        else:
            dead.add(state)
            del active[state]
            stack.pop()
            if path:
                path.pop()
    raise ArithmeticError("no terminal cycle")


def _finish(pages):
    """A smaller terminal graph via Kawamura's real-period folding lemma."""
    if not pages:
        return []
    folded = _fold(pages, 22, False)
    # Periods <= 11 are integers. Above 11 round to the strict lower integer.
    periods = tuple(int(a) if a <= 11 else ceil(a)-1 for a, _ in folded)
    roots = [page for _, page in folded]
    word = _quick(periods)
    if word is None:
        grouped = defaultdict(list)
        for d, page in zip(periods, roots):
            grouped[d].append(page)
        sizes = tuple(grouped)
        counts = tuple(len(pages) for pages in grouped.values())
        roots = [_group(pages) for pages in grouped.values()]
        word = _cycle(sizes, counts)
    freq = Counter(word)
    seen = Counter()
    slots = []
    for i in word:
        slots.append((roots[i], freq[i], seen[i]))
        seen[i] += 1
    return slots


class Schedule:
    def __init__(self, channels, dedicated, rows, prefix, steps, terminal):
        self.channels = channels
        self._dedicated = dedicated
        self._rows = rows
        self._prefix = prefix
        self._steps = steps
        self._terminal = terminal
        period = 12
        for tree in dedicated:
            period = lcm(period, _order(tree))
        for row in rows:
            for d, tree in row:
                period = lcm(period, d*_order(tree))
        free = period//12 * prefix[-1]
        for L, m, tree in steps:
            span = L * (_order(tree)//gcd(_order(tree), m))
            mult = span//gcd(span, free)
            period *= mult
            free = free*mult//L * (L-m)
        if terminal:
            span = len(terminal)
            for tree, freq, rank in terminal:
                if not rank:
                    order = _order(tree)
                    span = lcm(span, len(terminal)*(order//gcd(order, freq)))
            period *= span//gcd(span, free)
        self.period = period

    def at(self, t):
        if type(t) is not int:
            raise ValueError("time must be an integer")
        answer = [_expand(tree, t) for tree in self._dedicated]
        answer.extend(_expand(tree, t//d) for d, tree in self._rows[t % 12])
        a, b = _index(self._prefix, t), _index(self._prefix, t+1)
        for L, m, tree in self._steps:
            u, v = a*m//L, b*m//L
            answer.extend(_expand(tree, j) for j in range(u, v))
            a -= u
            b -= v
        if self._terminal:
            for j in range(a, b):
                q, r = divmod(j, len(self._terminal))
                tree, freq, rank = self._terminal[r]
                answer.append(_expand(tree, q*freq+rank))
        return tuple(dict.fromkeys(answer))


def construct(windows):
    windows = tuple(windows)
    if any(type(w) is not int or w < 1 for w in windows):
        raise ValueError("windows must be positive integers")
    W = sum(Fraction(1, w) for w in windows)
    channels = ceil(W + Fraction(97, 100)) if windows else 0
    dedicated, bins = _reduce(windows)
    rows, prefix = _initial(bins, channels-len(dedicated))
    free = {p: min(_index(prefix, t+p)-_index(prefix, t) for t in range(12))
            for p in sorted(bins)}
    steps = []
    while free:
        if min(free.values()) <= 0:
            raise ArithmeticError("nonpositive free capacity")
        if sum(Fraction(len(bins[p]), f) for p, f in free.items()) <= Fraction(83, 100):
            break
        p = next(iter(free))
        L = free.pop(p)
        m = len(bins[p])
        if m > L:
            raise ArithmeticError("group does not fit")
        # Use an explicit tuple even when m == 1 to track the cycle order.
        steps.append((L, m, tuple(bins.pop(p))))
        free = {q: f*(L-m)//L for q, f in free.items()}
    tail = _finish([(f, page) for p, f in free.items() for page in bins[p]])
    return Schedule(channels, dedicated, rows, prefix, steps, tail)


if __name__ == '__main__':
    import sys
    windows = [int(x) for x in sys.argv[1:]] or [2, 3, 7]
    plan = construct(windows)
    print("Channels:", plan.channels)
    print("Guaranteed period:", plan.period)
    for t in range(min(plan.period, 20)):
        print(t, plan.at(t))
