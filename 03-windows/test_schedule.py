"""Sampled and complete-period tests for the compact construction."""
from fractions import Fraction
from itertools import product
from math import ceil
from random import Random
import schedule


def check(windows):
    global full, slots, stages, largest
    plan = schedule.construct(windows)
    W = sum(Fraction(1, w) for w in windows)
    assert plan.channels <= ceil(W)+1
    assert plan.period >= 1
    stages = max(stages, len(plan._steps))
    largest = max(largest, plan.period)
    full += int(plan.period <= 1200)
    if plan.period <= 1200:
        horizon = 2*plan.period
    else:
        horizon = max(200, min(1200, 2*max(windows)))
    start = -horizon//2
    last = [None]*len(windows)
    for t in range(start, start+horizon):
        row = plan.at(t)
        assert len(row) <= plan.channels and len(row) == len(set(row))
        if t < start + 10 or t == 0:
            assert row == plan.at(t + plan.period) == plan.at(t-plan.period)
        for j in row:
            assert 0 <= j < len(windows)
            if last[j] is not None:
                assert t - last[j] <= windows[j], (j, t, windows)
            else:
                assert t-start < windows[j], (j, t, windows)
            last[j] = t
    slots += horizon
    for j, w in enumerate(windows):
        if plan.period <= 1200 or horizon >= w:
            assert last[j] is not None
            assert start+horizon-last[j] <= w


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("run without -O")
    rng = Random(428931)
    full = slots = stages = largest = 0
    cases = [[], [1], [2, 3, 7], [2, 3, 5], [1]*23, [10**100]*5,
             [2, 3, 10**35, 10**63, 9090909, 2001, 4567, 888, 999],
             [5]*4+[7]*6+[11]*10+[13]*12+[17]*16+[19]*18+[23]*22]
    for counts in product(range(2), range(3), range(2), range(2)):
        cases.append(sum(([a]*m for a, m in zip((2, 3, 4, 6), counts)), []))
    for _ in range(200):
        cases.append([rng.randint(1, 60) for _ in range(rng.randint(1, 86))])
    for _ in range(150):
        cases.append(sum(([p]*rng.randrange(p) for p in (2,3,5,7,11,13,17,19)), []))
    for _ in range(50):
        cases.append([rng.randint(5, 250) for _ in range(rng.randint(1, 350))])
    primes = [p for p in range(5, 250) if all(p % d for d in range(2, p))]
    for n in (12, 16, 24, 50):
        cases.append([p for p in primes[:n] for _ in range(p-1)])
    for _ in range(30):
        cases.append([p for p in primes[:22] for _ in range(rng.randrange(p//2, p))])
    for windows in cases:
        check(windows)
    print('Instances:', len(cases))
    print('Checked for two full periods:', full)
    print('Consecutive slots checked:', slots)
    print('Largest number of balanced group assignments:', stages)
    print('Largest guaranteed period:', largest)
    print('All checks passed')
