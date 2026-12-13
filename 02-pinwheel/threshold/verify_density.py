"""A finite certificate for 17/20 pinwheel packing. Python 3.9+, no dependencies."""
from fractions import Fraction as Q
from functools import lru_cache

LIMIT = Q(17, 20)
TIGHT = {
    (2,3): "12",
    (2,5,7): "1213",
    (3,4,4): "123",
    (3,4,7,9): "123124",
    (3,4,7,14,20): "13124123152",
    (3,4,7,15,18): "13124123152",
    (3,4,7,15,19): "13124123152",
    (3,4,7,15,20): "13124123152",
    (3,4,7,15,31,41): "1412315213124123126132",
}
CLOSED = ["1412315213124123126132", "1312413215123162", "13124152"]
CALENDARS = """
1**
12*1*21*
12*1321231*213
12*1321*1231*213
1241321*12314213
1321412312*
*1321412315213124132151231421312
*123142131251321412316213124132151231421312613214123152131241321
*1321412315213124132151231621312
12*1321*
1*21*12*1321*12*123
141231*215124132152
1**12*1*2
13*124132142
1321**1231*12*
1*213412*13214*123
15121341251321*4123
1*312*1*2
1**1*2
1231*41251*31241*5
12*14*1231**1241*3
12*13*1*21*31*
1*21*31412*134
1421513412*153
1312*1431*214*
1312415*12314612*1351421*6
1*13*12*14*1231*41*2
1*21**1*31*12*1**13*
1*
""".split()


def periods(word):
    # Return sorted true maximum cyclic distances, reordering the jobs if needed.
    out = []
    for x in set(word) - {"*"}:
        a = [i for i, y in enumerate(word) if y == x]
        out.append(max(y-x for x,y in zip(a, a[1:] + [len(word)+a[0]])))
    return tuple(sorted(out))


def fits(profile, P):
    return len(profile) <= len(P) and all(x <= p for x,p in zip(profile,P))


class Calendar:
    def __init__(self,word):
        self.word = word
        self.profile = periods(word)
        self.n = len(word)
        self.r = word.count("*")
        # Minimum number of free slots in i consecutive slots.
        doubled = word + word
        self.counts = [min(doubled[j:j+i].count("*") for j in range(self.n))
                       for i in range(self.n)]
    def f(self,d):
        return self.r*(d//self.n) + self.counts[d%self.n]
    @lru_cache(None)
    def factor(self,L):
        return max([Q(self.n,self.r)] +
                   [Q(d,self.f(d)) for d in range(L,L+self.n)])

    def accepts(self,P,L,s):
        if not fits(self.profile,P) or not self.f(L):
            return False
        k = len(self.profile)
        tail = [self.f(p) for p in P[k:]]
        m = min(tail + [self.f(L)])
        if m == 0:
            return False
        bound = Q(5,6) if m<4 else LIMIT
        return sum(Q(1,x) for x in tail) + s*self.factor(L) <= bound


def certify(words):
    calendars = [Calendar(w) for w in words]
    visited, tight, closed = [], set(), set()
    def visit(P,s):
        if s < 0 or len(P)>9:
            raise ArithmeticError(P)
        if P in TIGHT:
            if len(P)!=len(periods(TIGHT[P])) or not fits(periods(TIGHT[P]),P):
                raise ArithmeticError(P)
            tight.add(P)
            return
        if not s:
            if not any(len(periods(w))==len(P) and fits(periods(w),P) for w in CLOSED):
                raise ArithmeticError(P)
            closed.add(P)
            return
        # The next deadline, if present, is at least ceil(1/s).
        start = max(P[-1], -(-1//s))
        for L in range(start, max(128,start)+1):
            c = next((h for h in calendars if h.accepts(P,L,s)),None)
            if c is not None:
                visited.append((P,L,c.word))
                return
            visit(P+(L,),s-Q(1,L))
        raise ArithmeticError(P)
    for first in [2,3]:
        visit((first,),LIMIT-Q(1,first))
    return visited,tight,closed


if __name__=="__main__":
    vis,tight,closed = certify(CALENDARS)
    print("Calendar count",len(CALENDARS))
    print("Nodes certified by a calendar",len(vis))
    print("Maximum branch cutoff",max(L for P,L,c in vis))
    print("Maximum prefix size",max(len(P) for P,L,c in vis))
    print("Tight cases",len(tight),"of",len(TIGHT))
    print("Terminal cases",len(closed))
    print("All certificate checks passed.")
