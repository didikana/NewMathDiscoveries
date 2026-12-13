"""Exact finite checks for the integer pinwheel complexity threshold. Python 3.9+."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product

UPPER = Q(856695153,10**9)
BUDGET = [Q(729,1000),Q(696025,10**6),Q(680939,10**6),Q(673706,10**6)]
COST_SCALES = [Q(8,3),Q(16,3),Q(32,3),None]
FIXED_TIGHT = {
    (2,3): "12",
    (2,5,7): "1213",
    (3,4,4): "123",
    (4,5,5,5): "1234",
    (4,5,5,9,11): "12341235",
    (4,5,5,9,18,25): "14123512341623",
    (4,5,5,9,19,24): "14123512341623",
    (4,5,5,9,19,25): "14123512341623"
}
CALENDARS = """
*
1*
1**
12*
1***
1*2*
121*
123*
1**1*2
1*21*3
1*2*1**
1***1*2*
1*2*1*3*
12*1*21*
12*1321*
12*31*4*
1**12*1*2
1*213*123
1*213*124
1*312*1*2
1*12*31*24
1*123*1423
12*31*213*
1312*4152*
1**1*2*1*3*
1*12*12*132
1*1231*2142
1321412312*
1***12**1**2
1**213**12*3
1*2*1***1*3*
1*2*132*1*23
1*3*12**1**2
1*3*12**13*2
12**13*21*4*
12*314*213*4
1231*21321*4
13*12*1321*2
13*124132142
13421*321432
1**1*12*1*31*2
1**12*1**1*21*
1*12*31*241*32
1*123412*31423
1*123412351423
1*21*31412*134
1*213*121*312*
12*13*1*21*31*
12*1321231*213
13*12*1*321**2
1312*1431*214*
1312*4123*152*
1312*412351*26
132*1*123*1*2*
1321**1231*12*
1321*4123*124*
1412351*241325
1421513412*153
12**1*2*1**21**
12*31*2*1*321**
12*31*2*13*21**
13*123*142*15*2
13*214*123*142*
12*1321*1231*213
1241321*12314213
1*123*12*412*31*24
1*123*124*12*31*24
1*123*145*1*231*45
1*12431*52134*1253
1*132*14231*2*1342
1*134215**12341*52
1*213412*13214*123
12*13*1*21**1321**
12*14*1231**1241*3
12*14*1231*412*13*
121*3214*51*231*45
121356124315*21364
1214*5123*14*215*3
1231*4123154123145
1231*41251*31241*5
1312*4132*12*3142*
131254132*12431524
14123*142312341*23
15123*124*15231*24
161235124*12631524
16134215*612341*52
1*21*12*1321*12*123
1*321**123*1*2*132*
1*4123*12*31*241*32
13*12*412*31*2*14*2
13*12*4132*1*2314*2
13*21**12*31*2*1*2*
1412*1321*1241231*2
141231*215124132152
14312*512341*2315*2
15121341251321*4123
1**1231**1*21*13*12*
1**213**14**12*31**4
1*12315*14213*152134
1*12413*12*13*1421*3
1*12415*1321*41521*3
1*13*12*14*1231**142
1*13*12*14*1231*41*2
1*21*13*14*12*1*31*4
12**12341*2*13*214*3
12**132415231**21435
12*312*412*513*214*5
12*312*4152*13*214*5
12*31452123415*21345
12*413251*2314*2153*
125*123412*513*214*3
13**1*2*1**312**1**2
131251361421531*2164
1412*13*1241*31*213*
142*1*3512*413*215*3
ABCDAEBCADABCFADBCA*
ABCDAEFGAHBIA*DCA**B
1231*214312*1*213412*
12312*14213*12*13214*
1*1*321**41*2*13**124*
1*12*312*412**123*142*
1*12341253123412351423
1*12341523124312351423
1*1253124*132512*31423
121*4312*5123*14*2135*
1312*4125*123*124*152*
1312*41265123*12461*25
1312*4132*12*3124*132*
1312*41325123612431526
1412*3125*124312*5132*
1412351*2*1342125*132*
ABCDAFEBAG*CABDFAECBAG
1*2*13*21*312**132*12*3
1*312**124*12*31*2*14*2
1*4123*12**12341*2*13*2
1*4213*12431*2*13421*23
13*124512*3124*13251*42
13*214312*4132*14231*24
13412*512*312*413251**2
13412*5123*12*4132*15*2
13412*5123612*413251*62
13421*31245132*12431*25
1342153124*13251243152*
143125*132412*3152413*2
ABCDAEFGAHIBA*DCAGEFABH
1***123*1**21*3*12**1*32
1*3*124*1*321*4*123*1*42
12*31*421*3*124*13*21*43
12*3154213**124315*2134*
123*1**2134*12**13*21*4*
123*1*4*125*1*3*124*1*5*
123*1*42135*124*1*32154*
123*14*21*3512*41*321*5*
123*14*213*512**13421*5*
123*15*2134*12*513*21*4*
123*154213*6124*13521*46
123*154213*6124315*21346
123142151231421*12315214
12341*5*12*6134*12*51*6*
12341*5213*6124*13521*6*
1241321512*132141251321*
124152131241*21312514213
12431*52134*12531*42135*
12451*3214*5123*14521*3*
1245126314521*63142516*3
14*21*3*12**14321***123*
ABCDABECAFBAC*ABDCAEBCAF
ABCDAEFIAGHBA*DCAIEFABGH
ABCDAEHBAFGCAB*HADEBACGF
1*1*231**21**12**132*1**2
1*1*231*421*312*31*241*32
1*1*2413*21**123*142*1*32
1*132*14*21**12*31*241**2
1*132*14*215*123*1*241*52
1*132514*213*124*15231*42
1*132514*2163124*15231642
1*142*13521**12341*251*32
131*241*3215*123*14231*52
131*2514321**1234152*1342
1312*1421512*13212412*152
13142*1*321*4123*1*2413*2
13142*15321*4123*152413*2
1314251*321*4123*152413*2
13142516321*41235162413*2
13152*14321*512341*251342
1315241*3214512341*251342
13152614321*5123416251342
ABCDAEBFAGCBA*DABECAFBGAD
1*123*1*4*12*51**31*241**5
1*124*13**12**13*41*2*1*3*
1*124*135*126*13*41*251*36
1*1251341*213*1241531*2143
1213**124*156*1*321**41*56
12135*124*1*321*451*231*4*
1213512613214*123152163124
1312*14*12315*12*1341*21*5
1312*14*12315*1241*31*2145
1312*1451231**1241351*214*
1312*1541231**1241351*214*
131241*51231*612413*15216*
1312415*12314612*1351421*6
ABCDAEBGACFBADBCA*EBADCBAGF
ABCDAEBGACFBADBCAHEBADCBA*F
ABCDAEBFAHCBAGDAB*CAFBEADCBAHG
*1321412315213124132151231421312
ABCDAEBFAGCBAHDBAECBA*FABDCAGBEAH
ABCDAEFIAGHBA*DCA*EFABGHAIDCAFEBA*HG
1412351423161234152314123*14231512341623
1412351423161234152314123714231512341*23
""".split()
def require(ok,*args):
    if not ok:raise ArithmeticError(args)

def ceilings():
    for j,B in enumerate(BUDGET):
        m=8*2**j
        # Tail after 40 terms bounded by sum of 2/(m*2**i)
        S=sum(Q(1,m*2**i-1) for i in range(40))+Q(4,m*2**40)
        require(S*m/3<B)
        if j==0:require(Q(7,12)+S<UPPER)

def four_five_five():
    P=(4,5,5)
    X=set(product(*(range(p) for p in P)))
    D={(x,j,tuple(0 if j==i else t+1 for i,t in enumerate(x)))
       for x in X for j in range(-1,3)}
    while True:
        D={z for z in D if z[0] in X and z[2] in X}
        Y={x for x,j,y in D}&{y for x,j,y in D}
        if X==Y:break
        X=Y
    f={x:0 for x in X}
    for d in range(1,11):
        f={x:max(int(j==-1)+f[y] for a,j,y in D if a==x) for x in X}
        if d in (2,6,10):
            require(max(f.values())=={2:1,6:2,10:3}[d])
    print("Retained age states for (4,5,5)",len(X))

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
    def factor(self,L,shift):
        return max([Q(self.n,self.r)] +
                   [Q(d+shift,self.f(d)) for d in range(L,L+self.n)])

    def accepts(self,P,L,s,shift):
        if not self.f(L):return False
        tail=[self.f(p) for p in P[len(self.profile):]]
        m=min(tail+[self.f(L)])
        if not m:return False
        bound=Q(5,6) if m<4 else Q(17,20) if m==4 else Q(13,15)
        return sum(Q(1,x) for x in tail)+s*self.factor(L,shift)<=bound

def ceil(x):
    return -(-x//1)

def verify(words):
    G=[Calendar(w) for w in words]
    used=set()
    for level in [0,1,2,3]:
        totals=[0,0,0]
        h=COST_SCALES[level]
        shift=int(level!=0)
        budget=BUDGET[level] if shift else UPPER
        def cost(d):
            if not shift:return Q(1,d)
            if h is None:return Q(1,d+1)
            return h/(ceil(h*(d+1))-1)
        def go(P,s):
            require(s>0 and len(P)<=14,level,P,s)
            totals[0]+=1
            if not shift:
                if P in FIXED_TIGHT:
                    V=periods(FIXED_TIGHT[P])
                    require(len(P)==len(V) and fits(V,P))
                    totals[1]+=1
                    return
                if P in [(3,4,6),(3,4,7)]:
                    totals[1]+=1
                    return
            if shift and P in [(3,3,5),(3,4,4),(3,4,7,9)]:
                if P==(3,4,7,9):require(level==1)
                totals[1]+=1
                return
            C=[g for g in G if fits(g.profile,P)]
            L=max(P[-1],ceil(1/s)-shift)
            while s<cost(L):L+=1
            for _ in range(150):
                totals[2]=max(totals[2],L)
                g=next((x for x in C if x.accepts(P,L,s,shift)),None)
                if g:
                    used.add(g.word)
                    return
                go(P+(L,),s-cost(L))
                L+=1
            raise ArithmeticError(level,P,L)
        for d in ([2,3,4] if not shift else [3,4,5]):
            if d==5:
                # Covers minimum at least five via the empty calendar.
                require(Q(6,5)*budget<=Q(13,15))
                continue
            go((d,),budget-cost(d))
        print("Level",level,"nodes, special cases, max cutoff",*totals)
    return used

def phases():
    T=[
        (1,(3,3,5),2,'12312*132'),
        (2,(3,3,5),2,'2312*1321'),
        (1,(3,4,4),3,'212312*13'),
        (2,(3,4,4),3,'12312*132'),
        (1,(3,4,4),1,'12313213*213'),
        (2,(3,4,4),1,'12313213*213'),
        (1,(3,4,7,9),1,'12314213421*'),
    ]
    for r,P,special,w in T:
        n=len(w)
        require(n%3==0 and n<=12 and w.count('*')==1)
        for k,p in enumerate(P,1):
            A=[i for i,z in enumerate(w) if z==str(k)]
            require(A)
            for i,j in zip(A,A[1:]+[A[0]+n]):
                if j-i<=p:continue
                require(k==special and j-i==p+1 and
                        j*r//3-i*r//3==(p+1)*r//3)
    print("Phase calendars",len(T))
if __name__=='__main__':
    ceilings()
    four_five_five()
    phases()
    used=verify(CALENDARS)
    print("Calendars supplied",len(CALENDARS))
    print("Checks passed.")
