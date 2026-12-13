"""Independent small checks for the oriented Ramsey draft, with Python 3.
The proof in the text only needs pen-and-paper case analysis.
"""
from itertools import combinations, product


def adjacent(i,j):
    return (i-j)%8 in {1,2,6,7}


def arc(i,j):
    return (j-i)%8 in {1,6}


def independent(s):
    return all(not adjacent(i,j) for i,j in combinations(s,2))


def privates():
    P = set(range(3,8))
    rows = []
    for i,j in [(0,1),(1,2),(2,0)]:
        row=[]
        for y in sorted(P):
            if adjacent(j,y) or arc(y,i):
                continue
            row.append((None,y))
            for x in sorted(P):
                if arc(x,y) and not adjacent(x,i) and not arc(j,x):
                    row.append((x,y))
        rows.append(row)
    possible=[]
    survived=[]
    for pat in product(*rows):
        if set.union(*(set(pair) for pair in pat)) != P|{None}:
            continue
        possible.append(pat)
        X={x for x,y in pat if x is not None}
        Y={y for x,y in pat}
        for s in Y:
            if not independent(Y-{s}):
                continue
            for mask in product([False,True], repeat=2):
                U={x for x,z in zip(sorted(X),mask) if z}
                if any(arc(x,s) for x in U):
                    continue
                if any(arc(x,y) for x in X-U for y in Y-{s}):
                    continue
                survived.append((pat,s,U))
                assert 6 in U
                assert pat[1]==(6,7)
                assert not ({0,4} & (U|{s}))
                assert not adjacent(0,4)
    assert len(possible)==4 and len(survived)==3
    print('Four private assignments. Three remain after local constraints.')
    for pat,s,U in survived:
        print('  ',pat,'u sends to',s,'and receives from',U)


def bounds():
    f=[0,3,8,14,22,31,43,56,71]
    H={(3,14):0,(4,22):0,(4,21):20,(5,31):24,(5,30):44,
       (6,43):20,(6,42):50,(7,56):44,(7,55):76,(8,71):71,(8,70):94}
    def side(a,m,s):
        return max(0,m-f[a-s],2*m-s*(f[a-s+1]-1) if s>=2 else 0)
    def count(a,N,t):
        m=N-1-2*a+t
        e=min(side(a,m,a-i)+side(a,m,a-t+i) for i in range(t+1))
        return e,H[a-1,m]+2*m-e+t*(2*a-t+1)
    table=[
        (4,21,2,22,20), (5,31,1,50,22), (5,31,2,38,24),
        (5,30,2,36,44), (5,30,3,33,35),
        (6,43,1,78,20), (6,42,2,56,52),
        (7,56,1,109,39), (7,56,2,88,44), (7,55,2,84,76),
        (7,55,3,75,67), (8,71,2,126,60),
        (8,70,2,122,94), (8,70,3,111,87)]
    for a,N,t,e,h in table:
        E,value=count(a,N,t)
        assert E>=e and value<=h,(a,N,t,e,h,E,value)
    print('Deficit bounds verified for all',len(table),'small cases.')
    for a in range(7,10):
        b=a-1
        assert H[b,b*b+7]<=b*b+7
        assert H[b,b*b+6]<2*(b*b+6)-4*a
    print('Induction starts verified at a = 7, 8, 9.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable checks.')
    privates()
    bounds()
