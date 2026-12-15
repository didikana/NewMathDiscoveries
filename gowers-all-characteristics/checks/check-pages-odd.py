"""Formal odd-prime one-pair test for Section 12. No tensor input.
Generate the divided powers of y and V_j and the exterior letters U_j.
The differential sends U_j to gamma_q(y), V_j to U_j gamma_((p-1)q)(y).
Support size is in units of the physical size of y. The spectator switch
includes the whole-word sources. Otherwise only proper words are allowed.
"""
from math import comb
from collections import Counter

def add(dst, src, c, p):
    for k, a in src.items():
        b = (dst.get(k,0)+c*a) % p
        if b: dst[k]=b
        else: dst.pop(k,None)

def check(p,n,spectator):
    powers = [1]
    while p*powers[-1] <= n:
        powers.append(p*powers[-1])
    m=len(powers)
    # U uses indices 1..m. V uses m+1..2m-1.
    sizes=[1]+powers+powers[1:]
    def gen(i,r,word):
        if i==len(sizes):
            if spectator or sum(word)+r>1:
                yield (r,)+word
            return
        k=r//sizes[i]
        if i<=m: k=min(1,k)
        for a in range(k+1):
            yield from gen(i+1,r-a*sizes[i],word+(a,))
    words=sorted(gen(1,n,()),key=lambda w:(-sum(w),w))
    index={w:i for i,w in enumerate(words)}
    cols=[]
    for j,w in enumerate(words):
        col={}
        sign=1
        for i,q in enumerate(powers,1):
            z=list(w)
            if w[i]:
                h=q
                z[i]=0
            elif i<m and w[m+i]:
                h=q*(p-1)
                z[i]=1
                z[m+i]-=1
            else:
                continue
            z[0]+=h
            coeff=sign*comb(z[0],h)%p
            if coeff:
                add(col,{index[tuple(z)]:coeff},1,p)
            if w[i]: sign*=-1
        cols.append(col)
    for col in cols:
        v={}
        for k,a in col.items():
            add(v,cols[k],a,p)
        assert not v
    pivots={}
    paired=set()
    jumps=Counter()
    allowed={q-1 for q in powers}|{(p-1)*q for q in powers}
    for j,c in enumerate(cols):
        v=c.copy()
        while v:
            k=max(v)
            if k in pivots:
                add(v,pivots[k],-v[k],p)
                continue
            assert k not in paired and j not in paired and j!=k
            paired.update([j,k])
            pivots[k]={a:b*pow(v[k],-1,p)%p for a,b in v.items()}
            jump=sum(words[k])-sum(words[j])
            assert jump in allowed, (p,n,spectator,words[j],words[k],jump)
            jumps[jump]+=1
            break
    survivors=[words[k] for k in range(len(words)) if k not in paired]
    expected=[]
    if not spectator and n in powers[1:]:
        z=[0]*len(sizes)
        z[0]=n
        expected.append(tuple(z))
        z[0]=n-n//p
        z[powers.index(n)]=1
        expected.append(tuple(z))
    assert sorted(survivors)==sorted(expected), (p,n,spectator,survivors,expected)
    return len(words),jumps

if __name__=='__main__':
    for p,limit in [(3,81),(5,50),(7,50)]:
        total=0
        counts=Counter()
        for n in range(1,limit+1):
            for spectator in (True,False):
                k,hist=check(p,n,spectator)
                total+=k
                counts.update(hist)
        print("Odd p =",p,"through multiplicity",limit,"over",total,"basis words")
        print("Paired terms by increase in number of marks:",dict(sorted(counts.items())))
