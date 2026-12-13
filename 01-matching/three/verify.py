"""Exact identities and signs for the 19/30 bound. Python 3.10+, standard library."""
from fractions import Fraction as Q

from itertools import product

def require(p):
    if not p:
        raise ArithmeticError("certificate failure")

class Poly:
    def __init__(self, *a):
        v=list(map(Q,a)) or [Q(0)]
        while len(v)>1 and not v[-1]:
            v.pop()
        self.v=v
    def __add__(self, b):
        if not isinstance(b, Poly):
            b=Poly(b)
        return Poly(*(self[i]+b[i] for i in range(max(len(self.v),len(b.v)))))
    __radd__=__add__
    def __neg__(self): return Poly(*(-v for v in self.v))
    def __sub__(self, b): return self+(-b)
    def __rsub__(self,b): return b+(-self)
    def __getitem__(self,i):return self.v[i] if 0<=i<len(self.v) else Q(0)
    def __mul__(self,b):
        if not isinstance(b,Poly): b=Poly(b)
        vals=[Q(0)]*(len(self.v)+len(b.v)-1)
        for i,x in enumerate(self.v):
            for j,y in enumerate(b.v):
                vals[i+j]+=x*y
        return Poly(*vals)
    __rmul__=__mul__
    def __pow__(self,p):
        ret=Poly(1)
        for _ in range(p):ret=ret*self
        return ret
    def __truediv__(self,b):return self*Q(1,b)

z=Poly(0,1)
def positive(poly):
    require(poly[0]>0 and min(poly.v)>=0)

def majorant(x,t):
    positive(x**6-400*t**3*(x-Q(5,4)*t)**2*(x/2-t))
majorant(3+z,Poly(1))
majorant(2+3*z,1+z)
print('Pointwise polynomial minorant verified.')

def linear(L):
    P=(z-Q(5,4))**2*(1-z/2)
    H=Q(377,100)-Q(459,100)*z
    J=Q(164,100)-Q(476,100)*z+Q(213,100)*z**2
    X=Q(11,30)
    M=(X-Q(1,3))*(6/(3-X)-3*X)
    T=Q(25,2)
    a=1/(4*(T*Q(3,2)-L))
    b=1/(4*(T*Q(3,4)-L))
    out=(X+Q(12,25)*z)*P+T*M+a*(P-H)**2+(b-a)*(P-J)**2+z**6/400
    return out[0]+out[2],out[3],out[4],out[5],out[6]

r=3+z
u=2*r+1
v=3*(3*r+1)
B=3*r-1
C=3*r-2
D=3*r-4
# With s=u/v, common denominator B C D u^2.
den=B*C*D*u**2
a3=(r+1)*C*D*u**2
b0=6*r*(r-1)*D*u*v
b4=(3*r**2-3*r-2)*D*u*v
c3=20*r*(r+1)*D*u*v/3
c5=(r+1)*(5*r+2)*D*u*v
d0=10*r*(r-2)*(2*r-1)*v**2
d3=20*r*(r**2-r+4)*v**2/3
d4=30*r**2*(r-3)*v**2
d6=(7*r**3-43*r**2-38*r-8)*v**2
positive(3*den-b0)
positive(b4)
positive(10816*B**2*u-10000*(r+1)**2*v)
print('Auxiliary moment-coefficient signs verified.')

count=0
for low,high,L in [(Q(0),Q(12,100),Q(545,100)),(Q(-3,10),Q(0),Q(625,100)),(Q(-63,100),Q(-3,10),Q(7))]:
    g0,g3,g4,g5,g6=linear(L)
    require(g5<0 and g6>0)
    print('L =',L,'coefficients',*(str(x)for x in [g0,g3,g4,g5,g6]))
    for h,k,S,E in product([low,high],[0,1],[Q(207,100),Q(213,100)],[0,Q(2,5)]):
        V=k*(Q(756,10000)-Q(51,100)*h)
        poly=(g0*den+g3*a3*S*h+g4*(b0-b4*V)+g5*S*(c3*h-c5*Q(12,100)*V)
              +g6*(d0+d3*h*h-d4*V+d6*E*V))
        positive(-poly)
        count+=1
print(count,'endpoint polynomials have strictly negative constant and nonpositive coefficients.')

# Independent check of moment identities before division by s^(j/2).
# A tuple of exponents in a monomial is abbreviated by its list of factors.
from functools import lru_cache
from collections import Counter

def partitions(j):
    if j==0:
        yield ()
        return
    for sizes in partitions(j-1):
        yield sizes+(1,)
        for i,size in enumerate(sizes):
            yield sizes[:i]+(size+1,)+sizes[i+1:]

@lru_cache(None)
def distinct(sizes):
    if not sizes:
        return Counter({():1})
    a,tail=sizes[0],sizes[1:]
    out=Counter()
    if a!=1:
        for term,coef in distinct(tail).items():
            out[tuple(sorted(term+((a,) if a!=2 else ())))]+=coef
    for i,size in enumerate(tail):
        out.subtract(distinct(tuple(sorted(tail[:i]+(a+size,)+tail[i+1:]))))
    return out

def sample(j):
    pol={}
    for sizes in partitions(j):
        k=len(sizes)
        val=Poly(1)
        for i in range(j):
            val=val*((r if i<k else 3*r+1)-i)
        for term,coef in distinct(tuple(sorted(sizes))).items():
            pol[term]=pol.get(term,Poly(0))+coef*val
    return {k:p for k,p in pol.items() if p.v!=[0]}

targets=[None,{}, {():den}, {(3,):a3}, {():b0,(4,):-b4},
         {(3,):c3,(5,):-c5}, {():d0,(3,3):d3,(4,):-d4,(6,):d6}]
fall=Poly(1)
for j in range(1,7):
    fall=fall*(3*r+2-j)
    rows=sample(j)
    require(rows.keys()==targets[j].keys())
    for term,numer in rows.items():
        require((numer*den*v**(j//2)).v==(targets[j][term]*fall*u**(j//2)).v)
print("All moment identities through degree six verified. PASS")
