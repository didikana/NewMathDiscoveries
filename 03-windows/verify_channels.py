"""Integer certificate for One Extra Channel. Python 3.10+ standard library.
The code never uses a floating point number for a mathematical estimate.
Run with python3 verify_channels.py.
"""
from math import isqrt
from itertools import product

M = 4096
S = 10**16 * 47 * (12*M+17)
N = 10**6

def require(ok):
    if not ok:
        raise ArithmeticError("certificate bound failed")

def up(a,b):
    return -(-a//b)

def show(u):
    z=up(u*10**7,S)
    return '%d.%07d'%divmod(z,10**7)

def sieve():
    f=list(range(N+1))
    for p in range(2,isqrt(N)+1):
        if f[p]==p:
            for d in range(p*p,N+1,p):
                if f[d]==d:
                    f[d]=p
    s=sum(up((f[d]-1)*S,d*(d-1)) for d in range(8,N+1) if f[d]<d)
    s+=2*S//isqrt(N)
    print('Composite upper bound including tail',show(s))
    require(s*1000<165*S)
    return [p for p in range(5,N+1) if f[p]==p][:M]

def check_phases():
    periods=(2,3,4,6)
    worst=0
    for counts in product(range(2),range(3),range(2),range(2)):
        best=99
        for shifts in product(*(range(p) if m else (0,) for p,m in zip(periods,counts))):
            occ=[sum(((t-a+1)*m)%p<m for p,m,a in zip(periods,counts,shifts))
                 for t in range(12)]
            if max(occ)>up(5*sum(occ)+48,60):
                continue
            val=max(12*sum((occ*2)[t:t+r])-r*sum(occ)
                    for t in range(12) for r in (1,5,7,11))
            best=min(best,val)
        worst=max(worst,best)
    print('Maximum discrepancy over 24 patterns',str(worst)+'/12')
    require(worst<=17)

def log_upper(u,v):
    # v <= u. Scale to [1,2). Use log(x)=2 atanh((x-1)/(x+1)).
    require(u>=v>0)
    def short(a,b):
        t=(a-b)*S
        w=a+b
        x=up(t,w)
        z=x
        total=0
        for j in range(30):
            total+=up(2*z,2*j+1)
            z=up(z*x*x,S*S)
        return total+1 # 2*(1/3)^61/(1-1/9) < 1/S
    m=0
    while u>=2*v:
        m+=1
        v*=2
    return m*short(2,1)+short(u,v)

def profiles(primes):
    B=[up(S,p) for p in primes]+[60*S//(47*(12*M+17))]
    require(47*(12*M+17)*B[-1]==60*S)
    for _ in range(20):
        old=B.copy()
        for i in range(26,M-1):
            B[i]=max(old[i],up(old[i-1]+old[i+1],2))
    k=[12*i+17 for i in range(M+1)]
    T=[up(k[i]*B[i],12) for i in range(M+1)]
    require(max(T)*20<=7*S)
    D=[0]+[max(0,up(k[i]*(B[i-1]-B[i]),12)) for i in range(1,M+1)]
    mass=sum(i*D[i] for i in range(M+1))
    print('Sum of i times positive differences through 4096',show(mass))
    require(mass<=1000*S)
    E=[T[0]]+[max(T[i],T[i-1]) for i in range(1,M+1)]
    return k,D,E

def dual(profiles):
    k,D,E=profiles
    # A and B in units of 1/10000. Values of lambda in thousandths.
    A=5000
    choices=[(2,150),(3,120),(8,100),(20,90),(30,80),(50,70),
             (100,60),(300,50),(1000,40),(5000,32),(65536,26)]
    worst=0
    summary={}
    count=0
    while A<65536*10000:
        B=up(21*A,20)
        limit,j=next((a,l) for a,l in choices if A<=a*10000)
        initial=85*S//1000+up(j*log_upper(2*B,10000),1000)
        ans=initial
        total=0
        partial=0
        for i in range(1,M+1):
            # Lower bound for z_i using c_0 >= A/10000 and step <= 27/20.
            u=A-13500*i
            L=0
            if u>0:
                partial+=S//u
                L=u*(17*(S//A)+12*partial)//k[i]
            require(0<=L<=S)
            # Upper bound on the maximum of d*(1-x)-q*(1/x-1).
            d=D[i]
            q=12*j*S//(1000*k[i])
            if q>=d:
                val=0
            elif q*S*S>=d*L*L:
                val=d+q-2*isqrt(d*q)
            else:
                val=up((S-L)*(d*L-S*q),S*L)
            require(val>=0)
            total+=val
            end=E[i]
            if j*S>=170*end:
                end=up(83*end,100)
            ans=max(ans,initial+total+end)
        # Infinite sum beyond M, where log(k_M)>8.3.
        z=min(10000,83*j)
        extra=log_upper(10000,z)-3*S-z*S//10000+4*(isqrt(z*S*S//10000)+1)
        tail=initial+total+extra+108*S//1000
        val=max(tail,ans)
        if val*100>=80*S:
            print('Failure at grid',A,B,j,show(val))
        require(val*100<80*S)
        worst=max(worst,val)
        summary[j]=max(summary.get(j,0),val)
        count+=1
        A=B
    for j,x in summary.items():
        print('lambda x 1000 =',j,'upper bound',show(x))
    print('Intervals checked',count,'overall bound',show(worst))

if __name__=='__main__':
    require(2*S*9<8*3**61)
    check_phases()
    dual(profiles(sieve()))
    print('All checks passed')
