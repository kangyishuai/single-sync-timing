"""Three to twenty-nine rounds. All endpoint calculations use integers."""
from math import isqrt,factorial
from functools import lru_cache
import json
S=10**12;N=1200
GAP=27*S//16

def need(x):
    if not x:raise ArithmeticError('enclosure failed')

def ceil(a,b):
    return -(-a//b)

@lru_cache(maxsize=65536)
def negexp(x):
    need(0<=x<=S*13//10)
    lo=hi=S
    for j in range(20,0,-1):
        lo,hi=S-ceil(x*hi,S*j),S-x*lo//(S*j)
    return lo-1,hi

def pp(x,X,m,M):
    need(0<=x<=X<=S)
    e0=x+(x*x//(2*M*S) if M else 0)
    e1=X+ceil(X*X,2*(m*S-X))
    return negexp(e1)[0],min(S,negexp(e0)[1])

def row(b,i,l,h,m,M):
    x=i*l;X=min(S,i*h)
    p,P=pp(x,X,m,M)
    r=l*(b-i);R=h*(b-i)
    y=S*r//P;Y=min(S,ceil(S*R,p))
    z,Z=pp(y,Y,m,M)
    f=p*z//S;F=ceil(P*Z,S)
    g=f*(S+y)//S;G=ceil(F*(S+ceil(m*S*Y,m*S-Y)),S)
    v=ceil(S*S,p)-S-X+ceil(9*S,8*(N-1))
    need(v>=0 and 0<f<=F and 0<g<=G)
    j=ceil(4*P*P*v,9*S*(P+S-X))
    if X<S:j=min(j,ceil(R*R*P*P*v,2*(S-X)**3*S),ceil(2*P*P*v,9*S*(S-X)))
    return f,F,g,G,v,j

def check(l,h,b,m,M):
    N0=max(N,ceil(m*S,h))
    r=[row(b,i,l,h,m,M)for i in range(b+1)]
    upper=min(z[1]for z in r)
    considered=0
    for i in range(b+1):
        if r[i][0]>upper:continue
        adj=[j for j in (i-1,i+1) if 0<=j<=b]
        for j in adj:
            if r[j][0]>min(r[q][1]for q in adj):continue
            considered+=1
            t=min(i,j)
            cost=r[i][5]
            lam=0
            for k in range(b,-1,-1):
                if k==t or k==t+1:continue
                s=t+int(k>t)
                x=r[k];y=r[s]
                gap=x[0]-y[1]
                diff=max(x[3]-y[2],y[3]-x[2],0)
                price=min(GAP,ceil(diff*diff,4*gap)) if gap>0 else GAP
                if price>lam:
                    cost+=ceil((price-lam)*x[4],S)
                    lam=price
            allowance=isqrt(N0*S*S)*7494//1000000-cost
            if allowance<=0:return False
            diff=max(0,r[t][3]-r[t+1][2],r[t+1][3]-r[t][2])
            gap=max(0,r[j][0]-r[i][1])
            if 4*allowance*(allowance+N0*gap)*S<=N0*diff*diff*r[t][4]:
                # Goldstein bound at the central pair.
                pmin=pp(min(t*h,S),min(t*h,S),m,M)[0]
                # sqrt(n v)/(sqrt(2pi)) + 1/(2p), each term an upper bound in S units.
                scaled=isqrt(N0*r[t][4]*S*10**6//6283185)+1+ceil(S*S,2*pmin)
                if diff*scaled < allowance*S:continue
                return False
    need(considered>0)
    return True


def solve(b):
    count=depth=0
    pending=[(0,ceil(S,b),3,None,0,0)]
    while pending:
        l,h,m,M,d,e=pending.pop()
        m=max(m,ceil(l*N,S))
        if M and m>M:continue
        if check(l,h,b,m,M):
            count+=1;depth=max(depth,d+e);continue
        if d<10 or h-l>ceil(h,2*m) or (M and M==m):
            a=(l+h)//2
            if a<=l or d>26:raise ArithmeticError((b,l,h,m,M,d,e))
            pending.extend([(l,a,m,M,d+1,e),(a,h,m,M,d+1,e)])
        else:
            if e>22:raise ArithmeticError((b,l,h,m,M,d,e))
            s=2*m if not M else (m+M)//2
            pending.extend([(l,h,m,s,d,e+1),(l,h,s+1,M,d,e+1)])
    return [b,count,depth]


if __name__=='__main__':
    need(S*(13**21)<factorial(21)*(10**21))
    rows=[solve(b) for b in range(3,30)]
    need([q[0]for q in rows]==list(range(3,30)))
    need(min(q[1]for q in rows)>0 and sum(q[1]for q in rows)==154367)
    print(json.dumps(rows))
