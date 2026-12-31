"""Independent spot checks without chained interval powering.

Take powers of exact rational numerators and denominators. Only then enclose
each finished value on a fine grid. The final comparison squares once, after
the sign test, using Python integers. No imported screening routine.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

S=10**35

def need(ok,where):
    if not ok:raise ArithmeticError(where)

def up(a,b):
    need(a>=0 and b>0,'integer ceiling domain')
    return (a+b-1)//b

def pos(R,delta,left,n):
    return R>0 and delta>=0 and left>=0 and left<4*R*(R+n*delta)

def strict_theta(margin):
    # margin is measured after normalization by sqrt(n).
    need(0<margin<7494*10**6,'normalized gap')
    return 7494*S//10**6-margin*(S//10**12)

def date(n,k,b,i):
    # With p=A/B and d=1-m, write f=p d^k, g=p d^(k-1)(1+(k-1)m).
    A,B=(n-i)**k,n**k
    P=n*A
    r=(b-i)*B
    need(0<=k*r<=P,'power range')
    C=(P-r)**(k-1)
    den=n*B*P**(k-1)
    f=(C*(P-r)*S)//den
    g=(C*(P+(k-1)*r)*S)//den
    v=F(B-A,A)+(n-1)*(F((n-1)*(n-i)-i,(n-1)*(n-i))**k-1)
    need(v>=0,'negative variance')
    return f,g,v,F(A,B)

def trial(n,k,b,l,t,source,margin,R,terms):
    fs,gs,vs,ps=terms
    need(0<l<b and t in (l-1,l),'pair position')
    need(all(i==l or f>fs[l]+1 for i,f in enumerate(fs)),'unresolved minimum')
    # v is kept exact. Use exact v increments against upper suffix bounds,
    # enclosing each product on the common scale before the next addition.
    mx=Y=0
    for i in range(b,-1,-1):
        e=t if i<=t else t+1
        if i!=e:
            gap=fs[i]-fs[e]-1
            need(gap>0,'outer gap')
            dg=abs(gs[i]-gs[e])+1
            if i:mx=max(mx,up(dg*dg,4*gap))
        if i:
            step=vs[i]-vs[i-1]
            need(step>=0,'variance monotonicity')
            Y+=up(mx*step.numerator,step.denominator)
    p,v=ps[l],vs[l]
    m=n-k*l
    rem=[4*p*v/9,k*(k-1)*(b-l)**2*n*p*p*v/(2*m**3),2*n*p*p*v/(9*m)]
    if source=='B':rem.append(4*n*p*p*v/(9*(n*p+m)))
    J=min(rem)
    J=up(S*J.numerator,J.denominator)
    delta=max(0,abs(fs[t]-fs[t+1])-1)
    D=abs(gs[t]-gs[t+1])+1
    theta=7494*S//10**6
    # For B, test the stricter threshold obtained by subtracting the
    # reported margin exactly. Any unresolved equality fails this audit.
    if source=='B':theta=strict_theta(margin)
    r=theta*isqrt(n*S*S)//S-J-Y
    lhs=up(n*D*D*vs[t].numerator,vs[t].denominator)
    need(pos(r,delta,lhs,n),'margin or sign check')
    if source=='A':
        need(r*(2**58)>=S*R,'R0 not enclosed')
        need((4*r*(r+n*delta)-lhs)*(2**58)>=margin*S*S,'residual not enclosed')

def spot(rows,A,B):
    total=0
    for key in rows:
        n,k,b=key
        terms=tuple(zip(*(date(n,k,b,i) for i in range(b+1))))
        ma=A[key];mb=B[key]
        if ma[0]:
            trial(n,k,b,*ma[1:3],'A',*ma[3:],terms)
            total+=1
        if mb[0]:
            trial(n,k,b,*mb[1:3],'B',mb[3],0,terms)
            total+=1
    return total

def self_check():
    need(strict_theta(1)==7494*S//10**6-S//10**12,'one normalized unit')
    theta=strict_theta(10**9)
    need(theta==6494*S//10**6,'gap scale')
    # n=100 and D=Y=Delta=0. A gap of 0.001 leaves J strictly below
    # 10*(0.007494-0.001). Equality must fail, one unit below must pass.
    boundary=6494*S//10**5
    need(not pos(10*theta-boundary,0,0,100),'strict normalized threshold')
    need(pos(10*theta-boundary+1,0,0,100),'one unit below')
    need(not pos(-10,0,1,3),'negative R0')
    need(not pos(0,1,0,3),'R0=0')
    need(not pos(1,0,4,3) and pos(1,0,3,3),'strict boundary')
    need(not pos(1,-1,0,3),'negative difference')
    need(not pos(1,0,-1,3),'negative variance')

if __name__=='__main__':
    import sys
    self_check()
    folder=Path(sys.argv[1])
    a,b={},{}
    for row in (folder/'paired.tsv').read_text().splitlines()[1:]:
        v=tuple(map(int,row.split()))
        a[v[:3]]=v[3:8];b[v[:3]]=v[8:12]
    print('Independent sampled pass claims:',spot(a,a,b))
