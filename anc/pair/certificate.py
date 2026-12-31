"""Exact certificate for two readers. Independent of the dynamics programs.

Before the first crossing, states touching the boundary have the same
unconditional probability as in two independent partial permutations. Only
two integers can step into the stop set. Use this fact and common denominators.
"""
import json
from fractions import Fraction as F
from math import comb, lcm


def need(ok,label):
    if not ok:
        raise ArithmeticError(label)


def rational_boxes():
    # All tested expressions have exact rational coefficients.
    w=F(1,256)
    q0=F(707,1000)
    need(q0*q0<F(1,2) and (q0+F(1,1000))**2>F(1,2),'sqrt enclosure')
    eta=q0-w/2
    need(eta>F(705,1000) and 2*eta>1,'support')
    need((8+12*w/eta+4*w*w/(eta*eta))/(2*eta-1)<21,'reciprocal bound')
    # Bounds at the crossing
    alpha=F(3,2)/(1-2*w)
    need(alpha<F(38,25),'ratio s/m')
    need((1-F(25,38))/(F(1,2)-w)**2<F(3,2),'derivative')
    need(4*(F(1,25)+2*w)/(1-2*w)**2 < F(1,4),'second factorial')
    need((1+F(7,4))/(1-w)<3,'variance error')
    need((F(1,2)-w)*F(16,9)>F(81,100),'stopped root')
    need(F(2)*(F(9,10)+2)/(F(9,10)*(F(9,10)+1)**2)<F(9,5),'coefficient')
    P=lambda x:90*x**4+180*x**3-324*x**2-828*x+1000
    dP=lambda x:360*x**3+540*x**2-648*x-828
    a=F(13,10)
    need(1080*F(9,10)**2+1080*F(9,10)>648 and dP(a)>0,'convex')
    need(P(a)+dP(a)*(F(9,10)-a)>0,'tangent')
    need(F(15,2)*F(9,10)*q0>2 and 2*q0>F(10,9) and 2*q0>1, "convexity and sign")
    values=[]
    for i in range(707,1000):
        lo,hi=F(i,1000),F(i+1,1000)
        t=lo-w/2
        rounding=w*(4*hi-2+w*w/(4*t))/(4*t)
        fixed=((lo*(1-lo)+w/2)*(1-lo+w/2))**2/lo**4*(1+21*w)
        stopping=(F(9,100)+F(9,5)*(hi-q0))*(((1-lo)/lo)**2+3*w)
        values.append((rounding+fixed+stopping,i))
    val,i=max(values)
    need(val<F(69,2000)<F(1079,30240),'tail')
    return dict(boxes=len(values),worst_lower_millis=i,upper=str(val))


def each_budget(n,C):
    # W/C(n,s) and W/(s^2*C(n,s)) are divisible by every possible nonzero m.
    choices=C[n]
    W=lcm(*range(1,n+1))*lcm(*(choices[s]*s*s for s in range(n-n//2,n+1)))
    def ways(s,m):
        return C[s][m]*C[n-s][s-m] if max(0,2*s-n)<=m<=s else 0
    inv={}
    for s in range(n-n//2,n+1):
        part=W//choices[s]
        inv[s]=sum(ways(s,m)*(part//m) for m in range(max(1,2*s-n),s+1))
    def accept(m,r,unit):
        if not m:
            need(r==0,'empty last layer')
            return 0
        return (m-r)**2*(unit//m)
    for b in range(1,n//2+1):
        h=n-b
        alternatives=[s*s*(W//n)-2*(s-h)*W+(s-h)**2*inv[s] for s in range(n,h-1,-1)]
        fixed=min(alternatives)
        online=0
        mass=0
        for s in range(n,h,-1):
            unit=W//(s*s*choices[s])
            a,big=ways(s,h+1),ways(s,h+2)
            exact=a*(h+1)*(2*(s-h-1)+1)+big*(h+2)*(h+1)
            below=a*(h+1)*h
            mass+=(exact+below)*unit
            online+=exact*accept(h,s-h-1,unit)+below*accept(h-1,s-h-1,unit)
        need(mass==W,'first-passage law')
        need((n-2*b)*W<=online<=fixed<=alternatives[0]==alternatives[-1],'order')
        yield b,F(fixed-online,W)


def finite():
    C=[[comb(n,r) for r in range(n+1)] for n in range(256)]
    by_n=[]
    runner=None
    total=0
    equal=[]
    candidate=F(1079,30240)
    for n in range(2,256):
        local=list(each_budget(n,C))
        total+=len(local)
        top=max(v for _,v in local)
        by_n.append([n,str(top),[b for b,v in local if v==top]])
        for b,v in local:
            need(v<=candidate,'candidate violated')
            if v==candidate:
                equal.append([n,b])
            elif runner is None or v>runner[0]:
                runner=v,[[n,b]]
            elif v==runner[0]:
                runner[1].append([n,b])
    need(total==16256 and equal==[[12,6]],'maximum')
    return dict(cases=total,attained=equal,maximum=str(candidate),
                second=str(runner[0]),second_positions=runner[1],by_n=by_n)


if __name__=='__main__':
    print(json.dumps(dict(tail=rational_boxes(),small=finite()),separators=(',',':')))
