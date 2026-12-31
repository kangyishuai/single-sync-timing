"""Terminal regret accounting. No empirical data or simulation."""
from pathlib import Path
import json
import re
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from conditional import solve_case, day_decision


def need(x):
    if not x:raise ArithmeticError('uncertified')


def audit(n,k,digits):
    b=8;Q=10**digits
    need(k>=2 and k*b<=n)
    def lift(i,f):
        # Exact convex averages rounded down. Restrict each exposure to reachable indices.
        s=n-i
        g=f+[0]
        for left in range(n-(i+1)*k+1,n-i*k+1):
            for m in range(s,left-1,-1):
                g[m]+=m*(g[m-1]-g[m])//s
        return g
    def F(i):
        r=b-i;L=n-i*k
        return [0]*L+[Q*(m-r)**k//m**(k-1) if m else 0 for m in range(L,n-i+1)]
    # v is the adaptive remaining cost. At each decision compare the cost of
    # rejecting stopping with the cost of stopping. Both local regrets >=0.
    v=F(b)
    forced={b:[0]*len(v)}
    one=[(b,[0]*len(v))]
    for j in range(b-1,-1,-1):
        cont=lift(j,v)
        stop=F(j)
        v=list(map(min,stop,cont))
        skip=[x-y for x,y in zip(cont,v,strict=True)]
        take=[x-y for x,y in zip(stop,v,strict=True)]
        def defer(f):
            return [x+y for x,y in zip(skip,lift(j,f),strict=True)]
        forced={i:defer(r)for i,r in forced.items()}
        forced[j]=take
        one=[(i,defer(r)) for i,r in one]
        one.append((j,list(map(min,*forced.values()))))
    best=min(g[n] for g in forced.values())
    loss=min(r[n] for j,r in one)
    error=(2*k*b+2)*b+k*b+1
    fixed=[i for i,g in forced.items() if g[n]<=best+error*2]
    dates=[i for i,g in one if g[n]<=loss+error*2]
    return dict(n=n,k=k,Q=Q,err=error,W=v[n],gain=best,loss=loss,j=dates,i=fixed,
                when={j:r[n]for j,r in one})


def enclosures(items):
    need(len(items)==4)
    proof=[]
    for n,k,fixed,cell in items:
        absolute=solve_case(n,k,240)
        debit=audit(n,k,278)
        need(day_decision(absolute['fixed'])==(fixed,[fixed]))
        need(day_decision(absolute['obs'])==(4,[4]))
        need(debit['j']==[4] and debit['i']==[fixed])
        # All nine observation choices and the two benchmark values must
        # be compatible between independent arithmetic implementations.
        def overlap(interval,a,b,scale=10**240):
            lo,hi=interval
            need(lo<=hi and a<=b and a*scale<=hi*debit['Q'] and b*scale>=lo*debit['Q'])
        e=debit['err']
        w=debit['W']
        overlap(absolute['Vstar'],w,w+e)
        overlap(absolute['V0'],w+debit['gain']-e,w+debit['gain']+2*e)
        for i in range(9):
            x=w+debit['when'][i]
            overlap(absolute['obs'][i],x-e,x+2*e)
        a=debit['loss']
        overlap(absolute['diff'],a-e,a+e)
        match=re.fullmatch(r'\\\(([1-9])\.([0-9]{2})\\times10\^\{-([1-9][0-9]*)\}\\\)',cell)
        need(match)
        m,c=map(int,(match[1]+match[2],match[3]))
        need(c<=300)
        for lo,hi,scale in [(*absolute['diff'],10**240),(a-e,a+e,debit['Q'])]:
            need((2*m-1)*scale<2*10**(c+2)*lo<=2*10**(c+2)*hi<(2*m+1)*scale)
        proof.append(dict(n=n,team=k,fixed=fixed,observe=4,
                          costs=dict(lo=absolute['diff'][0],hi=absolute['diff'][1],digits=240),
                          regret=dict(lo=a-e,hi=a+e,digits=278)))
    return proof


def verify(items):
    expected=json.loads(Path(__file__).with_name("one-count.json").read_text())
    need(enclosures(items)==expected)
