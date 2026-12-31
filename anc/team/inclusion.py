from math import comb,lcm,isqrt
from fractions import Fraction as F
import sys
from functools import lru_cache
if hasattr(sys,"set_int_max_str_digits"):
    sys.set_int_max_str_digits(50000)
import csv


def calc(n,k,b):
    # Distribution of the unobserved intersection by inclusion-exclusion
    # on the named new items covered this round.
    @lru_cache(None)
    def trans(t,m):
        a=[(n-t-m+i)**k for i in range(1+min(m,k))]
        z=[]
        for i in range(len(a)):
            num=a[0]*comb(m,i)
            if num:z.append((m-i,num))
            a=[y-x for x,y in zip(a,a[1:])]
        assert sum(x for _,x in z)==(n-t)**k
        return z
    scale=lcm(*range(1,n+1))**(k-1)
    den=1
    powers=[1]
    for t in range(b):powers.append(powers[-1]*(n-t)**k)
    mass={n:1}
    states=[]
    fees=[]
    for t in range(b+1):
        states.append(mass)
        f={m: (m-b+t)**k*(scale//m**(k-1)) if m else 0 for m in mass}
        fees.append(f)
        nxt={}
        if t<b:
            for m,v in mass.items():
                for z,w in trans(t,m):nxt[z]=nxt.get(z,0)+w*v
            assert sum(nxt.values())==powers[t+1]
            mass=nxt
    opt=fees[-1].copy()
    fixed=[sum(v*fees[t][m]for m,v in states[t].items())*(powers[-1]//powers[t]) for t in range(b+1)]
    for t in range(b-1,-1,-1):
        mul=powers[-1]//powers[t]
        opt={m:min(fees[t][m]*mul,sum(opt[z]*w for z,w in trans(t,m)))for m in states[t]}
    unit=scale*powers[-1]
    assert fixed[0]==fixed[-1] and opt[n]<=min(fixed)
    return n,k,b,fixed.index(min(fixed)),str(F(min(fixed),unit)),str(F(opt[n],unit)),str(F(min(fixed)-opt[n],unit))


def cases():
    for n in range(2,81):
        for k in range(2,n+1):
            for b in range(1,n//k+1):
                yield n,k,b
    for n in [200,300,400]:
        for k in [n//10,n*1185812//10000000]:
            yield n,k,8


if __name__=='__main__':
    out=csv.writer(sys.stdout,lineterminator=chr(10))
    out.writerow('n k b t fixed_miss online_miss gain'.split())
    for spec in cases():
        out.writerow(calc(*spec))
