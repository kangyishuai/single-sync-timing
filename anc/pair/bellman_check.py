"""Exhaust every stopping decision at n up to 255. Never assume a threshold.

Use the number of still unseen documents, not identities of overlap pairs.
A state loses F if it stops immediately, or its transition-weighted next
value if it continues. Match the first-crossing certificate at every budget.
"""
from math import comb, lcm
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from certificate import each_budget


def exhaustive(limit=255):
    combinations=[[comb(n,r) for r in range(n+1)]for n in range(limit+1)]
    checks=choices=ties=0
    for n in range(2,limit+1):
        base=lcm(*range(1,n+1))
        div=[base//m if m else 0 for m in range(n+1)]
        # List of (probability denominator, uniform unseen-count weights,
        # and three continuation multiplicities) per future time step.
        layers=[]
        for s in range(n-n//2,n+1):
            hist=[]
            for m in range(2*s-n,s+1):
                hist.append((m,combinations[s][m]*combinations[n-s][s-m],
                             (s-m)**2,2*m*(s-m)+m,m*(m-1)))
            layers.append((s,combinations[n][s],hist))
        for b,gain in each_budget(n,combinations):
            h=n-b
            future=None
            mul=1
            best,bo=0,0
            for s,ways,hist in layers[h-(n-n//2):]:
                value=[0]*(n+1)
                mass=0
                r=s-h
                if r:
                    mul*=s*s
                for m,freq,a,c,e in hist:
                    fee=(m-r)*(m-r)*div[m]
                    mass+=freq*fee
                    now=fee*mul
                    if r:
                        if m<2:raise ArithmeticError("two new items infeasible")
                        cont=a*future[m]+c*future[m-1]+e*future[m-2]
                        chosen=now if now<cont else cont
                        if (now if m<=h else cont)!=chosen:
                            raise ArithmeticError(("threshold not optimal",n,b,s,m))
                        choices+=1
                        ties+=int(now==cont)
                        value[m]=chosen
                    else:
                        value[m]=now
                if not bo or mass*bo<best*ways:
                    best,bo=mass,ways
                future=value
            num=best*mul-bo*future[n]
            den=bo*mul*base
            if num*gain.denominator!=den*gain.numerator:
                raise ArithmeticError(("value mismatch",n,b))
            checks+=1
    return checks,choices,ties


if __name__=='__main__':
    print(*exhaustive())
