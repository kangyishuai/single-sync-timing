"""Rational enclosures only. No numeric root finder or math library."""
from fractions import Fraction as R
import json

def need(x):
    if not x:raise ArithmeticError('bound failed')

def positive(x):
    need(0<=x<=4)
    term=val=R(1)
    for j in range(1,41):
        term*=x/j
        val+=term
    return val, val+term*x/41/(1-x/42)

def expminus(x):
    l,u=positive(x)
    return 1/u,1/l

def gap(b,t,a):
    x=[expminus(a*i)for i in range(1,t+1)]
    return tuple(sum(k[d]for k in x)-(b-t-1)for d in (0,1))

def arctan_inv(n):
    # Alternating sums ending with a negative / a positive term.
    x=R(1,n)
    lo=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(10))
    return lo, lo+x**21/21

def bounds():
    a0,a1=arctan_inv(5)
    b0,b1=arctan_inv(239)
    need(R(31415926,10**7)<16*a0-4*b1<16*a1-4*b0<R(31415927,10**7))
    cases=[]
    for b in range(2,13):
        for t in range(b):
            r=b-t
            if r<=1 or r-1>=t:continue
            low=gap(b,t,R(1,b))[0]
            high=gap(b,t,R(1,13))[1]
            if (b,t)==(8,4):
                need(gap(b,t,R(1,b))[1]<0<gap(b,t,R(1,13))[0])
                case='focus'
            elif low>0:case='none'
            else:
                need(high<0)
                case='small'
            cases.append((b,t,case))
    a=R(1,13)
    small=2*a*a*expminus(2*a+2)[1]/9
    l=R(11858122809,10**11)
    u=R(11858122810,10**11)
    need(gap(8,4,l)[0]>0>gap(8,4,u)[1])
    pl,pu=expminus(4*u)[0],expminus(4*l)[1]
    yl,yu=4*l/pu,4*u/pl
    need(0<pl<pu and 0<yl<yu and pl>(1+4*u)*pu*pu)
    lo=l*l*expminus(2*yu)[0]*(pl-(1+4*u)*pu*pu)
    hi=u*u*expminus(2*yl)[1]*(pu-(1+4*l)*pl*pl)
    need(small<R(154,10**6)<R(157,10**6)<lo<hi<R(158,10**6))
    need(2*R(31415927,10000000)*R(5002484,10**9)**2<lo)
    need(2*R(31415926,10000000)*R(5002485,10**9)**2>hi)
    return dict(cases=cases,interval=[str(l),str(u)],max_score_lo_1e12=int(lo*10**12),
                max_score_hi_1e12=int(hi*10**12)+1,others_hi_1e12=int(small*10**12)+1)
if __name__=='__main__':print(json.dumps(bounds()))
