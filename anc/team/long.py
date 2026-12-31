"""Large-b case, integer enclosures over all K, b, n via beta and i/b."""
from math import isqrt,factorial
from functools import lru_cache
import json
S=3*10**12
N=1200
B=30
BINS=120
WIDTH=120
KREG=[(i,i)for i in range(3,14)]+[(14,20),(20,28),(28,35),(35,40),(40,50),(50,75),(75,None)]


def need(x):
    if not x:raise ArithmeticError('unverified interval')


def ceil(x,y):
    return -(-x//y)


def floorprod(*xs):
    p=S
    for d in xs:
        need(d>=0)
        p=p*d//S
    return p


def ceilprod(*xs):
    p=S
    for d in xs:
        need(d>=0)
        p=ceil(p*d,S)
    return p


def root(x):
    need(x>=0)
    r=isqrt(x*S)
    return r+int(r*r!=x*S)


@lru_cache(maxsize=65536)
def decay(x,k):
    need(0<=x<=S)
    if k is not None:
        num=S*pow(k*S-x,k);den=pow(k*S,k)
        return num//den,ceil(num,den)
    lo=hi=S
    for j in range(18,0,-1):
        lo,hi=S-ceil(x*hi,S*j),S-x*lo//(S*j)
    return lo-1,hi


def cell(lo,hi,kmin,kmax,z,w):
    # beta in [lo,hi], 1/K in [s,Smax], i/b in [z,w]
    s=S//kmax if kmax else 0
    Smax=ceil(S,kmin)
    x=floorprod(lo,z);X=ceilprod(hi,w)
    u=S-ceilprod(X,Smax);U=S-floorprod(x,s)
    p=decay(X,kmin)[0];P=decay(x,kmax)[1]
    r=lo*(S-w)//U;R=min(S,ceil(hi*(S-z),u))
    y=lo*(S-w)//P;Y=min(S,ceil(hi*(S-z),p))
    need(0<=r<=R<=S and 0<=y<=Y<=S)
    d=S-ceilprod(Y,Smax);D=S-floorprod(y,s)
    h=decay(Y,kmin)[0];H=decay(y,kmax)[1]
    curvature=(S-Smax)*(2*S-R)*h//(U*D)
    neg_lo=p*h*(S+floorprod(S-Smax,y))//(U*D)
    neg_hi=ceil(P*H*(S+ceilprod(S-s,Y)),u*d)
    pos_lo=(S-Smax)*y*h*(S-R)//(D*D*S)
    pos_hi=ceil((S-s)*Y*H*(S-r),d*d*S)
    slope=min(S,max(neg_hi-pos_lo,pos_hi-neg_lo))
    need(0<curvature and slope>=0)
    return max(8*S//27,curvature),slope


def entry(j,kmin,kmax):
    lo=S*j//WIDTH;hi=ceil(S*(j+1),WIDTH)
    def V(z):
        x=ceilprod(hi,z)
        # Eliminate uncertainty in beta at fixed prefix endpoint z.
        # The whole expression is monotone in x for each fixed K.
        x_low=floorprod(lo,z)
        u_high=S-floorprod(x_low,S//kmax if kmax else 0)
        v=ceil(S*S,decay(x,kmin)[0])-S-(x_low*S//u_high)+ceil(9*S,8*(N-1))
        need(v>=0)
        return v
    step=S//BINS
    cells=[cell(lo,hi,kmin,kmax,k*step,(k+1)*step)for k in range(BINS)]
    L=max(j for j in range(BINS//2,BINS) if (BINS-2*j)*6*S*BINS**2+lo*j*j*(3*BINS-j)>=0)
    H=min(j for j in range(BINS//2,BINS) if (BINS-2*j)*2*S*BINS+hi*j*j<=0)
    left=L-2*(BINS//B)
    right=H+2*(BINS//B)
    need(0<=left<right<=BINS)
    # Every grid neighbor of a minimizer is in these bins.
    min_z=L*step-S//B
    max_z=H*step+S//B
    pmax=decay(floorprod(lo,min_z),kmax)[1]
    Vcentral=V(max_z)
    xmax=ceilprod(hi,max_z)
    jensen=ceil(4*pmax*pmax*Vcentral,9*S*(pmax+S-xmax))
    slope=max(s for c,s in cells[left:right])
    amax=ceil(hi,B)
    if kmax:amax=min(amax,ceil(kmax*S,N))
    pair=ceil(slope*amax*root(Vcentral),2*S*S)
    L=0;cost=0
    for k in range(BINS-1,-1,-1):
        arc=cells[min(k,left):max(k+1,right)]
        c=min(x[0]for x in arc)
        d=max(x[1]for x in arc)
        upper=ceil(d*d,2*c)
        if upper>L:
            cost+=ceilprod(upper-L,V((k+1)*step))
            L=upper
    answer=ceil((jensen+cost)*S,isqrt(N*S*S))+pair
    return answer,jensen,cost,pair


def main():
    need(S%10==0 and S%BINS==0 and BINS%B==0 and BINS%10==0 and S<factorial(19))
    need(S%WIDTH==S%BINS==S%B==0 and WIDTH==BINS==120 and B==30)
    need(KREG[0][0]==3 and KREG[-1][1] is None and len(KREG)==18)
    need(all(l<=u for l,u in KREG[:-1]))
    need(all(u+1>=kl for (_,u),(kl,_) in zip(KREG,KREG[1:])))
    count=0
    peak=None;bad=[]
    for a,b in KREG:
        for j in range(WIDTH):
            count+=1
            v=entry(j,a,b)
            if peak is None or v[0]>peak[0][0]:peak=[v,j,a,b]
            if v[0]*1000000>=7494*S:bad.append([v,j,a,b])
    print(json.dumps(dict(intervals=WIDTH*len(KREG),bins=BINS,scale=S,worst=peak,unresolved=len(bad),examples=bad[:3])))
    need(not bad and count==2160 and peak[0][0]==21573982698)


if __name__=='__main__':main()
