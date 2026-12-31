"""Independently execute two direct recursions on the whole union and audit sample."""
from fractions import Fraction as F
from pathlib import Path
import subprocess,sys,os
if __name__=='__main__':sys.path.insert(0,str(Path(__file__).resolve().parent))
from inclusion import calc
def need(test,msg):
    if not test:raise ArithmeticError(msg)
def verify_pair(folder,bin_a,bin_b,union,selected):
    folder=Path(folder)
    need(set(union)<=set(selected),'missing fallback')
    small=[(n,k,b)for n in range(3,81)for k in range(3,n+1)for b in range(1,n//k+1)]
    need(len(small)==8462,'small keys')
    cases=small+selected
    need(cases==sorted(set(cases)) and all(3<=n<=1200 and 3<=k<=n and 1<=b<=n//k for n,k,b in cases),'invalid direct input')
    request=folder/'direct-input.tsv'
    request.write_text(''.join('%d %d %d\n'%c for c in cases),encoding='ascii')
    def get(exe,file):
        with request.open('rb')as src,(folder/file).open('wb')as dst:
            subprocess.run([str(exe)],stdin=src,stdout=dst,cwd=folder,check=True,timeout=360,
                           env=dict(PATH=os.environ['PATH'],TMPDIR=str(folder),HOME=str(folder)))
        with (folder/file).open()as data:
            for line in data:yield tuple(map(int,line.split()))
    fixed,adaptive,exact=map(F,calc(18,3,6)[4:])
    need(fixed==F(3021226313623411,800626053427200)and adaptive==F(168512022043352263,45035215505280000),'point values')
    need(exact==fixed-adaptive==F(74387433660499,2339491714560000) and exact**2>18*F(7494,10**6)**2,'point gap')
    seen=0;best=[None,None]
    for key,a,b in zip(cases,get(bin_a,'direct-A.tsv'),get(bin_b,'direct-B.tsv'),strict=True):
        # get() runs a full process before yielding its first row.
        n,k,h=key
        need(len(a)==len(b)==6 and key==a[:3]==b[:3],'misaligned direct outputs')
        L,U,S=a[3:];l,u,s=b[3:]
        need(0<=L<=U and 0<=l<=u and S==2**43 and s==12*10**12,'interval shape')
        need(U-L<=4*n*k+(n*n+1)*k*h+1,'A width')
        need(L*s<=u*S and l*S<=U*s,'disjoint intervals')
        if key==(18,3,6):
            need(L<=exact*S<=U and l<=exact*s<=u,'isolated point')
            seen+=1
        else:
            for i,(upper,scale) in enumerate(((U,S),(u,s))):
                need((10**6*upper)**2<n*(7494*scale)**2,'direct separation')
                # Rank the largest normalized upper endpoints without a square root.
                if best[i] is None or upper**2*best[i][0][0]>best[i][1]**2*n:
                    best[i]=(key,upper)
    need(seen==1,'unique witness')
    print('Both direct methods covered',len(cases),'keys:',len(small),'small,',len(union),
          'joint holds,',len(selected)-len(union),'additional probes.',flush=True)
    print('Largest non-witness upper ratios within direct keys:',best,flush=True)
    return best
if __name__=='__main__':
    wd=Path(sys.argv[1]).resolve()
    s=[list(map(int,row.split()))for row in (wd/'paired.tsv').read_text().splitlines()[1:]]
    a=[tuple(row[:3])for row in s]
    u=[tuple(row[:3])for row in s if not(row[3] and row[8])]
    verify_pair(wd,wd/'one',wd/'other',u,a)
