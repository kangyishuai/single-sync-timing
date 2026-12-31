"""Cross the independent middle-range filters. No row can disappear at the join."""
from array import array
from collections import Counter
from hashlib import sha256
from heapq import heappush,heappushpop
import json
from pathlib import Path
from random import Random

EXPECTED=2704699
SEED=167903
SAMPLE=128
EDGE=12

def need(ok,reason):
    if not ok:raise ArithmeticError(reason)

def ranks(lo,hi):
    # A canonical order independent of both producers: n, b, K.
    rank={};count=0
    for n in range(lo,hi+1):
        base=array('i',[-1])*(n//3+1)
        for b in range(3,n//3+1):
            base[b]=count-3
            count+=n//b-2
        rank[n]=base
    return rank,count

def slot(rank,low,high,n,k,b):
    if not(low<=n<=high and k>=3 and b>=3 and k*b<=n):
        raise ArithmeticError('illegal key')
    return rank[n][b]+k

def ledger(path,fields):
    with path.open('rb')as f:
        for line in f:
            cells=line.split()
            if len(cells)!=fields or len(line)>300 or not line.endswith(b'\n'):
                raise ArithmeticError('truncated ledger row')
            yield tuple(map(int,cells))

def smallest(heap,v,key):
    row=(-v,key)
    if len(heap)<EDGE:heappush(heap,row)
    else:heappushpop(heap,row)

def join(A,B,folder,low=81,high=1200):
    need(81<=low<=high<=1200,'range')
    rank,count=ranks(low,high)
    if (low,high)==(81,1200):need(count==EXPECTED,'reference count')
    flags=bytearray(count)
    a_l=array('h',[-1])*count
    a_t=array('h',[-1])*count
    edges={'A_squared':[],'A_positive':[],'B_direct':[]}
    chosen=set(Random(SEED).sample(range(count),min(SAMPLE,count)))
    sample=set();counts=Counter();neighbor_changes=0
    for n,k,b,passed,l,t,gap,r0 in ledger(A,8):
        h=slot(rank,low,high,n,k,b)
        if flags[h]:raise ArithmeticError('duplicate first key')
        if passed==1:
            need(0<l<b and t in (l,l-1) and gap>0 and r0>0,'invalid A pass')
            smallest(edges['A_squared'],gap,(n,k,b))
            smallest(edges['A_positive'],r0,(n,k,b))
        else:need(passed==0 and (l==-1 or 0<l<b) and t==-1 and gap==0 and r0==0,'invalid A hold')
        flags[h]=1+passed
        a_l[h]=l;a_t[h]=t
    need(0 not in flags,'missing first key')
    union=[]
    with (folder/'neighbors.tsv').open('w',encoding='ascii')as dif:
        dif.write('n K b l t_A t_B\n')
        for n,k,b,passed,l,t,gap in ledger(B,7):
            h=slot(rank,low,high,n,k,b)
            f=flags[h]
            if f not in (1,2):raise ArithmeticError('duplicate second key')
            if passed==1:
                need(0<l<b and t in (l,l-1) and gap>0,'invalid B pass')
                smallest(edges['B_direct'],gap,(n,k,b))
            else:need((passed,l,t,gap)==(0,-1,-1,0),'invalid B hold')
            kind=(f-1)*2+passed
            if kind==3:
                # B certifies a strictly unique minimizer, so A must select it too.
                need(a_l[h]==l,'incompatible minimizer')
                if a_t[h]!=t:
                    neighbor_changes+=1
                    dif.write(f'{n} {k} {b} {l} {a_t[h]} {t}\n')
            else:union.append((n,k,b))
            if h in chosen:sample.add((n,k,b))
            counts[kind]+=1
            flags[h]=4+kind
    need(1 not in flags and 2 not in flags and sum(counts.values())==count,'missing second key')
    need(len(sample)==len(chosen),'lost sample')
    union.sort()
    need(len(set(union))==len(union)==count-counts[3],'union coverage')
    selected=set(union)|sample
    measure={}
    for kind,heap in edges.items():
        vals=sorted((-gap,key)for gap,key in heap)
        measure[kind]=vals
        selected.update(key for gap,key in vals)
    for key in [(81,3,3),(81,3,27),(82,27,3),(1200,3,400),
                (1200,400,3),(1200,20,60),(1200,4,300)]:
        if low<=key[0]<=high:selected.add(key)
    # Keep both records, including all disagreements. Full ledgers can be retained
    # in the user-selected audit directory. The direct DP will also check the probes.
    def select(path,k):
        return {row[:3]:row[3:] for row in ledger(path,k) if row[:3]in selected}
    fst=select(A,8);snd=select(B,7)
    need(set(fst)==set(snd)==selected,'changed ledger')
    with (folder/'paired.tsv').open('w',encoding='ascii')as out:
        out.write('n K b passA lA tA marginA R0A passB lB tB marginB sampled\n')
        for key in sorted(selected):
            out.write(' '.join(map(str,(*key,*fst[key],*snd[key],int(key in sample))))+'\n')
    stats=dict(first=counts[2]+counts[3],second=counts[1]+counts[3],
               both=counts[3],first_only=counts[2],second_only=counts[1],
               hold_both=counts[0],held=len(union),total=count,neighbors=neighbor_changes,
               smallest=measure,probes=len(selected)-len(union),spot_seed=SEED,
               spot_count=len(sample),classification_sha256=sha256(flags).hexdigest())
    (folder/'coverage.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')
    return stats,union,sorted(selected),fst,snd

if __name__=='__main__':
    import sys
    directory=Path(sys.argv[1])
    report,*_=join(directory/'full-A.txt',directory/'full-B.txt',directory)
    print({k:v for k,v in report.items()if k!='smallest'})
