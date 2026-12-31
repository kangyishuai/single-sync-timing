"""Supplementary coverage of the joint pass region using exact rational powers."""
import hashlib,json,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit import need,spot
from reconcile import ledger

def examine(directory):
    directory=Path(directory)
    a=directory/'full-A.txt'
    b=directory/'full-B.txt'
    ref=Path(__file__).resolve().parent/'reference'
    checks=json.loads((ref/'digests.json').read_text())
    for f in (a,b):
        with f.open('rb') as s:
            need(hashlib.file_digest(s,'sha256').hexdigest()==checks[f.name],'rebuild audit ledgers')
    # For every n-band and pair of dyadic parameter bands, pick the
    # smallest certified A residual slack. All A passes are joint passes
    # in this ledger. This is checked again for every chosen key below.
    best={}
    for n,k,h,ok,l,t,g,r in ledger(a,8):
        if not ok:continue
        label=((n-81)//100,k.bit_length(),h.bit_length())
        row=(g,n,k,h,l,t,r)
        if label not in best or row<best[label]:best[label]=row
    chosen={(n,k,h):(1,l,t,g,r) for g,n,k,h,l,t,r in best.values()}
    peers={row[:3]:row[3:] for row in ledger(b,7) if row[:3] in chosen}
    need(set(chosen)==set(peers) and all(p[0]==1 for p in peers.values()),'joint passes required')
    print('Strata represented',len(chosen),flush=True)
    tests=spot(sorted(chosen),chosen,peers)
    need(tests==2*len(chosen),'stratified audit')
    print('Additional stratified checks',tests)
    print('Keys digest',hashlib.sha256(''.join('%d %d %d\n'%row for row in sorted(chosen)).encode('ascii')).hexdigest())

if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit('Pass the directory created with verify.py --audit-dir')
    examine(sys.argv[1])
