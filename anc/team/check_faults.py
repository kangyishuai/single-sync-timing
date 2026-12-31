"""Small disposable ledgers for adversarial coverage and sign checks."""
from pathlib import Path
from reconcile import join,need
import audit

def run_faults(folder):
    # A tiny n=81 example uses fictitious decisions, never as evidence of a bound.
    keys=[(81,k,b)for k in range(3,28)for b in range(3,81//k+1)]
    aa=['%d %d %d 1 1 1 1 1\n'%k for k in keys]
    bb=['%d %d %d 1 1 1 1\n'%k for k in reversed(keys)]
    A=folder/'fakeA';B=folder/'fakeB'
    def combine(a,b):
        A.write_text(''.join(a));B.write_text(''.join(b))
        return join(A,B,folder,81,81)
    def reject(a,b):
        try:combine(a,b)
        except (ArithmeticError,ValueError):return
        raise ArithmeticError('adversarial ledger accepted')
    need(not combine(aa,bb)[1],'empty union test')
    # With only one passing screen the key is never removed.
    first=aa.copy();first[0]='81 3 3 0 -1 -1 0 0\n'
    second=bb.copy();second[-1]='81 3 3 0 -1 -1 0\n'
    for a,b in [(first,bb),(aa,second),(first,second)]:
        need(combine(a,b)[1]==[(81,3,3)],'must retain every one-sided hold')
    for bad in [aa[:-1],[aa[1]]+aa[1:],['80 3 3 1 1 1 1 1\n']+aa[1:],
                ['81 3 3 1 1 1 1 -10\n']+aa[1:],['81 3 3 1 1 1 0 1\n']+aa[1:],
                ['81 3 3 1 1 1\n']+aa[1:]]:
        reject(bad,bb)
    for bad in [bb[:-1],bb[:-1]+[bb[1]],bb[:-1]+['81 3 3 1 2 1 1\n'],
                bb[:-1]+['81 3 3 1 1 1 0\n'],bb[:-1]+['81 3 3 1 1 1 1']]:
        reject(aa,bad)
    audit.self_check()
    print('Coverage, one-sided union, sign, equality and malformed-input tests passed.',flush=True)
