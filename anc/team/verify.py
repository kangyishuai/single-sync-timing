"""Build two filters and two direct recursions. Keep every unresolved key."""
import argparse,hashlib,json,os,sys,subprocess,tempfile
from pathlib import Path
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder))
from reconcile import join,need
from paired import verify_pair
from check_faults import run_faults
from audit import spot

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--audit-dir',type=Path,help='new directory for full ledgers and direct intervals')
    parser.add_argument('--middle-only',action='store_true')
    args=parser.parse_args()
    need(__debug__ and sys.version_info[:2]==(3,12),'use CPython 3.12 with assertions enabled')
    ref=folder/'reference';expected=json.loads((ref/'digests.json').read_text())
    other=folder.parent/'check2'
    with tempfile.TemporaryDirectory()as tmp:
        temp=Path(tmp).resolve()
        active=temp
        if args.audit_dir is not None:
            active=args.audit_dir.resolve()
            active.mkdir(mode=0o700,parents=False,exist_ok=False)
        env=dict(PATH=os.environ['PATH'],HOME=tmp,TMPDIR=tmp,LC_ALL='C')
        def run(*cmd,output=None):
            a=list(map(str,cmd))
            if output:
                with output.open('xb')as dest:
                    subprocess.run(a,stdout=dest,cwd=temp,check=True,env=env,timeout=600)
            else:
                return subprocess.check_output(a,cwd=temp,env=env,timeout=600,text=True,stderr=subprocess.STDOUT)
        for src,exe in [(folder/'interval.cpp','first'),(folder/'second.cpp','second'),
                        (folder/'direct.cpp','one'),(other/'verify.cpp','other')]:
            run('c++','-std=c++17','-O2',src,'-o',exe)
        a=json.loads(run('./first','--self-test'))
        need(a['failed']==0 and a['status']=='passed'and a['passed']==32,'first internal tests')
        b=run('./second','--self-test')
        need('35 checks, 0 failed' in b,'second internal tests')
        need('118/118' in run(sys.executable,'-IB',other/'test_small.py','./other'),'exact small instances')
        faults=temp/'faults';faults.mkdir()
        run_faults(faults)
        A=active/'full-A.txt';B=active/'full-B.txt'
        run('./first','--ledger',output=A)
        run('./second',output=B)
        stats,held,selected,ma,mb=join(A,B,active)
        need(stats['total']==2704699 and stats['held']==2506 and stats['hold_both']==2021,'domain or union')
        need(stats['first_only']==0 and stats['second_only']==485 and stats['both']==2702193,'paired classification')
        print('Full coverage:',stats['total'],'both excluded:',stats['both'],'direct union:',len(held),flush=True)
        checks=spot(selected,ma,mb)
        need(checks==817 and len(selected)==2672,'independent rational-power checks')
        print('Independent rational-power checks:',checks,flush=True)
        verify_pair(active,temp/'one',temp/'other',held,selected)
        required={'full-A.txt','full-B.txt','neighbors.tsv','paired.tsv','coverage.json',
                  'direct-A.tsv','direct-B.tsv','direct-input.tsv'}
        need(set(expected)==required,'reference manifest')
        for name in sorted(required):
            with (active/name).open('rb')as f:
                need(hashlib.file_digest(f,'sha256').hexdigest()==expected[name],name+' digest')
            if name in ('paired.tsv','coverage.json','direct-A.tsv','direct-B.tsv'):
                need((active/name).read_bytes()==(ref/name).read_bytes(),name+' comparison')
        if not args.middle_only:
            for name in ('short','long'):
                obj=json.loads(run(sys.executable,'-IB',folder/(name+'.py')))
                if name=='long':
                    need(obj['unresolved']==0 and obj['intervals']==2160 and obj['bins']==120,'large budgets')
                else:
                    need([r[0] for r in obj]==list(range(3,30)),'short labels')
                    need(all(r[1]>0 for r in obj)and sum(r[1]for r in obj)==154367,'short boxes')
                print(name,'verified',flush=True)
        print('Arithmetic checks completed.',flush=True)
if __name__=='__main__':main()
