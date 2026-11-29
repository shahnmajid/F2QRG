#!/usr/bin/env python3
"""Reproduce small counts and filtered quivers; --extended checks through eleven."""
import argparse,importlib.util,json,subprocess,sys,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from qlc_quiver_filter import select_quiver

def run(*args):
    subprocess.run([sys.executable,*map(str,args)],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)

def rows(path):return {r['n']:r for r in json.loads(Path(path).read_text())['rows']}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--extended',action='store_true');a=p.parse_args()
    upper=11 if a.extended else 9
    star=rows(ROOT/'data/eulerian-star-through10.json');star.update(rows(ROOT/'data/eulerian-star11.json'))
    full=rows(ROOT/'data/eulerian-full-through11.json')
    with tempfile.TemporaryDirectory(prefix='qlc-release-test-') as tmp:
        tmp=Path(tmp)
        for mode in ['star','full','all']:
            output=tmp/(mode+'.json')
            command=[ROOT/'eulerian-counts.py','--mode',mode,'--min-n',3,'--max-n',upper,'--workers',4,'--parts',128,'--output',output]
            run(*command)
            result=rows(output)
            for n,r in result.items():
                assert r['complete']
                assert r['eulerian_graphs']==star[n]['eulerian_graphs']
                assert r['both_graphs']==star[n]['both_graphs']
                if mode!='full':
                    assert r['histogram_dstar']==star[n]['histogram']
                    for key in ['star_sigma0_QLCs','star_sigma1_on_eulerian']:assert r[key]==star[n][key]
                if mode!='star':
                    assert r['histogram_d']==full[n]['histogram']
                    for key in ['sigma0_QLCs','sigma1_QLCs_on_eulerian','flat_QLCs_on_eulerian','flat_star_QLCs_on_eulerian']:assert r[key]==full[n][key]
                assert (r['all_graphs_totals'] is None)==(n%2==0)
            before=output.read_bytes();run(*command);assert before==output.read_bytes()
            incompatible=command.copy();incompatible[incompatible.index('--mode')+1]='full' if mode=='star' else 'star'
            failed=subprocess.run([sys.executable,*map(str,incompatible)],cwd=ROOT,capture_output=True)
            assert failed.returncode and output.read_bytes()==before
        # A short incomplete partition run can be resumed to the known n=10 count.
        checkpoint=tmp/'resume.json'
        command=[ROOT/'eulerian-counts.py','--mode','all','--min-n',10,'--max-n',10,'--parts',128,'--workers',2,'--output',checkpoint]
        run(*command,'--hours',0.0000001)
        assert not rows(checkpoint)[10]['complete']
        run(*command)
        assert rows(checkpoint)[10]['histogram_dstar']==star[10]['histogram']
        assert rows(checkpoint)[10]['histogram_d']==full[10]['histogram']
        allq=json.loads((ROOT/'qlc-qrg-quiver6.json').read_text())
        for kind in ('eulerian','co-eulerian'):
            output=tmp/(kind+'.json');run(ROOT/'qlc-qrg-quiver.py','--type',kind,'--out',output)
            actual=json.loads(output.read_text());expected=select_quiver(allq,kind)
            for key in ('nodes','clusters','arrows'):assert actual[key]==expected[key]
        # Check the user-facing report and catalogue commands.
        run(ROOT/'qlc-report.py','--raw',ROOT/'examples/qlc_raw6.jsonl','--max-n',6,'--qlc-only','--csv',tmp/'report.csv','--tex',tmp/'report.tex','--parametrize-alpha','--cyclic-cayley')
        run(ROOT/'qlc-cyclic-catalogue.py','--max-n',6,'--output',tmp/'cyclic.json')
        expected=[r for r in json.loads((ROOT/'data/qlc-cyclic-catalogue9.json').read_text()) if r['n']<=6]
        assert json.loads((tmp/'cyclic.json').read_text())==expected
        run(ROOT/'combine-eulerian-counts.py',ROOT/'data/eulerian-full-through11.json','--n',11,'--star-result',ROOT/'data/eulerian-star11.json','--output',tmp/'summary.json')
        summary=json.loads((tmp/'summary.json').read_text());assert summary['QLCs']==5283235 and summary['star_QLCs']==2703573
    print(f'PASS: modes through n={upper}, resume, mode mismatch rejection, both exact subquivers, reports, cyclic catalogue, and combining original run outputs.')
if __name__=='__main__':main()
