"""Exact classification for a nonconstant source metric on K_n, n>=5.

The source-metric endpoint equations force either all u_xy=0 or all nonzero:
a zero propagates along every non-backtracking directed walk in K_n. The zero
branch forces constant source weights. In the nonzero branch the factorisation
in the proof of thm:ffdw applies without a star assumption. It gives
h_x=c/s_x^2, sum(s_x)=sum(s_x^2)=0, s_0=1 and c=h_0. These relations are both
necessary and sufficient. Alpha is zero in odd characteristic.

Return actual sigma and alpha data and verify every solution in the original
tensor equations. This does not impose star preservation or invertibility.
"""
import itertools,json,time,argparse
from pathlib import Path
from qlc_finite_fields import Field,Calculus,analyse_sigma

def classify(q,h):
    began=time.monotonic();f=Field(q);n=len(h)
    if n<5 or f.p==2 or len(set(h))<2 or 0 in h:
        raise ValueError('Requires n>=5, odd characteristic and nonconstant nonzero source weights')
    c=Calculus(n,list(itertools.combinations(range(n),2)),f);metric={e:h[e[0]] for e in c.arrows}
    roots=[[1]]+[[a for a in range(1,q) if f.mul[a][a]==f.mul[h[0]][f.inv[h[x]]]] for x in range(1,n)]
    families=[];parameters=[];equations=c.sigma_equations(metric)
    for s in itertools.product(*roots):
        if f.total(s) or f.total(f.mul[a][a] for a in s):continue
        values=[]
        for x,y,z in c.paths:
            ratio=f.mul[s[y]][f.inv[s[z]]]
            values.append(f.neg[f.add[ratio][f.mul[ratio][ratio] if x==z else 0]])
        assert all(c.p.evaluate(e,values)==0 for e in equations)
        fam=analyse_sigma(c,metric,values)
        assert fam['alpha_dimension']==0
        parameters.append(s);families.append(fam)
    assert len({tuple(f['lambda']) for f in families})==len(families)
    return dict(field=q,n=n,source_weights=h,complete=True,status='complete',seconds=time.monotonic()-began,
                arrows=c.arrows,two_paths=c.paths,parameters=parameters,families=families,
                braidings=len(families),QLCs=sum(f['QLCs'] for f in families),star_QLCs=sum(f['star_QLCs'] for f in families),
                method='Exact nonconstant source-metric classification over the full field, with no star restriction; original tensor equations and alpha kernels verified')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--field',type=int,required=True);ap.add_argument('--weights',type=int,nargs='+',required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    r=classify(a.field,a.weights);a.output.write_text(json.dumps(r,indent=2)+'\n');print(json.dumps({k:v for k,v in r.items() if k not in ['families','arrows','two_paths','parameters']},indent=2))
