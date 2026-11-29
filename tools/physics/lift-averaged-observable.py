"""Compare moments with a lift-averaged observable to moments over lifts.

Keep the original graph/connection measure. For each (G, alpha) compute
m(G,alpha)=E_i[M(G,alpha,i)], then square m before the alpha/graph sum.
This does NOT square the graph-level average over alpha.
"""
from pathlib import Path
from fractions import Fraction
import json,math
from binary_scalar import adjacency,structure,scalar_forms,moments

base=Path(__file__).parent
original=json.loads((base/'binary-scalar-moments-through9.json').read_text())['graphs']
graphs=[]
connections=0
for r in original:
    n=r['n']
    if n<4: continue
    N=adjacency(r['graph6'].encode(),n)
    ns,ci,lift,nfree=structure(N)
    first=second=joint_second=Fraction(0)
    count=2**r['dstar']
    for a in range(count):
        m,m2=moments(scalar_forms(ns,ci,lift,a))
        # Independently: at a vertex the scalar is fair iff at least one
        # incident triangle component has been selected by alpha.
        active={v for edge,c in ci.items() if (a>>c)&1 for v in edge}
        assert m==Fraction(len(active),2*n)
        assert m*m<=m2
        first+=m;second+=m*m;joint_second+=m2
    assert first/count==Fraction(r['mean_M'])
    assert joint_second/count==Fraction(r['mean_M2'])
    graphs.append(dict(r,mean_averaged_squared=str(second/count),
                       mean_lift_variance=str((joint_second-second)/count)))
    connections+=count
rows=[]
for beta in [0,.5,1,2]:
    for cutoff in range(4,10):
        selected=[r for r in graphs if r['n']<=cutoff]
        logs=[math.log(r['star_QLCs'])-beta*float(Fraction(r['S'])) for r in selected]
        offset=max(logs); weights=[math.exp(v-offset) for v in logs];z=sum(weights)
        def avg(key): return sum(w*float(Fraction(r[key])) for w,r in zip(weights,selected))/z
        mean=avg('mean_M'); old2=avg('mean_M2'); new2=avg('mean_averaged_squared')
        lost=avg('mean_lift_variance')
        assert abs(old2-new2-lost)<1e-12
        rows.append(dict(cutoff=cutoff,beta=beta,mean=mean,
                         sd_old=math.sqrt(max(0,old2-mean*mean)),
                         sd_new=math.sqrt(max(0,new2-mean*mean)),
                         mean_squared_old=old2,mean_squared_new=new2,
                         removed_variance=lost))
out=dict(scope='4<=|G|<=N connected Eulerian classes, sigma0, all star alpha, S_G(alpha)=0. Weights exp(-beta S) per connection. New observable averages over star lifts before taking powers. Old observable includes lift fluctuations.',
         checks=dict(graphs=len(graphs),connections=connections,exact_first_moments_match=True,
                     exact_old_second_moments_match=True,independent_active_vertex_formula=True),
         rows=rows,graphs=graphs)
(base/'lift-averaged-observable-through9.json').write_text(json.dumps(out,indent=2)+'\n')
print(out['checks'])
for r in rows:
    if r['cutoff']==9: print(r)
