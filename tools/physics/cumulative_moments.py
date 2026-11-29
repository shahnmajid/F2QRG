"""Cutoff ensemble 4 <= |G| <= N, with the original graph weights.

The per-vertex Smith observable is S(G)/|G|, not S(G)/N.
Second moments are combined before taking standard deviations.
"""
import json
import math
from fractions import Fraction
from pathlib import Path

base=Path(__file__).parent
graphs=json.loads((base/'binary-scalar-moments-through9.json').read_text())['graphs']
result=[]
for beta in [0,.5,1,2]:
    for cutoff in range(4,10):
        bs=[r for r in graphs if 4<=r['n']<=cutoff]
        logs=[math.log(r['star_QLCs'])-beta*float(Fraction(r['S'])) for r in bs]
        offset=max(logs)
        w=[math.exp(log-offset) for log in logs]
        z=sum(w)
        def mix(means,seconds):
            mu=sum(a*v for a,v in zip(w,means))/z
            mu2=sum(a*v for a,v in zip(w,seconds))/z
            return mu,math.sqrt(max(0,mu2-mu*mu))
        mu,sd=mix([float(Fraction(r['mean_M'])) for r in bs],
                  [float(Fraction(r['mean_M2'])) for r in bs])
        acts=[float(Fraction(r['S'])) for r in bs]
        acts_per_vertex=[s/r['n'] for s,r in zip(acts,bs)]
        s_mu,s_sd=mix(acts,[s*s for s in acts])
        v_mu,v_sd=mix(acts_per_vertex,[s*s for s in acts_per_vertex])
        result.append(dict(cutoff=cutoff,beta=beta,log_Z=offset+math.log(z),
                           Z=math.exp(offset)*z,mean_binary=mu,sd_binary=sd,
                           mean_S=s_mu,sd_S=s_sd,mean_S_per_vertex=v_mu,sd_S_per_vertex=v_sd,
                           probability_largest_order=sum(a for a,r in zip(w,bs) if r['n']==cutoff)/z))
ground=[]
for cutoff in range(4,10):
    rows=[r for r in graphs if 4<=r['n']<=cutoff]
    minimum=min(Fraction(r['S']) for r in rows)
    rows=[r for r in rows if Fraction(r['S'])==minimum]
    count=sum(r['star_QLCs'] for r in rows)
    mu=sum(r['star_QLCs']*Fraction(r['mean_M']) for r in rows)/count
    mu2=sum(r['star_QLCs']*Fraction(r['mean_M2']) for r in rows)/count
    sm=sum(r['star_QLCs']*minimum/r['n'] for r in rows)/count
    sm2=sum(r['star_QLCs']*(minimum/r['n'])**2 for r in rows)/count
    ground.append(dict(cutoff=cutoff,minimum_S=str(minimum),graphs=len(rows),connections=count,
                       mean_binary=str(mu),variance_binary=str(mu2-mu*mu),
                       mean_S_per_vertex=str(sm),variance_S_per_vertex=str(sm2-sm*sm),
                       graph6=[r['graph6'] for r in rows]))
out=base/'cumulative-moments-through9.json'
out.write_text(json.dumps(dict(scope='Connected Eulerian graph isomorphism classes with 4<=|G|<=cutoff. Weights 2^dstar exp(-beta S). Binary scalar moments average uniformly over all star alpha and all star-compatible lifts conditional on G. Smith per-vertex observable is S(G)/|G|.',rows=result,beta_infinity=ground),indent=2)+'\n')
for r in result:
    print(r['beta'],r['cutoff'],'Z',round(r['Z'],6),'Smith/vertex',round(r['mean_S_per_vertex'],6),
          'binary',round(r['mean_binary'],6),'new-order fraction',round(r['probability_largest_order'],6))
