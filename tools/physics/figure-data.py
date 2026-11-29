"""Export the four panels of the scalar figure using lift-averaged observables."""
from pathlib import Path
import json
base=Path(__file__).parent
old=json.loads((base/'cumulative-moments-through9.json').read_text())['rows']
new={(r['cutoff'],r['beta']):r for r in json.loads((base/'lift-averaged-observable-through9.json').read_text())['rows']}
rows=[]
for r in old:
    b=new[r['cutoff'],r['beta']]
    assert abs(r['mean_binary']-b['mean'])<1e-12
    rows.append(dict(n=r['cutoff'],beta=r['beta'],mean_S_per_vertex=r['mean_S_per_vertex'],sd_S_per_vertex=r['sd_S_per_vertex'],mean_Scal=b['mean'],sd_Scal=b['sd_new']))
(base/'paper-scalar-figure.json').write_text(json.dumps(dict(scope='Cumulative connected Eulerian graphs 4<=|G|<=n; all star-preserving sigma0 connections; S_G(alpha)=0; lift average inside barScal before powers. The cutoff n is not the fixed graph order.',rows=rows),indent=2)+'\n')
print('Wrote paper-scalar-figure.json: 24 rows, four observables per row.')
