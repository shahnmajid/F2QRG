"""Induced Eulerian/co-Eulerian subquivers, retaining stable archive identifiers."""
from copy import deepcopy
from collections import Counter

def select_quiver(data, kind='both'):
    if kind not in ('both','eulerian','co-eulerian'): raise ValueError(kind)
    result=deepcopy(data)
    q={'eulerian':0,'co-eulerian':1}.get(kind)
    nodes=[n for n in data['nodes'] if q is None or n['q']==q]
    ids={n['id'] for n in nodes}; cids={n['cluster'] for n in nodes}
    arrows=[e for e in data['arrows'] if e['source'] in ids and e['target'] in ids]
    clusters=[c for c in data['clusters'] if c['id'] in cids]
    parent={i:i for i in ids}
    def find(i):
        while parent[i]!=i: parent[i]=parent[parent[i]];i=parent[i]
        return i
    for e in arrows:
        if e['isomorphism']: parent[find(e['source'])]=find(e['target'])
    summary=dict(graph_count=len({n['graph6'] for n in nodes}),nodes=len(nodes),clusters=len(clusters),
                 arrows=len(arrows),identities=sum(e['identity'] for e in arrows),
                 isomorphisms=sum(e['isomorphism'] for e in arrows),
                 nonisomorphisms=sum(not e['isomorphism'] for e in arrows),
                 qrg_isomorphism_classes=len({find(i) for i in ids}))
    lookup={n['id']:n['cluster'] for n in nodes}
    bundles=Counter((lookup[e['source']],lookup[e['target']]) for e in arrows if not e['isomorphism'])
    result.update(selection=kind,nodes=nodes,clusters=clusters,arrows=arrows,summary=summary,
        nonisomorphism_cluster_bundles=[dict(source=a,target=b,count=c) for (a,b),c in sorted(bundles.items())])
    return result
