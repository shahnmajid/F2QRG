"""Real directed metrics satisfying every necessary four-cycle equation.

The first arrow is normalized to 1. Remaining free arrow coordinates are
nonzero fixed-field values. Candidate IDs with a zero dependent coordinate
are discarded, without invoking the connection solver.
"""
import itertools


def square_rows(calc):
    p=calc.f.p;index={e:i for i,e in enumerate(calc.arrows)};rows=set()
    for a,b,c,d in itertools.permutations(range(calc.n),4):
        if all(e in index for e in ((a,b),(b,c),(c,d),(d,a))):
            row=[0]*len(index)
            for edge,sign in (((a,b),1),((d,a),1),((a,d),-1),((d,c),-1)):
                row[index[edge]]=(row[index[edge]]+sign)%p
            rows.add(tuple(row))
    return sorted(rows)


def metric_space(calc):
    if hasattr(calc,'_directed_metric_space'):return calc._directed_metric_space
    p=calc.f.p;m=len(calc.arrows);rows=[list(r) for r in square_rows(calc)];rank=0;pivots=[]
    # Reverse column order leaves the first arrow free: the constant vector
    # is a solution and its first coordinate is nonzero.
    for col in reversed(range(m)):
        pivot=next((i for i in range(rank,len(rows)) if rows[i][col]),None)
        if pivot is None:continue
        rows[rank],rows[pivot]=rows[pivot],rows[rank]
        scale=pow(rows[rank][col],-1,p);rows[rank]=[(x*scale)%p for x in rows[rank]]
        for i in range(len(rows)):
            if i!=rank and rows[i][col]:
                scale=rows[i][col];rows[i]=[(x-scale*y)%p for x,y in zip(rows[i],rows[rank])]
        pivots.append(col);rank+=1
    free=[i for i in range(m) if i not in pivots];assert free and free[0]==0
    dependent=[(col,[(j,(-rows[i][j])%p) for j in free if rows[i][j]]) for i,col in enumerate(pivots)]
    result=dict(free_columns=free,dependent_columns=dependent,normalised_candidates=(p-1)**(len(free)-1))
    calc._directed_metric_space=result
    return result


def decode_directed_metric(calc,metric_id):
    space=metric_space(calc);p=calc.f.p;values=[0]*len(calc.arrows);values[0]=1
    for j in space['free_columns'][1:]:
        metric_id,digit=divmod(metric_id,p-1);values[j]=digit+1
    if metric_id:raise ValueError('Metric candidate ID out of range')
    for j,terms in space['dependent_columns']:
        values[j]=sum(coef*values[k] for k,coef in terms)%p
        if values[j]==0:return None
    return dict(zip(calc.arrows,values))
