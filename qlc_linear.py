"""Classification-based enumeration over F2; no SAT solver required."""
import time

def kernel(rows,n):
    piv={}
    for row in rows:
        while row:
            i=row.bit_length()-1
            if i not in piv:piv[i]=row;break
            row^=piv[i]
    basis=[]
    for f in range(n):
        if f in piv:continue
        v=1<<f
        for i,row in sorted(piv.items()):
            if (row&v).bit_count()%2:v|=1<<i
        basis.append(v)
    return basis

def prepare(system):
    g=system.graph;N=[set(g.neighbors(x)) for x in range(g.n)]
    qs=[]
    if all(len(v)%2==0 for v in N):qs.append(0)
    if all(len(N[x]&N[z])%2==0 for x in range(g.n) for z in range(x+1,g.n)):qs.append(1)
    edges=list(system.alpha_var);idx={e:i for i,e in enumerate(edges)};branches=[];count=0
    for q in qs:
        rows=[]
        for x in range(g.n):
            for u in N[x]:
                for w in N[x]&N[u]:
                    row=(1<<idx[x,w])^(1<<idx[u,x])
                    if q:
                        for y in N[x]&N[w]:row^=1<<idx[y,x]
                    rows.append(row)
        count+=len(rows);branches.append((q,kernel(rows,len(edges))))
    system.linear_branches=branches
    system.equation_statistics={'equations':count,'linear_equations':count,'quadratic_equations':0,'maximum_degree':int(count>0)}

def solve(system,previous_solutions,solution_callback,progress_interval=0,max_models=0):
    started=time.monotonic();seen=set();total=0
    for r in previous_solutions:
        v=tuple(r['values'])
        if len(v)!=len(system.variable_names) or v in seen:raise ValueError('Invalid or duplicate prior assignment')
        system.validate_solution(v);seen.add(v);total+=1
    expected=sum(1<<len(b) for q,b in system.linear_branches)
    if total>expected:raise ValueError('Too many previous solutions')
    stop=False;edges=list(system.alpha_var)
    for q,basis in system.linear_branches:
        bits=0;last=0
        for i in range(1<<len(basis)):
            gray=i^(i>>1)
            if i:bits^=basis[(gray^last).bit_length()-1]
            last=gray
            values=[0]*len(system.variable_names)
            for (x,y,z),j in system.lambda_var.items():values[j]=q^int(x==z)
            for j,e in enumerate(edges):values[system.alpha_var[e]]=(bits>>j)&1
            if tuple(values) in seen:continue
            if max_models and total>=max_models:stop=True;break
            # Retain independent tensor checks and the original curvature analysis.
            invertible,zero=system.validate_solution(values);total+=1
            r={'type':'solution','graph6':system.graph.graph6(),'solution_number':total,'values':values,'true_variables':[v for v,b in zip(system.variable_names,values) if b],'invertible_sigma':invertible,'sigma_zero':zero}
            r.update(system.solution_analysis(values));solution_callback(r)
            if progress_interval and total%progress_interval==0:print(f'      {total:,} QLCs; linear enumeration',flush=True)
        if stop:break
    return dict(total=total,invertible=total,singular=0,zero_sigma=0,truncated=total<expected,elapsed_seconds_this_session=time.monotonic()-started)
