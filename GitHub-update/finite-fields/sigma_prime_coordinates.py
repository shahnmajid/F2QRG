"""F9 sigma solver using two F3 coordinates and one modular sum per equation.

The reduced equations have prime-field coefficients and degree at most two.
Encode x=a+w*b, w^2=2, with independent 0<=a,b<3. Sums use enough
bits for their full integer value before reduction, so no bit-vector overflow
can change a finite-field equation.
"""
import time,math
import z3

def solutions(calc,metric,timeout=3000,seeds=()):
    assert calc.f.q==9
    start=time.monotonic();eqs,eliminated=calc.p.reduce_linear(calc.sigma_equations(metric))
    removed={i for i,_ in eliminated};free=[i for i in range(len(calc.paths)) if i not in removed]
    variables={i:(z3.BitVec(f'a{i}',2),z3.BitVec(f'b{i}',2)) for i in free}
    solver=z3.Solver()
    for a,b in variables.values():solver.add(z3.ULT(a,3),z3.ULT(b,3))
    for poly in eqs:
        terms=[[],[]]
        for mon,c in poly.items():
            assert c<3 and len(mon)<=2
            if not mon:terms[0].append((c,()))
            elif len(mon)==1:
                terms[0].append((c,(variables[mon[0]][0],)))
                terms[1].append((c,(variables[mon[0]][1],)))
            else:
                a,b=variables[mon[0]];u,v=variables[mon[1]]
                terms[0].extend([(c,(a,u)),((2*c)%3,(b,v))])
                terms[1].extend([(c,(a,v)),(c,(b,u))])
        for row in terms:
            bound=sum(c*2**len(xs) for c,xs in row)
            if not bound:continue
            width=max(2,bound.bit_length());value=z3.BitVecVal(0,width)
            for c,xs in row:
                term=z3.BitVecVal(c,width)
                for x in xs:term=term*z3.ZeroExt(width-2,x)
                value=value+term
            solver.add(z3.URem(value,3)==0)
    def exclude(values):
        solver.add(z3.Or([v!=values[i]//3 if j else v!=values[i]%3 for i,ab in variables.items() for j,v in enumerate(ab)]))
    for values in seeds:
        assert all(calc.p.evaluate(e,values)==0 for e in calc.sigma_equations(metric))
        exclude(values);yield values,'solution'
    while True:
        remaining=timeout-(time.monotonic()-start)
        if timeout and remaining<=0:yield None,'timeout';return
        if timeout:solver.set(timeout=max(1,int(remaining*1000)))
        answer=solver.check()
        if answer==z3.unsat:yield None,'complete';return
        if answer!=z3.sat:yield None,solver.reason_unknown();return
        m=solver.model();vals={i:m.eval(a,model_completion=True).as_long()+3*m.eval(b,model_completion=True).as_long() for i,(a,b) in variables.items()}
        for i,poly in reversed(eliminated):vals[i]=calc.p.evaluate(poly,vals)
        vals=[vals[i] for i in range(len(calc.paths))]
        assert all(calc.p.evaluate(e,vals)==0 for e in calc.sigma_equations(metric))
        exclude(vals);yield vals,'solution'
