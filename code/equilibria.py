#!/usr/bin/env python3
"""Small-instance exact support/vertex enumerator (rational arithmetic).

Inputs U[theta][s][b], V[j][s][b], W[theta][j][s][b], pi[theta][j].
U/V are payoffs and W is surplus. All numeric primitives should be Fraction,
integer, or decimal string (float is accepted via its decimal representation).
Outputs exact minimum welfare over independent mixed ex-post equilibria.
This is deliberately exponential; intended for tiny instances and validation.
"""
from fractions import Fraction as F
from itertools import combinations,product
import json
from pathlib import Path

def frac(x):return x if isinstance(x,F) else F(str(x))
def subsets(n):
    return [v for k in range(1,n+1) for v in combinations(range(n),k)]
def solve(A,v):
    """Solve square rational linear system; return None if singular."""
    n=len(v); M=[[frac(x) for x in row]+[frac(y)] for row,y in zip(A,v)]
    for i in range(n):
        pivot=next((j for j in range(i,n) if M[j][i]),None)
        if pivot is None:return None
        M[i],M[pivot]=M[pivot],M[i];p=M[i][i]
        M[i]=[x/p for x in M[i]]
        for j in range(n):
            if j!=i:
                p=M[j][i];M[j]=[x-p*y for x,y in zip(M[j],M[i])]
    return tuple(row[-1] for row in M)
def vertices(support,ineq,n):
    """Vertices of simplex on support, subject to rows dot x >= 0."""
    d=len(support)
    rows=[tuple(frac(row[i]) for i in support) for row in ineq]
    rows.extend(tuple(F(i==j) for i in range(d)) for j in range(d))
    rows=list(dict.fromkeys(r for r in rows if any(r)))
    vs=set()
    for active in combinations(rows,d-1):
        x=solve([(1,)*d,*active],[1]+[0]*(d-1))
        if x is None or any(sum(c*y for c,y in zip(row,x))<0 for row in rows):continue
        full=[F(0)]*n
        for i,y in zip(support,x):full[i]=y
        vs.add(tuple(full))
    return sorted(vs)

def worst_equilibrium(U,V,W,pi,max_support_patterns=2_000_000):
    nt,nj=len(U),len(V);ns,nb=len(U[0]),len(U[0][0])
    n_patterns=(2**ns-1)**nt*(2**nb-1)**nj
    if n_patterns>max_support_patterns:raise ValueError(f"{n_patterns} patterns exceed explicit cutoff")
    U=[[[frac(x) for x in bs] for bs in ss] for ss in U]
    V=[[[frac(x) for x in bs] for bs in ss] for ss in V]
    minimum=None; witness=None; feasible=0
    for A in product(subsets(ns),repeat=nt):
        for B in product(subsets(nb),repeat=nj):
            X=[];Y=[]
            for t in range(nt):
                constraints=[[V[j][s][b]-V[j][s][bp] for s in range(ns)]
                             for j in range(nj) for b in B[j] for bp in range(nb)]
                vs=vertices(A[t],constraints,ns)
                if not vs:break
                X.append(vs)
            if len(X)!=nt:continue
            for j in range(nj):
                constraints=[[U[t][s][b]-U[t][sp][b] for b in range(nb)]
                             for t in range(nt) for s in A[t] for sp in range(ns)]
                vs=vertices(B[j],constraints,nb)
                if not vs:break
                Y.append(vs)
            if len(Y)!=nj:continue
            feasible+=1
            for ys in product(*Y):
                # For fixed buyer vector, seller minimizations separate by type.
                cost=lambda t,x:sum(frac(pi[t][j])*x[s]*ys[j][b]*frac(W[t][j][s][b])
                    for j in range(nj) for s in range(ns) for b in range(nb))
                xs=[min(X[t],key=lambda x:cost(t,x)) for t in range(nt)]
                value=sum(cost(t,x) for t,x in enumerate(xs))
                if minimum is None or value<minimum:
                    minimum=value;witness=(xs,ys)
    return {"value":minimum,"witness":witness,"patterns":n_patterns,"feasible_patterns":feasible}

def tests():
    # Matching pennies, only equilibrium is uniform mixing.
    U=[[[1,-1],[-1,1]]];V=[[[-1,1],[1,-1]]]
    W=[[[[0,2],[4,6]]]];pi=[[1]]
    out=worst_equilibrium(U,V,W,pi)
    assert out["value"]==3 and out["witness"][0][0]==(F(1,2),F(1,2))
    # Coordination game has bad equilibrium with welfare zero.
    U=[[[1,0],[0,2]]];V=U
    W=[[[[0,1],[1,4]]]]
    bad=worst_equilibrium(U,V,W,pi);assert bad["value"]==0
    return {"matching_pennies_worst":str(out["value"]),"coordination_worst":str(bad["value"]),
            "matching_pennies_patterns":out["patterns"],"matching_pennies_feasible":out["feasible_patterns"]}
if __name__=="__main__":
    result=tests();print(json.dumps(result,indent=2))
    (Path(__file__).resolve().parents[1]/"results"/"equilibrium_checks.json").write_text(json.dumps(result,indent=2)+"\n")
