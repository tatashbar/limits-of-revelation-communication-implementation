#!/usr/bin/env python3
"""Reproduce the numerical tables, the figure and the finite examples of the paper
"The Limits of Revelation". The checks illustrate proved statements; they do not replace the proofs.
"""
import csv, json, math, pathlib, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import brentq, minimize_scalar, linprog
from scipy.special import xlogy
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42  # embed TrueType fonts, not Type 3
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
RESULTS.mkdir(exist_ok=True); FIGURES.mkdir(exist_ok=True)

def H(p):
    p = np.clip(p, 0, 1)
    return -(xlogy(p,p)+xlogy(1-p,1-p))/math.log(2)
def I(d): return float(H(d/2)-H(d)/2)
def Ip(p,d): return float(H(p*d)-p*H(d))
def C(d):
    if d<=0: return 0.
    if d>=1: return 1.
    return math.log1p(d*math.exp((1-d)*math.log1p(-d)/d))/math.log(2)
def dI(d):
    return .5*math.log2((2-d)/(1-d))
def inverse_I(y):
    if y<=0: return 0.
    if y>=1: return 1.
    return brentq(lambda d:I(d)-y,0.,1.,xtol=1e-14)
def frontier(lam):
    if lam<=0: return .5
    if lam>=1: return 1.
    cap=C(1-lam)
    return inverse_I(cap)/(2*cap)
def loose_bound(lam):
    if lam<=0: return .5
    if lam>=1: return 1.
    return (1-lam)/(2*I(1-lam))
def pure_lottery(lam): return max(.5,min(1.,lam))
def pure_det(lam): return .5 if lam<1 else 1.
def k_max(m,B):
    return max(k for k in range(m+1) if k+(max(1,k+(k<m))-1).bit_length()<=B)

def table(name,columns,rows):
    with (RESULTS/(name+".csv")).open("w",newline="") as f:
        w=csv.writer(f); w.writerow(columns); w.writerows(rows)

def latex_rows(name,rows):
    headers = {"frontier_rows": r"$\lambda$ & Pure deterministic & Pure lottery & Mixed optimum & Loose bound",
               "separation_rows": "$k$ & Total bits & Pure upper & Mixed lower & Gap"}
    with (RESULTS/(name+".tex")).open("w") as f:
        f.write(r"\begin{tabular}{rrrrr}"+"\n"+r"\toprule"+"\n")
        f.write(headers[name]+r" \\"+"\n"+r"\midrule"+"\n")
        for row in rows: f.write(" & ".join(map(str,row))+r" \\"+"\n")
        f.write(r"\bottomrule"+"\n"+r"\end{tabular}"+"\n")

def numeric_frontier():
    vals=[0,.01,.1,.25,.5,.75,.9,.99,1.]
    rows=[(l,pure_det(l),pure_lottery(l),frontier(l),loose_bound(l)) for l in vals]
    table("frontier",["lambda","pure_deterministic","pure_lottery","mixed_optimum","loose_bound"],rows)
    latex_rows("frontier_rows",[(f"{l:.2f}",*[f"{x:.5f}" for x in v]) for l,*v in rows])
    xs=np.linspace(0,1,501)
    plt.figure(figsize=(7.2,4))
    plt.plot(xs,[frontier(x) for x in xs],lw=2.8,color="#007f83",label="Mixed optimum (mixed reports, allocation lotteries)")
    plt.plot(xs,[pure_lottery(x) for x in xs],lw=2,color="#d27622",ls="--",label="Pure reports, allocation lotteries")
    plt.plot([0,1],[.5,.5],lw=1.5,color="#596579",ls=":",label="Pure reports, deterministic allocation")
    plt.scatter([1],[1],color="#596579",s=22,zorder=5)
    plt.xlabel(r"Relative incentive tolerance $\lambda=\varepsilon/\eta$")
    plt.ylabel(r"Normalized surplus $mV/(gq)$")
    plt.xlim(0,1);plt.ylim(.46,1.035); plt.grid(alpha=.2);plt.legend(loc="upper left",fontsize=8)
    plt.tight_layout();plt.savefig(FIGURES/"frontier.pdf");plt.close()
    # The grid is an illustration, not a proof over a continuum.
    worst=0.; arg=None; cap_err=0.; aux=0.; points=0
    for l in [.001,.01,.05,.1,.25,.5,.75,.9,.99,.999]:
        c=1-l;R=C(c);s=inverse_I(R);A=1/dI(s);D=s/R-A
        aux=max(aux,l*dI(s)-.5)
        p= minimize_scalar(lambda p:-Ip(p,c),bounds=(0,1),method="bounded")
        cap_err=max(cap_err,abs(-p.fun-R))
        for r in np.unique(np.r_[np.linspace(0,2,401),l,1,4,10]):
            t=max(0.,1-l/r) if r>0 else 0.
            ds=np.linspace(0,1,201)
            # vectorized entropy evaluation
            gap=A*(H(ds/2)-H(ds)/2)+D*C(t)-min(1.,r)*ds
            j=int(np.argmin(gap)); v=float(gap[j]); points+=len(ds)
            if v<worst:worst=v;arg=(l,float(r),float(ds[j]))
    assert worst>-1e-9 and aux<1e-9 and cap_err<1e-8
    return {"grid_points":points,"min_scalar_slack":worst,"argmin":arg,
            "max_capacity_formula_error":cap_err,"max_auxiliary_violation":aux}

def finite_examples():
    ks=[(m,int(math.log2(m))+1,k_max(m,int(math.log2(m))+1)) for m in [16,64,256,1024,1048576]]
    table("finite_strict",["m","budget","active_services","share_first_best"],[(m,b,k,k/m) for m,b,k in ks])
    # 32-service positive-cost zero-rent discontinuity; four groups, 3 disjoint pairs each.
    pair_probability=1-F(3,4)**3
    zero_num=4*2*pair_probability
    zero_gap=F(3,8)*(zero_num-F(k_max(32,13),2))/32
    bic_num=7*2*pair_probability
    bic_gap=F(3,8)*(bic_num-F(k_max(64,20),2))/64
    return {"pair_probability":str(pair_probability),"zero_rent_expected_certified":str(zero_num),
            "zero_rent_surplus_gap_lower":str(zero_gap),"bic_expected_certified":str(bic_num),
            "bic_surplus_gap_lower":str(bic_gap)}

# Same three-service primitives as the randomized robust example.
TYPES=[("L",F(1,5),[F(1,5)]*3),("A",F(3,10),[F(1),F(2),F(4)]),
       ("B",F(3,10),[F(11,10),F(4),F(4)]),("C",F(1,10),[F(4),F(2),F(4)]),
       ("H",F(1,10),[F(4)]*3)]
def robust_example():
    # Deterministic optimum of Proposition 7: formula (detcover) evaluated exactly at one representative of
    # every sign class of prices in (c_L, v] and every cover of at most four words that contains 000 and 111.
    options=[[F(3,10),F(1),F(21,20),F(11,10),F(3,2),F(3)],
             [F(3,10),F(2),F(5,2),F(3)],[F(1,2),F(3)]]
    best=F(-1); best_code=None;best_price=None
    for prices in itertools.product(*options):
        for n in range(3):
            for extras in itertools.combinations(range(1,7),n):
                codes=[0,7,*extras]
                val=F(0)
                for _,weight,cost in TYPES:
                    compat=[s for s in codes if all(c==p or bool(s>>j&1)==(c<p) for j,(c,p) in enumerate(zip(cost,prices)))]
                    if not compat:break
                    val+=min(sum(weight*(3-c)/3*((s>>j)&1) for j,c in enumerate(cost)) for s in compat)
                else:
                    if val>best:best,best_code,best_price=val,codes,prices
    # Lottery mechanism of Proposition 7: the guarantee is computed against truthful buyer reports,
    # which the proof shows are forced in every equilibrium; examples_all_equilibria.py enumerates all equilibria.
    msgs=[("0",[F(0)]*3,[F(0)]*3),("L",[F(1)]*3,[F(3,2),F(2),F(3,2)]),
          ("A",[F(1),F(1),F(0)],[F(3,2),F(2),F(0)]),
          ("B",[F(9,10),F(0),F(0)],[F(279,200),F(0),F(0)])]
    total=F(0); rows=[]
    for name,w,c in TYPES:
        u=lambda a,j:a[2][j]-c[j]*a[1][j]
        bests=[a for a in msgs if all(u(a,j)==max(u(b,j) for b in msgs) for j in range(3))]
        val=min(sum(w*(3-c[j])*a[1][j]/3 for j in range(3)) for a in bests)
        total+=val;rows.append((name,"|".join(a[0] for a in bests),float(val)))
    assert best==F(19,20) and total==F(1031,1000)
    table("robust_lottery_types",["type","simultaneous_best_reports","weighted_surplus"],rows)
    return {"deterministic_optimum":str(best),"attaining_codes":best_code,
            "attaining_prices":[str(p) for p in best_price],"lottery_guarantee":str(total)}

def mixed_separation():
    # General counting bound; K is the number of available intermediate seller messages.
    rows=[]
    for k in [254,510,1022,2046,4094]:
        m=k+1;a=(k+2).bit_length()-1;b=(m+k-1).bit_length();B=a+b
        for free_split in [False,True]:
            amax=B-(m-1).bit_length() if free_split else a
            K=2**amax-2
            H=(1+math.isqrt(1+8*K))//2
            N=k*(k-1)//2; G=min(N,K+2*H*(k-1))
            upper=F(14,100)+F(9,10)*(F(99,100)*F(G,N)+F(2,100))
            lower=F(1171,2000)
            rows.append((k,free_split,B,K,H,N,G,float(upper),float(lower),float(lower-upper)))
    table("mixed_separation",["k","free_split","total_bits","K","H","pairs","good_pair_bound","pure_upper","mixed_lower","gap"],rows)
    row=next(r for r in rows if r[0]==510 and r[1]);assert row[-1]>0
    latex_rows("separation_rows",[(k,B,f"{u:.5f}",f"{l:.5f}",f"{g:.5f}") for k,free,B,K,H,N,G,u,l,g in rows if free])
    return {"fixed_split_k254":next(r for r in rows if r[0]==254 and not r[1]),"free_split_k510":row}

def challenge_example():
    # Three-service mixed-reference example of Section 8: the interval of mixing probabilities alpha of type X
    # at which no buyer gains from a challenge, by two floating-point linear programs.
    # Compare both challenges to each of three truthful payoffs.
    # affine forms a*alpha+b
    truthful=[(0,1.1),(1,0),(-1,1)]
    challenges=[(2,-1),(-2,1)]
    A=[];b=[]
    for ac,bc in challenges:
        for at,bt in truthful:
            A.append([ac-at]);b.append(bt-bc)
    low=linprog([1],A_ub=A,b_ub=b,bounds=[(0,1)],method="highs")
    high=linprog([-1],A_ub=A,b_ub=b,bounds=[(0,1)],method="highs")
    assert low.success and high.success and abs(low.x[0]-1/3)<1e-10 and abs(high.x[0]-2/3)<1e-10
    # The worst equilibrium surplus with and without challenges (157/150 and 49/50) is computed
    # by enumerating all equilibria in examples_all_equilibria.py.
    return {"alpha_interval":[float(low.x[0]),float(high.x[0])]}

def conflict_graph(patterns):
    return [set(j for j,b in enumerate(patterns) if j!=i and any(x!=y and x is not None and y is not None for x,y in zip(a,b))) for i,a in enumerate(patterns)]
def coloring(adj,k):
    # DSATUR branching, exact feasibility for small graphs.
    n=len(adj); color=[-1]*n
    def rec():
        un=[i for i,x in enumerate(color) if x<0]
        if not un:return color[:]
        i=max(un,key=lambda j:(len({color[v] for v in adj[j] if color[v]>=0}),len(adj[j]),-j))
        used={color[v] for v in adj[i] if color[v]>=0}
        for c in range(min(k,1+max(color)+1)):
            if c not in used:
                color[i]=c
                ans=rec()
                if ans is not None:return ans
                color[i]=-1
        return None
    return rec()
def chromatic(adj):
    for k in range(1,len(adj)+1):
        if coloring(adj,k) is not None:return k
    return 0
def codebook(patterns,colors):
    ans=[]
    for c in range(max(colors)+1):
        ps=[p for p,i in zip(patterns,colors) if i==c]
        row=[]
        for col in zip(*ps):
            known={x for x in col if x is not None}
            assert len(known)<=1
            row.append(next(iter(known),0))
        ans.append(row)
    return ans
def hardness_instance(n,edges):
    # join input graph to K3, then add common 1,0 columns and extreme types.
    v=n+3
    join=list(edges)+list(itertools.combinations(range(n,v),2))+[(i,j) for i in range(n) for j in range(n,v)]
    patterns=[]
    for t in range(v):
        patterns.append([1,0]+[1 if t==i else 0 if t==j else None for i,j in join])
    m=len(patterns[0]);patterns+=[[1]*m,[0]*m]
    costs=[[1 if x==1 else 3 if x==0 else 2 for x in p] for p in patterns]
    return patterns,costs
def hardness_checks():
    tests=[("triangle",3,[(0,1),(1,2),(0,2)],True),("K4",4,list(itertools.combinations(range(4),2)),False),
           ("path",5,[(i,i+1) for i in range(4)],True),("cycle5",5,[(i,(i+1)%5) for i in range(5)],True)]
    rows=[]
    for name,n,e,yes in tests:
        p,cost=hardness_instance(n,e); adj=conflict_graph(p);k=chromatic(adj);feas=k<=8
        assert feas==yes
        cb=codebook(p,coloring(adj,k))
        assert len(cb)==k
        rows.append((name,n,len(p),len(p[0]),k,feas,1/(2*len(p)*len(p[0]))))
    table("hardness_examples",["graph","input_vertices","seller_types","services","chromatic_conflict","first_best_8_messages","loss_gap"],rows)
    return rows

def main():
    results={"frontier_checks":numeric_frontier(),"finite_examples":finite_examples(),
             "robust_lottery":robust_example(),"mixed_reference_separation":mixed_separation(),
             "challenge_example":challenge_example(),"hardness_examples":hardness_checks()}
    (RESULTS/"checks.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))
if __name__=="__main__":main()
