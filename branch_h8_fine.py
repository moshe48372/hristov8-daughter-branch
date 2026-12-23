"""Family22d: h8 daughter fine eps scan around stable eps=0.01.
eps .0075,.0125,.015,.0175,.02,.025,.03 secant from existing pts."""
import json, os, sys, time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); NP=os.path.dirname(HERE)
sys.path.insert(0, os.path.join(NP,"agy1-carbon"))
import branch_h5 as bh, tb2_local as tb
ITOL=1e-12
edge=json.load(open(os.path.join(HERE,"h8_edge_family22.json")))
s=[r for r in edge if r["stable"]][-1]; mu0=s["mu"]
u,diag,ok=tb.slice_newton(np.array(s["u"]),mu0,tol=1e-11,itol=ITOL)
prob=bh.BranchProblem(diag["y0"],diag["T"],mu0,itol=ITOL)
w,dT,sv=prob.extract_null_tangent()
src=open(os.path.join(HERE,"branch_h8_trust.py")).read()
exec(src[src.index("def solve_tr"):src.index("recs = []")])
prev=json.load(open(os.path.join(HERE,"h8_trust_family22.json")))
fine=json.load(open(os.path.join(HERE,"h8_fine_family22.json"))); pts=[(0.0,prob.y_ref.copy(),prob.T_ref,mu0)]+[(r["eps"],np.array(r["y0"]),r["T"],r["mu"]) for r in fine]
recs=list(fine)
for eps in [0.07,0.08,0.09,0.10,0.11,0.13,0.15]:
    pts_sorted=sorted(pts)
    # secant from two nearest pts below/around
    below=[p for p in pts_sorted if p[0]<eps]
    (e1,y1,T1,m1),(e2,y2,T2,m2)=below[-2],below[-1]
    f=(eps-e2)/(e2-e1)
    y_seed,T_seed=y2+f*(y2-y1),T2+f*(T2-T1)
    mu_pred=mu0+(m2-mu0)*(eps/e2)**2
    print(f"\n-- eps={eps:g} mu_pred={mu_pred:.11f}",flush=True)
    t0=time.time()
    y,T,mu,Phi,dmin,clos,nF,ok2=solve_tr(y_seed,T_seed,mu_pred,eps)
    rec=bh.analyze_orbit(prob,y,T,mu,Phi,dmin,clos,nF,eps,ok2,"h8_upper")
    rec["seconds"]=round(time.time()-t0,1); rec["itol"]=ITOL; rec["trust_region"]=True
    recs.append(rec); pts.append((eps,y,T,mu))
    json.dump(recs,open(os.path.join(HERE,"h8_fine_family22.json"),"w"),indent=2)
print("ALL DONE")
