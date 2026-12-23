"""Family22: hristov-8 upper edge: walk mu from finewalk2 last stable
(1.046856) in 0.0001 steps to instability, then bisect bracket."""
import json, os, sys, time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); NP=os.path.dirname(HERE)
sys.path.insert(0, os.path.join(NP,"family3"))
import atlas
A=json.load(open(os.path.join(NP,"family3","atlas_results.json")))
last=A["hristov-8"]["directions"]["up"]["finewalk2"][-1]
u=np.array(last["u"]); mu=last["mu"]
print(f"start mu={mu} omega={last['omega']}",flush=True)
recs=[last]; stable=last; unstable=None
while mu < 1.0493:
    mu_new=round(mu+0.0001,10); t0=time.time()
    u2,diag,ok=atlas.newton(u,mu_new)
    if not ok:
        print(f"mu={mu_new} newton FAIL",flush=True); break
    r=atlas.info(u2,mu_new,diag); r["seconds"]=round(time.time()-t0,1)
    print(f"mu={mu_new:.6f} maxlam={r['maxlam']:.9f} omega={r['omega']} clos={r['closure']:.2e} {r['seconds']}s",flush=True)
    recs.append(r); u,mu=u2,mu_new
    json.dump(recs,open(os.path.join(HERE,"h8_edge_family22.json"),"w"),indent=1)
    if r["stable"]: stable=r
    else: unstable=r; break
if unstable:
    lo,hi=stable,unstable
    for i in range(18):
        mid=(lo["mu"]+hi["mu"])/2
        # secant seed from bracket u's
        f=(mid-lo["mu"])/(hi["mu"]-lo["mu"])
        useed=np.array(lo["u"])+f*(np.array(hi["u"])-np.array(lo["u"]))
        u2,diag,ok=atlas.newton(useed,mid)
        if not ok: print(f"bisect mu={mid} FAIL",flush=True); break
        r=atlas.info(u2,mid,diag)
        print(f"bisect mu={mid:.10f} maxlam={r['maxlam']:.9f} omega={r['omega']} stable={r['stable']}",flush=True)
        recs.append(r); json.dump(recs,open(os.path.join(HERE,"h8_edge_family22.json"),"w"),indent=1)
        if r["stable"]: lo=r
        else: hi=r
    print(f"BRACKET [{lo['mu']:.12f}, {hi['mu']:.12f}] type={atlas.classify(lo,hi)}",flush=True)
    print("parity stable side:",json.dumps(atlas.parity_at(np.array(lo['u']),lo['mu'])),flush=True)
print("ALL DONE")
