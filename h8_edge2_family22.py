"""Family22b: h8 upper edge finer: secant-seeded steps 2e-5 from 1.046956,
omegas coalescing (Krein?) 0.01367/0.01479. Bisect if unstable found."""
import json, os, sys, time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); NP=os.path.dirname(HERE)
sys.path.insert(0, os.path.join(NP,"family3"))
import atlas
recs=json.load(open(os.path.join(HERE,"h8_edge_family22.json")))
pts=[(r["mu"],np.array(r["u"])) for r in recs]
stable=recs[-1]; unstable=None
mu=stable["mu"]
while mu < 1.0485:
    mu_new=round(mu+0.00002,10)
    (m1,u1),(m2,u2)=pts[-2],pts[-1]
    useed=u2+(mu_new-m2)/(m2-m1)*(u2-u1)
    u3,diag,ok=atlas.newton(useed,mu_new)
    if not ok:
        print(f"mu={mu_new} newton FAIL, retry half step",flush=True)
        mu_new=round(mu+0.00001,10)
        useed=u2+(mu_new-m2)/(m2-m1)*(u2-u1)
        u3,diag,ok=atlas.newton(useed,mu_new)
        if not ok:
            print(f"mu={mu_new} newton FAIL again, stop",flush=True); break
    r=atlas.info(u3,mu_new,diag)
    print(f"mu={mu_new:.6f} maxlam={r['maxlam']:.9f} omega={r['omega']} clos={r['closure']:.2e}",flush=True)
    recs.append(r); pts.append((mu_new,u3)); mu=mu_new
    json.dump(recs,open(os.path.join(HERE,"h8_edge_family22.json"),"w"),indent=1)
    if r["stable"]: stable=r
    else: unstable=r; break
if unstable:
    lo,hi=stable,unstable
    for i in range(16):
        mid=(lo["mu"]+hi["mu"])/2
        f=(mid-lo["mu"])/(hi["mu"]-lo["mu"])
        useed=np.array(lo["u"])+f*(np.array(hi["u"])-np.array(lo["u"]))
        u3,diag,ok=atlas.newton(useed,mid)
        if not ok: print(f"bisect mu={mid} FAIL",flush=True); break
        r=atlas.info(u3,mid,diag)
        print(f"bisect mu={mid:.10f} maxlam={r['maxlam']:.9f} omega={r['omega']} stable={r['stable']}",flush=True)
        recs.append(r); json.dump(recs,open(os.path.join(HERE,"h8_edge_family22.json"),"w"),indent=1)
        if r["stable"]: lo=r
        else: hi=r
    print(f"BRACKET [{lo['mu']:.12f}, {hi['mu']:.12f}] type={atlas.classify(lo,hi)}",flush=True)
    print("parity stable side:",json.dumps(atlas.parity_at(np.array(lo['u']),lo['mu'])),flush=True)
print("ALL DONE")
