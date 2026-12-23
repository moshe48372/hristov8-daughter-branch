"""Family22: reproduce h15 HP seed stability at different prec/order/theta
(384/56/0.035 vs 320/50/0.04), eps 0.006 + 0.0075, same seeds."""
import json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "family4"))
import mpmath as mp
from hp import reduced_monodromy, stability_indices
mp.mp.dps = 80
HERE = os.path.dirname(os.path.abspath(__file__))
recs_in = json.load(open(os.path.join(HERE, "h8_fine_family22.json")))
prev = {r["eps"]: r for r in json.load(open(os.path.join(HERE, "h8_hp_seed_family22.json")))}
out = []
for eps_target in [0.04, 0.08]:
    seed = [r for r in recs_in if r["eps"] == eps_target][0]
    mu = mp.mpf(repr(seed["mu"])); T = mp.mpf(repr(seed["T"]))
    y = [mp.mpf(repr(v)) for v in seed["y0"]]
    t0 = time.time()
    Mred, res, resid, _ = reduced_monodromy(y, mu, T=T, prec=384, order=56, theta="0.035")
    si = stability_indices(Mred)
    clos = mp.sqrt(sum((res["yT"][i]-y[i])**2 for i in range(12)))
    mp_prev = mp.mpf(prev[eps_target]["margin_plus"]); mm_prev = mp.mpf(prev[eps_target]["margin_minus"])
    mp_new = 2-abs(si["s_plus"]); mm_new = 2-abs(si["s_minus"])
    rec = dict(eps=eps_target, mu=mp.nstr(mu,40), T=mp.nstr(T,40),
        closure_at_seed=mp.nstr(clos,10), dmin=res["dmin"], red_resid=mp.nstr(resid,10),
        s_plus=mp.nstr(si["s_plus"],30), s_minus=mp.nstr(si["s_minus"],30),
        det_minus_1=mp.nstr(si["det"]-1,10),
        margin_plus=mp.nstr(mp_new,15), margin_minus=mp.nstr(mm_new,15),
        margin_plus_rel_diff=mp.nstr(abs(mp_new-mp_prev)/mp_prev,6),
        margin_minus_rel_diff=mp.nstr(abs(mm_new-mm_prev)/mm_prev,6),
        secs=round(time.time()-t0,1))
    print(f"eps={eps_target} clos={rec['closure_at_seed']} margins {rec['margin_plus']}/{rec['margin_minus']} reldiff {rec['margin_plus_rel_diff']}/{rec['margin_minus_rel_diff']} det-1={rec['det_minus_1']} {rec['secs']}s", flush=True)
    out.append(rec)
    json.dump(out, open(os.path.join(HERE,"h8_hp_reproduce_family22.json"),"w"), indent=1)
print("ALL DONE")
