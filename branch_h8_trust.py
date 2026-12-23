"""Family22c: h8 upper-edge daughter, trust-region continuation.
mu_c=1.0470318388 (+1 pitchfork, parity -0.99993 asymmetric).
Caps |dy|<=0.01, |dT|<=0.05, |dmu|<=3e-4; eps .005..0.11 secant predictor."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); NP = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(NP, "agy1-carbon"))
import branch_h5 as bh, tb2_local as tb

ITOL = 1e-12
edge = json.load(open(os.path.join(HERE, "h8_edge_family22.json")))
s = [r for r in edge if r["stable"]][-1]; mu0 = s["mu"]
u, diag, ok = tb.slice_newton(np.array(s["u"]), mu0, tol=1e-11, itol=ITOL)
prob = bh.BranchProblem(diag["y0"], diag["T"], mu0, itol=ITOL)
w, dT, sv = prob.extract_null_tangent()
print(f"== h8_upper mu_ref={mu0:.11f} T={diag['T']:.8f} sv_min={sv[-3:]}", flush=True)

def solve_tr(y, T, mu, eps, maxit=30):
    y = np.array(y, float); T = float(T); mu = float(mu)
    F, J, Phi, yT, dmin, st = prob.equations(y, T, mu, eps)
    lam = 1e-7
    for it in range(maxit):
        WF = prob.W @ F; nF = float(np.linalg.norm(WF))
        clos = float(np.linalg.norm(F[:12]))
        print(f"  eps={eps:g} it{it:02d} clos={clos:.3e} mu={mu:.11f} T={T:.9f} "
              f"dmin={dmin:.5f} lam={lam:.0e}", flush=True)
        if clos < 3e-10 and nF < 5e-10:
            return y, T, mu, Phi, dmin, clos, nF, True
        WJ = prob.W @ J
        col = np.maximum(np.linalg.norm(WJ, axis=0), 1e-8)
        improved = False
        for _ in range(20):
            A_aug = np.vstack([WJ, np.sqrt(lam) * np.diag(col)])
            b_aug = np.concatenate([-WF, np.zeros(14)])
            dz, *_ = np.linalg.lstsq(A_aug, b_aug, rcond=None)
            fac = max(np.linalg.norm(dz[:12]) / 0.01, abs(dz[12]) / 0.05,
                      abs(dz[13]) / 3e-4, 1.0)
            dz = dz / fac
            step = 1.0
            while step > 1e-4:
                yn, Tn, mun = y + step*dz[:12], T + step*dz[12], mu + step*dz[13]
                Fn, Jn, Phin, yTn, dminn, stn = prob.equations(yn, Tn, mun, eps)
                if stn == 0 and float(np.linalg.norm(prob.W @ Fn)) < nF:
                    break
                step *= 0.5
            else:
                lam = max(lam * 10.0, 1e-9); continue
            y, T, mu, F, J, Phi, dmin = yn, Tn, mun, Fn, Jn, Phin, dminn
            lam = max(lam * 0.25, 1e-13); improved = True; break
        if not improved:
            print(f"  floor: clos={clos:.3e}", flush=True)
            return y, T, mu, Phi, dmin, clos, nF, clos < 1e-6
    WF = prob.W @ F; nF = float(np.linalg.norm(WF)); clos = float(np.linalg.norm(F[:12]))
    return y, T, mu, Phi, dmin, clos, nF, clos < 1e-6

recs = []
pts = [(0.0, prob.y_ref.copy(), prob.T_ref, mu0)]
for eps in [0.005, 0.01, 0.02, 0.04, 0.06, 0.08, 0.11]:
    if len(pts) >= 2:
        (e1, y1, T1, m1), (e2, y2, T2, m2) = pts[-2], pts[-1]
        f = (eps - e2) / (e2 - e1)
        y_seed, T_seed = y2 + f*(y2-y1), T2 + f*(T2-T1)
        mu_pred = mu0 + (m2 - mu0) * (eps/e2)**2 if e2 else mu0
    else:
        y_seed = prob.y_ref + eps*w; T_seed = prob.T_ref + eps*dT; mu_pred = mu0
    print(f"\n-- eps={eps:g} mu_pred={mu_pred:.11f}", flush=True)
    t0 = time.time()
    y, T, mu, Phi, dmin, clos, nF, ok2 = solve_tr(y_seed, T_seed, mu_pred, eps)
    rec = bh.analyze_orbit(prob, y, T, mu, Phi, dmin, clos, nF, eps, ok2, "h8_upper")
    rec["seconds"] = round(time.time()-t0, 1); rec["itol"] = ITOL
    rec["mu_pred_quadratic"] = float(mu_pred); rec["trust_region"] = True
    recs.append(rec)
    json.dump(recs, open(os.path.join(HERE, "h8_trust_family22.json"), "w"), indent=2)
    if clos > 1e-6 or abs(mu - mu_pred) > 0.002:
        print(f"STOP eps={eps:g} clos={clos:.2e} mu={mu:.8f} pred={mu_pred:.8f}", flush=True)
        break
    pts.append((eps, y, T, mu))
print("ALL DONE")
