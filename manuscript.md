# A linearly stable symmetry-breaking daughter segment at the upper edge of the hristov-8 stability window

**Moshe Barak** — 23 December 2026

*AI disclosure (plain): this result was produced in a multi-model AI
campaign managed and verified by Muse (Anthropic), with ChatGPT
(OpenAI), Gemini (Google) and Claude used for analysis, prediction and
cross-review. All numerical claims below were computed and re-checked
locally by the managing agent. The author takes responsibility for the
claims as stated.*

## Abstract

For the planar three-body problem with masses (1, 1, mu), the
hristov-8 periodic orbit of the Hristov et al. catalog is linearly
stable on a window of mu whose upper edge is a +1 (pitchfork)
bifurcation at mu_c = 1.0470318388 (bracket
[1.047031838623, 1.047031838928]), with an asymmetric critical
eigenvector (reversor parity -0.99993). We report the planar
symmetry-breaking daughter branch that bifurcates there. Parametrized
by a branch amplitude eps, the daughter is linearly unstable at
eps = 0.005 (largest nontrivial Floquet multiplier 1.0174), restabilizes,
and is **linearly stable for eps = 0.0075..0.09**, losing stability
again by eps = 0.10 (multiplier 2.159) as the larger Floquet frequency
approaches the period-doubling value 1/2. Along the stable segment mu
decreases from 1.04701577 to 1.04476558 and the period from
T = 33.584 to T = 30.966. High-precision re-integration (320-bit MPFR
Taylor, order 50) at eps = 0.04 and eps = 0.08 gives reduced-monodromy
stability indices (s_+, s_-) = (1.977295332632, 1.228189037950) and
(1.928263726107, -0.934963898353), i.e. margins 2 - |s| of
0.0227/0.7718 and 0.0717/1.0650 — orders of magnitude above every
numerical error indicator (closure at seed below 2.1e-8, determinant
1 to within 1.6e-7). Re-integration at independent settings (384-bit,
order 56, theta = 0.035) reproduced the margins to relative
differences of at most 3.3e-15 (eps=0.04: 1.2e-15 and 3.2e-16; eps=0.08: 2.6e-16 and 3.2e-15).

We do not claim the generic idea of a stable daughter orbit (known in
the spatial problem, Ozgen 2026). The claim is this planar, linearly
stable daughter segment at the hristov-8 upper-edge pitchfork, which
we could not find in the published catalogs and continuations we
checked (Section 5).

## 1. Introduction

Continuing catalogued equal-mass choreographies in the mass mu of the
third body, each family is linearly stable only inside a window of mu.
At the window edges a stability index typically crosses +2 (pitchfork,
possibly symmetry-breaking), -2 (period-doubling), or two indices
collide (Krein). For hristov-8 the upper edge is a +1 pitchfork with
an asymmetric critical mode, so a symmetry-breaking daughter branch
exists there; this note records that the daughter restabilizes and
carries a substantial linearly stable segment. Companion notes report
the analogous daughters of Butterfly I.5.A / hristov-5 (long stable
segment, DOI 10.5281/zenodo.25548496) and hristov-15 (very short
stable segment, DOI 10.5281/zenodo.25551932); the three together show
how strongly the stable range varies from family to family.

## 2. Parent edge

Masses (m1, m2, m3) = (1, 1, mu), planar, G = 1, zero total momentum,
center of mass at the origin. The parent was continued in the symmetric
slice; bisection on the largest nontrivial Floquet multiplier gives
the upper stability edge mu_c in [1.047031838623, 1.047031838928]. On
the stable side the small Floquet frequency tends to 0 (omega =
1.8e-5 at the bracket edge) while the second frequency stays at
omega = 0.01457, identifying a +1 bifurcation; the critical
eigenvector has reversor parity -0.99993, i.e. it is asymmetric. The
daughter preserves the t = 0 reflection symmetry (asymmetry measure
asym_R ~ 0 along the branch) and breaks the half-period spatiotemporal
symmetry (half-period moment-of-inertia defect growing from 0.039 at
eps = 0.0075 to 0.406 at eps = 0.09).

## 3. Daughter continuation

The daughter is parametrized by an amplitude
eps = (y0 - y_ref) . w, w the unit bifurcation tangent at the edge
point, with phase, rotation, center-of-mass, momentum and scale
gauges fixed explicitly. Unknowns (y0, T, mu) are solved by damped
Gauss–Newton with a tight trust region (per-iteration caps
|dy| <= 0.01, |dT| <= 0.05, |dmu| <= 3e-4), secant predictor in eps,
double precision, integrator tolerance 1e-12. Closure residuals are
at most 9.1e-10 on the converged points below.

| eps    | mu            | T          | max \|lambda\| | omega pair        | dmin     |
|--------|---------------|------------|----------------|-------------------|----------|
| 0.005  | 1.04702467168 | 33.66647289 | 1.017395071   | [0.02341822]      | 0.008716 |
| 0.0075 | 1.04701577411 | 33.58407612 | 1.000000040   | [0.00036518, 0.03081196] | 0.008458 |
| 0.01   | 1.04700336722 | 33.50189881 | 1.000000038   | [0.00394144, 0.0387926]  | 0.008205 |
| 0.02   | 1.04691912204 | 33.17531642 | 0.999999992   | [0.01157486, 0.07279918] | 0.007212 |
| 0.03   | 1.04678035820 | 32.85196190 | 1.000000021   | [0.01805264, 0.10817985] | 0.006262 |
| 0.04   | 1.04658775469 | 32.53159836 | 1.000000031   | [0.02400429, 0.14476069] | 0.005358 |
| 0.05   | 1.04634120563 | 32.21398219 | 0.999999992   | [0.02948389, 0.1831374]  | 0.004503 |
| 0.06   | 1.04603951627 | 31.89886036 | 1.000000083   | [0.0344687, 0.22445764]  | 0.003702 |
| 0.07   | 1.04567998582 | 31.58596621 | 1.000000029   | [0.03891335, 0.2708932]  | 0.002960 |
| 0.08   | 1.04525785398 | 31.27501396 | 0.999999997   | [0.04275596, 0.32741972]  | 0.002284 |
| 0.09   | 1.04476558457 | 30.96569291 | 1.000002112   | [0.04590849, 0.41378177]  | 0.001679 |
| 0.10   | 1.04419196349 | 30.65766298 | 2.158823287   | [0.04823662]      | 0.001152 |
| 0.11   | 1.04352101597 | 30.35055522 | 3.405616100   | [0.04952565]      | 0.000713 |

Reading: the branch leaves the pitchfork unstable (eps = 0.005),
restabilizes by eps = 0.0075 with the small frequency passing through
near zero, and remains stable while both frequencies grow; the larger
frequency reaches 0.414 at eps = 0.09 and the branch is strongly
unstable at eps = 0.10, consistent with a period-doubling loss between
eps = 0.09 and 0.10. mu(eps) decreases quadratically at small eps
(mu_c - mu ~ 0.285 eps^2). Points at eps >= 0.13 did not converge
(close approach dmin <= 1.3e-4) and are not claimed.

## 4. High-precision verification

Two stable points were re-integrated at their stored initial
conditions with a high-precision Taylor method (MPFR, 320-bit, order
50, theta = 0.04) including variational equations; stability indices
s_+, s_- are the traces of the two reduced 2x2 monodromy blocks
(stable iff both real with |s| < 2).

| eps  | closure at seed | s_+            | 2-\|s_+\| | s_-             | 2-\|s_-\| | det-1   |
|------|-----------------|----------------|-----------|-----------------|-----------|---------|
| 0.04 | 5.1652e-9       | 1.977295332632 | 0.022705  | 1.228189037950  | 0.771811  | 4.07e-8 |
| 0.08 | 2.0023e-8       | 1.928263726107 | 0.071736  | -0.934963898353 | 1.065036  | 1.59e-7 |

Re-integration at independent settings (384-bit, order 56,
theta = 0.035) reproduced the margins to relative differences of
at most 3.3e-15 (eps=0.04: 1.2e-15 and 3.2e-16; eps=0.08: 2.6e-16 and 3.2e-15) (h8_hp_reproduce_family22.json in the data archive).
This is numerical evidence at high precision, not an
interval-arithmetic certificate.

## 5. Relation to prior work

Checked on 2026-12-23; no prior hristov-8 daughter found:

- Ozgen (2026): 17 spatial linearly stable asymmetric orbits —
  different setting.
- Sonny (2026): equal-mass 35-orbit catalogue — no unequal-mass
  daughter.
- Li, Jing & Liao (2018): unequal masses only at
  m3 in {0.5, 0.75, 2, 4, 5, 8, 10}, symmetric slice only — absent by
  scope (mu ~ 1.045-1.047, daughter asymmetric).
- Li, Li & Liao (2021): one stable unequal-mass family (Moth-I word),
  0.001 mass grid — different family.
- threebodyorbits.com "New unequal-mass families" (2026): 42 unstable
  candidates plus a stable isola at mu ~ 0.612 — none is this daughter.
- Hristov, Hristova & Tanikawa (2025/2026): 971 stable equal-mass
  orbits — parent catalog, no daughter continuation.
- Fresh arXiv/Zenodo scan for a hristov-8 daughter: nothing found.

Residual risk: an unindexed continuation could contain this branch;
the claim is scoped accordingly.

## 6. Limitations

Numerical, not interval-certified. Segment endpoints are bracketed
only by the computed grid (unstable at eps = 0.005 and 0.10, stable at
0.0075..0.09); the restabilization and period-doubling points are not
located precisely. High-precision indices are evaluated at
double-precision seed points (closure below 2.1e-8), which is ample
given margins >= 0.0227.

## 7. Data and code availability

GitHub: https://github.com/moshe48372/hristov8-daughter-branch —
continuation/verification scripts and branch data
(h8_fine_family22.json with initial conditions,
h8_hp_seed_family22.json, h8_hp_reproduce_family22.json).
Zenodo: see the Zenodo record for this preprint (CC BY 4.0).

## References

- Suvakov, M. & Dmitrasinovic, V. (2013). Three classes of Newtonian
  three-body planar periodic orbits. Phys. Rev. Lett. 110, 114301.
- Hristov, I., Hristova, R. & Tanikawa, K. (2025). An extensive search
  for stable periodic orbits of the equal-mass zero angular momentum
  three-body problem. arXiv:2510.22802; New Astronomy 125, 102528
  (2026).
- Li, X., Jing, Y. & Liao, S. (2018). Over a thousand new periodic
  orbits of a planar three-body system with unequal masses. Publ.
  Astron. Soc. Japan 70, 64; arXiv:1709.04775.
- Li, X., Li, Y. & Liao, S. (2021). One family of 13315 stable periodic
  orbits of non-hierarchical unequal-mass triple systems. Sci. China
  Phys. Mech. Astron. 64, 219511. DOI 10.1007/s11433-020-1624-7.
- Ozgen, A. C. (2026). Linearly stable, fully asymmetric, spatial
  periodic orbits of the three-body problem. Zenodo.
- Barak, M. (2026). A linearly stable symmetry-breaking daughter
  branch at the lower edge of the Butterfly I.5.A stability window.
  Zenodo. DOI 10.5281/zenodo.25548496.
- Barak, M. (2026). A short linearly stable symmetry-breaking daughter
  segment at the lower edge of the hristov-15 stability window.
  Zenodo. DOI 10.5281/zenodo.25551932.
