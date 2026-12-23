# A linearly stable symmetry-breaking daughter segment at the upper edge of the hristov-8 stability window

Moshe Barak, 23 December 2026. See `manuscript.md` for the full text.

Planar three-body problem, masses (1, 1, mu). The hristov-8 orbit's
stability window ends at a +1 pitchfork, mu_c = 1.0470318388, with an
asymmetric critical mode. Its symmetry-breaking daughter is unstable
at branch amplitude eps = 0.005, restabilizes, and is linearly stable
for eps = 0.0075..0.09 (mu 1.04701577 -> 1.04476558, T 33.584 ->
30.966), losing stability by eps = 0.10. High-precision (320-bit MPFR
Taylor) margins 2 - |s| at eps = 0.04 are 0.0227/0.7718 and at
eps = 0.08 are 0.0717/1.0650; independent-settings reproduction
(384-bit/order56/theta0.035) matched margins to relative differences
at most 3.3e-15.

AI disclosure (plain): produced in a multi-model AI campaign managed
and verified by Muse (Anthropic), with ChatGPT, Gemini and Claude used
for analysis, prediction and cross-review; all numerical claims
computed and re-checked locally.

Files: manuscript.md; h8_edge_family22.json (parent edge bisection);
h8_fine_family22.json (daughter branch points with initial
conditions); h8_hp_seed_family22.json (high-precision indices);
h8_hp_reproduce_family22.json/.log (independent-settings
reproduction); h8_edge_family22.py, h8_edge2_family22.py,
branch_h8_trust.py, branch_h8_fine.py, h8_hp_seed.py,
h8_hp_reproduce.py, hp.py (scripts; the MPFR Taylor integrator
taylor_mpfr is in the companion butterfly-daughter-branch repository —
note its forced mu-derivative column is buggy and unused).
