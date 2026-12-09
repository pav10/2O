Numerical exploration (not rigorous) of the downspread bound in degree 9; see notes/degrees6-7.pdf, end of §9.

* `downspread_explore.py SEED N`: maximise nu = Var(theta), theta in R^9, subject to necessary conditions for a
  shortest vector x1 with Z[x1] in O_K: budget-cost for the rungs of P(x1), deg P <= 3; Var(P(x1)) >= nu;
  |Res(f, Q)| >= 1 for monic Q of degree <= 4 with small coefficients; disc(x1) > 14^9.  Result: nu ~ 6.0.
* `downspread_explore_modeX.py`: the same with the mode-X rung condition tau_+- >= min(3nu/2, nu+3/4).
  Result: nu ~ 4.5.
* `realize_shapes.py`: integer polynomials near the extremal shape; e.g. the monogenic field
  x^9-4x^8-17x^7+67x^6-25x^5-72x^4+37x^3+21x^2-7x-2 has nu(K) = Var(x1) = 5.358 (x1 shortest), and is
  excluded only by the square dichotomy at the rung x1+5 (mode YL).
