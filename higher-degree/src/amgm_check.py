# Random check of Lemma 6.3 (roadmap): for random configurations of k points on trace simplices, with log|Delta| the
# least value for which they are product-separated, the inequality of the lemma must fail for every p.  Run from
# higher-degree/: python3 src/amgm_check.py
import sys, math, numpy as np
sys.path.insert(0, 'src'); import amgm
rng = np.random.default_rng(7)
worst = -1e300
for trial in range(400):
    d = int(rng.integers(3, 33)); l = int(rng.integers(1, 7)); K = int(rng.integers(2, 12))
    # K random points on the trace-l simplex, concentrated near the centre (spread s), then theta = min normalised norm
    s = rng.choice([0.02, 0.1, 0.3, 1.0])
    X = (l / d) * np.exp(s * rng.standard_normal((K, d))); X = l * X / X.sum(axis=1, keepdims=True)
    theta = float(np.exp(np.min(np.sum(np.log(X), axis=1)) - d * math.log(l / d)))
    if theta <= 0 or theta > 1: continue
    logD = max(-np.sum(np.log(np.abs(X[a] - X[b]))) for a in range(K) for b in range(a + 1, K))  # smallest admissible log D
    for lp in np.linspace(-6, 10, 60):
        m = amgm.margin(K, math.exp(lp), d, l, logD, theta)
        worst = max(worst, m)
        if m > 0: print("VIOLATION", d, l, K, s, theta, logD, lp, m); sys.exit()
print("no violation in 400 random configurations; largest margin", worst)
