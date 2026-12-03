import sys
import numpy as np
from scipy.optimize import minimize
import mpmath as mp
import shape

for h in [int(a) for a in sys.argv[1:]] or [2, 3, 4, 5]:
    n = 2 * h + 2
    best = None
    rng = np.random.default_rng(1)
    for trial in range(60):
        x0 = np.sort(rng.uniform(0.05, 1.5, h))
        cons = [{"type": "eq", "fun": lambda b: float(shape.closure([mp.mpf(v) for v in b]))}]
        for j in range(h - 1):
            cons.append({"type": "ineq", "fun": lambda b, j=j: b[j + 1] - b[j]})
        cons.append({"type": "ineq", "fun": lambda b: b[0]})
        cons.append({"type": "ineq", "fun": lambda b: np.pi / 2 - b[-1]})
        r = minimize(lambda b: -float(shape.area([mp.mpf(v) for v in b])), x0, constraints=cons,
                     method="SLSQP", options={"ftol": 1e-15, "maxiter": 500})
        if r.success and (best is None or r.fun < best.fun):
            best = r
    print(n, -best.fun, list(best.x))
