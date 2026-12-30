import numpy as np
from scipy.optimize import minimize

h = np.pi / 2


def fsolve(k, n, bound):
    def fun(u):
        v = np.roll(u, -1)
        f = lambda x: np.arcsinh(k * np.sin(x))
        g = lambda x: k * np.cos(x) / np.hypot(1, k * np.sin(x))
        val = np.sum(f(u + v) + f(v - u))
        grad = g(u + v) - g(v - u) + np.roll(g(u + v) + g(v - u), 1)
        return -val, -grad

    bounds = [(0, h)] * n
    if bound:
        bounds[0] = (0, 0)
        bounds[-1] = (h, h)
    vals = []
    rng = np.random.default_rng(793)
    for x0 in [np.linspace(0, h, n)] + list(rng.uniform(0, h, (50, n))):
        sol = minimize(
            fun,
            x0,
            bounds=bounds,
            jac=True,
            method="L-BFGS-B",
            options=dict(ftol=1e-12, maxiter=300),
        )
        vals.append(sol)
    best = min(vals, key=lambda it: it.fun)
    return -best.fun / n - np.arcsinh(k), np.round(best.x / h, 4)


if __name__ == "__main__":
    tested = []
    print("n  k  unrestricted_excess  forced_zero_excess  residual")
    for n in range(3, 12):
        for k in (0.71, 0.73, 0.8, 0.9, 1, 1.03, 1.05, 1.1, 1.2, 1.4, 2, 3, 5, 10, 100):
            x, a = fsolve(k, n, False)
            y, b = fsolve(k, n, True)
            diff = x - max(y, 0.0)
            print(n, k, "%.12g %.12g %.12g" % (x, y, diff), flush=True)
            tested.append(diff)
    print("cases", len(tested), "largest positive residual", max([0.0] + tested))
