"""Build supporting-plane certificates using floating-point search."""

import json
import numpy as np
from scipy.optimize import minimize

SCALE = 10**12
D = 2**18
h = np.pi / 2
CASES = [
    ("1.2", 3),
    ("2", 3),
    ("4", 4),
    ("10", 5),
    ("20", 6),
    ("50", 7),
    ("70", 8),
    ("100", 9),
    ("200", 10),
]


def terms(k, u):
    c = h * (u[1:] + u[:-1])
    d = h * np.diff(u)

    def F(x):
        return np.arcsinh(k * np.sin(x))

    def G(x):
        return h * k * np.cos(x) / np.hypot(1, k * np.sin(x))

    val = np.sum(F(c) + F(d))
    grad = np.zeros(len(u))
    grad[:-1] += G(c) - G(d)
    grad[1:] += G(c) + G(d)
    return val, grad


def point(k, j, a, full):
    top = 1.0 if full else 1.0 - a

    def obj(x):
        v, g = terms(k, np.r_[0.0, x, a])
        return -v, -g[1:-1]

    x = 2 * np.arcsin(np.sqrt(np.arange(1, j) / j)) / np.pi * top
    if j > 1:
        order = np.diff(np.eye(j - 1), axis=0)
        cs = (
            ({"type": "ineq", "fun": lambda z: order @ z, "jac": lambda z: order},)
            if j > 2
            else ()
        )
        y = minimize(
            obj,
            x,
            jac=True,
            bounds=[(0.0, top)] * (j - 1),
            method="SLSQP",
            constraints=cs,
            options={"ftol": 1e-12, "maxiter": 200},
        )
        x = np.sort(y.x)
    return np.rint(np.r_[x, a] * SCALE).astype(int).tolist()


def bound(k, line, l, r, full=False):
    u = np.r_[0.0, np.array(line) / SCALE]
    v, g = terms(k, u)
    slope = max(np.cumsum(g[1:-1][::-1]), default=0.0)

    def end(a):
        val = v - np.dot(g, u) + g[-1] * a + max(slope, 0.0) * (1 if full else 1 - a)
        if not full:
            val += (np.arcsinh(k) - np.arcsinh(k * np.sin(h * (2 * a - 1)))) / 2
        return val / (len(line) + 1)

    return max(end(l), end(r))


def build(key, period):
    k = float(key)
    win = point(k, period - 1, 1.0, True)
    target = terms(k, np.r_[0.0, np.array(win) / SCALE])[0] / period
    H = np.arcsinh(k)
    stop = 1 + int((k - H / 2) / (target - H))
    blocks = []
    for j in range(1, stop):
        full = point(k, j, 1.0, True)
        if j != period - 1 and bound(k, full, 1.0, 1.0, True) >= target:
            raise ArithmeticError(
                ("full", k, j, full, target, bound(k, full, 1.0, 1.0, True))
            )
        cells = []

        def add(l, r):
            line = point(k, j, (l + r) / (2 * D), False)
            cap = bound(k, line, l / D, r / D)
            if cap < target - 1e-9:
                cells.append([r, line])
            elif r - l < 2:
                raise ArithmeticError(("nonfull", k, j, l, r, cap, target))
            else:
                mid = (l + r) // 2
                add(l, mid)
                add(mid, r)

        add(D // 2, D)
        blocks.append([full, cells])
    print(
        key,
        period,
        "length bound",
        stop,
        "planes",
        sum(1 + len(cells) for full, cells in blocks),
        flush=True,
    )
    return blocks


if __name__ == "__main__":
    with open("planes.json", "w") as out:
        json.dump({k: build(k, p) for k, p in CASES}, out, separators=(",", ":"))
