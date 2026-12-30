"""Reconstruct the trial bonds and diagonalize the full heat-bath chain."""

import json
import mpmath as mp
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

CELLS = [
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


def bonds(k, line):
    # Solve the local determinant at equality in the original variables.
    x = [mp.mpf(1)] + [mp.cospi(mp.mpf(t) / 10**12) for t in line]
    u = [mp.mpf(0)] + [mp.pi * t / (2 * 10**12) for t in line]
    out = []
    for a, b, s, t in zip(x, x[1:], u, u[1:]):
        z = k * k * (a - b)
        T = (z + mp.sqrt(z * z + 4 * (1 + k * k * (1 - a * b)))) / 2
        c = mp.acosh(T)
        check = mp.asinh(k * mp.sin(s + t)) + mp.asinh(k * mp.sin(t - s))
        if abs(c - check) > mp.mpf("1e-45"):
            raise ArithmeticError("bond reconstruction")
        out.append(c / 2)
    return out + [mp.mpf(0)]


def gap(js):
    # Symmetric similarity transform using detailed balance.
    n = len(js)
    rows = []
    cols = []
    data = []
    for tag in range(1 << n):
        x = [1 if tag & (1 << i) else -1 for i in range(n)]
        total = 0.0
        for i in range(n):
            field = js[i - 1] * x[i - 1] + js[i] * x[(i + 1) % n]
            rate = 1 / (1 + np.exp(2 * x[i] * field))
            total += rate
            rows.append(tag)
            cols.append(tag ^ (1 << i))
            data.append(-1 / (2 * np.cosh(field)))
        rows.append(tag)
        cols.append(tag)
        data.append(total)
    L = coo_matrix((data, (rows, cols)), shape=(1 << n, 1 << n)).tocsr()
    if n <= 7:
        return np.linalg.eigvalsh(L.toarray())[:2]
    v0 = np.random.default_rng(11).standard_normal(1 << n)
    return np.sort(
        eigsh(L, k=2, which="SA", v0=v0, return_eigenvectors=False, tol=1e-13)
    )


def run(key, js):
    k = float(key)
    target = 1 - k / np.hypot(1, k)
    zero, val = gap(list(map(float, js)))
    print(
        "k",
        key,
        "size",
        len(js),
        "mean",
        mp.nstr(2 * sum(js) / len(js), 17),
        "target and full gap",
        format(target, ".14g"),
        format(val, ".14g"),
    )
    if abs(zero) > 2e-10 or abs(val - target) > 2e-10:
        raise ArithmeticError("spectrum")


if __name__ == "__main__":
    with open("planes.json") as f:
        data = json.load(f)
    mp.mp.dps = 70
    for key, p in CELLS:
        run(key, bonds(mp.mpf(key), data[key][p - 2][0]))
    for key in (".5", ".8", "1", "2"):
        k = mp.mpf(key)
        H = mp.asinh(k)
        run(key, [H / 2] * 5)
        if k > mp.sqrt(0.5):
            a = mp.asin(mp.sqrt(1 + k * k) / (mp.sqrt(3) * k))
            b = mp.asinh(k * mp.sin(a))
            c = (H - mp.asinh(k * mp.sin(2 * a - mp.pi / 2))) / 2
            run(key, [b, c, b, 0])
