"""Independent high-precision stationarity and crossing checks."""

import json
import mpmath as mp


def branch(s, j):
    k = mp.exp(s)
    h = mp.pi / 2

    def f(x):
        return mp.asinh(k * mp.sin(x))

    def g(x):
        return k * mp.cos(x) / mp.sqrt(1 + (k * mp.sin(x)) ** 2)

    def d(x):
        return (
            -k * (1 + k * k) * mp.sin(x) / (1 + (k * mp.sin(x)) ** 2) ** mp.mpf("1.5")
        )

    if j == 1:
        a = mp.asin(mp.sqrt(1 + k * k) / (k * mp.sqrt(3)))
        z = [f(a), f(h), f(2 * a - h)]

        def average(X):
            return X[0] + (X[1] - X[2]) / 4

    else:
        u = [mp.asin(mp.sqrt(mp.mpf(i) / j)) for i in range(j + 1)]
        for _ in range(30):
            M = mp.matrix(j - 1)
            b = mp.matrix(j - 1, 1)
            for i in range(1, j):
                l, c, r = u[i - 1 : i + 2]
                b[i - 1] = g(l + c) + g(c - l) + g(c + r) - g(r - c)
                M[i - 1, i - 1] = d(l + c) + d(c - l) + d(c + r) + d(r - c)
                if i < j - 1:
                    M[i - 1, i] = M[i, i - 1] = d(c + r) - d(r - c)
            if mp.norm(b) < mp.sqrt(mp.eps):
                break
            dx = mp.lu_solve(M, -b)
            for i in range(1, j):
                u[i] += dx[i - 1]
        else:
            raise ArithmeticError("stationarity")
        if any(a >= b for a, b in zip(u, u[1:])):
            raise ArithmeticError("order")
        z = [f(b + sgn * a) for a, b in zip(u, u[1:]) for sgn in (-1, 1)]

        def average(X):
            return mp.fsum(X) / (j + 1)

    return average(z), average([mp.tanh(x) for x in z])


def cross(l, r, j, digits):
    with mp.workdps(digits):
        s = mp.mpf(l + r) / 2000000
        for _ in range(20):
            v, d = branch(s, j)
            w, e = branch(s, j + 1)
            if abs(v - w) < mp.sqrt(mp.eps):
                break
            s -= (v - w) / (d - e)
        else:
            raise ArithmeticError("root")
        if not l < s * 1000000 < r:
            raise ArithmeticError("location")
        return s


if __name__ == "__main__":
    mp.mp.dps = 80
    with open("panels.json") as stream:
        data = json.load(stream)
    l = 0
    for r, j, _, _, transition in data:
        if transition:
            a = cross(l, r, j, 50)
            b = cross(l, r, j, 80)
            if abs(a - b) > mp.mpf("1e-20"):
                raise ArithmeticError("precision")
            print(j, "log k", mp.nstr(b, 22), "k", mp.nstr(mp.exp(b), 22))
        l = r
