"""Threshold interval and separate numerical diagnostics for Section 14."""

import mpmath as mp
import numpy as np


def require(condition):
    if not condition:
        raise ArithmeticError("odd-size diagnostic failed")


def constants():
    mp.mp.dps = 65
    k0 = 1 / mp.sqrt(2)
    mu = 1 / mp.sqrt(3)
    h = mp.pi / 2
    g = 16 * mp.sqrt(mp.mpf(2) / 3) / 81

    def cost(x):
        z = h - 2 * x
        r = (
            -k0
            * (1 + k0**2)
            * mp.sin(z)
            / (1 + k0**2 * mp.sin(z) ** 2) ** mp.mpf("1.5")
        )
        return mp.sqrt(abs((mu**2 - r**2) / (2 * mu)))

    I = mp.quad(cost, [0, h / 2, h])
    # Substitute t=|cos(2x)|. Use (2+t^2)^3-27 t^2=(1-t^2)^2(8+t^2).
    alt = mp.sqrt(mu / 2) * mp.quad(
        lambda t: mp.sqrt((1 - t**2) * (8 + t**2) / (2 + t**2) ** 3), [0, 1]
    )
    require(abs(I - alt) < mp.mpf("1e-50"))
    for power in (5, 10, 14):
        delta = mp.mpf(10) ** (-power)
        k = k0 + delta
        a = mp.asin(mp.sqrt((1 + k**2) / (3 * k**2)))

        def f(t):
            return mp.asinh(k * mp.sin(t))

        gain = (4 * f(a) - f(2 * a - h) - 3 * mp.asinh(k)) / (4 * delta**3)
        require(abs(gain - g) < 3 * delta)
    s = (4 * I**2 / g) ** (mp.mpf(1) / 3)
    print("I, g, threshold", *(mp.nstr(w, 15) for w in (I, g, s)))
    return float(mu), float(I), float(g), float(s)


def direct(n, mu, I, g, s):
    # Construct a path using the two alternating quadratic costs.
    h = np.pi / 2
    k = 1 / np.sqrt(2) + s * n ** (-2 / 3)
    a = np.arcsin(np.sqrt((1 + k**2) / (3 * k**2)))
    count = n // 8
    pairs = (n - 4 * count - 1) // 2
    grid = np.linspace(0, h, 131073)

    def weights(x):
        t = np.cos(2 * x)
        r = -3 * t / (2 + t**2) ** 1.5
        return (mu + r) / 2, (mu - r) / 2

    p, m = weights(grid)
    eta = n ** (-0.5)
    density = np.sqrt(2 * (p + eta) * (m + eta) / (mu + 2 * eta))
    coord = np.r_[0, np.cumsum(density[1:] + density[:-1])]
    x = np.interp(np.linspace(0, coord[-1], pairs + 1), coord, grid)
    p, m = weights(x[:-1])
    mid = x[:-1] + np.diff(x) * (m + eta) / (mu + 2 * eta)
    arc = np.empty(2 * pairs + 1)
    arc[::2] = x
    arc[1::2] = h - mid
    u = np.r_[np.tile([0, a, h - a, h], count), arc]
    require(len(u) == n)
    # Evaluate raw bonds via the hyperbolic determinant, without D or b.
    X = np.cos(2 * u)
    Y = np.roll(X, -1)
    w = k**2 * (X - Y) / 2
    T = w + np.sqrt(1 + k**2 * (1 - X * Y) + w**2)
    T[(u == h) | (np.roll(u, -1) == 0)] = 1
    require(np.min(T) >= 1 - 1e-13)
    observed = n * np.sum(np.arccosh(np.maximum(1, T)) - np.arcsinh(k))
    predicted = 0.5 * g * s**3 - 2 * I**2
    print(n, "scaled trial and reference", "%.6f %.6f" % (observed, predicted))
    return abs(observed - predicted)


def certify():
    from fractions import Fraction as Q
    from math import comb
    from flint import arb, ctx

    ctx.prec = 192
    degree = 128

    def coeff(p, q):
        out = [Q(1)]
        for i in range(1, 1 + degree):
            out.append(out[-1] * (p + 1 - i) / (i * q))
        return out

    a, b = coeff(Q(1, 2), 8), coeff(Q(-3, 2), 2)
    total = Q(0)
    for j in range(degree + 1):
        moment = Q(comb(2 * j, j), 4 ** (j + 1) * (j + 1))
        total += moment * sum(a[i] * b[j - i] for i in range(j + 1))

    def ball(t):
        return arb(t.numerator) / t.denominator

    tail = ball(27 * Q(2, 3) ** (degree + 1))
    integral = (ball(total) * arb.pi() + (-tail).union(tail)) * (
        1 / (2 * arb(3).sqrt())
    ).sqrt()
    g = 16 * (arb(2) / 3).sqrt() / 81
    c = (4 * integral**2 / g).root(3)
    require(arb("1.49169319050144") < c and c < arb("1.49169319050145"))
    print("Certified threshold", c.str(17))


if __name__ == "__main__":
    certify()
    mu, I, g, s = constants()
    for r in (0.8, 1.2):
        errors = [direct(n, mu, I, g, s * r) for n in (4097, 16385, 65537)]
        require(errors[-1] < errors[0] and errors[-1] < 0.025)
