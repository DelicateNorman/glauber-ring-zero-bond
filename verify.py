"""Check all period claims from rational supporting-plane data."""

import json
from copy import deepcopy
from flint import arb, ctx

ctx.prec = 180
h = arb.pi() / 2
SCALE = 10**12
D = 2**18
CLAIMS = {
    "1.2": 3,
    "2": 3,
    "4": 4,
    "10": 5,
    "20": 6,
    "50": 7,
    "70": 8,
    "100": 9,
    "200": 10,
}


def require(ok):
    if not ok:
        raise ValueError("uncertified claim")


def tangent(k, line, j):
    require(len(line) == j and all(type(x) is int and 0 <= x <= SCALE for x in line))
    require(line == sorted(line))
    u = [arb(0)] + [arb(x) / SCALE for x in line]
    value = arb(0)
    grad = [arb(0) for i in u]
    for i in range(j):
        for sign in (-1, 1):
            z = k * ((u[i + 1] + sign * u[i]) * h).sin()
            value += z.asinh()
            df = h * k * ((u[i + 1] + sign * u[i]) * h).cos() / (1 + z * z).sqrt()
            grad[i] += sign * df
            grad[i + 1] += df
    const = value - sum(d * x for x, d in zip(u, grad))
    suffix = arb(0)
    best = arb(0)
    for d in reversed(grad[1:-1]):
        suffix += d
        best = best.max(suffix)
    return value, const, grad[-1], best


def certify(key, p, blocks):
    k = arb(key)
    H = k.asinh()
    require(2 <= p <= len(blocks))
    win = blocks[p - 2][0]
    require(win[-1] == SCALE)
    score, const, last, best = tangent(k, win, p - 1)
    trial = score / p
    upper = (const + last + best) / p
    require(trial > H and upper < trial + arb("0.000001"))
    require((len(blocks) + 2) * (trial - H) > k - H / 2)
    planes = 0
    for j, (full, cells) in enumerate(blocks, 1):
        require(full[-1] == SCALE)
        _, c, g, b = tangent(k, full, j)
        if j != p - 1:
            require(c + g + b < (j + 1) * trial)
        planes += 1
        left = D // 2
        for right, line in cells:
            require(type(right) is int and left < right <= D)
            _, c, g, b = tangent(k, line, j)
            for endpoint in (left, right):
                a = arb(endpoint) / D
                close = (H - (k * ((2 * a - 1) * h).sin()).asinh()) / 2
                require(c + g * a + b * (1 - a) + close < (j + 1) * trial)
            left = right
            planes += 1
        require(left == D)
    return trial, upper, planes


def negative(data):
    key = "1.2"
    count = 0
    for change in range(8):
        rows = deepcopy(data[key])
        p = CLAIMS[key]
        if change == 0:
            p += 1
        elif change == 1:
            rows = rows[:-2]
        elif change == 2:
            rows[1][0][-1] -= 1
        elif change == 3:
            rows[1][0][0] = 1
        elif change == 4:
            rows[0][1].pop()
        elif change == 5:
            rows[0][1][0][0] = D // 2
        elif change == 6:
            rows[2][0][0] = 0.0
        elif change == 7:
            rows[2][1][0][1] = [SCALE] * 3
        try:
            certify(key, p, rows)
        except ValueError:
            count += 1
        else:
            raise ArithmeticError(("accepted", change))
    return count


if __name__ == "__main__":
    with open("planes.json") as f:
        data = json.load(f)
    total = 0
    for key, p in CLAIMS.items():
        lo, hi, n = certify(key, p, data[key])
        print("k", key, "period", p, "K", lo.str(15), hi.str(15), "planes", n)
        total += n
    print("planes", total, "rejected mutations", negative(data))
