"""Certified transition panels in s=log k. No optimizer is used."""

import json
from flint import arb, ctx
from verify import h, SCALE, D, tangent, require

ctx.prec = 180
R = 10**6


def first(k):
    if k * k < 2:
        z = ((1 + k * k) / (3 * k * k)).sqrt().asin()
    else:
        require(k * k >= 2)
        z = h / 2
    return (k * z.sin()).asinh() + (k.asinh() - (k * (2 * z - h).sin()).asinh()) / 4


def score(s, row):
    k = (arb(s) / R).exp()
    raw = tangent(k, row, len(row))[0]
    if len(row) == 1:
        raw += (k.asinh() - (k * (h * (arb(2 * row[0]) / SCALE - 1)).sin()).asinh()) / 2
    else:
        require(row[-1] == SCALE)
    return raw / (len(row) + 1)


def dual(k, j, line):
    if j == 1:
        v = first(k)
        return v, v
    val, c, g, b = tangent(k, line, j)
    require(line[-1] == SCALE)
    return val / (j + 1), (c + g + b) / (j + 1)


def endpoint(s, eligible, limit, top, records):
    k = (arb(s) / R).exp()
    H = k.asinh()
    require(H < limit)
    if top == 2:
        require(k * k < 2)
    else:
        require(
            H + (k - H / 2) / (top + 2) < limit or H + (k / (top + 1)).asinh() < limit
        )
    if 1 not in eligible:
        require(first(k) < limit)
    count = 1
    for j in range(2, top + 1):
        line, cells = records.get(str(j), [[], []])
        full = j * (H + (k / j).asinh()) / (j + 1)
        if j not in eligible:
            if line:
                require(dual(k, j, line)[1] < limit)
                count += 1
            else:
                require(full < limit)
        if not cells:
            require(
                full + H / (2 * (j + 1)) < limit
                or H + ((j - 1) * (k / (2 * (j - 1))).asinh() + H / 2) / (j + 1) < limit
            )
            continue
        left = D // 2
        for right, pt in cells:
            require(type(right) is int and left < right <= D)
            _, c, g, b = tangent(k, pt, j)
            for u in (left, right):
                a = arb(u) / D
                close = (H - (k * (h * (2 * a - 1)).sin()).asinh()) / 2
                require(c + g * a + b * (1 - a) + close < (j + 1) * limit)
            count += 1
            left = right
        require(left == D)
    return count


def crossing(l, r, j, proof):
    d = 5000
    require(len(proof) == 4)
    data = []
    for s, lines in zip([l - d, l, r, r + d], proof):
        k = (arb(s) / R).exp()
        data.append([dual(k, j, lines[0]), dual(k, j + 1, lines[1])])
    require(data[1][0][0] > data[1][1][1] and data[2][0][1] < data[2][1][0])
    inc = (data[1][1][0] - data[0][1][1]) * R / d
    if j == 1:
        k = (arb(l).union(arb(r)) / R).exp()
        require(k * k < 2)
        earlier = ((2 + 5 * k * k) / (4 + k * k).sqrt() + k) / (4 * (1 + k * k).sqrt())
    else:
        earlier = (data[3][0][1] - data[2][0][0]) * R / d
    require(inc > earlier)
    return inc - earlier


def verify(panels, verbose=False):
    left = 0
    active = 1
    count = 0
    for right, j, win, caps, evidence in panels:
        require(type(right) is int and left < right <= 8700000)
        require(type(j) is int and j == active and len(win) == j and len(caps) == 2)
        eligible = [j, j + 1] if evidence else [j]
        top = 2 if right <= 290000 else 64
        for s, records in zip((left, right), caps):
            limit = score(s, win) - (arb(right - left) / R) ** 2 / 4
            count += endpoint(s, eligible, limit, top, records)
        if evidence:
            gap = crossing(left, right, j, evidence)
            if verbose:
                print(j, left, right, "slope separation", gap.str(6))
            active += 1
        left = right
    require(left == 8700000 and active == 15)
    end = arb(87) / 10
    T = arb(4).log() + 2 * end - 1
    require(15 + arb(15).log() < T and T < arb("15.25") + arb("15.25").log())
    return count


if __name__ == "__main__":
    with open("panels.json") as f:
        data = json.load(f)
    n = verify(data, True)
    print(len(data), "panels", n, "first-branch checks and supporting planes")
