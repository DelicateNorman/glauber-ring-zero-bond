"""Generate interval subdivisions for the transition proof."""

from search import *
from functools import lru_cache

R = 10**6
TRANS = [
    0.149065635,
    1.08529197,
    1.97333269,
    2.70040091,
    3.35049593,
    3.95903767,
    4.54329574,
    5.11242996,
    5.67153307,
    6.22354596,
    6.77024275,
    7.31275291,
    7.85183987,
    8.38805051,
]


@lru_cache(None)
def candidate(s, j):
    k = np.exp(s / R)
    if j == 1:
        return [
            int(
                round(
                    min(1, max(0.5, np.arcsin(np.hypot(k, 1) / (np.sqrt(3) * k)) / h))
                    * SCALE
                )
            )
        ]
    return point(k, j, 1.0, True)


def val(s, line):
    k = np.exp(s / R)
    u = np.r_[0.0, np.array(line) / SCALE]
    add = (np.arcsinh(k) - np.arcsinh(k * np.sin(h * (2 * u[-1] - 1)))) / 2
    return (terms(k, u)[0] + add) / len(u)


def base(s, j):
    k = np.exp(s / R)
    H = np.arcsinh(k)
    full = j * (H + np.arcsinh(k / j)) / (j + 1)
    other = full + H / (2 * (j + 1))
    c = (j - 1) * np.arcsinh(k / (2 * (j - 1))) + H / 2 if j >= 2 else 1e6
    return full, min(other, H + c / (j + 1))


@lru_cache(None)
def shortbound(s, j):
    k = np.exp(s / R)
    if j == 1:
        a = min(np.arcsin(np.hypot(k, 1) / (np.sqrt(3) * k)), h)
        a = max(h / 2, a)
        return (
            np.arcsinh(k * np.sin(a))
            + (np.arcsinh(k) - np.arcsinh(k * np.sin(2 * a - h))) / 4
        )
    line = candidate(s, j)
    return bound(k, line, 1.0, 1.0, True)


@lru_cache(None)
def nonfull(s, j, l, r):
    k = np.exp(s / R)
    line = point(k, j, (l + r) / (2 * D), False)
    return bound(k, line, l / D, r / D), line


class NeedSplit(Exception):
    pass


def endpoint(s, eligible, limit, top):
    k = np.exp(s / R)
    H = np.arcsinh(k)
    if H >= limit:
        raise NeedSplit()
    if (
        top > 2
        and min(H + (k - H / 2) / (top + 2), H + np.arcsinh(k / (top + 1))) >= limit
    ):
        raise NeedSplit()
    if 1 not in eligible and shortbound(s, 1) >= limit:
        raise NeedSplit()
    records = {}
    for j in range(2, top + 1):
        full, other = base(s, j)
        line = []
        cells = []
        if j not in eligible and full >= limit - 1e-10:
            if shortbound(s, j) >= limit - 1e-10:
                raise NeedSplit()
            line = candidate(s, j)
        if other >= limit - 1e-10:

            def add(l, r):
                ub, pt = nonfull(s, j, l, r)
                if ub < limit - 1e-10:
                    cells.append([r, pt])
                elif r - l < 2:
                    raise ArithmeticError(("nonfull", s, j, l, ub, limit))
                else:
                    m = (l + r) // 2
                    add(l, m)
                    add(m, r)

            add(D // 2, D)
        if line or cells:
            records[j] = [line, cells]
    return records


def panel(l, r, j, swap=False):
    eligible = [j, j + 1] if swap else [j]
    mid = (l + r) // 2
    win = candidate(mid, j)
    safe = ((r - l) / R) ** 2 / 4 + 1e-9
    top = 2 if r <= 290000 else 64
    for s in (l, r):
        limit = val(s, win) - safe
        if limit < np.arcsinh(np.exp(s / R)):
            raise NeedSplit()
        if 1 not in eligible and shortbound(s, 1) >= limit:
            raise NeedSplit()
        for a in range(max(j - 1, 2), min(j + 2, top + 1)):
            if a not in eligible and shortbound(s, a) >= limit:
                raise NeedSplit()
    caps = [endpoint(s, eligible, val(s, win) - safe, top) for s in (l, r)]
    evidence = []
    if swap:
        for s in (l - 5000, l, r, r + 5000):
            evidence.append([candidate(s, j), candidate(s, j + 1)])
    return [r, j, win, caps, evidence]


def buildall():
    points = []

    def add(l, r, j):
        try:
            if r - l > 80000:
                raise NeedSplit()
            pts = panel(l, r, j)
            points.append(pts)
        except NeedSplit:
            if r - l < 50:
                raise ArithmeticError(("tiny", l, r, j))
            m = (l + r) // 2
            add(l, m, j)
            add(m, r, j)

    start = 0
    for j, t in enumerate(TRANS, 1):
        l, r = round(t * R) - 2000, round(t * R) + 2000
        add(start, l, j)
        points.append(panel(l, r, j, True))
        start = r
        print("transition", j, "panels", len(points), flush=True)
    add(start, 8700000, 15)
    return points


if __name__ == "__main__":
    with open("panels.json", "w") as out:
        json.dump(buildall(), out, separators=(",", ":"))
