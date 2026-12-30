"""Independent rational point checks and deliberate failures for verify.py."""

from fractions import Fraction as F

from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify as v


def reject(label, fn):
    try:
        fn()
    except ValueError as exc:
        v.need(label == str(exc), "unexpected rejection")
        print("REJECT", label)
    else:
        raise AssertionError(label + " was accepted")


def ev(t, u):
    # de Casteljau evaluation of the first axis.
    while len(t) > 1:
        t = (1 - u) * t[:-1] + u * t[1:]
    return t[0]


def point(t, h, x, w):
    return ev(ev(ev(t, h), x), w)


def exercise(p, j):
    q = len(v.knots(p)) - 1
    shape = (q, v.K + 1, v.N + 1, v.M + 1)
    c = (np.arange(np.prod(shape), dtype=np.int64).reshape(shape) ** 2 % 101) - 50
    c[0, :, 0] = c[-1, :, -1] = 0
    c[1:, :, 0] = c[:-1, :, -1]
    t = v.checked(c, p)
    n, s = v.residual(p, j, t)
    a, b = F(2) ** p, F(2) ** j
    y = [F(u, v.G) for u in v.knots(p)]
    for i, (h, x, w) in zip(
        [0, q // 2, q - 1],
        [(F(0), F(1), F(1, 3)), (F(1, 5), F(2, 3), F(3, 4)), (F(1), F(1, 9), F(0))],
    ):
        d = y[i + 1] - y[i]
        u = t[i]
        dx = v.N * np.diff(u, axis=1)
        dxx = (v.N - 1) * np.diff(dx, axis=1)
        dt = v.M * np.diff(u, axis=2)

        def val(r):
            return point(r, h, x, w) / F(v.D)

        lhs = (
            d * (1 + w) * val(dt)
            + (y[i] + d * x - b * (1 + h)) * val(dx)
            - a * a * (1 + w) ** 2 * val(dxx) / d
        )
        rhs = point(n[i], h, x, w) / F(s)
        v.need(lhs == rhs, "polynomial identity")
    if p > v.P0:
        sub = v.restrict(t[:, :, :, 0], p)
        old = [F(u, v.G) for u in v.knots(p - 1)]
        for i, (left, right) in enumerate(zip(old, old[1:])):
            z = left + (right - left) * F(2, 5)
            k = next(k for k in range(q) if y[k] < z < y[k + 1])
            val = ev(t[k, 0, :, 0], (z - y[k]) / (y[k + 1] - y[k]))
            v.need(ev(sub[i, 0], F(2, 5)) == val * 2 ** (2 * v.N), "subdivision")
    return c


def main():
    for p, j in [(v.P0, v.J0), (-9, -5), (-1, -2), (0, -2)]:
        c = exercise(p, j)
    # The integral of (u^2 v)^2 is 1/15.
    r = np.array([[[0, 0], [0, 0], [0, 1]]], dtype=object)
    m = v.norms(r, 1)[0]
    v.need((m - F(1, v.U)) ** 2 <= F(1, 15) <= m * m, "Gram integral")
    v.need(v.weight(F(1, 256), F(1, 4), F(0), F(1, 8)) == 128, "near")
    v.need(v.weight(F(1, 512), F(1, 4), F(0), F(1, 8)) == 2 + F(1, 8192), "far")
    print("PASS polynomial identity, subdivision, Gram integral, weights")
    reject("shape", lambda: v.checked(c[:-1], 0))
    c[0, 0, 0, 0] += 1
    reject("boundary", lambda: v.checked(c, 0))
    c[0, 0, 0, 0] -= 1
    c[0, 0, -1, 0] += 1
    reject("continuity", lambda: v.checked(c, 0))
    # A vanishing candidate has a huge jump from initial data 1.
    z = v.checked(
        np.zeros((len(v.knots(v.P0)) - 1, v.K + 1, v.N + 1, v.M + 1), dtype=np.int64),
        v.P0,
    )
    defect = v.assess(z, v.P0, -2, None)
    v.need(defect[3] == 2**14, "initial jump")
    good = [F(41772, 100000), F(0), F(0), F(0)]
    for i, label in enumerate(
        ("integral budget", "residual budget", "gradient budget", "jump budget")
    ):
        bad = good.copy()
        bad[i] = defect[3] if i == 3 else F(1)
        reject(label, lambda: v.limits(bad))
    print("PASS negative tests")


if __name__ == "__main__":
    main()
