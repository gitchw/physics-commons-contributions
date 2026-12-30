"""Independent, exact rational check of the five existing trial bounds.

Input is the pinned Zhang-Cui trials.json. Read only data, no network access.
The theorem does not use trial values. See README.md for the error estimates.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

DIGEST = "e6c105921440e370aec792dea3a94253529852c42ed37890112dd5508f355e8e"
N = 64
ERR = F(10**6, 2**N)
GRID = 2**80


def require(ok, message):
    if not ok:
        raise ValueError(message)


def up(x):
    return F(-((-x * GRID) // 1), GRID)


def down(x):
    return -up(-x)


# Polynomials are coefficient lists in ascending order.
def scale(c, f):
    return [c * v for v in f]


def add(*polys):
    out = [F(0)] * max(map(len, polys))
    for poly in polys:
        for i, v in enumerate(poly):
            out[i] += v
    return out


def mul(f, g):
    out = [F(0)] * (len(f) + len(g) - 1)
    for i, v in enumerate(f):
        for j, w in enumerate(g):
            out[i+j] += v*w
    return out


def coeff(f, g, n, start=0):
    return sum((f[i]*g[n-i] for i in range(start, min(n+1, len(f)))), F(0))


def segment(x, r, end_x, end_r):
    delta = end_x/x - 1
    dr = end_r-r
    require(0 < delta <= F(1, 5) and x <= 100, "x range")
    require(abs(dr) <= min(F(1, 10), delta), "slope range")
    # x(w)=x*(1+delta*w), r(w)=r+dr*w, 0<=w<=1.
    U, R = [F(1), delta], [r, dr]
    A = mul(R, R)
    L = add([F(1)], A)
    Den = mul(U, L)
    Num = scale(-4*delta, A)
    residual = add(scale(dr/delta, mul(U, L)), scale(-1, mul(R, A)))
    M = scale(end_x-x, add(mul(residual, residual), scale(2, mul(A, A)), A))
    # Den Y' = Num Y, Den t' = delta R, L J' = M Y.
    Y, angle, cost = [F(1)], [], []
    derivative = []
    for n in range(N+1):
        rhs = delta * (R[n] if n < len(R) else 0)
        angle.append((rhs-coeff(Den, angle, n, 1))/Den[0])
        cost.append((coeff(M, Y, n)-coeff(L, cost, n, 1))/L[0])
        if n < N:
            val = (coeff(Num, Y, n)-coeff(Den, derivative, n, 1))/Den[0]
            derivative.append(val)
            Y.append(val/(n+1))

    def integral(poly):
        return sum(term/(i+1) for i, term in enumerate(poly))

    y_hi = up(sum(Y)+ERR)
    t_lo = down(integral(angle)-ERR)
    j_hi = up(integral(cost)+ERR)
    require(y_hi > 0 and j_hi >= 0, "segment positivity")
    return y_hi, t_lo, j_hi


def bounds(trial):
    points = [(F(x), F(r)) for x, r in trial["knots"]]
    c = F(1, 2)
    require(points[0] == (c, c) and points[-1][1] == 1, "endpoints")
    for i, (x, r) in enumerate(points):
        require(0 <= r <= min(x, 1), "cap")
        require(i == len(points)-1 or r < 1, "early hit")
        require(i == 0 or points[i-1][0] < x, "order")
    # 50 terms end at a negative term in the arctangent series.
    t_lo = down(sum((-1)**n*c**(2*n+1)/(2*n+1) for n in range(50)))
    j_hi = up(t_lo + F(1, GRID) + c**101/101 - c/(1+c*c))
    speed_hi = F(1)/(1+c*c)**2
    for start, end in zip(points, points[1:]):
        factor, dt, dj = segment(*start, *end)
        t_lo += dt
        j_hi = up(j_hi + speed_hi*dj)
        speed_hi = up(speed_hi*factor)
    X = points[-1][0]
    j_hi += 2*X*speed_hi
    require(t_lo > 0, "angle")
    # A partial sum lower-bounds exp(2*t_lo).
    term = exp_lo = F(1)
    for n in range(1, 81):
        term *= 2*t_lo/n
        exp_lo += term
    return up(X/(2*exp_lo)), up(j_hi)


def certify(limits, trial):
    lam, cost = limits
    require(lam < F(trial["budget"]), "budget")
    require(cost < F(trial["upper"]), "cost")


def decimal_ceiling(x):
    k = -((-x * 10**10)//1)
    return f"{k//10**10}.{k%10**10:010d}"


def reject(fn, reason):
    try:
        fn()
    except ValueError as exc:
        if str(exc) == reason:
            return
        raise
    raise RuntimeError("negative control passed")


def main(path):
    raw = Path(path).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == DIGEST, "input digest")
    data = json.loads(raw)
    require(len(data) == 5, "trial count")
    print("Zhang-Cui data, independent rational upper enclosures")
    for label, trial in data.items():
        result = bounds(trial)
        certify(result, trial)
        print(label, "lambda <=", decimal_ceiling(result[0]),
              "J0 <=", decimal_ceiling(result[1]), "strict claims pass")
    for name, field in [("budget", "budget"), ("cost", "upper")]:
        bad = dict(trial, **{field: "0"})
        reject(lambda: certify(result, bad), name)
    base = [("0.5", "0.5"), ("0.55", "0.54"), ("1.2", "1")]
    for point, reason in [(("0.5", "0.4"), "order"), (("0.55", "0.56"), "cap"),
                          (("1", "1"), "early hit"), (("0.8", "0.5"), "x range"),
                          (("0.51", "0.2"), "slope range")]:
        reject(lambda: bounds({"knots": [base[0], point, base[2]]}), reason)
    print("Invalid trial or enclosure inputs rejected: 7")
    print("Scope: existing strict upper bounds only.")


if __name__ == "__main__":
    main(sys.argv[1])
