"""Finite consistency checks for PC-91371. Only the standard library is needed."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def trace(signs):
    z = (0, 0)
    used = set()
    path = [z]
    for sign in signs:
        x, y = z
        step = (x, y + sign) if z in used else (x + sign, y)
        used.add(z)
        path.append(step)
        z = step
    return path


def validate(path):
    seen = set()
    h = Counter()
    v = Counter()
    for z, dest in zip(path, path[1:]):
        dx, dy = dest[0] - z[0], dest[1] - z[1]
        require(abs(dx) + abs(dy) == 1, "unit")
        require(bool(dx) == (z not in seen), "departure")
        (h if dx else v)[z] += 1
        seen.add(z)
    H, R = sum(h.values()), len(set(path))
    require(H == len(seen) and H <= R <= H + 1, "clock")
    require(sum(h[z] * v[z] for z in v) == sum(v.values()), "overlap")
    return H


def fourier(path, endpoint_sign=1):
    # At multiples of pi/2 all real and imaginary components are small integers.
    roots = (1, 1j, -1, -1j)
    for u, s in product(range(4), repeat=2):
        def phase(z):
            return roots[(u * z[0] + s * z[1]) % 4]

        h = v = sh = sv = 0
        for z, dest in zip(path, path[1:]):
            dx, dy = dest[0] - z[0], dest[1] - z[1]
            h += abs(dx) * phase(z)
            v += abs(dy) * phase(z)
            sh += dx * phase(z)
            sv += dy * phase(z)
        a, b = 1 - roots[u].real, 1 - roots[s].real
        noise = 1j * (roots[u].imag * sh + roots[s].imag * sv)
        endpoint = phase(path[0]) - phase(path[-1])
        require(a * h + b * v == noise + endpoint_sign * endpoint, "endpoint")


def reject(reason, fn, *args):
    try:
        fn(*args)
    except ValueError as err:
        require(str(err) == reason, "unexpected reason")
        return
    raise ValueError("mutation accepted")


def check():
    n = 8
    hx = xx = yy = 0
    for signs in product((-1, 1), repeat=n):
        path = trace(signs)
        hx += validate(path)
        x, y = path[-1]
        xx += x*x
        yy += y*y
        for end in range(1, n + 1):
            fourier(path[:end + 1])
    require(hx == xx and n * 2**n - hx == yy, "second moments")
    print("PASS: 256 sign strings of length 8, all prefixes at 16 frequencies")
    print("Sums over the strings (H, X^2, Y^2):", hx, xx, yy)

    p = Q(1, 8)
    require(5*p + 7*p == Q(3, 2), "Young")
    require(3*p - 2*p == p, "angular gain")
    require(Q(1, 16) + Q(1, 64) < p, "upper norm margin")
    for t in (8, 63, 64, 65, 1000, 10**9):
        for r in {4, t, max(4, t // 2), min(8, t)}:
            w = max(2, isqrt(isqrt(r**3 // t)))
            height = r // w
            rate_squared = max(Q(t, r), Q(t*t, r**4))
            cost = Q(r, w*w) + Q(t, height*height)
            require(w >= 2 and height >= 2 and w*height <= r, "box")
            require(cost**2 <= 400*rate_squared, "box cost")
    print("PASS: exponent identities and selected integer rectangles")

    reject("departure", validate, [(0, 0), (0, 1)])
    reject("departure", validate, [(0, 0), (1, 0), (0, 0), (-1, 0)])
    reject("endpoint", fourier, [(0, 0), (1, 0)], -1)
    print("PASS: rejected vertical first step, horizontal repeat, reversed endpoint")
    print("Scope: finite checks only. The probability bounds require the proof.")


if __name__ == "__main__":
    check()
