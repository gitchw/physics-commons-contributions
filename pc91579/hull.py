"""Exact circumscribed-polygon competitor. Python standard library only."""
from fractions import Fraction as F
from itertools import combinations
from math import gcd, lcm, isqrt


def require(test, message):
    if not test:
        raise ValueError(message)


def rotate(p):
    x, y = p
    return (-(x + 3*y)/2, (x - y)/2)


def normals(n):
    arc = []
    for j in range(n + 1):
        t = F(j, n)
        arc.append(((3-t*t)/(3+t*t), 2*t/(3+t*t)))
    sector = arc[:-1] + [rotate((x, -y)) for x, y in arc[:0:-1]]
    return sector + list(map(rotate, sector)) + [rotate(rotate(p)) for p in sector]


def homogeneous(x, y, z):
    d = lcm(x.denominator, y.denominator, z.denominator)
    return (int(x*d), int(y*d), int(z*d), d)


def polygon(ns):
    # All points use (x,y,z) for Euclidean (x,sqrt(3)*y,z).
    require(len(set(ns)) == len(ns), "duplicate normal")
    for a, b in ns:
        require(a*a + 3*b*b == 1, "nonunit normal")
    pts = []
    for (a, b), (c, d) in zip(ns, ns[1:] + ns[:1]):
        k = a*d - b*c
        require(k > 0, "normal order")
        pts.append(homogeneous((d-b)/k, (a-c)/(3*k), 0))
    for a, b in ns:
        for x, y, _, w in pts:
            require(a.numerator*x*b.denominator + 3*b.numerator*y*a.denominator
                    <= w*a.denominator*b.denominator, "invalid base vertex")
    return pts


def raised():
    pts = []
    for r, h in [(78915,61499), (69590,80801), (63834,89009),
                 (53839,95241), (45127,100000)]:
        p = (F(r,100000), F(0))
        for _ in range(3):
            pts.append(homogeneous(*p, F(h,100000)))
            p = rotate(p)
    return pts


def orientation(p, q, r):
    x, y, _, w = p
    a, b, _, d = q
    u, v, _, e = r
    return (w*a-x*d)*(w*v-y*e) - (w*b-y*d)*(w*u-x*e)


def convex(points):
    pts = sorted(points, key=lambda p: (F(p[0], p[3]), F(p[1], p[3])))
    def chain(seq):
        out = []
        for p in seq:
            while len(out) >= 2 and orientation(out[-2], out[-1], p) <= 0:
                out.pop()
            out.append(p)
        return out[:-1]
    return chain(pts) + chain(reversed(pts))


def area(poly):
    return sum(F(x*b-y*a, 2*w*d)
               for (x,y,_,w), (a,b,_,d) in zip(poly, poly[1:] + poly[:1]))


def plane(p, q, r):
    x, y, z, w = p
    u, v, t, s = q
    i, j, k, m = r
    g, h, l = u*w-x*s, v*w-y*s, t*w-z*s
    U, V, W = i*w-x*m, j*w-y*m, k*w-z*m
    a, b, c = h*W-l*V, l*U-g*W, g*V-h*U
    if not c:
        return None
    d = a*x+b*y+c*z
    div = gcd(a*w,b*w,c*w,d) * (1 if c > 0 else -1)
    return (a*w//div,b*w//div,c*w//div,d//div)


def candidates(top, base):
    yield from combinations(top, 3)
    for p in base:
        for q, r in combinations(top, 2):
            yield p, q, r
    for p, q in zip(base, base[1:] + base[:1]):
        for r in top:
            yield p, q, r


def faces(top, base):
    pts = top + base
    found = {}
    for triple in candidates(top, base):
        key = plane(*triple)
        if key is None or key in found:
            continue
        a,b,c,d = key
        face = []
        for p in pts:
            x,y,z,w = p
            side = a*x+b*y+c*z-d*w
            if side > 0:
                break
            if not side:
                face.append(p)
        else:
            ar = area(convex(face))
            require(ar > 0, "zero projected area")
            found[key] = ar
    return found


def drag(table, base_area):
    require(sum(table.values()) == base_area, "incomplete coverage")
    # Each plane ax+by+cz=d has squared physical slope (3a^2+b^2)/(3c^2).
    return sum(ar * F(3*c*c, 3*c*c+3*a*a+b*b)
               for (a,b,c,d), ar in table.items())


def reject(fn, reason):
    try:
        fn()
    except ValueError as e:
        require(str(e) == reason, "unexpected rejection")
        print("PASS negative test -", reason)
    else:
        raise ValueError("accepted invalid input")


def check_upper():
    ns = normals(40)
    base, top = polygon(ns), raised()
    require(len(base) == 240 and len(top) == 15, "point count")
    for layer in (top, base):
        coords = {(F(x,w), F(y,w), F(z,w)) for x,y,z,w in layer}
        for x,y,z in coords:
            require((x,-y,z) in coords and (*rotate((x,y)),z) in coords, "symmetry")
            require(0 <= z <= 1, "height")
            if z:
                require(x*x+3*y*y < 1, "outside disk")
    require(any(z == w for _,_,z,w in top), "no unit height")
    require(set(convex(base)) == set(base), "nonextreme base")
    a = area(base)
    require(a == area(convex(base)), "base order")
    table = faces(top, base)
    j = drag(table, a)
    scale = 10**10
    up = isqrt(3*scale*scale*j.numerator**2 // j.denominator**2) + 1
    # The add-one step gives a strict upper bound even for an integer square root.
    require(scale == 10**10 and up <= 11381828268, "upper target")
    require(3*j*j < F(11381828268, scale)**2, "squared upper target")
    print("PASS D3 outer hull -", len(table), "upper faces, exact area coverage")
    print("J(outer) <", str(up // scale) + "." + str(up % scale).zfill(10))
    reject(lambda: polygon([(F(2),F(0))]+ns[1:]), "nonunit normal")
    table.popitem()
    reject(lambda: drag(table, a), "incomplete coverage")


if __name__ == "__main__":
    check_upper()
