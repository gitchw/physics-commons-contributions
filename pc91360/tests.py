"""Independent checks by clipping the three Voronoi cells in physical space."""
from fractions import Fraction as F
from itertools import product
from random import Random

from cover import BASE, COEFF, canonical, children, surplus, vertices
from integral import average, energy, lower
from local_bound import check_local


def require(value, message):
    if not value:
        raise ArithmeticError(message)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def det(a, b, c):
    return sum(a[i]*(b[i-2]*c[i-1] - c[i-2]*b[i-1]) for i in range(3))


def polygon(points, normal):
    """Projected monotone hull in any nonsingular coordinate projection."""
    i = next(i for i in range(3) if normal[i])
    X, Y = (i+1) % 3, (i+2) % 3
    ordered = sorted(set(points), key=lambda p: (p[X], p[Y]))

    def chain(seq):
        h = []
        for r in seq:
            while len(h) >= 2:
                p, q = h[-2:]
                if ((q[X]-p[X])*(r[Y]-p[Y])
                        > (q[Y]-p[Y])*(r[X]-p[X])):
                    break
                h.pop()
            h.append(r)
        return h[:-1]

    return chain(ordered) + chain(reversed(ordered))


def clip(faces, normal):
    offset = dot(normal, normal)
    if all(dot(normal, p) <= offset for face in faces for p in face):
        return faces
    kept, cap = [], []
    for face in faces:
        points = []
        for p, q in zip(face, face[1:] + face[:1]):
            a, b = dot(normal, p)-offset, dot(normal, q)-offset
            if a <= 0:
                points.append(p)
                if a == 0:
                    cap.append(p)
            if a*b < 0:
                r = tuple((a*y-b*x)/(a-b) for x, y in zip(p, q))
                points.append(r)
                cap.append(r)
        if len(points) >= 3:
            kept.append(points)
    cut = polygon(cap, normal)
    require(len(cut) >= 3, "broken cap")
    kept.append(cut)
    return kept


def voronoi(V):
    """Return integral and individual cell volumes. Duplicate sites are merged."""
    m = sum(V[0])
    sites = sorted({tuple(sum(row[:i]) % m for row in V) for i in range(3)})
    corners = list(product((F(-m), F(m)), repeat=3))
    cube = []
    for i in range(3):
        for sign in (-1, 1):
            cube.append(polygon([p for p in corners if p[i] == sign*m],
                                tuple(int(i == j) for j in range(3))))
    volumes = []
    moment = F(0)
    for site in sites:
        faces = cube
        for other in sites:
            if other == site:
                continue
            diff = [(x-y) % m for x, y in zip(other, site)]
            for normal in product(*((d, d-m) if d else (0,) for d in diff)):
                faces = clip(faces, normal)
        volume = F(0)
        for face in faces:
            a = face[0]
            for b, c in zip(face[1:], face[2:]):
                v = abs(det(a, b, c)) / 6
                volume += v
                z = tuple(sum(t) for t in zip(a, b, c))
                moment += v*(dot(a, a) + dot(b, b) + dot(c, c) + dot(z, z))/20
        volumes.append(volume/(8*m**3))
    require(sum(volumes) == 1, "cell volumes do not fill the torus")
    return moment/(32*m**5), volumes


def tests():
    center = ((1, 1, 1),)*3
    half = ((0, 1, 1), (1, 0, 1), (1, 1, 0))
    collapsed = ((1, 0, 0),)*3
    bcc = ((0, 1, 1),)*3
    require(energy(center) == BASE == F(13, 108), "diagonal test")
    require(energy(half) == surplus(half) == F(1, 8), "second equality case")
    require(energy(collapsed) == F(1, 4), "collision limit")
    require(energy(bcc) == F(19, 128), "two distinct BCC sites")
    require(average(0, 0, ((1, 0), (0, 1), (0, 0))) == F(2, 3),
            "third-coordinate face omitted")
    require(average(-1, -1, ((2, 0), (0, 2))) == F(5, 12), "three-line test")
    require(average(0, 0, ((1, -1), (-1, 1))) == F(1, 3), "rank one")
    cases = [center, half, collapsed, bcc, ((5, 4, 5), (7, 7, 0), (1, 7, 6)),
             ((32, 33, 31), (31, 32, 33), (31, 33, 32)),
             ((1, 8191, 8192), (8192, 1, 8191), (8191, 8192, 1))]
    rng = Random(91360)
    for m in (3, 4, 7, 8, 11, 16, 31, 64, 127):
        for _ in range(3):
            rows = []
            for _ in range(3):
                a, b = sorted((rng.randrange(m+1), rng.randrange(m+1)))
                rows.append((a, b-a, m-b))
            cases.append(tuple(rows))
    unequal = 0
    for V in cases:
        integral, volumes = voronoi(V)
        require(integral == energy(V) == energy(canonical(V)), ("integral", V))
        require(lower(V) <= integral and surplus(V) <= integral, ("bounds", V))
        unequal += int(len(volumes) == 3 and len(set(volumes)) > 1)
    require(unequal > 0, "missing unequal-volume test")
    print("Independent Voronoi matches", len(cases), "unequal-volume triples", unequal)

    # Negative controls. Rejection must survive execution under python -O.
    require(energy(half) < BASE + (COEFF + F(1, 1000000))/2, "oversized coefficient")
    for V in (((1, 0, 0),)*2, ((-1, 1, 1),)*3, ((0, 0, 0),)*3,
              ((1, 1, 1), (0, 1, 1), (1, 0, 0))):
        try:
            energy(V)
        except ValueError:
            continue
        raise ArithmeticError("invalid gap data accepted")
    try:
        check_local(F(1, 16))
    except ArithmeticError as exc:
        require("budget" in str(exc), "unexpected error")
    else:
        raise ArithmeticError("unjustified radius accepted")
    require(len(list(children(((0, 0, 0, 1),)*3))) == 4, "subdivision")
    require(set(vertices((1, 1, 1, -1))) == set(half), "inverted triangle")
    require(F(13, 108)**3 / 3 > F(19, 192)**3 / 2, "BCC comparison")
    print("Negative controls passed (coefficient, malformed gaps, enlarged radius)")


if __name__ == "__main__":
    tests()
