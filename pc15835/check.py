"""Independent floating-point checks for PC-15835. Python 3.10+, standard library.

The inputs are rounded examples, not enclosures. Trace rays by Cartesian circle
intersection and reflection, without the proof's angular return formula.
"""
from decimal import Decimal as D, getcontext

getcontext().prec = 105
HALF = D("0.5")
ZERO = D(0)
ONE = D(1)
CASES = (
    ((32, 4, 16, 4),
     "0.4857830112435191831129166525471736362949193681776640478908017823867679466354296947",
     "19.34246885163195905621227658812572429962960742164430191956011732765961969676928291",
     "0.0007908197012427655649056487864056942945787900159907469360417998170408205626625437889"),
    ((256, 4, 131, 4),
     "0.5006552053632478700345536342463367399191516239690186100596890710229701527045850564",
     "1157.059814866440130157592971752617707697436352035865430587095777149804452855125049",
     "0.00001307920769476659336989617456961370859217686537490330807284841146743199473830691053"),
    ((512, 3, 262, 3),
     "0.5006747839889217979584029978710129514351278388437435787151751146584846082929790898",
     "8218.553120860282955836829180999733522950523856277691503617285635686071169822973009",
     "0.000003272954795515042051689724859878353714132686020623878429602673060580134818772273704"),
)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def add(u, v):
    return u[0]+v[0], u[1]+v[1]


def sub(u, v):
    return u[0]-v[0], u[1]-v[1]


def mul(k, v):
    return k*v[0], k*v[1]


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def left(v):
    return -v[1], v[0]


def norm(v):
    return dot(v, v).sqrt()


def unit(v):
    return mul(ONE/norm(v), v)


def table(b, c):
    d = (1-b)/2
    height = (1-d*d).sqrt()
    # Recover the right center directly from the perpendicular bisector.
    # Its abscissa is (1-c)/2 since it, the bottom center and the
    # bottom-right junction are collinear with distance ratio c.
    corners = [(-HALF, ZERO), (HALF, ZERO), (b/2, height), (-b/2, height)]
    side_x = (1-c)/2
    side_y = height/2 + d*(side_x-(1+b)/4)/height
    centers = [(ZERO, side_y/c), (side_x, side_y),
               (ZERO, height+(side_y-height)*b/(b-2*side_x)), (-side_x, side_y)]
    radii = [norm(sub(p, o)) for p, o in zip(corners, centers)]
    for i, p in enumerate(corners):
        check(abs(norm(sub(p, centers[i-1]))-radii[i-1]) < D("1e-95"), "endpoint")
        check(norm(sub(unit(sub(p, centers[i-1])), unit(sub(p, centers[i]))))
              < D("1e-95"), "common tangent")
    check(abs(radii[1]/radii[0]-c) < D("1e-95"), "ratio")
    check(radii[1] > radii[0] > radii[2] and radii[3] == radii[1], "curvature")
    return corners, centers, radii


def impact(x, v, geometry):
    points, centers, radii = geometry
    hits = []
    for i, (o, r) in enumerate(zip(centers, radii)):
        w = sub(o, x)
        t = dot(w, v)
        disc = r*r - dot(w, w) + t*t
        if disc <= 0:
            continue
        for root in (t-disc.sqrt(), t+disc.sqrt()):
            if root < D("1e-80"):
                continue
            y = add(x, mul(root, v))
            p, q = points[i], points[(i+1) % 4]
            # Each arc is the part of its circle right of its directed chord.
            if dot(left(sub(q, p)), sub(y, p)) < 0:
                hits.append((root, i, y))
    check(len(hits) == 1, "ray intersection")
    _, i, y = hits[0]
    normal = unit(sub(y, centers[i]))
    check(dot(v, normal) > 0, "incoming ray")
    return i, y, unit(sub(v, mul(2*dot(v, normal), normal)))


def trace(geometry, counts, h, sine=ZERO, centered=True):
    corners, centers, _ = geometry
    tangent = left(unit(sub(corners[0], centers[0])))
    v = add(mul((1-sine*sine).sqrt(), tangent), mul(sine, left(tangent)))
    x = add(corners[0], mul(h, left(v)))
    closest, err = ONE, ZERO
    for i, n in enumerate(counts):
        for _ in range(n):
            j, x, v = impact(x, v, geometry)
            check(i == j, "itinerary")
            closest = min(closest, *(norm(sub(x, p)) for p in corners))
        endpoint = corners[(i+1) % 4]
        target = left(unit(sub(endpoint, centers[i])))
        offset = dot(sub(x, endpoint), left(v))
        err = max(err, norm(sub(v, target)), abs(offset-h))
    if centered:
        check(err < D("1e-70"), "parallel crossing or height")
    check(closest > D("1e-6"), "junction clearance")
    return dot(v, left(tangent)), offset, err, closest


def field(counts, radii, h, x, y):
    dx = dy = ZERO
    for n, r in zip(counts, radii):
        a = 2*n / (h*(2*r-h)).sqrt()
        term = a*(y+r*x*x/2)
        dx += term
        dy -= term*r*x
    return dx, dy


def compare(geometry, counts, h, flip=False):
    eps = D("1e-18")
    worst = ZERO
    for x, y in [(D("0.5"), D("-0.25")), (D("-0.125"), D("0.5"))]:
        s, h1, _, _ = trace(geometry, counts, h+eps**2*y, eps*x, False)
        observed = (s-eps*x)/eps**2, (h1-h-eps**2*y)/eps**3
        dx, dy = field(counts, geometry[2], h, x, y)
        expected = dx, -dy if flip else dy
        for v, w in zip(observed, expected):
            worst = max(worst, abs(v-w)/max(ONE, abs(w)))
    check(worst < D("1e-7"), "scaled field")
    return worst


def reject(test, reason):
    try:
        test()
    except ValueError as exc:
        if str(exc) == reason:
            print("Rejected:", reason)
            return
        raise
    raise RuntimeError("false acceptance: "+reason)


def main():
    for counts, b, c, h in CASES:
        geometry, h = table(D(b), D(c)), D(h)
        _, _, err, gap = trace(geometry, counts, h)
        worst = compare(geometry, counts, h)
        print(f"period {sum(counts)}: crossing error {err:.3E}, "
              f"min endpoint distance {gap:.3E}, field error {worst:.3E}")
    counts, b, c, h = CASES[0]
    geometry, h = table(D(b), D(c)), D(h)
    reject(lambda: trace(geometry, (31, 5, 16, 4), h), "itinerary")
    reject(lambda: trace(geometry, counts, h+D("1e-20")), "parallel crossing or height")
    reject(lambda: compare(geometry, counts, h, flip=True), "scaled field")
    print("PASS (numerical cross-check only)")


if __name__ == "__main__":
    main()
