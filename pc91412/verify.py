"""Exact checks for the nine-jump bound. Standard library, no external inputs."""
from fractions import Fraction as F
from math import comb


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def show(x, places=12, upper=False):
    scale = 10**places
    n = -((-x * scale) // 1) if upper else (x * scale) // 1
    return f"{n // scale}.{n % scale:0{places}d}"


def binomial(j):
    return F(comb(2*j, j), 4**j)


def q_squared(x, upper):
    # x = r^2. All terms are nonnegative and c_j <= 1.
    n = 20
    s = sum(binomial(j)**2 * x**j for j in range(n))
    if upper:
        s += x**n / (1-x)
    return (1-x) * s**2


def neglog_bounds(z):
    # -log(z) for 0 < z < 1.
    check(0 < z < 1, "log domain")
    y = 1-z
    n = 18
    a = sum(y**k/k for k in range(1, n+1))
    return a, a + y**(n+1)/((n+1)*z)


def compare_old():
    lo, hi = F("0.17157287525380990"), F("0.17157287525380991")
    check((3-hi)**2 < 8 < (3-lo)**2, "r0 bracket")
    # r(1/2) follows from ((1+r)/(1-r))^2 = 15/7.
    check(F(15, 7) < F(119, 81)**2, "contrast maximum")
    # Q decreases by the derivative estimate in the proof.
    qlo, qhi = F("0.99254417849105741"), F("0.99254417849105743")
    check(qlo**2 < q_squared(hi**2, False), "Q0 lower")
    check(q_squared(lo**2, True) < qhi**2, "Q0 upper")
    for name, a, b, l, h in [
        ("lower", 1-hi**2, 1-lo**2, "33.468072850", "33.468072851"),
        ("upper", qlo, qhi, "133.622758841", "133.622758842"),
    ]:
        check(F(l) < 1/neglog_bounds(a)[1], name + " left")
        check(1/neglog_bounds(b)[0] < F(h), name + " right")
        print(f"Proposal {name} coefficient in ({l}, {h})")


LAYERS = ("s", "xy", "de", "zt", "f", "xz", "d", "yt", "e")
P = (0, 1, 0, 1, 0, -1, 0, -1, 0)
Q = (0, 0, 1, 0, 0, 0, -1, 0, -1)


def check_relations(layers=LAYERS, signs=(1, -1)*4+(1,)):
    check(len(layers) == len(signs) == 9, "nine layers")
    check(all(w and set(w) <= set("sxyztdef") for w in layers),
          "parameters")
    check(sum(map(len, layers)) == 14, "block length")
    mat = []
    for v in "sxyztdef":
        row = [F(w.count(v)) for w in layers]
        check(len({i % 2 for i, a in enumerate(row) if a}) == 1, "mass separation")
        for mode in (P, Q):
            check(sum(a*b for a, b in zip(row, mode)) == 0, "frequency constraint")
        mat.append(row)
    # Eliminate to show that P and Q exhaust the kernel.
    rank = 0
    for j in range(9):
        pivot = next((k for k in range(rank, len(mat)) if mat[k][j]), None)
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        basis = [a/mat[rank][j] for a in mat[rank]]
        for k in range(rank+1, len(mat)):
            mat[k] = [a-mat[k][j]*b for a, b in zip(mat[k], basis)]
        rank += 1
    check(rank == 7 and (P[1], Q[1], P[2], Q[2]) == (1, 0, 0, 1), "kernel")
    # Count the four endpoint and five interior factors for arbitrary p,q.
    modes = list(zip(P, Q)) + [(0, 0)]
    types = [abs(p) + 2*abs(q) for p, q in modes]
    edges = [tuple(sorted(x)) for x in zip(types, types[1:])]
    check(sorted(edges) == [(0, 1)]*3 + [(0, 2)] + [(1, 2)]*5, "factors")
    for k in (-1, 1):
        path = [k*(p+q) for p, q in modes]
        sign = 1
        for u, v, step in zip(path, path[1:], signs):
            check(step in (-1, 1), "boost sign")
            if u != v:
                check(abs(u-v) == 1, "diagonal path")
                sign *= step * (-1 if u else 1)
        check(sign == -1, "lost cancellation")


# l,u bound r. a,m are lower bounds, delta,Qcap are upper bounds.
ROWS = [
    tuple(map(F, ("0.17157287525", "0.172", "0.08544", "0.96255", "0.272", "0.992544179"))),
    tuple(map(F, ("0.172", "0.19", "0.085", "0.954", "0.3", "0.99252"))),
]
CAP = F("0.9347775")
RHO = F("0.9347776")
RATE = F("1.069773")


def row_bound(row):
    l, u, a, m, delta, qcap = row
    check(0 < l < u <= F("0.19") and min(a, m, delta, qcap) > 0, "positive bounds")
    x = u*u
    check(a**2 < (1-x)*l*l*(F(1, 2)+3*l*l/16)**2, "a lower")
    check(m**2 < (1-x)*(1-3*x/(4*(1-x)))**2, "m lower")
    check(1-m*m < delta**2, "off-diagonal bound")
    check(q_squared(l*l, True) < qcap**2, "Q cap")
    b, c = u/2, 3*x/8
    loss = (2*b**8/(1-u**8) + 2*b**6/(1-u**6)
            + 2*c**4/(1-u**3) + 2*(b**4+b*c**3)*delta**5)
    gain = 2*a**4*m**5
    total = qcap**9 - gain + loss
    check(total < CAP, "contraction")
    return gain, loss, total


def rate_check(lam=RATE):
    check(lam > 1 and CAP < RHO and lam*RHO < 1, "geometric slack")
    lower, upper = neglog_bounds(1/lam)
    check(F("133.43914") < 9/upper < 9/lower < F("133.43915"), "coefficient")


def multiply(a, b):
    x, y, z, t = a
    u, v, w, h = b
    return (x*u+y*w, x*v+y*h, z*u+t*w, z*v+t*h)


def check_scattering(word, w, scale_mass=16):
    # Raw state (u_j,u_{j-1}) versus bond state, independently propagated.
    x = w*w
    raw = bond = (1, 0, 0, 1)
    for h in word:
        raw = multiply((2-h*x, -1, 1, 0), raw)
        q = 1-h*x/2
        bond = multiply((q, w*(1-h*x/4), -h*w, q), bond)
    a, b, c, d = raw
    check(a*d-b*c == 1, "raw determinant")
    cos = 1-8*x
    sin2 = 1-cos*cos
    check(sin2 > 0, "open lead band")
    # Conjugate by the columns (exp(+/-i theta),1).
    alpha2 = (((a-d)*cos+b-c)**2+(a+d)**2*sin2)/(4*sin2)
    beta2 = ((a-d+(b-c)*cos)**2+(b+c)**2*sin2)/(4*sin2)
    check(alpha2-beta2 == 1 and alpha2 >= 1, "flux")
    a, b, c, d = bond
    check(a*d-b*c == 1, "bond determinant")
    imp2 = scale_mass/(1-scale_mass*x/4)
    transmission = 4/(2+a*a+d*d+b*b*imp2+c*c/imp2)
    check(transmission*alpha2 == 1, "lead matching")
    return transmission


def scattering_tests():
    word = tuple(1+i % 2 for i, layer in enumerate(LAYERS) for _ in layer)
    check(len(word) == 14 and sum(a != b for a, b in zip(word, word[1:])) == 8,
          "last change excluded until the next site")
    words = [(1,), (2,), (1,)*9, (2,)*9, (1, 2)*6, word, word+(2,),
             tuple(3-h for h in word)]
    for seq in words:
        for w in (F(1, 2**16), F(1, 4), F(1, 2)-F(1, 2**16)):
            check(check_scattering(seq, w) == check_scattering(seq[::-1], w),
                  "reciprocity")
    print("24 exact flux, lead-matching and reversal tests (no integration)")


def reject(call, *args):
    try:
        call(*args)
    except ValueError:
        return
    raise RuntimeError("corrupted input passed")


def main():
    compare_old()
    check_relations()
    check_relations(signs=(-1, 1)*4+(-1,))
    print("Eight integer parameters, rank seven, both orientations checked")
    check((3-ROWS[0][0])**2 > 8 and ROWS[0][1] == ROWS[1][0]
          and ROWS[1][1] == F("0.19"), "interval coverage")
    for i, row in enumerate(ROWS, 1):
        g, h, t = row_bound(row)
        print(f"Row {i}: gain >= {show(g)}, loss <= {show(h, upper=True)}, "
              f"mean <= {show(t, upper=True)}")
    rate_check()
    print("lambda * cap =", show(RATE*CAP, 13, True))
    print("lambda * rho =", show(RATE*RHO, 13, True))
    print("9/log(lambda) in (133.43914, 133.43915)")
    scattering_tests()
    reject(check_scattering, (1,), F(1, 4), 1)
    reject(check_scattering, (2,), F(1, 2))
    reject(check_relations, ("s", "xy", "dx") + LAYERS[3:])
    reject(check_relations, LAYERS[:-1]+("d",))
    reject(check_relations, LAYERS, (1,)*9)
    reject(row_bound, ROWS[0][:2]+(F("0.086"),)+ROWS[0][3:])
    reject(row_bound, ROWS[0][:3]+(F("0.98"),)+ROWS[0][4:])
    reject(row_bound, ROWS[0][:4]+(F("0.25"),)+ROWS[0][5:])
    reject(row_bound, ROWS[0][:5]+(F("0.99"),))
    reject(rate_check, F("1.069774"))
    print("Rejected 10 negative controls")
    print("PASS: finite arithmetic and mode checks only")


if __name__ == "__main__":
    main()
