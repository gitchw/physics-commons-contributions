"""Exact trigonometric tests for the five directions, in Q(sqrt(5))."""
import sympy as sp
from math import comb
from sympy.polys.rings import ring
from sympy.polys.domains import QQ


def need(value, name):
    if not value:
        raise ArithmeticError(name)


# z = tan(offset/2)/tan(pi/10), 0 <= z <= 1
field = QQ.algebraic_field(sp.sqrt(5))
polys, z = ring("z", field)
r = polys.ground_new(field.from_sympy(sp.sqrt(5)))
unit = polys.one
a, b = (r-1)/4, -(r+1)/4
cosine = (unit, a, b, b, a)
sine_scaled = (0*unit, a, (3-r)/4, (r-3)/4, -a)
u = z*z*(5-2*r)/5
den = 1+u
c = [cosine[j]*(1-u)+2*sine_scaled[j]*z for j in range(5)]
h = [den+v for v in c]
order = (0, 1, 4, 2, 3)


def nonnegative(t):
    # Rational comparison in the positive real embedding.
    co = t.to_list()
    if len(co) < 2:
        return not co or co[0] >= 0
    x, y = co
    if x >= 0:
        return y >= 0 or 5*x*x >= y*y
    return y >= 0 and y*y >= 5*x*x


def prove(p, name, pieces=1):
    if not p:
        return
    n = p.degree()
    # Substitute z=(i+(i+1)X)/(pieces*(1+X)) and clear the denominator.
    for i in range(pieces):
        for j in range(n+1):
            coeff = field.zero
            for (k,), val in p.items():
                m = sum(comb(k, s)*i**(k-s)*(i+1)**s*comb(n-k, j-s)
                        for s in range(max(0, j+k-n), min(k, j)+1))
                coeff += val*(m*pieces**(n-k))
            need(nonnegative(coeff), (name, i, j, coeff))


def norm2(f, k):
    return sum(f[i]*f[j]*cosine[(k*(i-j)) % 5] for i in range(5) for j in range(5))


def check():
    need(r*r == 5*unit and nonnegative(r[(0,)]) and
         not nonnegative((-r)[(0,)]), "real embedding")
    for j in range(5):
        need(cosine[j]**2*(5-2*r)/5+sine_scaled[j]**2 == (5-2*r)/5,
             "scaled sine")
    for j in range(4):
        prove(h[order[j]]-h[order[j+1]], "order")
    for n in range(1, 6):
        f = [h[j]**2 if j in order[:n] else polys.zero for j in range(5)]
        s = sum(f)*den**2
        w = sum((2*c[j]**2-den**2)*f[j] for j in range(5))
        m = norm2(f, 1)*den**4
        prove(w, ("W", n))
        prove((4*s+13*w)**2-64*m, ("scale", n), 4)
        prove((s+19*w)**2-36*m, ("joint", n), 4)
    for n in range(1, 6):
        # Threshold at the highest node gives a constant. Also include knot zero.
        t = h[order[n]] if n < 5 else polys.zero
        f = [2*den-(h[j] if j in order[:n] else t) for j in range(5)]
        g = sum((den-2*c[j])*f[j] for j in range(5))
        prove(g, ("L", n))
        prove(g**2-16*den**2*norm2(f, 1), ("first", n), 4)
        prove(g**2-36*den**2*norm2(f, 2), ("second", n), 4)
    # Violations at a vertex and an interior point must both be detected.
    for damaged in (z-1, (2*z-1)**2-1):
        try:
            prove(damaged, "bad")
        except ArithmeticError:
            continue
        raise ArithmeticError("accepted damaged angular polynomial")
    print("Two negative angular controls rejected.")
    print("Five prefix and five concave-generator tests passed over Q(sqrt(5)).")


if __name__ == "__main__":
    check()
