"""Exact auxiliary tests for PC-5679. Python 3, standard library only.

Integrals are normalized by pi on the unit disk and by 2*pi for angles.
These tests do not prove existence, compactness or the PDE estimates.
"""
from fractions import Fraction as F
from math import factorial as fac


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


class P(dict):
    """Sparse polynomials in the physical or the scaled Cartesian coordinates."""

    def __init__(self, terms):
        if not isinstance(terms, dict):
            terms = {(0, 0): terms}
        super().__init__((ij, F(a)) for ij, a in terms.items() if a)

    def __add__(self, other):
        result = self.copy()
        for ij, c in P(other).items():
            result[ij] = result.get(ij, 0) + c
        return P(result)

    __radd__ = __add__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        result = {}
        for (i, j), a in self.items():
            for (k, l), b in P(other).items():
                ij = (i + k, j + l)
                result[ij] = result.get(ij, 0) + a * b
        return P(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = P(1)
        for _ in range(n):
            out = out * self
        return out

    def dx(self):
        return P({(i-1, j): i*a for (i, j), a in self.items() if i})

    def dy(self):
        return P({(i, j-1): j*a for (i, j), a in self.items() if j})

    def lap(self):
        return self.dx().dx() + self.dy().dy()

    def scale(self, r):
        return P({(i, j): a*r**(i+j) for (i, j), a in self.items()})

    def at(self, x0, y0):
        return sum(a*x0**i*y0**j for (i, j), a in self.items())


x, y = P({(1, 0): 1}), P({(0, 1): 1})
rr = x*x + y*y


def angular(i, j):
    if i % 2 or j % 2:
        return F(0)
    a, b = i//2, j//2
    return F(fac(i)*fac(j), 4**(a+b)*fac(a)*fac(b)*fac(a+b))


def mean(p, r):
    return sum(c*angular(i, j)*r**(i+j) for (i, j), c in p.items())


def disk(p):
    return sum(2*c*angular(i, j)/(i+j+2) for (i, j), c in p.items())


def shell(p, lo, hi):
    # Direct integral of p(x,y) * y / (x^2+y^2) with area measure.
    return sum(c*angular(i, j+1)*(hi**(i+j+1)-lo**(i+j+1))/(i+j+1)
               for (i, j), c in p.items())


def velocity(psi):
    return psi.dy(), -psi.dx()


def curl(u):
    return u[1].dx() - u[0].dy()


def div(u):
    return u[0].dx() + u[1].dy()


def adv(u, p):
    return u[0]*p.dx() + u[1]*p.dy()


def momentum(u, p, lam, b):
    return tuple(-w.lap() + adv(u, w) + dp + lam*(w-far)
                 for w, dp, far in zip(u, (p.dx(), p.dy()), (b, 0)))


def force_tests():
    # Extend the bump by zero outside the disk. Adding grad(p) breaks
    # reflection of the force itself but leaves its curl unchanged.
    k = (1-rr)**3
    p = x*y*k
    u = k + p.dx(), p.dy()
    g = curl(u)
    require(g == 6*y*(1-rr)**2 and g == -k.dy(), "signed smooth curl")
    require(disk(u[0]) == disk(y*g) == F(1, 4), "axial resultant")
    require(disk(u[1]) == -disk(x*g) == 0, "transverse resultant")
    bad = k*(1+4*rr)
    require(disk(bad) > 0 and (-bad.dy()).at(0, F(1, 8)) < 0,
            "positive resultant does not imply signed curl")
    print("PASS disk force with gradient: F/pi=(1/4,0), sign-changing control rejected")

    # h=1-x^2 on [-1,1], zero elsewhere. Test functions equal the given
    # polynomials near the support, with an even nonnegative cutoff.
    def trace_pair(test):
        return sum(c*(F(2, i+1)-F(2, i+3)) for (i, j), c in test.dy().items()
                   if j == 0 and i % 2 == 0)

    require(trace_pair(y) == F(4, 3) and trace_pair(y**3) == 0, "line force")
    require(-trace_pair(y*(1+x**2)) < 0, "reversed line force")
    # Independent signed checks of the kernel against reflected source pairs.
    grid = [F(i, 4) for i in range(6)]
    for a in grid:
        for h in grid:
            for z in grid:
                near = max(0, 1-a*a-(h-z)**2)**4
                far = max(0, 1-a*a-(h+z)**2)**4
                require(near >= far, "reflected kernel")
    print("PASS axial line: F1=4/3, flat test=0, reverse rejected, 216 kernel pairs")


def mean_tests():
    base = y*(9-rr) + x*y
    signed = [base, -base, y, 2*base + x*x*y**3 - 3*y**5]
    count = 0
    for i, psi in enumerate(signed):
        u = velocity(psi)
        require(not div(u), "divergence")
        for r in (F(1, 32), F(2, 3), F(1), F(8)):
            drop = mean(u[0], r) - mean(u[0], 2*r)
            integral = shell(curl(u), r, 2*r)
            require(drop == integral, "circle vs area")
            if i == 0:
                require(drop > 0 and drop != -integral, "wrong sign")
            elif i == 1:
                require(drop < 0, "reverse")
            elif i == 2:
                require(drop == 0, "constant")
            count += 1
    print(f"PASS circle differences vs area curl moments: {count} cases, both signs and zero")


def equation_tests():
    psi = y*(2+x+3*x*x-y*y+x**3) + y**5
    u = velocity(psi)
    p = x**3*y - x*y + 5*rr
    head = p + (u[0]**2 + u[1]**2)*F(1, 2)
    checks = 0
    for b in (0, F(1, 10**8), 3):
        for lam in (0, F(1, 64)):
            f = momentum(u, p, lam, b)
            drag = lam*(u[0]*(u[0]-b) + u[1]*u[1])
            left = head.lap() - adv(u, head)
            right = curl(u)**2 + drag + div(f) - u[0]*f[0] - u[1]*f[1]
            require(left == right, "forced Bernoulli identity")
            if lam:
                require(left != right - 2*drag, "flipped drag sign")
            for r, m in ((1, 1), (2, 3), (8, 17)):
                v = tuple(w.scale(r)*F(1, m) for w in u)
                om = curl(v)
                actual = -F(1, m*r)*om.lap() + adv(v, om) + F(r, m)*lam*om
                expected = curl(f).scale(r)*F(r*r, m*m)
                require(actual == expected, "scaled vorticity equation")
                if lam and r != 1:
                    require(actual != expected + F(1-r, m)*lam*om, "missing scale")
                checks += 1
    print(f"PASS original momentum vs head and scaled curl: {checks} cases, sign/scale mutations detected")


def profile_tests():
    # The stream and its first derivatives vanish on the unit circle.
    psi = (y+x*y)*(1-rr)**4
    v = velocity(psi)
    om = curl(v)
    lhs = disk(om*v[1].dx())
    rhs = disk(v[0].dx()**2 + v[1].dx()**2)
    require(lhs == rhs and rhs > 0 and disk(om.dx()*v[1]) == -rhs, "horizontal identity")
    require(adv(v, psi) == P(0), "stream cancellation")
    print(f"PASS compact stream: horizontal energy/pi={rhs}, opposite sign rejected")

    # Circular levels centered at (0,2), translated to local coordinates.
    # On the disk, psi=1-r^2 and omega=4. The primitive psi^3 extends
    # by zero with its first two derivatives. This vortex solves the
    # unforced local curl equation for zero drag only.
    psi = 1-rr
    v = velocity(psi)
    om = curl(v)
    test = psi**3
    require(not adv(v, test), "cycle transport")
    for q in (0, F(1, 8), 1):
        direct = disk((-om.lap() + adv(v, om) + q*q*om)*test)
        weak = disk((om.dx()+q*q*psi.dx())*test.dx()
                    + (om.dy()+q*q*psi.dy())*test.dy())
        require(direct == weak == q*q, "closed cycle drag")
    print("PASS closed cycle residual/pi: 0, 1/64, 1; constant curl fails for positive drag")

    # A list of means does not encode the transport equation.
    n = 4096
    drops = [F(1, n)]*n
    require(sum(drops) == 1 and sum(d*d for d in drops) == F(1, n), "diffuse control")
    print("PASS diffuse control: sum=1, sum of squares=1/4096; no PDE inferred")


if __name__ == "__main__":
    force_tests()
    mean_tests()
    equation_tests()
    profile_tests()
    print("Auxiliary checks only. The existence proof requires expert review.")
