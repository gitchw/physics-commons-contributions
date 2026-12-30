"""Exact finite-jet tests of the construction. Python 3.10+, standard library only.

Each coefficient lies in Q(i). Scalar series use z alone. All operations are
truncated by total degree. No finite test certifies the convergence estimate.
"""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache

CAP = 9


class C(tuple):
    """Gaussian rationals."""
    def __new__(cls, a=0, b=0):
        if isinstance(a, C):
            return a
        return super().__new__(cls, (Q(a), Q(b)))

    def __bool__(self):
        return bool(self[0] or self[1])

    def __add__(self, other):
        if isinstance(other, P):
            return NotImplemented
        a, b = self
        c, d = C(other)
        return C(a+c, b+d)

    __radd__ = __add__

    def __neg__(self):
        return C(-self[0], -self[1])

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if isinstance(other, P):
            return NotImplemented
        a, b = self
        c, d = C(other)
        return C(a*c-b*d, a*d+b*c)

    __rmul__ = __mul__

    def conj(self):
        return C(self[0], -self[1])

    def inv(self):
        a, b = self
        den = a*a + b*b
        return C(a/den, -b/den)


class P(dict):
    def __init__(self, x=0):
        if isinstance(x, dict):
            super().__init__((ij, C(a)) for ij, a in x.items()
                             if a and sum(ij) <= CAP)
        else:
            super().__init__({(0, 0): C(x)} if x else {})

    def __add__(self, other):
        out = dict(self)
        for ij, a in P(other).items():
            out[ij] = out.get(ij, ZERO) + a
        return P(out)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, dict):
            return P({k: v*other for k, v in self.items()})
        d = {}
        for (i, j), a in self.items():
            for (k, l), b in other.items():
                if i+j+k+l <= CAP:
                    idx = (i+k, j+l)
                    d[idx] = d.get(idx, ZERO) + a*b
        return P(d)

    __rmul__ = __mul__

    def cut(self, n):
        return P({ij: a for ij, a in self.items() if sum(ij) <= n})

    def dr(self, axis=0):
        d = {}
        for ij, a in self.items():
            if ij[axis]:
                key = list(ij)
                key[axis] -= 1
                d[tuple(key)] = a*ij[axis]
        return P(d)

    def compose(self, t):
        if any(j != 0 for i, j in self):
            raise ValueError("requires a scalar series")
        p = P()
        for i in range(max((i for i, j in self), default=0), -1, -1):
            p = p*t + self.get((i, 0), ZERO)
        return p

    def coeff(self, n):
        return self.get((n, 0), ZERO)

    def unit_inv(self):
        a = self.coeff(0).inv()
        h = 1-self*a
        out = P(a)
        for _ in range(CAP):
            out = a+h*out
        return out

    def swap(self):
        return P({(j, i): a for (i, j), a in self.items()})

    def rot(self, n):
        return P({(i, j): a*power(n*(i-j)) for (i, j), a in self.items()})

    def at_zero_phase(self):
        d = {}
        for (i, j), a in self.items():
            key = (i+j, 0)
            d[key] = d.get(key, ZERO) + a
        return P(d)

    def real(self):
        return self == P({(j, i): a.conj() for (i, j), a in self.items()})


ZERO = C()
z, w = P({(1, 0): 1}), P({(0, 1): 1})
half = Q(1, 2)
lam = C(Q(3, 5), Q(4, 5))


@lru_cache(None)
def power(n):
    if n < 0:
        return power(-n).conj()
    return C(1) if n == 0 else lam*power(n-1)


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def trig(t, odd):
    out, term = P(), P(1)
    for k in range(CAP+1):
        if k % 2 == odd:
            out += term*Q((-1)**(k//2), factorial(k))
        term *= t
    return out


def inverse(g):
    h = z
    nonlinear = g-z
    for _ in range(CAP):
        h = z-nonlinear.compose(h)
    require(g.compose(h) == z, "inverse coordinate")
    return h


def radial(p):
    return P({(i+j, 0): a for (i, j), a in p.items() if i == j})


def invariant(pair):
    d = (pair[0]+pair[1])*half
    return P({(i, j): a for (i, j), a in d.items() if i == j})


def shift(pair, i, n):
    return pair[1-i].rot(n)


def edges(F, tables):
    actions, first, second, mixed = [], [], [], []
    for i in range(2):
        u, v = shift(F, i, -1), F[i]
        x, y = (u+v)*half, (u-v)*half
        co, si = trig(y, 0), trig(y, 1)
        q = tables[i].compose(x)
        qp = tables[i].dr().compose(x)
        qpp = tables[i].dr().dr().compose(x)
        actions.append(q*co-1)
        first.append((qp*co-q*si)*half)
        second.append((qp*co+q*si)*half)
        mixed.append((qpp+q)*co*Q(1, 4))
    E = [second[i]+shift(first, i, 1) for i in range(2)]
    return actions, E, mixed


def physical_defects(F, tables, n):
    # Construct impact coordinates in the plane, test collinearity
    # with the prescribed velocity by taking the planar determinant.
    pts = []
    for i in range(2):
        angle = (shift(F, i, -1)+F[i])*half
        q, qp = tables[i].compose(angle), tables[i].dr().compose(angle)
        c, s = trig(angle, 0), trig(angle, 1)
        pts.append((q*c-qp*s, q*s+qp*c))
    defects = []
    for i in range(2):
        dx, dy = (pts[i][j]+pts[1-i][j].rot(1) for j in range(2))
        defects.append((trig(F[i], 0)*dy-trig(F[i], 1)*dx).cut(n))
    return defects


def block(F, Q0, prescribed, m, mutation=""):
    n = 2*m
    g = F[0].at_zero_phase()
    # Here Q0 is the full support in the moving coordinate, including 1.
    gi = inverse(g)
    table = Q0.compose(gi)
    actions, E, mixed = edges(F, [table, prescribed])
    require(not any(p.cut(m) for p in E), "input order")
    M = (F[0]+shift(F, 0, -1))*half
    Y = (shift(F, 0, -1)-F[0])*half
    H = gi.compose(M)
    require(H.at_zero_phase() == z, "normalized endpoint")
    residual = radial(actions[0]+actions[1]).cut(n+1)
    U, hpow, cos_y = P(), P(1), trig(Y, 0)
    for j in range(2, n+2, 2):
        hpow = hpow*H*H
        column = radial(hpow*cos_y).cut(n+1)
        a = -residual.coeff(j)*column.coeff(j).inv()
        residual += column*a
        U += P({(j, 0): a})
    require(not residual and not U.cut(m+1), "mean projection")
    _, f, _ = edges(F, [(Q0+U).compose(gi), prescribed])
    W = []
    for i in range(2):
        back = shift(F, i, -1)
        det = F[i].dr()*back.dr(1)-F[i].dr(1)*back.dr()
        W.append(mixed[i]*det)
    Wbar = invariant(W)
    require(not any((d-Wbar).cut(m-1) for d in W), "Wronskian order")
    winv = Wbar.unit_inv()
    u = [P(), P()]
    # b is the signed exponent of the column multiplier in (17).
    for b in (1, -1):
        scale = C(1) if mutation == "missing rotation" else power(b)
        rhs = [(-b*F[i].dr((b+1)//2)*f[i]*winv*scale).cut(n)
               for i in range(2)]
        for sig in (1, -1):
            r = (rhs[0]+sig*rhs[1])*half
            modes = {}
            for (j, k), a in r.items():
                denom = power(j-k)*sig-power(b)
                require(bool(denom), "resonance not canceled")
                modes[j, k] = a*denom.inv()
            solution = P(modes)
            for i in range(2):
                if mutation != "lost alternating sector" or sig == 1:
                    u[i] += F[i].dr((1-b)//2)*solution*(sig**i)
    # Reverse the second component before averaging.
    # u_1(-s-beta) = (u_1 swapped)(s+beta).
    t = (u[0]+u[1].swap().rot(1))*half
    t = t.cut(n)
    require(t.real() and not t.cut(m), "real and high-order increment")
    Fnew = [(F[0]+t).cut(n), (F[1]+t.swap().rot(1)).cut(n)]
    change = Q0.dr()*g.dr().unit_inv()*t.at_zero_phase()
    Qnew = (Q0+U+(P() if mutation == "lost transport" else change)).cut(n+1)
    newtable = Qnew.compose(inverse(Fnew[0].at_zero_phase()))
    require(not any(physical_defects(Fnew, [newtable, prescribed], n)),
            "physical reflection")
    return Fnew, Qnew


def run(b, asymmetric, mutation=""):
    c2 = lam[0]**2
    ratio = c2*(b+1)/(b-1)
    a = (1+ratio)/(1-ratio)
    k = (a-1)*lam[1]/(2*lam[0])
    prescribed = 1+z*z*(b*half)
    if asymmetric:
        prescribed += z*z*z*Q(1, 7)-z*z*z*z*Q(1, 11)
    x = z*C(half, -k*half)+w*C(half, k*half)
    F = [x, x.swap().rot(1)]
    Q0 = 1+z*z*(a*half)
    for m in (1, 2, 4):
        F, Q0 = block(F, Q0, prescribed, m, mutation)
    return a, k, Q0.compose(inverse(F[0].at_zero_phase()))


def main():
    for b, asymmetric in [(Q(0), False), (Q(0), True), (Q(4, 5), True), (Q(5), True)]:
        a, k, table = run(b, asymmetric)
        trace = ((2-a-b)**2-(1+a)**2-(1+b)**2)/((1+a)*(1+b))
        require(trace == 2*power(2)[0], "physical trace")
        require(table.coeff(2) == C(a*half), "curvature")
        require(all(not v[1] for v in table.values()), "real support")
        if not asymmetric:
            quartic = (2*a*k*k-k**4-(lam[1]+k*lam[0])**4)/24
            require(table.coeff(4) == C(quartic), "circle quartic")
            require(all(i % 2 == 0 for i, j in table), "circle parity")
        else:
            require(any(i % 2 != 0 for i, j in table), "asymmetric output")
        print(f"PASS b={b}, odd input={asymmetric}, a={a}, k={k}, "
              f"q0[4]={table.coeff(4)[0]}, q0[5]={table.coeff(5)[0]}, "
              "both reflection defects vanish through degree 8")
    for bad in ("missing rotation", "lost alternating sector", "lost transport"):
        try:
            run(Q(0), True, bad)
        except ArithmeticError as e:
            require(str(e) == "physical reflection", f"wrong rejection: {e}")
            print(f"REJECT {bad} at physical reflection")
        else:
            raise ArithmeticError(f"mutation survived: {bad}")


if __name__ == "__main__":
    main()
