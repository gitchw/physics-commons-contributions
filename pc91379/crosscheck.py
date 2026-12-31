"""Small independent checks. No input files, numerical libraries or tolerances."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


class K:
    """a + b sqrt(3) + i (c + d sqrt(3)), rational components."""
    def __init__(self, a=0, b=0, c=0, d=0):
        self.v = a, b, c, d

    @staticmethod
    def lift(o):
        return o if isinstance(o, K) else K(o)

    def __add__(self, o):
        return K(*(x+y for x, y in zip(self.v, K.lift(o).v)))

    __radd__ = __add__

    def __neg__(self):
        return K(*(-x for x in self.v))

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return -self + o

    def __mul__(self, o):
        a, b, c, d = self.v
        e, f, g, h = K.lift(o).v
        return K(a*e+3*b*f-c*g-3*d*h, a*f+b*e-c*h-d*g,
                 a*g+3*b*h+c*e+3*d*f, a*h+b*g+c*f+d*e)

    __rmul__ = __mul__

    def conj(self):
        a, b, c, d = self.v
        return K(a, b, -c, -d)

    def __eq__(self, other):
        return self.v == K.lift(other).v

    def sign(self):
        a, b, c, d = self.v
        require(c == d == 0, "expected real")
        x = a if a*a >= 3*b*b else b
        return (x > 0) - (x < 0)


r, i = K(0, 1), K(0, 0, 1)
half = Q(1, 2)
quarter = Q(1, 4)


def lin(*terms):
    out = {}
    for coeff, M in terms:
        for index, value in M.items():
            out[index] = out.get(index, K()) + coeff * value
    return {key: x for key, x in out.items() if x != 0}


def eye(n):
    return {(k, k): K(1) for k in range(n)}


def proj(u):
    den = sum((x.conj()*x for x in u), K())
    require(den != 0 and den == den.v[0], "rational norm")
    return {(j, k): x*y.conj()*Q(1, den.v[0]) for j, x in enumerate(u)
            for k, y in enumerate(u) if x != 0 and y != 0}


def blocks(*pieces):
    offset, result = 0, {}
    for length, piece in pieces:
        result.update({(x+offset, y+offset): v for (x, y), v in piece.items()})
        offset += length
    return result


def action(A, psi, right=False):
    out = {}
    for (a, b), x in A.items():
        for (u, v), y in psi.items():
            if b == (v if right else u):
                t = (u, a) if right else (a, v)
                out[t] = out.get(t, K()) + x*y
    return {key: x for key, x in out.items() if x != 0}


def inner(p, q):
    return sum((x.conj()*q[t] for t, x in p.items() if t in q), K())


def point(n, A, B, psi, projective=True):
    """Evaluate the question literally, independently compare signed correlations."""
    require(len(A) == len(B) == 3, "arity")
    for M in A+B:
        require(all(0 <= u < n and 0 <= v < n and x.conj() == M.get((v, u))
                    for (u, v), x in M.items()), "Hermiticity")
        if projective:
            require(action(M, M) == M, "idempotence")
    require(all(0 <= u < n and 0 <= v < n for u, v in psi), "state shape")
    norm = inner(psi, psi)
    require(norm == norm.v[0] and norm.sign() > 0, "norm")
    left = [action(m, psi) for m in A]
    right = [action(m, psi, True) for m in B]
    a = [inner(psi, x) for x in left]
    b = [inner(psi, x) for x in right]
    p = [[inner(psi, action(m, x)) for x in right] for m in A]
    raw = (-a[1]-b[0]-2*b[1]+p[0][0]+p[0][1]+p[1][0]+p[1][1]
           -p[0][2]+p[1][2]-p[2][0]+p[2][1])
    X, Y = [[lin((2, x), (-1, psi)) for x in values] for values in (left, right)]
    # Kaniewski's Eq. (1), settings in order 2,1,3 at both sites.
    x, y, z = X[1], X[0], X[2]
    u, v, w = Y[1], Y[0], Y[2]
    C = (inner(x, lin((1, u), (1, v), (1, w))) +
         inner(y, lin((1, u), (1, v), (-1, w))) +
         inner(z, lin((1, u), (-1, v))))
    require(4*(norm+raw) == C+2*(a[0]+a[1]-b[0]-b[1]), "normalization")
    sq = [lin((1, x), (1, y), (-1, u), (-1, v)),
          lin((1, x), (-1, y), (-1, w)), lin((1, u), (-1, v), (-1, z))]
    sos = sum((inner(t, t) for t in sq), K())
    sos += sum((j*(norm-inner(t, t)) for j, t in zip([2,2,1,2,2,1], X+Y)), K())
    require(sos == 2*(5*norm-C) and sos.sign() >= 0, "sum of squares")
    if n <= 11:
        require(((norm*quarter-raw)*2**64 - (5*norm-C)).sign() >= 0, "strengthening")
        require((raw == norm*quarter) == (C == 5*norm), "equality")
    return raw*Q(1, norm.v[0]), C*Q(1, norm.v[0])


def qubit(phase):
    a = (2+r)*quarter
    b = (2-r)*quarter
    return [{(0, 0): a, (1, 1): b, (0, 1): K(s*quarter), (1, 0): K(s*quarter)}
            for s in (-1, 1)] + [proj([K(1), phase])]


def pair(p, q):
    return 2, proj([K(p), K(q)])


def twelve():
    # Direct block data of #13550, sources.md, from Falconi Section 7.4.
    A, B = [], []
    for s in (-1, 1):
        A.append(blocks((1, eye(1)), *(pair(p, s*q) for p, q in
                        [(9,41),(5,21),(15,61),(1,4),(16,53)]), (1, eye(1) if s == 1 else {})))
        B.append(blocks(*(pair(p, s*q) for p, q in
                        [(31,6),(13,3),(33,8),(4,1),(23,6),(19,9)])))
    A.append(blocks(*([pair(1, 1)]*6)))
    B.append(blocks((1, eye(1)), *([pair(1, 1)]*5), (1, eye(1))))
    psi = {(t, t): K(d) for t, d in enumerate([196,300,396,488,579,668,757,846,931,1000,998,891])}
    return A, B, psi


def direct_mixed(n, A, B, mixture):
    # Build density entries rho_{uv,ab} and trace against the six effects.
    rho = {}
    for weight, state in mixture:
        for (u, v), x in state.items():
            for (a, b), y in state.items():
                key = u, v, a, b
                rho[key] = rho.get(key, K()) + weight*x*y.conj()
    def ev(M, N):
        return sum((t*M[a,u]*N[b,v] for (u,v,a,b), t in rho.items()
                    if (a,u) in M and (b,v) in N), K())
    I = eye(n)
    require(ev(I,I) == 1, "mixed-state trace")
    p = [[ev(x, y) for y in B] for x in A]
    return (-ev(A[1],I)-ev(I,B[0])-2*ev(I,B[1])+p[0][0]+p[0][1]+p[1][0]+p[1][1]
            -p[0][2]+p[1][2]-p[2][0]+p[2][1])


def scalar_checks():
    a, c, eta = r*half, Q(9,16), Q(1,256)
    def maximum(x, y):
        return x if (x-y).sign() >= 0 else y
    def weight(x):
        def cost(sign):
            return x*sign*a+c*(x-sign*a)+eta*(sign*x-a)*(sign*x-a)
        return 1-maximum(cost(-1), cost(1))
    def other(z, sign):
        return quarter + (sign*c-a)*(z-a)
    grid = [K(Q(j,16)) for j in range(17)] + [a, K(c/(1-2*eta))]
    for z in grid:
        for l, h in [(weight(z),weight(-z)),(other(z,1),other(z,-1))]:
            require(l.sign() >= 0 and h.sign() >= 0 and (4*l*h-1+z*z).sign() >= 0, "product")
            if z == 0:
                require((l-half).sign() >= 0 and (h-half).sign() >= 0, "singleton")
        for b, s, t in product(grid, (-1,1), (-1,1)):
            x, y = z*s, b*t
            val = x*y+c*(x-y)+weight(x)+other(b,t)
            require((1+quarter+64*(b-a)*(b-a)-val).sign() >= 0, "auxiliary cell")
    print(f"Auxiliary bound: {len(grid)**2*4} exact signed cells including endpoints, kink and tie")


def main():
    scalar_checks()
    deterministic = [point(1, [eye(s) for s in bits[:3]], [eye(s) for s in bits[3:]], eye(1))[0].v[0]
                     for bits in product((0, 1), repeat=6)]
    require(max(deterministic) == 0, "classical")
    print("64 deterministic assignments: local maximum 0")
    phases = [K(1), i, K(-1), -i, K(Q(3,5), 0, Q(4,5))]
    ops = [qubit(p) for p in phases]
    A = [blocks(*[(2, q[j]) for q in ops], (1, eye(j % 2))) for j in range(3)]
    states = [{(2*t, 2*t): K(1), (2*t+1, 2*t+1): phase} for t, phase in enumerate(phases)]
    for state in states + [lin(*[(t+1, d) for t, d in enumerate(states)])]:
        require(point(11, A, A, state) == (quarter, 5), "tie in dimension eleven")
    mixture = [(Q(t+1,30), d) for t,d in enumerate(states)]
    require(direct_mixed(11, A, A, mixture) == quarter, "density matrix")
    print("11x11: five equal-angle blocks, complex phases, rank-10 pure tie and rank-5 mixture pass")
    # Purposely use different phases on the two sides.
    require((point(2, ops[0], ops[1], eye(2))[0]-quarter).sign() < 0, "mismatched phase")
    print("REJECTED mismatched phase as a maximizer")
    rng = Random(91379)

    def vector(n):
        return [K(rng.randrange(1, 6), 0, rng.randrange(-4, 5)) for _ in range(n)]

    for t in range(6):
        L, R = [], []
        for side in [L, R]:
            angles = [(1, 3), (1, 3), (2, 5), (4, 7), (3, 8)]
            rng.shuffle(angles)
            for s in [-1, 1]:
                side.append(blocks(*(pair(x, s*y) for x, y in angles),
                                   (1, eye(int((t+s+(side is R)) % 3 == 0)))))
            side.append(proj(vector(11)))
            require(action(side[0], side[2]) != action(side[2], side[0]), "commuting sample")
        state = {(u,v): x for u in range(11) for v,x in enumerate(vector(11))}
        point(11, L, R, state)
        # A convex combination of projectors, not assumed projective.
        effect = lin((Q(2,3), L[0]), (Q(1,3), L[2]))
        require(action(effect, effect) != effect, "POVM test ineffective")
        point(11, [effect]+L[1:], R, state, False)
    print("6 dense complex states with five pairs per party and a singleton: projectors and POVMs pass")
    L, R, state = twelve()
    score, C = point(12, L, R, state)
    target = Q(168537926881665035081795643221209, 673986236299034595853419863330360)
    require(score == target and target > quarter and (C-5).sign() <= 0, "twelve")
    print(f"REJECTED extension to dimension twelve: score {target} > 1/4")
    print("PASS: original probabilities, signed correlations, sum of squares and dimension controls")


if __name__ == '__main__':
    main()
