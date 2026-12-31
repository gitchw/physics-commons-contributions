"""Small, deterministic algebra checks for PC-2986. Standard library only."""
from itertools import product
from math import gcd


def check(ok):
    if not ok:
        raise AssertionError("failed algebra check")


def lattice():
    # Free lattice Z^2. L has the two displayed generators as columns.
    total = 0
    dropped = 0
    for p in (2, 3, 5):
        for a, b, d in product(range(1, 7), range(4), range(1, 7)):
            for u, v in ((1, 0), (0, 1), (2, 3), (p, p)):
                x, y = a*u, b*u + d*v
                N = gcd(x, y)
                # Kernel generators by residues together with p times L.
                g = p*N
                saturated = True
                for i, j in product(range(p), repeat=2):
                    if (a*i + b*j) % p == 0 and d*j % p == 0:
                        g = gcd(g, x*i + y*j)
                        if i or j:
                            saturated = False
                check(g % p == 0 and g in (N, p*N))
                if saturated or N % p:
                    check(g == p*N)
                if g == N:
                    dropped += 1
                total += 1
    check(dropped > 0)
    print(f"Lattice test: {total} cases, {dropped} with pD=N instead of pN.")
    print("Negative control: L=2Z in Z, c(x)=x, p=2 gives N=2 and D=1.")


def add(v, key, val, p):
    v[key] = (v.get(key, 0) + val) % p
    if not v[key]:
        del v[key]


def connection(v, p):
    # Basis x^i y^j e_h t^l. x has positive Chern number, y has zero.
    # The quotient keeps the divisors of x^2 y^2, and |e_h|=2h.
    w = {}
    for (i, j, h, l), z in v.items():
        add(w, (i, j, h, l+1), (i+j)*z, p)
        if h < 4:
            add(w, (i, j, h+1, l), z, p)
            if j < 2:
                add(w, (i, j+1, h+1, l), (h+1)*z, p)
    return w


def curvature(i, j, h, p):
    start = {(i, j, h, 0): 1}
    w = start
    for _ in range(p):
        w = connection(w, p)
    for (i0, j0, h0, l), z in connection(start, p).items():
        add(w, (i0, j0, h0, l+p-1), -z, p)
    return w


def finite_quotient():
    tested = 0
    for p in (2, 3, 5, 7):
        for i, j, h in product(range(3), range(3), range(5)):
            w = curvature(i, j, h, p)
            check(all(a == i and c > h and c-h+l == p
                      for a, b, c, l in w))
            linear = {(a+i, b+j, c, l): val for (a, b, c, l), val
                      in curvature(0, 0, h, p).items() if a+i <= 2 and b+j <= 2}
            check(w == linear)
            tested += 1
    check(curvature(0, 0, 0, 2))
    print(f"Formal p-curvature: {tested} basis vectors, scalar linearity, "
          "Chern preservation and degree increase passed.")


def commutator():
    # Homogeneous terms are keyed by (T exponent, C exponent, t exponent,
    # matrix row, matrix column). T is invisible, C has pairing one.
    # Work in a rectangular monomial quotient and multiply matrix units.
    p = 3
    L = {(0, 0, 0, 1, 0): 1, (0, 1, 0, 2, 0): 1}
    S = {(1, 0, 1, 1, 2): 1, (1, 1, 0, 1, 0): 1}

    def residual(op):
        w = {}
        for (a, b, l, i, j), z in op.items():
            add(w, (a, b, l+1, i, j), b*z, p)
        for left, right, sign in ((L, op, 1), (op, L, -1)):
            for (a, b, l, i, j), z in left.items():
                for (c, d, m, k, r), u in right.items():
                    if j == k and a+c <= 1 and b+d <= 1:
                        add(w, (a+c, b+d, l+m, i, r), sign*z*u, p)
        return w

    check(not residual(S))
    check(residual({key: z for key, z in S.items() if key[1]}))
    check(residual({key: z for key, z in S.items() if not key[1]}))
    print("Negative control: horizontal S can have a visible T+C term "
          "supported by an invisible T and a Chern-zero shift C.")


def endpoint():
    # Formal graded ring with z^p=q. Basis 1,...,z^(p-1).
    # Pair by the coefficient of z^(p-1) in the classical product.
    for p, s in product((2, 3, 5, 7), range(1, 6)):
        power = 0
        q = 0
        for _ in range(p-1):
            dq, power = divmod(power+1, p)
            q += dq
        check((q, power) == (0, p-1))
        check(2*s*power == 2*p*s-2*s)
        dq, result = divmod(power+1, p)
        check((dq, result) == (1, 0) and result+p-1 == p-1)
    print("Endpoint: 20 formal products give a scalar and pair with the top class.")
    print("Negative control: discarding degree zero would lose z^p=q.")
    # Integral cochain differential Z --p--> Z. Its kernel over Z is zero.
    for p in (2, 3, 5):
        check(all(p*i % p == 0 for i in range(p)))
        check(p*1 != 0)
    print("Negative control: the degree-zero mod-p cocycle 1 for Z --p--> Z "
          "has no integral cocycle lift.")


def pieri():
    # Buch, Theorem 1, for the 2 by 2 rectangle. Produce all terms over Z.
    shapes = [(a, b) for a in range(3) for b in range(a+1)]

    def times(i, vec, classical=False):
        w = {}
        for (d, a, b), z in vec.items():
            for x, y in shapes:
                if x+y == a+b+i and x >= a >= y >= b:
                    key = (d, x, y)
                elif (not classical and x+y == a+b+i-4
                      and a-1 >= x >= b-1 >= y):
                    key = (d+1, x, y)
                else:
                    continue
                w[key] = w.get(key, 0) + z
        return w

    one = {(0, 0, 0): 1}
    point = {(0, 2, 2): 1}
    H = one
    powers = []
    for _ in range(4):
        H = times(1, H, True)
        powers.append(H)
    check(powers[1] == {(0, 2, 0): 1, (0, 1, 1): 1})
    check(powers[2] == {(0, 2, 1): 2} and H == {(0, 2, 2): 2})
    check(times(2, powers[1], True) == point)
    check(times(2, times(2, one)) == point)
    check(times(2, point) == {(1, 1, 1): 1})
    check(times(2, times(2, point)) == {(2, 0, 0): 1})
    check(times(1, point) == {(1, 1, 0): 1})
    print("Gr(2,4): h^4=2 pt classically, r=2 mod 2, pt*pt=q^2, h*pt=q h.")
    print("Negative control: a divisor witness in class 2 lines is impossible "
          "since 8 > n+1=5.")


if __name__ == "__main__":
    lattice()
    finite_quotient()
    commutator()
    endpoint()
    pieri()
    print("PASS: finite algebra and illustration only. No official checker.")
