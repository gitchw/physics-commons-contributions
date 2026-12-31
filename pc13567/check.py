"""Exact checks supporting the proof. No third-party dependencies."""
from fractions import Fraction as F
from math import comb
import sys

import characters
import gauge

H = F(5, 2)
C0 = F(-25, 2)


def anomalies():
    # Tuple entries are multiplicity, fermion R, V and H.
    data = [((x+1)*(y+1)*(z+1), F(r, 3)-1, F(v, 2), F(h, 2))
            for z, y, x, r, v, h in gauge.ROWS.values()]
    data.append((9, F(1), F(0), F(0)))
    tr = lambda fn: sum(n*fn(r, v, h) for n, r, v, h in data)
    assert tr(lambda r, v, h: r) == tr(lambda r, v, h: v) == 0
    rh, vh = tr(lambda r, v, h: r*h*h), tr(lambda r, v, h: v*h*h)
    assert (rh, vh) == (F(-10, 3), 10)
    d = F(1, 3)
    assert 2 + (rh-vh/3)/4 + (d-1)/2 == 0
    assert vh/4 - F(5, 2) == 0
    t, t3 = [tr(lambda r, v, h: (r-v/3)**j)+3+2*(d-1)**j for j in (1, 3)]
    a, c = 3*(3*t3-t)/32, (9*t3-5*t)/32
    assert (a, c) == (F(55, 48), F(25, 24))
    print(f"fermion traces R*, (R*)^3 = {t}, {t3}; a4 = {a}, c4 = {c}")


def act(m, word, c):
    # Apply L_m to a string of L_(-j) on the vacuum. No PBW sorting needed.
    if not word:
        return {(-m,): F(1)} if m <= -2 else {}
    j, tail = word[0], word[1:]
    out = {(j,)+p: x for p, x in act(m, tail, c).items()}
    for p, x in act(m-j, tail, c).items():
        out[p] = out.get(p, 0)+(m+j)*x
    if m == j:
        out[tail] = out.get(tail, 0)+c*(m**3-m)/12
    return out


def gram(left, right, c):
    if not left:
        return F(not right)
    return sum((a*gram(left[1:], p, c) for p, a in
                act(left[0], right, c).items()), F(0))


def ward(word):
    # Commute each positive Virasoro mode through X_(4-level).
    if not word:
        return F(1)
    return ((H-1)*(word[0]+1)-(4-sum(word)))*ward(word[1:])


def block(c):
    # Compute the first three nontrivial vacuum block coefficients in
    # the descendant basis, without decomposing into global primaries.
    v, u = (4,), (2, 2)
    aa, ab, bb = gram(v, v, c), gram(v, u, c), gram(u, u, c)
    det = aa*bb-ab*ab
    if not det:
        raise ValueError("singular level-four Gram matrix")
    l, r = ward(v), ward(u)
    j, k = (l*bb-r*ab)/det, (r*aa-l*ab)/det
    a3, a2 = [-ward((n,))**2/gram((n,), (n,), c) for n in (2, 3)]
    assert a2 == a3
    return a3, a2, -(j*l+k*r), j, k


def correlator(z, c, b, s, w):
    a3, a2, a1, _, _ = block(c)
    return (-1 - 1/z**5 + a3/z**3 + (a2+s)/z**2 + (a1+3*s/2-w)/z
            + b/(z-1)**2 - 3*b/(2*(z-1)))


def crossed(c, b, s, w):
    # Both signs, and both sides of the pole at 1.
    for z in map(F, ["-3", "-1", "-1/4", "1/5", "2/3", "3/2", "4"]):
        if correlator(z, c, b, s, w) != correlator(1/z, c, b, s, w)/z**5:
            return False
    return True


def crossing():
    for c in [F(-40), F(-13), C0, F(-12), F(-6), F(-9, 2)]:
        a1 = block(c)[2]
        assert a1 == -225*(2*c+25)/(8*c*(5*c+22))
        assert (a1 >= 0) == (c <= C0)
        # Formal solutions of crossing, including some of inadmissible sign.
        for b in (F(0), F(2, 9)):
            assert crossed(c, b, b/2, a1-3*b/4)
        print(f"vacuum block c = {str(c):>5}, simple-pole coefficient = {a1}")
    try:
        block(F(-22, 5))
    except ValueError:
        assert ward((2, 2))-F(3, 5)*ward((4,)) == F(27, 4)
    else:
        raise AssertionError("degenerate endpoint undetected")
    assert crossed(C0, F(0), F(0), F(0))
    # Inversion at z=-1 detects omission of the constant at infinity.
    assert correlator(F(-1), C0, F(0), F(0), F(0)) == 0
    assert not crossed(C0, F(2), F(1), F(0))
    assert not crossed(C0, F(0), F(0), F(1))
    assert not crossed(C0, F(0), F(1), F(0))
    print("crossing: singular endpoint and three inconsistent residuals rejected")


def x_on_vac(i, word):
    # X_i on Virasoro vacuum descendants, leaving monomials acting on X.
    if not word:
        if i >= 0:
            return {}
        assert i >= -3
        return {(1,)*(-i-1): F(1, 2) if i == -3 else F(1)}
    j, tail = word[0], word[1:]
    out = {(j,)+p: a for p, a in x_on_vac(i, tail).items()}
    for p, a in x_on_vac(i-j, tail).items():
        out[p] = out.get(p, 0)+(i+(H-1)*(j-1))*a
    return out


def mode_checks():
    _, _, _, j, k = block(C0)
    assert (j, k) == (F(-1, 5), F(2, 15))  # L_-4 and L_-2^2
    a = ward((2,))/gram((2,), (2,), C0)
    b = ward((3,))/gram((3,), (3,), C0)
    comm = {}
    for i, word, factor in [(0, (3,), b), (1, (4,), -j), (1, (2, 2), -k)]:
        for key, val in x_on_vac(i, word).items():
            comm[key] = comm.get(key, 0)+factor*val
    assert comm == {(1, 1): F(1, 6), (2,): F(-2, 3)}
    for d in map(F, ["-1/2", "0", "1/2", "1", "5/2", "3", "13"]):
        # Zero modes of L_-4, L_-2^2, L_-3, L_-2 on a highest-weight vector.
        coeffs = [j*3*d+k*(d*d+2*d), b*(-2*d), a*d]
        value = sum(comb(2, i)*v for i, v in enumerate(coeffs))
        assert value == d*(2*d+1)/15
        assert (value == 0) == (d in (0, F(-1, 2)))
        if d > 0:
            assert d+2 != F(6, 4) and value != 0
    print("modes: Jacobi gives D^2/6 - 2 L(-2)/3; roots -1/2, 0 retained")

def characters_test():
    # Exponents count half-units. Independent theta and Virasoro sums
    # from Deb et al. (82)-(85) and Jiang (178).
    top = 80
    trip, extra, both = [[0]*(top+1) for _ in range(3)]
    for m in range(-top, top+1):
        for j, coeff, vec in [(3, 2*m+1, trip), (1, -2*m, extra)]:
            a, rem = divmod((8*m+j)**2-9, 8)
            assert not rem
            if coeff and 0 <= a <= top:
                vec[a] += coeff
    for n in range(top+1):
        a = 2*n*n+3*n
        if a <= top:
            both[a] += n+1
        if a+2*n+2 <= top:
            both[a+2*n+2] -= n+1
    for row in (trip, extra, both):
        for step in range(2, top+1, 2):
            for i in range(step, top+1):
                row[i] += row[i-step]
    assert all(x+y == z for x, y, z in zip(trip, extra, both))
    assert all(v == 0 for v in trip[1::2])
    assert (trip[5], both[5]) == (0, 2)
    print("characters: theta vs Virasoro through q^40; q^(5/2) W(4)=0, A(4)=2")


def gauging():
    limit = gauge.MAX
    first = gauge.compute()
    second = characters.compute(limit)
    assert first == second, "outer weight polynomials disagree"
    t = [gauge.project_outer(r) for r in first]
    assert t == [characters.outer(r) for r in second]
    assert {i: a for i, a in enumerate(t) if a} == {0: 1, 16: 1, 20: 2}
    print("gauging: all intermediate outer Laurent coefficients agree")
    print("u^0 through u^20:", *t)
    # Omitting the degree-zero outer doublet tower keeps only the singlet.
    truncated = [r.get(0, 0)-r.get(4, 0) for r in first]
    assert truncated != t
    i = next(i for i, (a, b) in enumerate(zip(truncated, t)) if a != b)
    print(f"negative: keeping only outer k=0 first fails at u^{i}, got {truncated[i]}")
    assert gauge.project_z({-gauge.Z: 1, gauge.Z: 1}) == {3: 1}
    assert gauge.project_outer({-2: 1, 2: 1}) == 1
    assert gauge.project_outer({}) == 0
    assert gauge.project_outer({0: 1}) == 1
    print("zero modes: empty, vacuum and defining doublet tests passed")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run with assertions enabled")
    anomalies()
    crossing()
    mode_checks()
    characters_test()
    gauging()
    print("PASS: local arithmetic checks only, no official verifier or 4d existence test")
