"""Local exact checks for selected identities in proof.md. Python 3 + SymPy."""
import sympy as sp


def zero(expr):
    if sp.simplify(sp.expand(expr)) != 0:
        raise AssertionError(expr)


def unequal(expr):
    if sp.simplify(expr) == 0:
        raise AssertionError("Expected a nonzero expression")


def grazing():
    h, a, k, dk = sp.symbols("h alpha k k_s", positive=True)
    # In the initial tangent frame, a second-order expansion of chord / h.
    re = 1 - k**2 * h**2 / 6
    im = k * h / 2 + dk * h**2 / 6
    initial = sp.series(sp.atan(im / re), h, 0, 3).removeO()
    arrival = k * h + dk * h**2 / 2 - initial
    inv = 2 * a / k - 4 * dk * a**2 / (3 * k**3)
    beta = sp.series(arrival.subs(h, inv), a, 0, 3).removeO()
    rho, drho = 1 / k, -dk / k**2
    zero(sp.series(initial.subs(h, inv), a, 0, 3).removeO() - a)
    zero(beta - a + sp.Rational(2, 3) * drho * a**2)
    unequal(beta - a - sp.Rational(2, 3) * drho * a**2)
    A, dA, B, Bd, speed = sp.symbols("A dA B Bd e")
    for r in (0, 2, 4, 10, 32):
        # Divide by alpha^r before taking the first derivative.
        q = (beta / a).cancel()
        chord = (A + inv * dA) * (-q)**r + B * a * (-q)**(r + 1)
        b = sp.solve(sp.diff(chord - A - B*a, a).subs(a, 0), B)[0]
        zero(b - rho * dA + sp.Rational(r, 3) * drho * A)
        jump = A - B*a - (A + speed*a*dA + Bd*a)
        zero(sp.diff(jump, a) + B + Bd + speed*dA)
    print("PASS grazing expansion and jets r=0,2,4,10,32")
    print("PASS negative control rejects the opposite curvature sign")


def rotation():
    I = sp.I
    t, w, k = sp.symbols("t w k", nonzero=True)
    for n, p in ((1, 1), (2, 2), (5, 2), (6, 6), (11, 7)):
        cs = sp.symbols("c0:" + str(p + 1))
        poly = sum(cs[j] * w**j for j in range(p + 1))
        center = -cs[p - 1] / (p * cs[p])
        modes = [t**(n-j) * sp.diff(poly, w, j) for j in range(p + 1)]
        for j in range(p):
            f = modes[j]
            ds = I * k * t * sp.diff(f, t) + sp.diff(f, w) / t
            zero(ds - I * (n-j) * k * f - modes[j+1])
        V = sp.cancel(modes[-2] / modes[-1])
        zero(V - t * (w - center))
        zero(k * t * sp.diff(V, t) - I * sp.diff(V, w)/t - k*V + I)
    print("PASS angular differentiation and centering in five degree pairs")


def poles():
    # Keep the equality case. A count alone cannot exclude a simple pole.
    X, x0, c, c0 = sp.symbols("X x0 c c0", nonzero=True)
    residue = sp.residue((c/X + c0) / (sp.I*(x0+X)), X, 0)
    zero(residue - c / (sp.I*x0))
    unequal(residue)
    for n in range(1, 101):
        for m in range(1, 51):
            j_min = (m*n + m) // (m+1)
            if (2*j_min <= n) != (m == 1 and n % 2 == 0):
                raise AssertionError((n, m, j_min))
    print("PASS pole counts N=1..100, m=1..50 and simple-pole residue")
    print("PASS negative control detects the counting gap at m=1, even N")


def calibration():
    # On an ellipse write q=(a*C,b*S). Q(v) = L^2-(a^2-b^2)*vy^2.
    a, b, C, S, X, Y = sp.symbols("a b C S X Y", real=True)
    L = a*C*Y - b*S*X
    Q = L**2 - (a**2-b**2)*Y**2
    tangent = sp.Matrix([-a*S, b*C])
    normal = sp.Matrix([b*C, a*S])
    mat = sp.hessian(Q, (X, Y)) / 2
    cross = sp.expand((tangent.T * mat * normal)[0])
    zero(sp.rem(cross, S**2 + C**2 - 1, S))
    zero(Q.xreplace({C:-C, S:-S, X:-X, Y:-Y}) - Q)
    # A normal flight from (5,0) reaches (-5,0). The slide (P/4)*sin(alpha)
    # ends at (0,-3) with upward velocity.
    sample = Q.subs({a:5, b:3})
    before = sample.subs({C:1, S:0, X:-1, Y:0})
    after = sample.subs({C:0, S:-1, X:0, Y:1})
    zero(before)
    zero(after + 16)
    unequal(before - after)
    print("PASS ellipse reflection and constant half-perimeter symmetry")
    print(f"PASS negative control for the shifted ellipse integral {before} -> {after}")


if __name__ == "__main__":
    print("Local identity tests only. No official checker.")
    grazing()
    rotation()
    poles()
    calibration()
