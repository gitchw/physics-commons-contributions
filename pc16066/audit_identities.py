"""Exact identity checks for CORRECTION.md. Run with python -B audit_identities.py.

SymPy 1.14.0 was used for the recorded output. These are local checks of
signs and coefficients. They do not certify the comparison theorem.
"""
import sympy as sp


def check(label, expr, bad_expr):
    """Accept the identity and require a deliberately wrong version to fail."""
    def reduced(f):
        return sp.simplify(sp.trigsimp(sp.expand(f)))

    good = reduced(expr)
    bad = reduced(bad_expr)
    if good != 0 or bad == 0:
        raise AssertionError((label, good, bad))
    print("PASS", label, "| rejected sign or term mutation")


m, d, b, q = sp.symbols("m d b q", positive=True)
A, C = m**2 / (b*d), d**2 / b
mu, nu = 1/A, C/A
Q = d + m**2 / (2*d**2)

# Recover the boundary vector field directly from surface pressure.
B, I = sp.symbols("B I", real=True)
R = d * sp.exp(-B)
F = (m**2 / (2*R) + (d*(1+I) - Q)*R) / b
rhs = A*(sp.exp(B) - sp.exp(-B))/2 + C*sp.exp(-B)*I
check("Bernoulli boundary", F - rhs, F - rhs + 2*C*sp.exp(-B)*I)
check("zero mode", (sp.diff(F, B) - sp.diff(F, I)).subs({I: 0, B: 0}) - (A-C),
      (sp.diff(F, B) - sp.diff(F, I)).subs({I: 0, B: 0}) - A)

# In the normalized mode, integrate sinh^2(qt)/sinh^2(q) in closed form.
mass = (sp.sinh(2*q)/(4*q) - sp.Rational(1, 2))/sp.sinh(q)**2
D = A*q*sp.cosh(q)/sp.sinh(q) - C - q**2
res = sp.diff(D, q) - 2*A*q*(mass-mu)
check("dispersion slope and signed mass", res, res - 4*A*q*mu)
vt, v1, N = sp.symbols("vt v1 N")
bulk = -vt
trace = -mu*(-A*vt + C*v1 + N)
check("trace cancellation", bulk + trace + nu*v1 + mu*N,
      bulk - trace + nu*v1 + mu*N)

# Conjugacy at a point, then an integrated half-strip cut with W=(1-s)^2.
s, t = sp.symbols("s t", real=True)
h = t + 2*s*t + 3*s**2*t - t**3
P, T = sp.diff(h, s), -sp.diff(h, t)
W = (1-s)**2
def int_t(f):
    return sp.integrate(f, (t, 0, 1))


def int_s(f):
    return sp.integrate(f, (s, 0, 1))


L = int_s(W * (T**2 - P**2).subs(t, 1))
bulk = int_s(W*int_t(T**2-P**2) - 2*sp.diff(W, s)*int_t(t*T*P))
edge = -2*W.subs(s, 0)*int_t(t*T*P).subs(s, 0)
check("weighted conjugacy with endpoint", L-bulk-edge, L-bulk)

# Horizontal force on a conformal section.
ang, pressure = sp.symbols("ang pressure", real=True)
u, w = (m/R)*sp.cos(ang), (m/R)*sp.sin(ang)
xt, yt = -R*sp.sin(ang), R*sp.cos(ang)
res = (pressure+u**2)*yt - u*w*xt - (pressure + m**2/R**2)*yt
check("momentum flux across a tilted cut", res, res + 2*u*w*xt)

# v1 = -integral(beta), L2 = integral(beta^2-alpha^2), a = top angle.
a, L2, eps = sp.symbols("a L2 eps", real=True)
Y = d*(1 + eps*v1 + eps**2*L2/2)
J = Q*Y - Y**2/2 + m**2/(2*d)*(1 - eps*v1 + eps**2*L2/2) - b*(1-eps**2*a**2/2)
pred = m**2/(2*d)*(L2 - nu*v1**2 + mu*a**2)
res = J.expand().coeff(eps, 1)*eps + (J.expand().coeff(eps, 2) - pred)*eps**2
check("stationary force and quadratic term", res, res - b*a**2*eps**2)

# Physical linear rotation with Hamiltonian -J has frequency q/d.
M = mass-mu
omega_form = m**2*q*M
hamiltonian_hessian = m**2*q**2*M/d
check("physical symplectic normalization", omega_form*q/d - hamiltonian_hessian,
      omega_form - hamiltonian_hessian)

# Finite-interval Legendre identity at a vertical cut, with arbitrary slope.
Ht = sp.symbols("Ht", positive=True)
U = sp.symbols("U", real=True)
energy = m**2*U**2/Ht - m**2*(1+U**2)/(2*Ht)
force = (m**2/Ht**2 - m**2*(1+U**2)/(2*Ht**2))*Ht
cap_energy = -b*U**2/sp.sqrt(1+U**2) + b*sp.sqrt(1+U**2)
cap_force = -b/sp.sqrt(1+U**2)
check("bulk Legendre sign", energy+force, energy-force)
check("surface Legendre sign", cap_energy+cap_force, cap_energy-cap_force)
print("Scope: exact local identities only. See Sections 5-7 for half-line tracking.")
