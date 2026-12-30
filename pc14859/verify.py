"""Exact local algebra checks for proof.md. Run with Python -B and SymPy."""
import sympy as s

Q = s.Rational
passed = []
rejected = []


def check(name, expr):
    if s.simplify(expr) != 0:
        raise ArithmeticError(name + " failed: " + str(expr))
    passed.append(name)


def reject(name, expr):
    if s.simplify(expr) == 0:
        raise ArithmeticError(name + " was not rejected")
    rejected.append(name)


def f(y, h):
    return y*(h + y - y**2)


def F(y, h):
    return h*y**2/2 + y**3/3 - y**4/4


# Start from Cartesian derivatives of a tangential tensor at (x,0).
x, eps, c, lam = s.symbols("x eps c lambda", positive=True)
z, y, v, h, d, u, p, B, J = s.symbols("z y v h d u p B J", real=True)
r = s.sqrt(x**2+z**2)
S = s.Function("S")
M = s.Function("rho")
qxx = S(r)*(z**2-x**2)/(2*r**2)
qxz = -S(r)*x*z/r**2
div = (s.diff(qxx, x)+s.diff(qxz, z)).subs(z, 0)
lap = (s.diff(qxx, x, 2)+s.diff(qxx, z, 2)).subs(z, 0)
strain = (s.diff(M(r), x, 2)-s.diff(M(r), z, 2)).subs(z, 0)
check("radial divergence", div + S(x).diff(x)/2 + S(x)/x)
check("radial Laplacian", -2*lap - S(x).diff(x, 2) - S(x).diff(x)/x + 4*S(x)/x**2)
check("traceless strain", strain - M(x).diff(x, 2) + M(x).diff(x)/x)
reject("omitted angular potential", -2*lap - S(x).diff(x, 2) - S(x).diff(x)/x)
reject("reversed curvature flux", div + S(x).diff(x)/2 - S(x)/x)

# Formal differentiation along (2), v = y'.
hp = 2*y/x + d
vp = (u - f(y, h))/eps**2 - v/x + 4*y/x**2


def total(expr):
    return (s.diff(expr, x) + v*s.diff(expr, y)
            + hp*s.diff(expr, h) + vp*s.diff(expr, v))


dp = s.symbols("dp")
check("density elimination", total(v+2*y/x) + dp - (v+hp)/x
      - (vp+v/x-4*y/x**2+dp-d/x))
check("running mass", total(x**2*h)-2*x*(h+y)-x**2*d)
check("potential derivative", s.diff(F(y, h), y)-f(y, h))
E = eps**2*v**2/2 + F(y, h)
H = E + eps**2*(y*v/x-y**2/x**2)
rhs = (y**4-h*y**2)/x + 6*eps**2*y**2/x**3 + (v+y/x)*u + y**2*d/2
check("energy with errors", total(H)-rhs)
reject("bare energy in place of corrected energy", total(E)-rhs)
hm = -Q(2, 9)
j0 = Q(2, 3)
check("completed squares", H - eps**2*(v+y/x)**2/2 + 3*eps**2*y**2/(2*x**2)
      + (hm-h)*y**2/2 + y**2*(y-j0)**2/4)
check("energy at equilibrium", F(y, y**2-y)-y**3*(3*y-2)/12)
check("trace energy", F(J, B)-J**2*(B-hm-(J-j0)**2/2)/2)
reject("core matched at the linear threshold", F(1, 0))
reject("front matched at the Lambert fold", F(Q(1, 2), -Q(1, 4)))
a0, b0 = s.symbols("a0 b0", positive=True)
check("growth inequality square", 3*a0**2+b0**2-(a0+s.sqrt(Q(2, 3))*b0)**2
      - 2*(a0-b0/s.sqrt(6))**2)

# Differentiate both obstacle ansatzes with arbitrary W, then use the pulse ODE.
W = s.Function("W")
t = s.symbols("t")
k = s.sqrt(c/x)


def residual(scale, arg):
    # Differentiate first with t independent, then apply t = arg(x).
    def D(expr):
        return s.diff(expr, x)+s.diff(expr, t)*s.diff(arg, x)
    w = scale*W(t)
    expr = eps**2*(D(D(w))+D(w)/x-4*w/x**2)+f(w, h)
    return expr.subs(W(t).diff(t, 2), -f(W(t), p))


L = residual(k, (x-c)/eps)
L0 = k*W(t)*(h-p+(k-1)*W(t)-(k**2-1)*W(t)**2-Q(15, 4)*eps**2/x**2)
check("compact pulse", L-L0)
reject("flat pulse curvature", L-L0-Q(15, 4)*eps**2*k*W(t)/x**2)
U = residual(x**2, (x**2-1)/(2*eps))
U0 = x**2*W(t)*(h-x**2*p+x**2*(1-x**2)*W(t)**2)
check("wall obstacle", U-U0-6*eps*x**2*W(t).diff(t))
reject("wall drift coefficient five", U-U0-5*eps*x**2*W(t).diff(t))

# Green map evaluated on a basis of monomial forcings.
n = s.symbols("n", positive=True)
green = J*x**2 - x**2*(1-x**n)/(n*(n+4))
check("inverse on positive powers", green.diff(x, 2)+green.diff(x)/x-4*green/x**2-x**n)
resonant = J*x**2+x**2*s.log(x)/4
check("inverse on constants", resonant.diff(x, 2)+resonant.diff(x)/x-4*resonant/x**2-1)
check("exterior integral", s.diff(x**(2/(1+lam)), x)-2*x*x**(-2*lam/(1+lam))/(1+lam))
check("radial integral", s.diff(x-j0-s.log(x/j0)/2, x)-(2*x-1)/(2*x))
radius = s.sqrt(x/j0)*s.exp(j0-x)
check("width slope", (-radius.diff(x)/(2*x-1)).subs(x, j0)-Q(3, 4))
q = Q(1, 3)
check("coexistence interval endpoint", hm+(q-j0)**2/2+Q(1, 6))
if not (F(q, -Q(1, 5)) < 0 < F(j0, -Q(1, 5))):
    raise ArithmeticError("coexistence witness")
reject("trace identified with the upper equilibrium", f(q, -Q(1, 5)))
a = Q(1, 2)/(Q(1, 100)+Q(1, 2))
w2 = a**2
core = 1+w2*hm
front = 1+w2*j0**2
amp = w2*j0/a
check("core density", core-Q(18409, 23409))
check("front density", front-Q(33409, 23409))
check("front amplitude", amp-Q(100, 153))
if not core > w2*(1/a-1):
    raise ArithmeticError("moment check")
# Rational margins in section 5.6. Use pi < 4 for the time bound.
e = Q(1, 100000)
b = -Q(1, 5)
inner = -Q(21, 100)
outer = -Q(9, 50)
center = Q(499, 500)
left = Q(997, 1000)
tail = Q(995, 1000)
gap = Q(1, 1000)
margins = {
    "half duration": 20**2*(inner-hm)-4,
    "support left": center-20*e-left,
    "support right": Q(999, 1000)-center-20*e,
    "k squared": gap-20*e/left,
    "pulse height": 1-(1+gap)*j0,
    "p_t bound": b-inner-2*(1-left)/left-3*gap,
    "curvature": gap-Q(15, 4)*e**2/left**2,
    "tail rate min": hm+(q-j0)**2/2-outer-Q(1, 100),
    "tail rate max": Q(1, 4)+outer,
    "upper sign": outer-b-(Q(10, 9)+3)*e,
    "center growth": 3-(1+2*Q(36, 100))**2,
    "h increase": hm+Q(9, 10)-Q(2, 3),
    "final interval": b-2*(1-tail)/tail-hm,
    "potential turns": -f(Q(3, 4), b),
    "speed bound": 2*(Q(36, 100)*Q(2, 3)**2/20-Q(1, 160))-Q(1, 20)**2,
    "variation": (1-tail)*tail/(20*e)-1,
    "physical moments": 1-w2*(Q(9, 10)+1/a-1),
}
for name, value in margins.items():
    if value <= 0:
        raise ArithmeticError(name + " has no strict margin")
if margins["variation"] != Q(191, 8):
    raise ArithmeticError("unexpected variation margin")
print("identities:", len(passed))
print("positive rational margins:", len(margins))
print("mutations rejected:", len(rejected))
for name in rejected:
    print("  rejected:", name)
print("B = -1/5: F(1/3,B) =", F(q, -Q(1, 5)), "F(2/3,B) =", F(j0, -Q(1, 5)))
print("example: a =", a, "w^2 =", w2, "core =", core, "front =", front, "S =", amp)
print("PASS: auxiliary exact algebra only")
