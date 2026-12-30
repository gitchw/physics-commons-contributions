"""Algebra checks for proof.md. No numerical optimization or remote code."""
import sympy as s

r, a, t, x, gamma, p, v = s.symbols("r a t x gamma p v", positive=True)
a = r**2
P = (1-3*a)/(1+a)
B = (1-r)**2/(1+a)
V = (3-a)*(1-a)**2/(2*(1+a))
d = r*s.sqrt(1+a)
W = (1-r)**2/(3*a-1)
orig = (t-r**3)**2 + 2*a**2 + a
square = (t+r*(1-a))**2 + (1-a)**2
boundary = (1-3*a)*(1+a) + 2*r*t
primitive = -(1-a)**2/2
count = 0


def zero(expr):
    global count
    if s.factor(expr) != 0:
        raise ValueError("identity failed")
    count += 1


zero(orig + boundary - square)
zero(square - primitive.diff(r)*t - (1-3*a)*primitive - t**2 - (1+a)*V)
zero(P - (1-4*a/(1+a)))
zero(B - (1-2*r/(1+a)))
zero(B.diff(r) + 2*(1-a)/(1+a)**2)
zero(V.diff(r)/V + 2*r/(3-a) + 4*r/(1-a) + 2*r/(1+a))
zero(P + d.diff(r)/s.sqrt(1+a) - (2-a)/(1+a))
zero(V - d**2 - (1-3*a)*(a**2+3)/(2*(1+a)))
zero(B + P*W)
zero(W.diff(r) + 2*(1-r)*(3*r-1)/(3*a-1)**2)

# With positive weights A, D incorporating H, the reciprocal-speed gap
# has a square numerator. The common factor alpha_1 + alpha_2 is one.
A, D, j, k = s.symbols("A D j k", positive=True)
gap = A/j + D/k - (A+D)**2/(A*j+D*k)
zero(gap - A*D*(j-k)**2/(j*k*(A*j+D*k)))

# Pointwise length bound and its integral.
m = (s.sqrt(x**(-2)+gamma**2)-gamma)/2
zero(m*(1+r**2) - (r/x-gamma) - m*(r-1/(2*m*x))**2)
anti = s.sqrt(1+gamma**2*x**2) - s.asinh(1/(gamma*x)) - gamma*x
zero(s.simplify(anti.diff(x) - 2*m))

# Terminal ray, derivative with respect to v, and the two squares.
Q = 1-p+p*v**2
q = s.sqrt(Q)
h = Q**(-1/(2*p))
zero(h.diff(v)/h + v/Q)
zero(-Q*q.diff(v) + v*q - (1-p)*v*q)
zero(Q-v**2 - (1-p)*(1-v**2))
zero((v/q).diff(v) - (1-p)/q**3)
print("Exact algebraic identities:", count)

# Intentional sign, square and weight errors give nonzero residuals.
bad = [
    orig - boundary - square,
    V - d**2 - (1+3*a)*(a**2+3)/(2*(1+a)),
    B - P*W,
    (A/j + D/k - 2*(A+D)/(j+k)).subs({A: 1, D: 4, j: 1, k: 2}),
    Q-v**2 - (1-p)*(1+v**2),
]
for residual in bad:
    try:
        zero(residual)
    except ValueError:
        continue
    raise RuntimeError("bad identity passed")
print("Corrupted identities rejected:", len(bad))
print("Scope: symbolic checks only. The variational argument requires review.")
