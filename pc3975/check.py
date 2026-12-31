"""Exact consistency checks for the PC-3975 argument. No PDE solver."""
from fractions import Fraction as Q
from itertools import product


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def endpoint(p):
    return min((p-1)/(2*p), Q(1, 4)) * (p-1)/(2*p-1)


def exponents():
    p = Q(6, 5)
    require(endpoint(p) == Q(1, 84), "example exponent")
    for p in map(Q, ("101/100", "6/5", "4/3", "2", "3", "17")):
        h = (p-1)/(2*p-1)
        require((1-1/(2*p-1))/2 == h, "low levels")
        require((p-1)/(2*p-1) == h, "high levels")
        require(1/(2*p/(p+1)) == (1+1/p)/2, "exterior interpolation")
        b = min((p-1)/(2*p), Q(1, 4))
        require((1-1/min(p, 2))/2 == b, "wall supremum")
        target = Q(99, 100)*endpoint(p)
        for j in range(1, 32):
            eps = Q(1, 2**j)
            s = min(p, 2) - eps
            gamma, q = 1-eps, 1+eps
            if s <= 1 or gamma <= 1/s or q >= p:
                continue
            eta = (gamma-1/s)/(1+gamma)
            beta = eta*(1-eps)
            theta = (1/q-1/p)/(1-1/p)
            if target < beta*h*theta:
                require(0 < beta < eta < b and s*(1+gamma) > 1, "strict powers")
                break
        else:
            raise AssertionError("no admissible exponents")
    print("PASS  exact powers at six p values including p=6/5, ceiling 1/84")


def profile():
    p, mu = Q(6, 5), Q(3, 2)
    l, centers = Q(1, 8), (Q(1, 3), -Q(1, 2))
    require(max(map(abs, centers))+l < 1 and abs(centers[0]-centers[1]) > 2*l,
            "embedded disks")
    require(mu*p < 2 and mu > 1, "Lp curl and unbounded velocity")
    require(Q(1, 64) < (2-mu)/(10-mu), "monotone inner radius")
    # Coefficients after factoring z^(-mu/2) from 2k+2z k_z.
    poly = (1, -4, 6, -4, 1)
    curl = [(2-mu+2*j)*a for j, a in enumerate(poly)]
    factor = [Q(0)]*5
    for j, a in enumerate((1, -3, 3, -1)):
        factor[j] += a*(2-mu)
        factor[j+1] -= a*(10-mu)
    require(curl == factor, "curl factorization")
    require(sum(c/(j+1-mu/2) for j, c in enumerate(curl)) == 0,
            "zero signed integral")
    print("PASS  disk separation, curl polynomial, monotone core and zero circulation")


def layers():
    # Radius squared is the area coordinate on a unit disk (area divided by pi).
    # Nonincreasing step data with a plateau, jumps and both signs.
    f = (7, 3, 3, 0, -1, -4)
    n = len(f)
    count = 0
    for sigma, j, y in product((-1, 1), range(n), range(-10, 11)):
        t = Q(2*j+1, 2*n)

        def level(z):
            return Q(sum(x > z for x in f), n)

        def primitive(x):
            return (1 if x >= 0 else -1)*sum(
                1-2*level(z) for z in range(min(x, 0), max(x, 0)))

        a, b = sigma*y, f[j]
        gap = primitive(a)-primitive(b)-(1-2*t)*(a-b)
        integral = sum(2*abs(t-level(z)) for z in range(min(a, b), max(a, b)))
        require(gap == integral and (gap == 0) == (a == b), "layer identity")
        count += 1
    # Exact integral of |t-c| over unions of grid intervals.
    n = 7
    for cut, mask in product(range(2*n+1), range(2**n)):
        c = Q(cut, 2*n)
        area = cost = Q(0)
        for j in range(n):
            if (mask >> j) & 1:
                a, b = Q(j, n)-c, Q(j+1, n)-c
                area += b-a
                cost += (abs(b)*b-abs(a)*a)/2
        require(4*cost >= area*area, "layer area bound")
    print(f"PASS  {count} signed layer gaps and 1920 exact area inequalities")


def stress():
    # Evaluate V^T J Hess(psi) V for rational orthonormal polar frames.
    for c, s in ((Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13))):
        for a, b in ((-4, -4), (3, -2)):
            hxx = a*c*c+b*s*s
            hxy = (a-b)*s*c
            hyy = a*s*s+b*c*c
            for vr, vt in product(range(-2, 3), repeat=2):
                x, y = vr*c-vt*s, vr*s+vt*c
                actual = -x*(hxy*x+hyy*y)+y*(hxx*x+hxy*y)
                require(actual == (a-b)*vr*vt, "polar contraction")
    radial, angular = (3, -2, 4, -5), (1, 1, -2, 3)
    def flux(v, swirl):
        return sum(r*(t+swirl) for r, t in zip(v, angular))
    require(flux(radial, 19) == flux(radial, 0), "circle cancellation")
    print("PASS  polar stress, isotropic Hessian and zero-flux cancellation")
    return flux((3, -2, 4, -4), 19) == flux((3, -2, 4, -4), 0)


def controls(bad_flux):
    # On radius eps choose amplitude eps^(-2/p), p=6/5, eps=1/8.
    # Normalized total mass is 1/2. Its first absolute moment is only 1/24.
    mass = Q(32, 64)
    first = Q(2, 3)*mass/8
    require(first == Q(1, 24), "concentrated mass")
    negatives = {
        "critical power falsely included in L^(4/3)": Q(3, 2)*Q(4, 3) < 2,
        "core crosses sign change": Q(1, 4) < Q(1, 19),
        "nonzero radial flux cancels": bad_flux,
        "first moment alone bounds mass with factor ten": mass <= 10*first,
        "upper rate endpoint admissible": Q(1, 84) < endpoint(Q(6, 5)),
        "wall exponent positive at gamma=1/s": (Q(5, 6)-1/Q(6, 5)) > 0,
    }
    for label, passed in negatives.items():
        require(not passed, label)
        print("REJECT  " + label)


if __name__ == "__main__":
    exponents()
    profile()
    layers()
    controls(stress())
    print("PASS  local algebra and negative controls only. Expert review required.")
