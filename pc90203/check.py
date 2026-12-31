"""Finite arithmetic and counterexamples for proof.md, using only the standard library."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def reject(statement, name):
    require(not statement, "missed negative control " + name)
    print("REJECTED  " + name)


def moment(indices, ball=False):
    """Normalized spherical monomial moment via Gaussian pairing, optionally in the ball."""
    counts = [indices.count(i) for i in range(3)]
    if any(n % 2 for n in counts):
        return F(0)
    d = len(indices)
    value = F(prod(prod(range(1, n, 2)) for n in counts), prod(range(3, 3+d, 2)))
    return value * F(3, d+3) if ball else value


def hessian():
    # The coordinate singled out in x_1 h is index 0 here.
    tt = uu = tu = F(0)
    for i, j in product(range(3), repeat=2):
        lin = [int(i == 0 and k == j) + int(j == 0 and k == i)
               + int(i == j and k == 0) for k in range(3)]
        cubic = (i, j, 0)
        for k in range(3):
            inner = moment(cubic+(k,))
            require(inner == F(lin[k], 15), "cubic projection")
            tu += lin[k]*inner
            tt += lin[k]**2*moment((k, k))
        uu += moment(cubic+cubic)
    require((3*tt, 3*uu, 3*tu) == (15, 1, 3), "Hessian moments")
    a, b = 3*tu**2/tt, 3*(uu-tu**2/tt)
    require((a, b) == (F(3, 5), F(2, 5)), "Hessian channels")
    # On clearing the denominators, polynomial degrees are at most four.
    for n in range(7):
        d = F(n, 24)
        u, v = 3-d, 2+d
        ratio = (u/v)**2
        require(a*u*u + b*ratio*v*v == u*u, "mass coefficient")
        require(a*u - b*ratio*v == u*d/v, "derivative coefficient")
        # Gamma(z+1) = z Gamma(z), after extracting h_1.
        require(16*((u/2)*(d/2))**2 == u*u*d*d, "pair recurrence")
    print("PASS      angular moments and polynomial identities, weights 3/5 and 2/5")
    reject(a*9 + b*4 == 9, "replace degree-three Hardy weight by degree one")
    # Count ordered versus unordered directly at a nonsingular configuration.
    pts = (0, 1, 3, 8)
    ordered = sum(F(1, abs(x-y)**5) for x in pts for y in pts if x != y)
    unordered = sum(F(1, (x-y)**5) for x in pts for y in pts if x > y)
    require(ordered == 2*unordered, "pair factor")
    reject(ordered == unordered, "identify ordered and unordered interactions")


def local(d):
    # Coarse pi bounds 3 < pi < 4. Upper bounds for the regularized local integral.
    require(2*16*(F(1, 2)+4) < 150 and 2*F(4, 4)*F(1, 2) > F(1, 10),
            "kinetic normalization")
    require(F(1, 1000) < F(1, 30)**2 and 2*30**2 < 10**4, "gamma bounds")
    require(F(5, 3)/3 > F(1, 2) and 2*2**2*3**2 == 72, "degree-one upper bound")
    require(2*F(1, 1000)*F(1, 2)/16 > F(1, 10**5), "hemisphere")
    require(20*16*2*F(4, 3) < 10**4, "exterior tail")
    # Derivatives for chi(r) r^(-alpha), alpha <= 5/4, r >= 1/8.
    require(64*(10+6) <= 2000 and 64*(180+2*10*6+96) < 10**5, "cutoff")
    require(10**5 + 64*12*16 < 10**6, "Taylor remainder")
    require(20*(16*10**6 + 8**4*(16*5+10)) < 10**10, "far field")
    M = 10**30
    floor = F(1, 10**11)
    for loss in (10**4*10**18, 10**10):
        require((F(M, 10**5)-loss)/(2*M*10**4) > floor, "regional floor")
    require((1-F(1, 10**5))/2 > floor and M+10**7 <= 10**31, "inner floor")
    # exp(-100) < (3/8)^100 since e > 8/3. For t < -200 integrate explicitly.
    tail = 2*10**31*F(3, 8)**100
    require(2*tail < 1 and 1+2*20200+406*tail < 10**5, "log moments")
    require(1+201*d <= 2 and 2*10**5*d <= floor, "derivative absorption")
    require(72*20*3 <= 10**4, "log mass cost")
    require(2*9**4*1000 / F(4*448) + 8 <= 10**6*(1-F(24, 448)), "radial average")
    require(64*1000 + 2*9*25*24**2 < 10**6, "Hessian average")
    require(4*10**6*(10**6+1) <= 10**14, "complement bound")
    require(10**19*d*d <= min(1, 10**4*d), "other harmonics")
    print("PASS      regional constants and endpoint absorption")
    # With u=x_1 the regional energy is zero, normalized mass is 1/5,
    # and normalized potential is 1/(2*d). Test using m >= 10^-3.
    reject(0 >= F(1, 1000)*d*d/(2*d), "drop the local mass error for a linear function")


def geometry():
    require(F(4, 31) < F(1, 4), "long differences survive")
    require(256*8/F(2*4) <= 256, "projection")
    require(comb(5, 3) == 10 and 22*(11-10) >= 11, "rank")
    require(moment((0, 0), True) == F(1, 5), "linear variance")
    diag = moment((0, 0, 0, 0), True) - F(1, 25)
    off = moment((0, 0, 1, 1), True) - F(1, 25)
    require(diag+2*off == F(4, 175) and diag-off == F(2, 35), "quadratic variance")
    require((16**2-5-175)**2 > 4*5*175, "evaluation differences")
    require(2*comb(9, 2)*16**4 < 5*10**6, "triple projection")
    require(2*(1+F(8, 33))**3 < 16 and 32*33**5*2 < 10**10, "dyadic packing")
    # Exhaustive small collinear configurations including ties and very tight pairs.
    from itertools import combinations
    cases = 0
    for n in range(3, 7):
        for xs in combinations((0, 1, 2, 31, 32, 33, 65, 1000, 1001), n):
            tau = {x: sorted(abs(x-y) for y in xs if y != x)[1] for x in xs}
            cost = F(0)
            for x in xs:
                active = 0
                for y in xs:
                    if x == y:
                        continue
                    D = min(abs(z-y) for z in xs if z not in (x, y))
                    if 32*abs(x-y) < D:
                        active += 1
                        require(32*tau[x] <= 33*D, "local scale")
                    else:
                        cost += F(1, abs(x-y)**5)
                        require(tau[x] <= 33*abs(x-y), "omitted distance")
                require(active <= 1, "disjoint balls")
            require(cost <= 10**10*sum(F(1, t**5) for t in tau.values()), "omitted sum")
            cases += 1
    print("PASS      projection, geometry and", cases, "collinear configurations")
    # The two spectators are near opposite edges of a unit ball.
    xs = (F(-9, 10), F(9, 10))
    radius = (xs[1]-xs[0])/4
    y, z = xs[0], xs[0]+F(1, 3)
    require(abs(y) < 1 and abs(z) < 1 and abs(y-z) > F(1, 4), "control geometry")
    reject(abs(z-xs[0]) >= radius, "enlarge isolated balls to D/4 and keep all long differences")


def feedback(q, exponent):
    return F(5, 4)*5*10**6*2**5*F(1, q**(exponent-5))


def net(d):
    return F(1, 10**17) - 10**4*33**5*d - 10**15*d*d


def assembly(d):
    q = 50
    require(F(q-1, q)**3 > F(4, 5) and 16/F(7, 2) < 5, "centre and scale integrals")
    rho = feedback(q, 10)
    require(rho == F(16, 25), "scale feedback")
    coeff = F(5, 4)*22*256*5*q**5*5*150
    require(coeff/(1-rho) < 10**17, "second-neighbour bound")
    require(net(d) >= F(1, 10**18), "theorem remainder")
    print("PASS      feedback", rho, "and S <= 10^17 L")
    print("PASS      delta = 10^-30 gives net coefficient >= 10^-18")
    reject(feedback(q, 6) < 1, "use volume alone with the same majorant")
    reject(feedback(40, 10) < 1, "absorb with scale ratio 40 using the stated bounds")
    reject(net(F(1, 10**28)) >= 0, "extend this arithmetic estimate to delta = 10^-28")
    reject(net(F(1, 2)) >= 0, "infer the fourth-order case from these constants")


if __name__ == "__main__":
    delta = F(1, 10**30)
    hessian()
    local(delta)
    geometry()
    assembly(delta)
    print("Finite checks only. The analytic argument requires expert review.")
