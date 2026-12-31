"""Rational certificates for the bounds in proof.md. Run with python -B check.py."""
from fractions import Fraction as F
from math import isqrt
from hull import require, reject, check_upper


def L(v):
    return 2*v**3 / (1+v*v)**2


def b(v):
    return v*v*(3+v*v) / (1+v*v)**2


def atan_sum(q, n):
    return sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(n))


PI = F("3.14159265")
ROOT3 = F("1.73205080")
C6 = PI*ROOT3/6


def constants():
    require(16*atan_sum(5,10)-4*atan_sum(239,3) > PI, "Machin lower bound")
    require(ROOT3**2 < 3, "sqrt3")
    require(F("2.23606797")**2 < 5, "sqrt5")
    require(F("0.7265426")**2 > 5-2*F("2.23606797"), "tan36")
    print("PASS elementary constants")


def floor_cuberoot(m):
    a = 1 << ((m.bit_length()+2)//3)
    while True:
        z = (2*a + m//(a*a))//3
        if z >= a:
            require(a**3 <= m < (a+1)**3, "integer cube root")
            return a
        a = z


def switch(x,v,n=512):
    # Integrand for T_x(v) is convex in w. Enclose midpoint and trapezoid sums.
    require(0 < x < v < 1, "parameter order")
    scale = 10**13
    step = (v-x)/n
    def sample(i):
        w = x+step*i/2
        cube = (1+v*v)**2 * (1-w*w/3)**3 / ((v*w)**3*(1+w*w)**5)
        return floor_cuberoot((scale**3*cube.numerator)//cube.denominator)
    lo = sum(sample(i) for i in range(1,2*n,2))
    hi2 = sample(0)+sample(2*n)+2*sum(sample(i) for i in range(2,2*n,2))+2*n
    return lo*step/scale, hi2*step/(2*scale)


def sqrt_down(x):
    scale = 10**13
    return F(isqrt(x.numerator*scale**2//x.denominator),scale)


def log_down(v):
    z = (1-v)/(1+v)
    partial = sum(z**(2*i+1)/(2*i+1) for i in range(10))
    return -2*(partial + z**21/(21*(1-z*z)))


def down(q):
    digits = str((q.numerator*10**8)//q.denominator).zfill(9)
    return digits[:-8] + "." + digits[-8:]


def harmonic():
    # T_j and T'_j at z, checking the rational and pi*sqrt(3) parts separately.
    coeff = [(0, F(1,6)), (F(1,6), F(1,27)), (0, -F(5,36)),
             (0, -F(1,18)), (0, -F(1,36)), (-F(1,6), F(1,54))]
    for z in [F(-1), F(-1,2), F(1,2), F(1)]:
        T, H = [1,z], [0,1]
        for _ in range(4):
            H.append(2*T[-1]+2*z*H[-1]-H[-2])
            T.append(2*z*T[-1]-T[-2])
        for i in range(2):
            value = sum(c[i]*v for c,v in zip(coeff,T))
            slope = sum(c[i]*v for c,v in zip(coeff,H))
            if abs(z) == 1:
                require(value == 0, "endpoint")
            else:
                r = F(1,3) if z > 0 else F(1,6)
                require(value == (0,r)[i] and slope == (1,-4*z*r/3)[i],
                        "Hermite data")
    print("PASS area polynomial at all interpolation nodes")


def all_profiles():
    # Only s is uncertain. Propagate the coefficient D=t^2(c+L/2)
    # with a lower bound for the drag and two bounds for the sign checks.
    x = F("0.391")
    v = [F(200,257-6*i) for i in range(10)]
    s0,s1 = switch(x,v[0])
    require(0 < s0 <= s1 < F("0.73"), "first switch")
    D0,D1 = [3*L(v[0])*s**2/2 for s in (s0,s1)]
    value = PI*b(x)
    for i,z in enumerate(v):
        t = F(70+3*i,100) if i else s0
        tmax = t if i else s1
        r = F(73+3*i,100)
        if i:
            jump = t*(b(z)-b(v[i-1])) + t**2*(L(z)-L(v[i-1]))/2
            D0 += jump
            D1 += jump
            require(D1 <= 3*L(z)*t*t/2, "c above L")
        require(D0 >= L(z)*r*r/2, "negative c")
        value -= 4*(r-t)*(3*L(z)/2-D0/(r*tmax))
    require(value > F("0.93663"), "all-profile target")
    print("PASS all profiles >", down(value))


def cyclic(x,v,C,integral=False):
    s0,s1 = switch(x,v)
    require(0 < s0 <= s1 < 1, "switch interval")
    u0 = sqrt_down(s0**2*(3-2*s0*v))
    u1 = sqrt_down(s1**2*(3-2*s1*v))+F(1,10**13)
    require(s1 < u0 <= u1 < 1, "second switch")
    D = L(v)*(F(3,8)*(v**-4-1)+(v**-2-1)/2+log_down(v)/2)
    require(D > 0 and u0+(1-u1*v)*D >= 1, "short final interval")
    # M = 2u - 3s/2 - v*(u^2-s^2)/2 - u^2/(2s).
    middle = 2*u1-3*s0/2-v*(u0**2-s1**2)/2-u0**2/(2*s1)
    penalty = L(v)*(middle + (1-u0*v)*(1-u0))/C
    require(0 < penalty < b(x), "penalty range")
    if integral:
        require(s0 > F("0.3839") and 3*u1*v < 2, "weight interval")
        # pi/C_6 = 2 sqrt(3). Use the equivalent 6/sqrt(3).
        peak = 6*L(v)*(1-u0*v)/ROOT3
        require(peak < F("0.5522"), "peak weight")
        require(2*(F("1.14172")-F("1.138183")) > peak*F("0.0128"), "energy")
        print("PASS third moment integral > 0.0128 for competitive C3 profiles")
    return PI*(b(x)-penalty)


def rotations():
    tests = [
        ("C3", "0.40621", "0.775806", 2*C6/3, "1.05989"),
        ("C4", "0.43024", "0.699232", PI/4, "1.10602"),
        ("C5", "0.44545", "0.659254", PI/(5*F("0.7265426")), "1.12858"),
        ("C6 or higher", "0.45619", "0.634346", C6, "1.14172"),
        ("small modes", "0.45619", "0.634346", 89*C6/90, "1.13840"),
    ]
    for name,x,v,C,target in tests:
        bound = cyclic(F(x),F(v),C,integral=(C == C6))
        require(bound > F(target), name+" target")
        print("PASS", name, ">", down(bound))
    reject(lambda: cyclic(F("0.46"), F("0.634346"), C6), "short final interval")
    reject(lambda: switch(F("0.5"), F("0.4")), "parameter order")


if __name__ == "__main__":
    constants()
    harmonic()
    all_profiles()
    rotations()
    check_upper()
