"""Small algebraic checks for the PC-3970 proof. No PDE solver or dependencies."""

import math
from fractions import Fraction as F
from itertools import product


def require(condition, name):
    if not condition:
        raise ValueError(name)


def reject(test, label):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == label, "unexpected error")
        print("REJECTED", label)
        return
    raise RuntimeError("missed negative control " + label)


def image_entry(x, y, row, col):
    # Differentiate 2*pi*K at an argument, before taking the image difference.
    r2 = x*x + y*y
    v = (-y, x)
    rotation = ((0, -1), (1, 0))
    return F(rotation[row][col], r2) - F(2*v[row]*(x, y)[col], r2**2)


def kernel(sign):
    for x, y in product([-7, -1, 2, 9], [1, 4, 11]):
        for i, j in product(range(2), repeat=2):
            entry = image_entry(-x, -y, i, j) - image_entry(-x, y, i, j)
            expected = F(4*x*y, (x*x+y*y)**2) * ((1, 0), (0, -1))[i][j]
            require(entry == expected, "image derivative")
            if i == j == 0:
                right_or_left = 1 if x > 0 else -1
                require(entry * sign * right_or_left < 0, "reversed plateaux")


def image_velocity(point, source):
    # The positive factor 1/(2*pi) is suppressed.
    dx = point[0]-source[0]
    dy = point[1]-source[1]
    dy_bar = point[1]+source[1]
    d = dx*dx+dy*dy
    d_bar = dx*dx+dy_bar*dy_bar
    return (-dy/d + dy_bar/d_bar, dx/d - dx/d_bar)


def drift(force_fixed):
    wall = (F(0), F(0))
    left = (F(-4), F(1, 2))
    right = (-left[0], left[1])
    bump = image_velocity(wall, left)
    require(bump[0] > 0 and bump[1] == 0, "wall kernel sign")
    require(bump == image_velocity(wall, right), "odd core cancellation")
    obs = (F(3, 8), F(5, 4))
    a, b = image_velocity(obs, left)
    require(image_velocity((-obs[0], obs[1]), right) == (a, -b),
            "label reflection identity")
    # Odd pair plus a positive unmatched excess on the left.
    velocity = bump[0] * F(1, 32)
    tracked_speed = 0 if force_fixed else velocity
    require(velocity-tracked_speed == 0, "pinned material origin despite drift")


def tail(taper):
    # At fixed positive horizontal distance x, the tail integral from y upward
    # has primitive x/(2*(x*x+y*y)). Check its derivative and the tail fraction.
    for x, y in product([1, 3, 10], [0, 1, 7, 51]):
        den = 2*(x*x+y*y)
        minus_derivative = F(x*4*y, den**2)
        require(minus_derivative == F(x*y, (x*x+y*y)**2), "tail derivative")
        require(F(x, den)/F(1, 2*x) == 1/(1+F(y, x)**2), "tail ratio")
    theta = F(1, 8)
    # Integrate the larger envelope f^(-2) on both halves of width Z.
    for width in [2, 32, 128, 100000]:
        area = 2/theta*(1-1/(1+theta*width/2)) if taper else F(width)
        require(area <= 2/theta, "flat taper with claimed bounded envelope")


def faces(square):
    # Rational stress tests across k in [0.6, 2/3]. These are samples only.
    count = 0
    for k, c in product([F(3, 5), F(7, 11), F(2, 3)], [1, 4, 100]):
        theta = k/(2*c)
        c1 = c + 4*k/theta
        beta = c1+c+1
        d = 2*c1+3*c+k
        q = 2*(d+3)/(3*k)
        L = 1+2*(1+q)*(d+3)/theta
        require(L > c and beta > c1+c, "vertical faces")
        for m in map(F, [0, 1, 10, 10**4, 10**12]):
            Z = max(8*m/k, 4*(d+1)/k)
            cost = L*(1+m*m) if square else L
            for z in [F(0), m/(4*k), Z/4, Z/2, 3*Z/4, Z-1, Z]:
                w = Z-z
                f = 1+theta*min(z, w)
                dv = 2*k*z - 2*m - 2*c1 - c*f
                if z <= w:
                    dz = k*z+c+c*f-cost
                    estimate = 3*k*z/2-2*m-d+theta*cost/f
                    require(dv-theta*dz/f >= estimate, "outer reduction")
                    require(estimate > 0, "omitted squared expansion cost")
                    count += 1
                if w <= z:
                    dw = k*w+c*f
                    require(dv-theta*dw/f >= 3*k*z/2-2*m-d > 0, "inner face")
                    count += 1
    return count


def horizon(log_inverse_epsilon, T):
    # Illustration of the strict separation needed after (13) with C=C4=1.
    # The test is on logarithms to avoid underflow. No domain constants inferred.
    k = 2/math.pi
    lhs = math.exp(-T)*(1+log_inverse_epsilon)
    rhs = max(1+math.log(8), 1+math.log(2)+math.exp(k*T))
    require(lhs > rhs, "fixed comparison error on an extended horizon")


def main():
    kernel(-1)
    drift(False)
    tail(True)
    print("PASS image derivative, compression sign, wall drift, reflection and strip tail")
    print("PASS rational top-face samples", faces(True))
    horizon(100, 1)
    print("PASS illustrative finite-window separation")
    reject(lambda: kernel(1), "reversed plateaux")
    reject(lambda: drift(True), "pinned material origin despite drift")
    reject(lambda: tail(False), "flat taper with claimed bounded envelope")
    reject(lambda: faces(False), "omitted squared expansion cost")
    reject(lambda: horizon(100, 10), "fixed comparison error on an extended horizon")
    print("PASS auxiliary checks only. Expert review required.")


if __name__ == "__main__":
    main()
