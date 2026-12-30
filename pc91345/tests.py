"""Independent identities and negative controls. No external packages."""
from math import comb, factorial
import verify as v

D, M = v.D, v.M


def equal(a, b):
    if a != b:
        raise ArithmeticError("test mismatch")


def reject(label, action):
    try:
        action()
    except ArithmeticError:
        print("rejected:", label)
        return
    raise ArithmeticError("accepted bad input: " + label)


def value(coeff, x, y):
    return sum(a*x**j*y**(len(coeff)-1-j) for j, a in enumerate(coeff))


def power(coeff):
    # Deliberately no packed arithmetic or production conversion matrices.
    p = [0]*len(coeff)
    for j, a in enumerate(coeff):
        for k in range(len(coeff)-j):
            p[j+k] += a * (-1)**k * comb(len(coeff)-1-j, k)
    return p


def direct(f, g):
    # Integrate term by term by expanding (t-x)^j as an ordinary polynomial.
    out = [0]*(M+1)
    fac = factorial(M)
    for i, a in enumerate(power(f)):
        for j, b in enumerate(power(g)):
            if a and b:
                out[i+j+1] += a*b*sum(
                    (-1)**l*comb(j, l)*(fac//(i+l+1)) for l in range(j+1))
    return out


def run():
    f = [((j*71 + 13) % 199 - 99) * (1 << (j+7)) for j in range(D+1)]
    g = [j*j - 35*j + 3 for j in range(D+1)]
    for a, b in [(f, g), (g[::-1], f[::-1])]:
        actual = v.triangle(3*v.pack(a)*v.pack(b) + v.pack(b)**2)
        expected = [3*x+y for x, y in zip(direct(a, b), direct(b, b))]
        equal(power(actual), expected)
    print("direct polynomial integration vs packed products: PASS")
    for a in (f, f[::-1]):
        for x, y in [(0, 1), (1, 0), (2, 5), (3, 2)]:
            equal(value(v.left_half(a), x, y), value(a, x, x+2*y))
    print("half-band substitutions including endpoints: PASS")

    one = [v.W*comb(D, i) for i in range(D+1)]
    first = v.triangle(2*v.pack(one)**2)
    second = v.triangle(v.pack(one)**2)[::-1]
    # At 2+t the two numerators are 2t and 1-t.
    for j in range(M+1):
        equal(first[j], v.W**2*v.FACT*2*(comb(M-1, j-1) if j else 0))
        equal(second[j], v.W**2*v.FACT*comb(M-1, j))
    a = v.multiplier(2)
    approx = v.propose(first, a)
    v.validate(first, approx, a)
    v.validate(second, v.propose(second, a), a)
    print("exact two-count law on [2,3]: PASS")
    reject("nonzero endpoint for a vanishing probability",
           lambda: v.validate(first, [1]+approx[1:], a))
    reject("dropped symmetric split",
           lambda: v.validate([x//2 for x in first], approx, a))
    reject("unreversed second triangle",
           lambda: v.validate(second[::-1], v.propose(second, a), a))
    reject("packing overflow", lambda: v.pack([1 << v.LIMIT]+[0]*D))
    equal(v.sign_ok([(1, 3, 1)], 2, 1, 1, 1), True)
    equal(v.sign_ok([(1, 2, 1)], 2, 1, 1, 1), False)
    equal(v.sign_ok([(1, 1, 1)], 2, 1, 1, 1), False)
    equal(v.sign_ok([(1, 3, 1), (1, 1, 1)], 2, 1, 1, 1), False)
    print("sign controls (simple, double, nonreal, one bad coordinate): PASS")


if __name__ == "__main__":
    run()
