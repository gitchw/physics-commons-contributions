"""Recheck the 63-entry numerical template of Zhang and Cui, proof.md section 5."""
from functools import lru_cache
from math import gcd

# Source: DelicateNorman/michelson-blind-frequencies, commit 983e561,
# proof.md, section 5. The template and its original proof are theirs.
PATTERN = "-+-++--++0+--+-0+--+--+-+0+-++-0-++-+0+-+--+--+0-+--+0++--++-+-"


def divrem(a, b):
    if b[-1] != 1:
        raise ValueError("need a monic divisor")
    a = list(a)
    q = [0] * (len(a)-len(b)+1)
    for i in reversed(range(len(q))):
        q[i] = a[i+len(b)-1]
        for j, x in enumerate(b):
            a[i+j] -= q[i]*x
    return q, a[:len(b)-1]


@lru_cache(None)
def phi_poly(n):
    # z^n-1 is the product of the cyclotomic polynomials indexed by divisors.
    a = [-1] + [0]*(n-1) + [1]
    for d in range(1, n):
        if not n % d:
            a, rem = divrem(a, phi_poly(d))
            if any(rem):
                raise ValueError("non-exact division")
    return a


def check_template():
    t = ["-0+".index(x)-1 for x in PATTERN]
    m = [sum(c*j**k for j, c in enumerate(t)) for k in range(7)]
    if len(t) != 63 or t != t[::-1] or m != [0]*6+[-227381760]:
        raise ValueError("template moments or symmetry")
    orders = []
    for n in range(1, 2*62**2+1):
        count = 0
        for k in range(1, n+1):
            count += gcd(n, k) == 1
            if count > 62:
                break
        if count <= 62 and not any(divrem(t, phi_poly(n))[1]):
            orders.append(n)
    if orders != [1, 2, 4, 8]:
        raise ValueError("template orders")
    print("Zhang-Cui template moments", m, "root orders", orders)


if __name__ == "__main__":
    check_template()
