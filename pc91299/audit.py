"""Separate exact cover audit, without importing the search or primary checker."""
from itertools import product
from json import loads
from math import prod
from pathlib import Path
import gzip

T = 2**44
U = 2**20
B = 345314186095736  # units of 10^-14
E = 1210618016120398
C = 10**14
PAIRS = [(i, j) for i in range(6) for j in range(i+1, 6)]
BITS = list(product((0, 1), repeat=5))


def require(test):
    if not test:
        raise ArithmeticError("cover audit failed")


def centered_test(cubes):
    # Basis e_j-e_5, j=0,...,4. Scale the quadratic form by C*T^3.
    a = [[B*T**3*(1+int(i == j)) for j in range(5)] for i in range(5)]
    for (s, t), weight in zip(PAIRS, cubes, strict=True):
        row = [int(t == j)-int(s == j)-int(t == 5) for j in range(5)]
        for i in range(5):
            for j in range(5):
                a[i][j] -= C*weight*row[i]*row[j]
    # Laplace expansion in the last row for each subset of the columns.
    minors = [1]
    for mask in range(1, 32):
        r = mask.bit_count()-1
        cols = [j for j in range(5) if mask & (1 << j)]
        minors.append(sum((-1)**(r+k)*a[r][j]*minors[mask ^ (1 << j)]
                          for k, j in enumerate(cols)))
    require(all(minors[(1 << k)-1] > 0 for k in range(1, 6)))


def corners(box, numerators):
    require(len(numerators) == 15 and all(type(z) is int and z > 0 for z in numerators))
    cubes = [t*t*t for t in numerators]
    centered_test(cubes)
    # Retain negative axial quadratics. For positive ones use the midpoint tangent.
    # This produces a concave function and we check all 32 corners.
    h = [0]
    for l, r in box:
        require((l+r) % 2 == 0)
        h.append(h[-1]+(l+r)//2)
    coeff = [T**3-15*t for t in cubes]
    intercept = 45*T*T*U*U*sum(numerators)
    for bits in BITS:
        x = [0]
        for interval, bit in zip(box, bits):
            x.append(x[-1]+interval[bit])
        value = intercept
        for (i, j), w in zip(PAIRS, coeff):
            z, m = x[j]-x[i], h[j]-h[i]
            value += w*(z*z if w < 0 else m*(2*z-m))
        require(value*C > 30*T**3*U**2*(E+800))


def main():
    data = loads(gzip.decompress(Path(__file__).with_name("tree.json.gz").read_bytes()))
    it = iter(data)
    counts = [0, 0]
    # Deliberately coarser reference intervals, justified by the anchor certificate.
    centers = [1189117599406, 1039899789150, 1004119063983, 1039899789150, 1189117599406]

    def visit(box, level):
        tag = next(it)
        if type(tag) is int and tag == -1:
            k = level % 5
            a, b = box[k]
            mid, rem = divmod(a+b, 2)
            require(not rem and a < mid < b)
            return sum(visit(box[:k]+[sub]+box[k+1:], level+1) for sub in ((a, mid), (mid, b)))
        if type(tag) is int and tag == 0:
            for interval, g in zip(box, centers):
                require(all(abs(x*10**12-g*U) + 2*U <= 50000000*U for x in interval))
            counts[0] += 1
        else:
            corners(box, tag)
            counts[1] += 1
        return prod(b-a for a, b in box)

    require(visit([(0, 4*U)]*5, 0) == (4*U)**5)
    sentinel = object()
    require(next(it, sentinel) is sentinel and len(data) == 2*sum(counts)-1)
    print(f"PASS separate audit: {counts[0]} local boxes, {counts[1]} centered matrices, "
          f"{32*counts[1]} corner inequalities, full volume")


if __name__ == "__main__":
    main()
