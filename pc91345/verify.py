"""Exact certificate for PC-91345, all real 1 < s <= 64. See finite.md."""
import argparse
from math import comb, factorial, isqrt

N, D, W, E = 64, 70, 1 << 384, 1 << 48
M = 2 * D + 1
FACT = factorial(M)
# Each packed input digit is checked to be < 2**LIMIT in magnitude.
LIMIT = W.bit_length() + factorial(D).bit_length() + 2 * D + 10
WIDTH = 2 * LIMIT + 3 * N.bit_length() + D.bit_length() + 8
HALF = 1 << (WIDTH - 1)
MASK = 2 * HALF - 1
INTEGER = int


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def basis_matrix(deg):
    return [[comb(deg-i, j-i) for i in range(j+1)] for j in range(deg+1)]


LIFT = basis_matrix(M)
LOW = basis_matrix(D)
JET = [[(-1)**(j-i) * factorial(j) * a for i, a in enumerate(row)]
       for j, row in enumerate(LOW)]
SCALE = [FACT // factorial(j) for j in range(M+1)]


def apply(matrix, v):
    require(len(matrix) == len(v), "dimension")
    return [sum(a*b for a, b in zip(row, v)) for row in matrix]


def pack(coeff):
    x = INTEGER(0)
    for digit in reversed(apply(JET, coeff)):
        require(abs(digit) < 1 << LIMIT, "input packing bound")
        x = (x << WIDTH) + digit
    return x


def triangle(x):
    """Recover the sum of triangular convolutions in degree M, scaled by M!."""
    power = [0]
    for j in range(1, M+1):
        digit = int((x + HALF) & MASK) - HALF
        power.append(digit * SCALE[j])
        x = (x - digit) >> WIDTH
    require(x == 0, "packed overflow")
    return apply(LIFT, power)


def products(bands, total, side):
    # Combine the two orders only for distinct band indices.
    out = {}
    for i in range(total//2+1):
        j = total-i
        for k, x in bands[i][side].items():
            for ell, y in bands[j][side].items():
                m = k+ell+1
                out[m] = out.get(m, 0) + (1 if i == j else 2)*x*y
    return out


def multiplier(n):
    # ((n-1)(1-t)+nt) ((1-t)+t)^D
    return [(n-1)*comb(D, i) + (n*comb(D, i-1) if i else 0)
            for i in range(D+2)]


def propose(H, a):
    """Heuristic only. Solve from the two endpoints with integer rounding."""
    f = [0]*(D+1)
    for right in (0, 1):
        b = a[::-1] if right else a
        for i in range((D+2-right)//2):
            j = -1-i if right else i
            v = H[j] // (W*FACT)
            v -= sum(b[i-l]*f[-1-l if right else l] for l in range(i))
            f[j] = (v + b[0]//2)//b[0]
    return f


def validate(H, f, a):
    require(len(f) == D+1 and min(f) >= 0 and max(f) > 0, "coefficient signs")
    for j in range(M+1):
        V = W*FACT*sum(a[j-i]*f[i] for i in range(max(0, j-D-1), min(D, j)+1))
        require(E*abs(V-H[j]) <= V, "residual inequality")


def left_half(f):
    return [x << (D-j) for j, x in enumerate(apply(LOW, f))]


def candidates(lo, hi):
    shift = 40 + (hi.bit_length()-lo.bit_length())//2
    p = isqrt((lo << max(0, 2*shift)) // (hi << max(0, -2*shift)))
    u, v = p << max(0, -shift), 1 << max(0, shift)
    for a, b in [(1, 1), (4, 5), (5, 4), (2, 3), (3, 2),
                 (9, 10), (10, 9), (1, 2), (2, 1)]:
        yield a*u, b*v


def sign_ok(rows, d, index, u, v):
    # Signs after removal of the lowest power and multiplication by (-1)^index.
    weights = [(-1)**abs(j-index) * u**j * v**(d-j) for j in range(d+1)]
    weights = [x*(E-2*N if x > 0 else E+2*N) for x in weights]
    return all(sum(a*b for a, b in zip(weights, row)) > 0 for row in rows)


def witnesses(columns):
    mass = [sum(col) for col in columns]
    rows = list(zip(*columns))
    d = len(columns)-1
    require(len(rows) == D+1 and min(mass) > 0, "empty column")
    previous = (0, 1)
    for i in range(1, d):
        for u, v in candidates(mass[i-1], mass[i+1]):
            if u*previous[1] > v*previous[0] and v > 0 and sign_ok(rows, d, i, u, v):
                previous = u, v
                break
        else:
            raise ArithmeticError("no ordered sign witness")
    return max(0, d-1)


def verify(end=N):
    require(2 <= end <= N and 2*N < E, "parameter range")
    require(2*N**3*(D+1)*(1 << (2*LIMIT)) < HALF, "carry bound")
    bands = []
    tests = residuals = 0
    for n in range(end):
        if n < 2:
            fs = {n: [W*comb(D, j) for j in range(D+1)]}
        else:
            first = products(bands, n-1, 0)
            second = products(bands, n-2, 1)
            keys = list(range((n+1)//2, n+1))
            require(sorted(set(first) | set(second)) == keys, "support")
            a = multiplier(n)
            fs = {}
            for k in keys:
                x = triangle(first.get(k, 0))
                y = triangle(second.get(k, 0))
                H = [l+r for l, r in zip(x, reversed(y))]
                f = propose(H, a)
                validate(H, f, a)
                fs[k] = f
                residuals += M+1
            for side in (1, -1):
                # Reverse on the second half. Orientation does not affect signs.
                tests += witnesses([left_half(fs[k][::side]) for k in keys])
        bands.append([{k: pack(f[::h]) for k, f in fs.items()} for h in (1, -1)])
        if (n+1) % 8 == 0 or n+1 == end:
            print(f"through s={n+1}: residual coordinates={residuals}, "
                  f"half-band witnesses={tests}", flush=True)
    print(f"PASS all real 1 < s <= {end}, D={D}, scale=2^384, tolerance=2^-48")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gmp", action="store_true", help="optional gmpy2 integer acceleration")
    parser.add_argument("--smoke", action="store_true", help="only through length 8")
    args = parser.parse_args()
    if args.gmp:
        from gmpy2 import mpz
        INTEGER = mpz
    verify(8 if args.smoke else N)
