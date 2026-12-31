"""Integer certificates for PC-91618. Python 3, standard library only."""

from sys import argv


class Uncertified(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Uncertified(reason)


def count(p, q, bits=88, extra=48):
    """Total number of positive roots below p/q, requiring a root-free endpoint."""
    if p == 0:
        return 0
    require(p > 0 and q > 0, "endpoint")
    unit = 1 << bits
    num = p * unit * unit
    step = 2 * q * unit
    n = (p + q - 1) // q + extra
    # Enclose J_(n+1)/J_n and I_(n+1)/I_n in units of 1/unit.
    jl, ju, il, iu = 0, unit, 0, unit
    sign_j = sign_w = 1
    total = 0
    for j in range(n, 0, -1):
        # Reciprocal recurrence, endpoints rounded outwards.
        a = j * step
        lo, hi = a - p * ju, a - p * jl
        if lo <= 0 <= hi:
            raise Uncertified("J denominator")
        jl, ju = num // hi, -((-num) // lo)
        il, iu = num // (a + p * iu), -((-num) // (a + p * il))
        if hi < 0:
            sign_j = -sign_j
        # W_(j-1) / (I_(j-1) J_(j-1)) is the sum of the new ratios.
        if jl + il > 0:
            w = sign_j
        elif ju + iu < 0:
            w = -sign_j
        else:
            raise Uncertified("W sign")
        if w != sign_w:
            total += j
        sign_w = w
    return total


def isolate(limit):
    """Bisect until each interval has total count at most one."""
    evaluations = depth = singles = 0
    right = count(limit, 1)
    stack = [(0, limit, 0, 0, right)]
    while stack:
        a, b, h, low, high = stack.pop()
        depth = max(depth, h)
        require(low <= high, "nonmonotone count")
        if high - low < 2:
            singles += high - low
            continue
        require(h < 64, "depth limit")
        mid = count(a + b, 1 << (h + 1))
        evaluations += 1
        stack.append((2*a, a+b, h+1, low, mid))
        stack.append((a+b, 2*b, h+1, mid, high))
    require(singles == right, "incomplete isolation")
    return singles, evaluations + 1, depth


def certify_tail(limit, top):
    """Inertia of an upper comparison matrix for all x >= limit."""
    pairs = 0
    for k in range(1, top + 1):
        for m in range(k):
            prev, cur, neg = 0, 1, 0
            for j in range(m + 1, k):
                prev, cur = cur, 2*(j+1)*cur - limit**2*prev
                require(cur != 0, "vanishing leading minor")
                neg += (prev * cur < 0)
            require(neg == (k-m-1)//2, "tail not covered")
            pairs += 1
    return pairs


def series_count(x):
    """Independent endpoint audit from the defining J and I series, even x."""
    t = x*x // 4
    require(x % 2 == 0, "even endpoint required")
    values = []
    for m in range(x + 2):
        # Remove (x/2)^m / m!. Keep both sums over n! (m+1)_n.
        a = b = power = 1
        for n in range(1, 2*x + 1):
            power *= t
            a = n*(m+n)*a + (-power if n % 2 else power)
            b = n*(m+n)*b + power
        # All later term ratios are below 1/2 in absolute value.
        values.append(((a-power, a+power), (b-power, b+power)))

    def product(left, right):
        v = [a*b for a in left for b in right]
        return min(v), max(v)

    signs = []
    for (j, i), (k, l) in zip(values, values[1:]):
        lows, highs = zip(product(j, l), product(i, k))
        require(sum(lows) > 0 or sum(highs) < 0, "series sign")
        signs.append(sum(lows) > 0)
    require(signs[-1], "series tail")
    return sum(j for j in range(1, len(signs)) if signs[j] != signs[j-1])


def reject(label, operation, expected):
    try:
        operation()
    except Uncertified as exc:
        require(str(exc) == expected, "unexpected rejection")
        print("rejected", label, "-", exc)
        return
    raise Uncertified("negative test passed unexpectedly")


def main(limit, top):
    require(limit > 0 and top >= 1, "range")
    reject("inadequate precision", lambda: count(32, 1, 2), "W sign")
    reject("short tail", lambda: count(10, 1, 1, 0), "J denominator")
    reject("too small a cutoff", lambda: certify_tail(2, 3), "tail not covered")
    reject("overextended order range", lambda: certify_tail(512, 40),
           "tail not covered")
    pairs = certify_tail(limit, top)
    print("tail: x >=", limit, "maximum order", top, "pairs", pairs, flush=True)
    roots, endpoints, depth = isolate(limit)
    print("0 < x <=", limit, "isolated roots", roots,
          "positive endpoints", endpoints, "maximum depth", depth)
    if limit % 2 == 0:
        direct = series_count(limit)
        require(roots == direct, "series count mismatch")
        print("independent endpoint series count", direct)
    print("PASS (local certificate only)")


if __name__ == "__main__":
    if len(argv) == 1:
        main(512, 39)
    elif len(argv) == 3:
        main(int(argv[1]), int(argv[2]))
    else:
        raise SystemExit("usage: python -B check.py [positive_limit top_order]")
