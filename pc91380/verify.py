"""Finite integer inequalities in proof.md. No graph data or external packages."""
from itertools import accumulate
from math import isqrt

LIMIT = 312


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def linear_cost(count):
    return count * (4 * count**2 - 1) // 3


def prefixes(prices):
    ordered = sorted(prices)
    require(len(ordered) >= LIMIT, "insufficient prices")
    return tuple(accumulate(ordered[:LIMIT], initial=0))


def costs(integer_class):
    # Free choice of the radius squared. In the noninteger case use the
    # cheaper residue 2 even when all radii have residue 3.
    free = []
    d = 1
    while len(free) < LIMIT:
        d += 1
        if d % 4 in ((0, 1) if integer_class else (2,)) and isqrt(d)**2 != d:
            free.append(d)

    # Four lower bounds on the ordered radii squared at each index b.
    grouped = []
    for b in range(LIMIT):
        odd, even = (2*b + 1)**2, (2*b + 2)**2
        if integer_class:
            row = sorted([2*even, 3*even, 5*odd, 5*even, 13*odd])[:4]
        else:
            row = [2*odd, 6*odd, 10*odd, 14*odd]
        grouped.extend(row)

    def prices(radii):
        return (2*(2*a + 1)**2 + 8*q for a in range(LIMIT) for q in radii)

    return prefixes(prices(free)), prefixes(prices(grouped))


def cases(integer_class, four, free, grouped):
    # r counts ALL removed columns. k counts retained quadratic pairs.
    end = 623 if four else 71
    max_r = (6 if integer_class else 5) if four else 4
    for r in range(1, max_r + 1):
        for n in range(11, end + 1, 2):
            for k in range((n-r)//2 + 1):
                ell = n - r - 2*k
                if ell and not integer_class:
                    continue
                price = free[k]
                if four:
                    j = min(3, k)
                    price = max(price, grouped[k-j] + j*free[1])
                    price += {5: 10, 6: 40}.get(r, 0)
                elif r == 4:
                    price += 34
                yield r, (linear_cost(ell) + price - n*(n-1), n, ell, k)


def check(integer_class, four, free, grouped):
    count = 0
    minima = {}
    for r, row in cases(integer_class, four, free, grouped):
        require(row[0] > 0, (r, row))
        count += 1
        minima[r] = min(row, minima.get(r, row))
    largest = (6 if integer_class else 5) if four else 4
    require(set(minima) == set(range(1, largest+1, 1 if integer_class else 2)),
            "incomplete r coverage")
    print("at most four rows" if four else "degrees at most two",
          "integer" if integer_class else "noninteger", "cases", count)
    for r, (gap, n, ell, k) in sorted(minima.items()):
        print(f"  r={r} min_gap={gap} at n={n} linear={ell} pairs={k}")


def negative_tests(free, grouped):
    # Dropping the exceptional quadratic charge no longer proves n=71.
    gap = linear_cost(5) + free[31] - 71*70
    require(gap == -23, "exceptional-pair control")
    # Relaxing the four-family constraint loses the all-orders bound.
    gap = linear_cost(5) + free[37] - 81*80
    require(gap < 0, "family control")
    # A corrupted table must fail the same positivity check.
    try:
        check(True, False, (0,)*len(free), grouped)
    except AssertionError as exc:
        require(isinstance(exc.args[0], tuple), "wrong rejection")
    else:
        raise AssertionError("zero prices accepted")
    print("negative controls passed (omitted charge, unrestricted families, zero prices)")


def main():
    for h in range(613):
        # The saturated degree-four case in section 2.
        n = 11 + h
        gap = linear_cost(n-6) - n*(n-1)
        require(3*gap == 165 + 236*h + 57*h*h + 4*h**3, "degree four")
    print("degree-four difference verified through n=623; first gap 55")
    for integer_class in (True, False):
        free, grouped = costs(integer_class)
        require(free[1] == grouped[1] == (42 if integer_class else 18),
                "first quadratic price")
        check(integer_class, True, free, grouped)
        check(integer_class, False, free, grouped)
        if integer_class:
            negative_tests(free, grouped)
    print("PASS: finite inequalities only")


if __name__ == "__main__":
    main()
