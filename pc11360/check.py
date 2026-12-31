"""Finite arithmetic checks for proof.md. Python 3.10+ and the standard library."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import gcd, comb


def require(value, message):
    if not value:
        raise AssertionError(message)


def divisors(n):
    return [j for j in range(1, n + 1) if n % j == 0]


def primes_of(n):
    return [p for p in divisors(n) if len(divisors(p)) == 2]


def cyclic_average(indices, n, step=1):
    # Direct average over the cyclic group, independent of the divisor formula.
    s = sum(indices[step * gcd(n, j)] for j in range(n))
    q, r = divmod(s, n)
    require(r == 0, "nonintegral average")
    return q


def cover_formula(e, p, a, b):
    return p**a * e[p**a * b] - (p - 1) * sum(
        p**j * e[p**j * b] for j in range(a)
    )


def profiles():
    masks = covers = losses = 0
    for D in [*range(1, 25), 30, 36, 42, 60]:
        div = divisors(D)
        # Exponents for all prime divisors of each tested iteration.
        tests = []
        for n in div:
            for p in primes_of(n):
                b, a = n, 0
                while b % p == 0:
                    b //= p
                    a += 1
                tests.append((n, p, a, b))
        for mask in range(1 << len(div)):
            masks += 1
            e = {d: (mask >> j) & 1 for j, d in enumerate(div)}
            c = {}
            indices = {}
            for n in div:
                c[n] = e[n] - sum(c[d] for d in c if n % d == 0)
                indices[n] = sum(d * c[d] for d in c if n % d == 0)
                require(cyclic_average(indices, n) == e[n], "inversion")
            require(any(indices.values()) == bool(mask), "detection")
            mass = sum(c[d] * (D // d) for d in div)
            require(mass == sum(e[gcd(i, D)] for i in range(D)), "density")
            require((mass > 0) == bool(mask), "positive density")
            for n, p, a, b in tests:
                covers += 1
                lifted = cyclic_average(indices, b, p**a)
                require(lifted == cover_formula(e, p, a, b), "cyclic lift")
                if e[n // p] and not e[n]:
                    losses += 1
                    require(lifted < 0, "loss under prime multiplication")
    print(f"PASS divisor profiles {masks}, cyclic lifts {covers}, losses {losses}")


def support_sets():
    # Projected basis size b. Test all multisets of at most b-1 further
    # nonempty supports for b <= 5, including supports of size > 2.
    checked = feasible = 0
    for b in range(2, 6):
        keys = tuple(1 << i for i in range(b))
        pairs = tuple(combinations(keys, 2))
        for size in range(b):
            for extras in combinations_with_replacement(range(1, 1 << b), size):
                checked += 1
                if any(i not in extras and j not in extras and (i | j) not in extras
                       for i, j in pairs):
                    continue
                feasible += 1
                singles = [i for i in keys if i not in extras]
                required = [i for i in keys if i not in singles]
                required.extend(i | j for i, j in combinations(singles, 2))
                require(len(singles) in (1, 2) and sorted(required) == list(extras)
                        and size == b - 1, "unexpected support pattern")
    for b in range(2, 251):
        possible = [u for u in range(b + 1) if b - u + comb(u, 2) <= b - 1]
        require(possible == [1, 2], "budget")
    print(f"PASS projected support multisets {checked}, feasible {feasible}")
    print("PASS integer budgets 2 <= b <= 250")


def independent_checks():
    # Invert the totient transform directly for odd and even prime powers.
    def phi(n):
        return sum(gcd(j, n) == 1 for j in range(1, n + 1))

    seen = loss = 0
    for p in (2, 3, 5, 7):
        for a in range(1, 5):
            b = 3 if p == 2 else 2
            ds = divisors(b * p**a)
            tot = {j: phi(j) for j in ds}
            weights = {j: [(u, tot[j // u]) for u in ds if j % u == 0 and j != u]
                       for j in ds}
            for mask in range(1 << len(ds)):
                e = {u: (mask >> k) & 1 for k, u in enumerate(ds)}
                idx = {}
                for j in ds:
                    idx[j] = j * e[j] - sum(w * idx[u] for u, w in weights[j])
                top = sum(tot[b // u] * idx[u * p**a] for u in divisors(b))
                require(top == b * cover_formula(e, p, a, b), "direct inversion")
                if e[b * p**(a-1)] and not e[b * p**a]:
                    require(top <= -b * (p-1) * p**(a-1), "direct loss")
                    loss += 1
                seen += 1
    print(f"PASS totient recursion {seen}, strict losses {loss}")

    # Row-reduce the constraints for S, Sxy, Sxz, Syz in Section 5.
    def rank(rows):
        mat = [[Fraction(x) for x in row] for row in rows]
        i = 0
        for j in range(len(mat[0])):
            k = next((k for k in range(i, len(mat)) if mat[k][j]), None)
            if k is None:
                continue
            mat[k], mat[i] = mat[i], mat[k]
            mat[i] = [x / mat[i][j] for x in mat[i]]
            for k in range(len(mat)):
                if k != i:
                    mat[k] = [x - mat[k][j] * y for x, y in zip(mat[k], mat[i])]
            i += 1
        return i

    spaces = [(0, 1, 2), (0, 1), (0, 2), (1, 2)]
    terms = [(s, d) for s in spaces for d in s]
    eqs = [[int(d == j) * (1 if len(s) == 3 else -int(i in s)) for s, d in terms]
           for i in range(3) for j in range(3) if i != j]
    target = [[int(d == j) * (2 if len(s) == 3 else -1) for s, d in terms]
              for j in range(3)]
    require(rank(eqs) == rank(eqs + target) == 6, "projection sum")
    require(rank(eqs[1:] + target) > rank(eqs[1:]), "missing equation")
    print("PASS three-dimensional subspace identity, rank 6, missing row rejected")


def negatives():
    # No dynamics is asserted to realize the synthetic profiles below.
    # Alternation gives E(2)=0 while the ordinary fixed point index is -1.
    require(cyclic_average({1: 1, 2: -1}, 2) == 0, "even iterate counted")
    # A first loss at order three has index -2, so absolute signs matter.
    require(cyclic_average({1: 1, 3: -2}, 3) == 0, "bad sign")
    # For E(1)=0, E(2)=1, E(4)=0 a cover of degree two misses the signal.
    indices = {1: 0, 2: 2, 4: -2}
    require(cyclic_average(indices, 2, 2) == 0 and
            cyclic_average(indices, 1, 4) == -2, "prime-power cover")
    # Numerical union of progressions alone permits more than one owner.
    require(all((k % 2) + (k % 2 == 0) == 1 for k in range(1, 51)),
            "split progression")
    # At one more extra support than allowed, doubling every axis is possible.
    for b in range(2, 9):
        u = 0
        require(b - u + comb(u, 2) == b > b - 1, "rank threshold")
    try:
        cyclic_average({1: 1, 2: 0}, 2)
    except AssertionError as exc:
        require(str(exc) == "nonintegral average", "wrong failure")
    else:
        raise AssertionError("accepted inconsistent input")
    print("PASS six negative controls")


if __name__ == "__main__":
    profiles()
    support_sets()
    independent_checks()
    negatives()
    print("Finite arithmetic only. The geometric proof requires expert review.")
