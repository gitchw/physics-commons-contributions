"""Finite consistency checks for the proof. No analytic certification."""
from fractions import Fraction
from itertools import product
from math import factorial


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sources(edges):
    # An edge i -> j means that j follows the first critical hit of i.
    remaining = set(range(len(edges)))
    order = []
    while remaining:
        incoming = {edges[i] for i in remaining}
        available = remaining - incoming
        require(available, "cycle in the critical-hit graph")
        i = min(available)
        remaining.remove(i)
        order.append(i)
    return order


def check_ordering():
    accepted = rejected = 0
    for m in range(1, 6):
        for edges in product(range(-1, m), repeat=m):
            # Independently follow each forward path until it stops or repeats.
            cyclic = False
            for start in range(m):
                p = start
                for _ in range(m):
                    if p < 0:
                        break
                    p = edges[p]
                if p >= 0:
                    cyclic = True
            try:
                order = sources(edges)
            except ValueError:
                require(cyclic, "rejected a forest")
                rejected += 1
            else:
                require(not cyclic, "accepted a cycle")
                for i, j in enumerate(edges):
                    if j >= 0:
                        require(order.index(i) < order.index(j), "wrong release order")
                accepted += 1
    print(f"Critical-hit graphs through 5 labels: {accepted} acyclic, {rejected} cyclic rejected")


def check_residues():
    # Exact partial fractions and cubic decay in section 3.
    count = 0
    for a, b, z in product(range(-3, 4), repeat=3):
        if len({a, b, z}) < 3:
            continue
        ra = Fraction(z - b, b - a)
        rb = Fraction(a - z, b - a)
        require(ra + rb + 1 == 0 and a * ra + b * rb + z == 0, "decay")
        w = 5
        kernel = Fraction((z - a) * (z - b), (w - a) * (w - b) * (w - z))
        require(kernel == ra / (w - a) + rb / (w - b) + Fraction(1, w - z),
                "partial fractions")
        count += 1
    print(f"Kernel identities: {count} exact rational triples")


def split(n, k, h, delay, block):
    require(n >= 1 + k + h + delay and min(k, h, delay, block) > 0, "short path")
    return divmod(n - 1 - k - h - delay, block)


def check_lengths():
    count = 0
    for k, h, delay, b in product(range(1, 6), repeat=4):
        base = 1 + k + h + delay
        for n in range(2 * (base + b), 2 * (base + b) + 3 * b):
            words, extra = split(n, k, h, delay, b)
            require(k + delay + extra + words * b + h == n - 1, "index error")
            require(0 <= extra < b and 2 * b * words >= n, "word count")
            count += 1
    for q in range(2, 11):
        # A sufficient offset to absorb at most q! conjugate copies.
        bits = factorial(q).bit_length()
        require(2**bits >= factorial(q), "normalization loss")
    print(f"First-return length decompositions: {count} exact checks")


def verify_path(path, n, target, critical_label, singulars, criticals):
    require(len(path) == n + 1, "length")
    require(path[0] in singulars and path[-1] == target and target in singulars,
            "endpoint")
    require(path[-2] == critical_label and critical_label in criticals, "critical target")
    require(singulars.isdisjoint(path[1:-1]), "early singular")
    require(criticals.isdisjoint(path[:-2]), "early critical")


def check_portraits():
    count = 0
    for m in range(1, 5):
        for tau in product(range(m), repeat=m):
            for ns in product((3, 4), repeat=m):
                # Expand the abstract first-return graph to a unit-step graph.
                edges = {}
                criticals = {("c", i) for i in range(m)}
                for i, j in enumerate(tau):
                    path = [i] + [(i, t) for t in range(1, ns[i]-1)] + [("c", j), j]
                    verify_path(path, ns[i], j, ("c", j), set(range(m)), criticals)
                    for a, b in zip(path, path[1:]):
                        require(edges.setdefault(a, b) == b, "inconsistent shared target")
                for start in range(m):
                    seen = {}
                    p = start
                    while p not in seen:
                        seen[p] = len(seen)
                        p = edges[p]
                    period = len(seen) - seen[p]
                    cycle = {v for v, t in seen.items() if t >= seen[p]}
                    require(cycle & criticals, "cycle without critical point")
                    require(period == sum(ns[i] for i in range(m) if i in cycle),
                            "wrong period")
                count += 1
    print(f"Weighted first-return portraits through 4 labels: {count} expanded graphs")


def negatives():
    def test(path):
        verify_path(path, 3, 1, "c", {0, 1}, {"d", "c"})
    cases = [
        ("cycle in the critical-hit graph", lambda: sources((1, 0))),
        ("short path", lambda: split(8, 2, 3, 3, 4)),
        ("length", lambda: test([0, "c", 1])),
        ("endpoint", lambda: test([0, "x", "c", 0])),
        ("critical target", lambda: test([0, "x", "d", 1])),
        ("early singular", lambda: test([0, 1, "c", 1])),
        ("early critical", lambda: test([0, "d", "c", 1])),
    ]
    for reason, run in cases:
        try:
            run()
        except ValueError as error:
            require(str(error) == reason, "unexpected rejection")
        else:
            raise RuntimeError(f"accepted invalid example: {reason}")
    print(f"Negative tests: {len(cases)} rejected for the expected reasons")


if __name__ == "__main__":
    check_residues()
    check_ordering()
    check_lengths()
    check_portraits()
    negatives()
    print("PASS for finite checks only. The analytic theorem requires expert review.")
