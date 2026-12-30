"""Independent finite diagnostics by sorted energy, not premises of the theorem."""
from bisect import bisect_left
from fractions import Fraction as F
from collections import defaultdict


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def gap(row, r):
    return r * F(row+1, 2500) / sum(F(1, j) for j in range(1, 2*row+2, 2))


def events(levels, cutoff):
    before = set()
    for t in sorted(levels):
        if t > cutoff:
            return
        if before:
            yield t, before
        before.update(levels[t])


def square_grid(r, half):
    levels = defaultdict(set)
    for x in range(1, 181):
        for y in range(1, 30):
            if half and x == y:
                continue
            levels[r*x*x+y*y].add((x, y))
    # r >= 1/64. The first omitted indices are well above the cutoff.
    count = crowded = 0
    ordered = sorted(levels)
    for t, before in events(levels, 400):
        m, n = max(before, key=lambda z: z[::-1])
        if half and n == 2:
            check(t == 10 and len(before) == 2, "first half-square level")
            continue
        stop = t + gap(n, r)
        check(t <= r*(m+1)**2+n*n and t <= r+(n+1)**2, "missing neighbor")
        pivot = {(m, n), (n, m)} if half else {(m, n)}
        segment = ordered[bisect_left(ordered, t):bisect_left(ordered, stop)]
        short = {z for d in segment for z in levels[d]}
        crowded += int(any(r*x*x+y*y > t for x, y in short))
        spent = set()
        for x, y in short:
            dx, dy = (1, 0) if r*x*x > y*y else (0, 1)
            u, v = x-2*dx, y-2*dy
            while min(u, v) > 0:
                check((u, v) not in short | pivot, "uncancelled lower mode")
                u, v = u-2*dx, v-2*dy
            for h in range(1, 17):
                a, b = x+2*h*dx, y+2*h*dy
                check((a, b) not in spent and r*a*a+b*b > stop, "shared short tail")
                spent.add((a, b))
        count += 1
    return count, crowded


def fold(i, j, half):
    # Sort the triple of coordinates whose adjacent differences are i and j.
    a, b, c = sorted((i+j, j, 0), reverse=True)
    i, j = a-b, b-c
    if min(i, j) == 0 or (half and i == j):
        return None
    return (max(i, j), min(i, j)) if half else (i, j)


def triangular_grid(half):
    levels = defaultdict(set)
    for i in range(1, 65):
        for j in range(1, 65):
            if not half or i > j:
                levels[i*i+i*j+j*j].add((i, j))
    count = 0
    for t, before in events(levels, 3200):
        i, j = max(before, key=lambda z: (sum(z), z[0]))
        n = i+j
        stop = t + gap(n, 1)
        check(stop < t+1, "diagnostic cutoff assumes integral spacing")
        used = set()
        for a, b in levels[t]:
            for h in range(1, (a+b-1)//2+1):
                check(fold(a-h, b-h, half) != (i, j), "pivot below near mode")
            for h in range(1, 17):
                z = fold(a+h, b+h, half)
                check(z is not None and z not in used, "near orbit reused")
                used.add(z)
        used.clear()
        for h in range(1, 33):
            pairs = [(i+h, j+h)]
            if n <= 6 and j == 1:
                pairs.append((i+2*h, j-h))
            for a, b in pairs:
                z = fold(a, b, half)
                if z is None:
                    check(h == 1 and b == 0, "unexpected wall")
                    continue
                check(z not in used and a*a+a*b+b*b > stop, "pivot orbit reused")
                used.add(z)
        count += 1
    return count


if __name__ == "__main__":
    cases = [(F(1), True)] + [(r, False) for r in
             (F(1), F(999999, 1000000), F(7, 8), F(5, 8), F(3, 8), F(1, 64))]
    results = [square_grid(*args) for args in cases]
    count, crowded = map(sum, zip(*results))
    check(crowded > 0, "no adjacent distinct levels in the short interval")
    print(f"PASS sorted square/rectangle levels: {count}, including {crowded} with a distinct nearby level")
    print(f"PASS sorted triangular levels: {triangular_grid(False)} full, {triangular_grid(True)} half")
