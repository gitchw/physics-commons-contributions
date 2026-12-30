"""Small deterministic checks for the local constructions in proof.md.

No random sampling. The infinite-volume argument is analytic.
"""
from collections import deque
from itertools import product


def check(cond, msg):
    if not cond:
        raise AssertionError(msg)


def rate2(spin, neighbors, thresholds=(3, 4)):
    """Twice the actual change rate in the four-stream construction."""
    return sum(sign != spin and neighbors.count(sign) >= threshold
               for sign in (-1, 1) for threshold in thresholds)


def rates(thresholds):
    for spin in (-1, 1):
        for neighbors in product((-1, 1), repeat=6):
            field = sum(neighbors)
            expected = 1 if field == 0 else 2 * (spin * field < 0)
            if rate2(spin, neighbors, thresholds) != expected:
                return False
    return True


def cube(h):
    return product(range(-h, h + 1), repeat=3)


def shift(x, i, d):
    return x[:i] + (x[i] + d,) + x[i + 1:]


def sweep(h, sign, corrupt=False):
    config = {x: sign * (-1) ** (h - max(map(abs, x))) for x in cube(h)}
    changes = 0
    for j in range(1, h + 1):
        target = sign * (-1) ** (h - j)
        sites = list(cube(j - 1))
        if corrupt and j == 2:
            sites.remove((0, 0, 0))
            sites.insert(0, (0, 0, 0))
        for x in sites:
            if config[x] == target:
                return False
            if any(config[shift(x, i, -1)] != target for i in range(3)):
                return False
            config[x] = target
            changes += int(x == (0, 0, 0))
    return changes == h and set(config.values()) == {sign}


def spans(width, height, seeds, threshold):
    """Independent queue computation of bootstrap closure within a face."""
    counts = [[0] * height for _ in range(width)]
    active = set(seeds)
    queue = deque(active)
    while queue:
        x, y = queue.popleft()
        for u, v in ((x-1, y), (x+1, y), (x, y-1), (x, y+1)):
            if 0 <= u < width and 0 <= v < height and (u, v) not in active:
                counts[u][v] += 1
                if counts[u][v] >= threshold:
                    active.add((u, v))
                    queue.append((u, v))
    return len(active) == width * height


def face(m, width, height, direction):
    cx, cy = (width-1)//2, (height-1)//2
    a, r = m//16, m//4
    x, y = cx + direction * a, cy
    check(0 <= x-r <= cx-a <= cx+a <= x+r < width, "horizontal geometry")
    check(0 <= y-r <= cy-a <= cy+a <= y+r < height, "vertical geometry")
    # Seed square of radius 1 and one off-corner site on each new side.
    seeds = set(product(range(x-1, x+2), range(y-1, y+2)))
    for j in range(1, r):
        for d in (-1, 1):
            seeds.add((x+d*(j+1), y-d*j))
            seeds.add((x+d*j, y+d*(j+1)))
    # Add one site per central segment in each row and column.
    seeds.update((cx + (-1)**i * a, i) for i in range(height))
    seeds.update((i, cy + (-1)**i * a) for i in range(width))
    check(spans(width, height, seeds, 2), "supported face failed")
    return spans(width, height, seeds, 3)


def main():
    check(rates((3, 4)), "incorrect change rate")
    check(not rates((4, 4)), "missing tie was accepted")
    check(not rates((3, 3)), "double tie was accepted")
    print("PASS actual change rates for 128 local states and two tie mutations")
    for h in range(6):
        for sign in (-1, 1):
            check(sweep(h, sign), "prefix sweep failed")
    check(not sweep(2, 1, corrupt=True), "illegal center-first order was accepted")
    print("PASS 12 prefix schedules including zero changes and both signs")
    print("PASS rejected the illegal center-first sweep")
    cases = 0
    unsupported_failures = 0
    for m, dx, dy, d in product((16, 17, 31, 32, 33), (0, 1), (0, 1), (-1, 1)):
        unsupported_failures += int(not face(m, m+dx, m+dy, d))
        cases += 1
    check(unsupported_failures > 0, "support mutation went undetected")
    print(f"PASS {cases} supported faces, {unsupported_failures} fail without support")
    for m in (16, 17, 32, 101):
        b = m**6
        check(m*(1+3*m**4) <= b, "packing")
        check(2*m <= b, "error recurrence")
        check(m**5 >= 3**8, "second moment amplification")
    print("PASS sample integer inequalities for M in {16,17,32,101}")
    print("Finite checks only. The theorem requires the argument in proof.md.")


if __name__ == "__main__":
    main()
