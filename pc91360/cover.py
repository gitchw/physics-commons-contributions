"""Cover the six-dimensional product of gap simplices by exact subdivision."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import permutations, product
from integral import energy, lower

PERM = tuple(permutations(range(3)))
BASE = F(13, 108)
COEFF = F(1, 108)


def canonical(t):
    # Axis permutations and simultaneous permutations of the three gap labels.
    return min(tuple(sorted((row[i], row[j], row[k]) + row[3:] for row in t))
               for i, j, k in PERM)


@lru_cache(None)
def vertices(row):
    a, b, c, s = row
    return ((a+s, b, c), (a, b+s, c), (a, b, c+s))


def children(box):
    # The signed side lengths are integers in the common denominator.
    j = max(range(3), key=lambda i: abs(box[i][3]))
    if abs(box[j][3]) == 1:
        box = tuple(tuple(2*x for x in row) for row in box)
    a, b, c, s = box[j]
    if abs(s) != 2:
        raise ArithmeticError("Incorrect refinement scale")
    h = s // 2
    for sub in ((a+h, b, c, h), (a, b+h, c, h), (a, b, c+h, h),
                (a+h, b+h, c+h, -h)):
        yield canonical(box[:j] + (sub,) + box[j+1:])


def local(box, m):
    return all(32 * abs(3*a - m) <= m
               for row in box for v in vertices(row) for a in v)


def boundary(box, m):
    # Each row has one small gap. These gaps must have different labels.
    labels = set()
    for row in box:
        i = min(range(3), key=row.__getitem__)
        labels.add(i)
        for v in vertices(row):
            if 8192*v[i] > m or 4096*abs(v[(i+1)%3] - v[(i+2)%3]) > m:
                return False
    return len(labels) == 3


def half_vertex(V):
    m = sum(V[0])
    return (m % 2 == 0 and all(sorted(row) == [0, m//2, m//2] for row in V)
            and len(set(V)) == 3)


def surplus(V):
    m = sum(V[0])
    penalty = COEFF * sum((3*a - m)**2 for row in V for a in row) / (9*m*m)
    return BASE + penalty


def cover():
    boxes = {((0, 0, 0, 1),)*3}
    last_m = 0
    print("step m boxes local boundary interpolated split fast_integrals full_integrals", flush=True)
    for level in range(61):
        m = 2 ** ((level + 2) // 3)
        scale = 3 if level % 3 == 0 else 9 - 3 * (level % 3 - 1)
        # Just after refinement the three side multipliers are 1,2,2 or 1,1,2.
        loss = F(scale, 9*m*m)
        if m != last_m:
            cache = {}
            last_m = m
        short = exact = near = edge = good = 0
        remaining = []
        direct = {}

        def passes(V):
            nonlocal short, exact
            if V in direct:
                return direct[V]
            key = canonical(V)
            if key not in cache:
                target = surplus(key)
                delta = lower(key) - target
                if delta > loss:
                    short += 1
                else:
                    delta = energy(key) - target
                    exact += 1
                    if delta < 0 or (delta == 0 and not half_vertex(key)):
                        raise ArithmeticError(("vertex failed", key, delta))
                cache[key] = delta
            direct[V] = cache[key] > loss
            return direct[V]

        for box in sorted(boxes):
            if (sum(row[3]**2 for row in box) != scale
                    or any(sum(row) != m for row in box)):
                raise ArithmeticError("Invalid triangle scale")
            if local(box, m):
                near += 1
            elif m >= 8192 and boundary(box, m):
                edge += 1
            elif all(passes(V) for V in product(*(vertices(row) for row in box))):
                good += 1
            else:
                remaining.append(box)
        print(level, m, len(boxes), near, edge, good, len(remaining), short, exact, flush=True)
        if not remaining:
            return
        boxes = {child for box in remaining for child in children(box)}
    raise ArithmeticError("Unresolved boxes at depth limit")


if __name__ == "__main__":
    cover()
