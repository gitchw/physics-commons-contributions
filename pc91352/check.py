"""Finite geometry checks for proof.md. No knot recognition or asymptotic tests."""
from itertools import product


def require(condition, label):
    if not condition:
        raise ValueError(label)


def rejects(function, *args):
    try:
        function(*args)
    except ValueError:
        return
    raise AssertionError("negative test accepted")


def step(p, q):
    return sum(abs(x - y) for x, y in zip(p, q)) == 1


def segment(p, q):
    """Points after p up to and including q along a lattice axis."""
    delta = [b - a for a, b in zip(p, q)]
    require(sum(d != 0 for d in delta) == 1, "axis segment")
    length = sum(map(abs, delta))
    return [tuple(x + i * d // length for x, d in zip(p, delta))
            for i in range(1, length + 1)]


def cycle(points, n):
    require(n >= 4 and n % 2 == 0, "even length")
    require(len(points) == n == len(set(points)), "vertex count")
    edges = frozenset(tuple(sorted((a, b)))
                      for a, b in zip(points, points[1:] + points[:1]))
    require(len(edges) == n and all(step(a, b) for a, b in edges), "edges")
    return edges


# Both walks share their endpoints. The second coordinate of the end can
# differ from the first, exercising the reversal at every other interface.
def variants(kind):
    a = (0, 0, 0)
    if kind == "same":
        return [[a, (0, 0, i), (0, 1, i), (0, 1, 0)] for i in (-1, 1)]
    if kind == "adjacent":
        return [[a, (0, 0, i), (1, 0, i), (1, 0, 0)] for i in (-1, 1)]
    if kind == "thin":
        return variants("same")
    return [[a, (0, 0, i), (1, 0, i), (1, 1, i), (1, 1, 0)]
            for i in (-1, 1)]


def assembly(kind, codes, gap=None):
    walks = [variants(kind)[i] for i in codes]
    m = len(walks[0])
    if kind == "same":
        # Both exits at x = -1/2.
        points = walks[0] + [(-1-x, y, z) for x, y, z in reversed(walks[1])]
        return cycle(points, 2*m)
    if kind == "adjacent":
        # First exit x = -1/2, last exit y = -1/2.
        points = []
        for i, (flip_x, flip_y) in enumerate([(0, 0), (0, 1), (1, 1), (1, 0)]):
            chunk = [(-1-x if flip_x else x, -1-y if flip_y else y, z)
                     for x, y, z in walks[i]]
            points.extend(chunk[::-1] if i % 2 else chunk)
        return cycle(points, 4*m)

    width = walks[0][-1][0] + 1
    q = len(walks) // 2
    if gap is None:
        gap = 4*m+4

    def row(parts, offset):
        out = []
        for j, walk in enumerate(parts):
            block = [(j*width + (width-1-x if j % 2 else x), y+offset, z)
                     for x, y, z in walk]
            out.extend(block[::-1] if j % 2 else block)
        return out

    def link(a, b, sign):
        p = (a[0]+sign, a[1], a[2])
        r = (b[0]+sign, b[1], b[2])
        return [p] + segment(p, r)

    low, high = row(walks[:q], 0), row(walks[q:], gap)
    points = (low + link(low[-1], high[-1], 1) + high[::-1]
              + link(high[0], low[0], -1))
    return cycle(points, 2*q*m+2*gap+2)


def check_assemblies():
    total = 0
    for kind, copies in [("same", 2), ("adjacent", 4), ("opposite", 2),
                         ("opposite", 4), ("opposite", 6), ("thin", 6)]:
        outputs = {assembly(kind, codes) for codes in product((0, 1), repeat=copies)}
        require(len(outputs) == 2**copies, "anchored collision")
        total += len(outputs)
    print("Anchored independent placements checked:", total)


def stack(choices, remainder):
    """Local x,z path replacing a unit edge. Each piece is a planar
    polygon of perimeter 8 with an off-centre top port. Its two extreme
    marked edges have displacement +1 in x. Use height-reflected copies.
    """
    left, right = [(0, 0, 0)], [(1, 0, 0)]
    height = 0
    for j, flip in enumerate(choices):
        # Planar 2-by-2 rectangle. Incoming port [0,1] becomes [1,2]
        # at the far side. Reverse the height on alternate layers.
        require(flip in (0, 1), "fixture code")
        # Clip the left corner in the second fixture.
        # Both polygons retain the same two ports.
        back = bool(j % 2)
        start, end = (1, 0) if back else (0, 1)
        base = height+1
        height += 3
        side_a = [(0, 0, base), (0, 0, base+1), (0, 0, height), (1, 0, height)]
        side_b = [(1, 0, base), (2, 0, base), (2, 0, base+1), (2, 0, height)]
        if flip:
            side_a[2] = (1, 0, base+1)
        if back:
            side_a = [(x, y, base+height-z) for x, y, z in side_a[::-1]]
            side_b = [(x, y, base+height-z) for x, y, z in side_b[::-1]]
        require((side_a[0][0], side_a[-1][0]) == (start, end), "stack drift")
        left.extend(side_a)
        right.extend(side_b)
    require(remainder == 0 or (remainder >= 4 and remainder % 2 == 0), "rectangle parity")
    for side in ((left, right) if remainder else ()):
        x, y, z = side[-1]
        side.extend(segment(side[-1], (x, y, z+remainder//2)))
    path = left + right[::-1]
    require(len(path) == 2+8*len(choices)+remainder, "added length")
    return path


def grid_fixture(q, remainder):
    # Two horizontal and two vertical segments. Each attachment is at
    # the same relative location, with a separate parity padding check.
    spacing = 36
    path = []
    choices = [(j*j+j//2) % 2 for j in range(q)]
    for corner, direction, z in [((0, 0), (0, 1), 1),
                                  ((0, spacing), (1, 0), 0),
                                  ((spacing, spacing), (0, -1), 1),
                                  ((spacing, 0), (-1, 0), 0)]:
        pieces = stack(choices, remainder if corner == (0, 0) else 0)

        def place(s, h=0):
            return (corner[0]+s*direction[0], corner[1]+s*direction[1],
                    z + (2*z-1)*h)

        path.extend(place(i) for i in range(8))
        path.extend(place(8+x, h) for x, _, h in pieces)
        path.extend(place(i) for i in range(10, spacing+1))
    edges = cycle(path, 4*(spacing+1+8*q)+remainder)
    require(sum({a[2], b[2]} == {0, 1} for a, b in edges) == 4, "plane count")


def check_stacks():
    for q in (1, 2, 3, 4):
        images = {cycle(stack(bits, 4), 2+8*q+4)
                  for bits in product((0, 1), repeat=q)}
        require(len(images) == 2**q, "lost piece identity")
        grid_fixture(q, 32)
        grid_fixture(q, 62)
    print("Stack choices checked: 30. Two-height grid fixtures: 8.")


def check_padding():
    count = 0
    for k in (4, 10, 18):
        for t in (4, 12, 100):
            for target in (1, 2, 17):
                for extra in (0, 2, k*t-2):
                    initial = 2*k*(4*t+4)+k
                    n = initial+(target+1)*k*t+extra
                    q = (n-initial)//(k*t)-1
                    r = n-initial-k*q*t
                    require(q == target and k*t <= r < 2*k*t and not r % 2,
                            "padding range")
                    count += 1
    print("Padding boundary cases:", count)


def main():
    check_assemblies()
    check_stacks()
    check_padding()
    square = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]
    cycle(square, 4)
    rejects(cycle, square[:3]+square[:1], 4)
    rejects(cycle, square, 5)
    rejects(cycle, square[:3]+[(0, 2, 0)], 4)
    rejects(assembly, "opposite", [0, 1, 1, 0], 0)
    rejects(stack, [1], 3)
    rejects(stack, [0, 1], 2)
    print("Negative tests rejected: 6.")
    print("PASS: finite geometry only. No knot classification or asymptotic verdict.")


if __name__ == "__main__":
    main()
