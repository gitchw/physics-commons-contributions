"""Independent cell counts and deliberate failure cases. No external packages."""
from collections import Counter
from itertools import combinations, product
import unittest
import verify as v


def distribution(widths):
    # Product of finite geometric sums by sliding windows.
    counts = [1]
    for m in widths:
        if m < 0:
            return []
        new = []
        acc = 0
        for i in range(len(counts)+m):
            if i < len(counts):
                acc += counts[i]
            if i > m:
                acc -= counts[i-m-1]
            new.append(acc)
        counts = new
    return counts


def at(polynomial, i):
    return polynomial[i] if 0 <= i < len(polynomial) else 0


def cells(u, s):
    all_sites = distribution(u)
    inner_sites = distribution(w-2 for w in u)
    origins = distribution(w-1 for w in u)
    n = at(all_sites, s)
    f = 2*(n - at(inner_sites, s-4) - 2)
    t = at(origins, s-1) + at(origins, s-3)
    o = at(origins, s-2)
    return n, t, o, f


def cell_score(data):
    n, t, o, f = data
    p = 2*n - 2 - f//2 + 2*t - 6*o
    return n, t+4*o, f, p, p+12*o-6*t


class Checks(unittest.TestCase):
    def test_all_box_scores_by_cells(self):
        count = 0
        # Deliberately different loop order from verify.enumerate_all.
        for m in range(1, 15):
            for a, b, c in product(range(1, m+1), repeat=3):
                if a <= b <= c:
                    u = a, b, c, m
                    for s in range(m, 2*m+1):
                        if 2*s <= a+b+c+m:
                            self.assertEqual(v.box(u, s), cell_score(cells(u, s)))
                            count += 1
        self.assertEqual(count, 10593)

    def test_all_twin_scores_by_cells(self):
        count = 0
        for m in range(1, 9):
            for k in range(1, m+1):
                for h in range(1, k+1):
                    first, second = (cells((m, m, m, z), m) for z in (k, h))
                    n, t, o, f = (a+b for a, b in zip(first, second))
                    n -= sum(range(1, m+2))
                    f -= 2*m*m
                    self.assertEqual(v.twin(m, h, k), cell_score((n, t, o, f)))
                    count += 1
        self.assertEqual(count, 120)

    def test_small_known_cells(self):
        self.assertEqual(v.box((1, 1, 1, 1), 1), (4, 1, 4, 6, 0))
        self.assertEqual(v.box((1, 1, 1, 1), 2), (6, 4, 8, 0, 12))
        self.assertEqual(v.twin(1, 1, 1), (5, 2, 6, 9, -3))

    def test_contact_stars_by_explicit_mesh(self):
        for key in v.WINNERS:
            widths, s = key
            X = v.points(*key)
            indices = {x: i for i, x in enumerate(X)}
            edges, _ = v.distances(X)
            stars = {(i, j): [0, 0] for i, j, _ in edges}
            counts = [0, 0]
            triangles = Counter()
            for z in product(*(range(w) for w in widths)):
                residual = s-sum(z)
                if residual not in (1, 2, 3):
                    continue
                kind = int(residual == 2)
                counts[kind] += 1
                ids = sorted(indices[tuple(a+b for a, b in zip(z, r))]
                             for r in product((0, 1), repeat=4) if sum(r) == residual)
                for edge in combinations(ids, 2):
                    if edge in stars:
                        stars[edge][kind] += 1
                for tri in combinations(ids, 3):
                    if all(edge in stars for edge in combinations(tri, 2)):
                        triangles[tri] += 1
            self.assertEqual(counts, [46, 25])
            self.assertEqual(set(triangles.values()), {1, 2})
            self.assertEqual(sum(t == 1 for t in triangles.values()), 92)
            rims = Counter(edge for tri, n in triangles.items() if n == 1
                           for edge in combinations(tri, 2))
            self.assertEqual(set((a, b, rims[e]) for e, (a, b) in stars.items()),
                             {(2, 2, 0), (1, 1, 2), (1, 0, 2), (0, 1, 2)})

    def test_duplicate_rejected(self):
        x = v.points(*v.WINNERS[0])
        x[0] = x[1]
        with self.assertRaisesRegex(ValueError, "distinct"):
            v.distances(x)

    def test_wrong_slice_rejected(self):
        x = v.points(*v.WINNERS[1])
        x[0] = (0, 0, 0, 0)
        with self.assertRaisesRegex(ValueError, "different slices"):
            v.distances(x)

    def test_isolated_site_cannot_have_left_inverse(self):
        X = v.points(*v.WINNERS[0])
        edges, _ = v.distances(X)
        rows = v.extended_rows(X, [e for e in edges if 0 not in e[:2]])
        with self.assertRaisesRegex(ValueError, "singular"):
            v.solve_integer(rows)

    def test_one_corrupt_entry_rejected(self):
        X = v.points(*v.WINNERS[1])
        edges, _ = v.distances(X)
        rows = v.extended_rows(X, edges)
        num, den = v.solve_integer(rows)
        num[0][0] += 1
        with self.assertRaisesRegex(ValueError, "identity failed"):
            v.check_inverse(rows, edges, num, den)

    def test_wrong_site_count_rejected(self):
        with self.assertRaisesRegex(ValueError, "distinct"):
            v.distances(v.points(*v.WINNERS[1])[:-1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
