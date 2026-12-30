"""Finite exact sanity checks for proof.md. Python 3.9+, standard library."""

from fractions import Fraction as F

ROOT = (0, 0)
BETA = F(11, 2)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def reject(condition, message):
    require(not condition, "faulty alternative passed: " + message)


def neighbors(v):
    x, y = v
    return [(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]


def edge(x, y):
    require(y in neighbors(x), "non-lattice edge")
    return frozenset((x, y))


def graph(path):
    return {edge(x, y) for x, y in zip(path, path[1:])}


def voltage(edges, source, sink=ROOT):
    """Return the grounded dipole voltage and determinant by elimination."""
    vertices = sorted(set().union(*edges) - {ROOT})
    rows = []
    for x in vertices:
        adj = {w for w in neighbors(x) if edge(x, w) in edges}
        rows.append([F(len(adj) if x == v else -int(v in adj))
                     for v in vertices] + [F(int(x == source) - int(x == sink))])
    det = F(1)
    for i, row in enumerate(rows):
        pivot = row[i]
        require(pivot > 0, "positive pivot")
        det *= pivot
        rows[i] = [a / pivot for a in row]
        for j in range(len(rows)):
            if j != i:
                mult = rows[j][i]
                rows[j] = [a - mult * b for a, b in zip(rows[j], rows[i])]
    v = {ROOT: F(0)}
    v.update((x, row[-1]) for x, row in zip(vertices, rows))
    for x in v:
        current = sum(v[x] - v[w] for w in neighbors(x) if edge(x, w) in edges)
        require(current == int(x == source) - int(x == sink), "current balance")
    return v, det


def probabilities(x, edges):
    weights = {w: BETA if edge(x, w) in edges else F(1) for w in neighbors(x)}
    return {w: weight / sum(weights.values()) for w, weight in weights.items()}


def check_cycle():
    # The first arm is traversed out and back. Its endpoint is the source.
    arm = [ROOT, (0, 1), (0, 2), (1, 2), (2, 2)]
    path = arm + arm[-2::-1] + [(1, 0), (2, 0), (2, 1)]
    y, x = arm[-1], path[-1]
    old = graph(path)
    new = old | {edge(x, y)}
    v, det = voltage(old, y)
    u, _ = voltage(old, y, x)
    after, newdet = voltage(new, y)
    r = u[y] - u[x]
    z = v[y] - v[x]
    drop = v[y] - after[y]
    gain = after[y] - v[x]
    require((r, gain, drop) == (7, 2, 2), "two-arm cycle")
    require(newdet == det * (1 + r), "determinant ratio")
    require(all(after[t] == v[t] - u[t] * z / (1 + r) for t in v), "rank-one update")
    require(drop == z * z / (1 + r), "resistance drop")
    require(gain == z * (1 - u[x]) / (1 + r), "cross-graph change")
    require(gain * gain <= (1 + r) * drop, "weighted estimate")
    reject(gain <= 1, "unit cross-graph increment")
    reject(gain * gain <= drop, "missing resistance factor")
    print("Cycle: pre-resistance 7, voltage increase 2, resistance loss 2, determinant ratio 8")
    print("PASS: current balance, rank-one update, (3), determinant and both negative controls")

    leaf = (3, 2)
    extended = new | {edge(y, leaf)}
    same, _ = voltage(extended, y)
    moved, _ = voltage(extended, leaf)
    require(same[leaf] == after[y] == same[y], "pendant insertion")
    require(moved[leaf] == after[y] + 1, "moving to leaf")
    require(moved[leaf] == 5 - drop, "telescoping loss")
    print("PASS: pendant insertion, source move and (7)")
    return old, v, y


def check_conditionals(edges, v, y):
    def f(x):
        return F(x[0] ** 2 - 3 * x[1] + x[1] ** 2)

    for x in v:
        prob = probabilities(x, edges)
        require(sum(prob.values()) == 1, "probabilities")
        used = [w for w in neighbors(x) if edge(x, w) in edges]
        b = len(used) + (4 - len(used)) / BETA
        drift = sum(prob[w] * (v[w] - v[x]) for w in used)
        require(drift == (int(x == ROOT) - int(x == y)) / b, "old-edge drift")
        corrected = sum(prob[w] * (1 if w in used else BETA) * (f(w) - f(x))
                        for w in neighbors(x))
        require(corrected == sum(f(w) - f(x) for w in neighbors(x)) / b, "correction")
        for w in neighbors(x):
            if w not in used:
                require(prob[w] == 1 / (BETA * b), "specified unused-edge probability")
    print("PASS: normalized kernel, old-edge drift, first-crossing correction and link probability")


def check_two_steps():
    expected = F(0)
    for x, px in probabilities(ROOT, set()).items():
        for w, pw in probabilities(x, {edge(ROOT, x)}).items():
            expected += px * pw * len({ROOT, x, w})
    require(expected == 2 + 3 / (BETA + 3), "two steps")
    reject(expected == 2 + F(3, 4), "one-way reinforcement")
    print("Two steps at beta = 11/2: expected range", expected)
    print("PASS: exact two-step identity and directed-edge negative control")


if __name__ == "__main__":
    check_conditionals(*check_cycle())
    check_two_steps()
    print("Finite checks passed. The asymptotic result requires proof.md.")
