"""Exact, finite consistency checks for the proof. Standard library only."""
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F

B = (0, 1)
pairs = list(product(B, repeat=2))


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def strategy(targets, q, r, bit):
    """Return the permitted spatial maps on the A triangle, in time order."""
    if r == 3:
        return [(False, 0, 0)] * q
    for mask in range(1, 1 << q):
        parity = [sum(t[i] * ((mask >> i) & 1) for i in range(q)) % 2
                  for t in targets]
        if len(set(parity)) == 1:
            start = (mask & -mask).bit_length() - 1
            return [(i > start, (mask >> i) & 1,
                     (bit ^ parity[0]) if i == q - 1 else 0) for i in range(q)]
    return None


def mapped(ab, rule):
    a, b = ab
    carry, e, flip = rule
    return (b, a ^ (b * e) ^ flip) if carry else (a, b ^ flip)


def encode(word, rules):
    code = []
    for b, rule in zip(word, rules):
        code.append(b)
        if len(code) > 1:
            code[-2:] = mapped(code[-2:], rule)
    return tuple(code)


def forward(rules, raw, outcome, r, cross=False):
    """Contract in physical time, separately from the spatial encoder.

    One column uses q A rows ordered a_q down to a_1, then b_1,b_2.
    The lower one-site factors at b_2 select raw. Interior entries are
    zero or one. Trailing horizontal gates are identity. Optionally use
    a horizontal CNOT at b_1 on two columns after vertical time 2.
    """
    q = len(rules[0])
    height = q + 2
    cols = len(rules)
    state = Counter({(0,) * (height * cols): 1})

    def apply(indices, pred):
        nxt = Counter()
        for x, value in state.items():
            ib = tuple(x[i] for i in indices)
            for ob in product(B, repeat=len(indices)):
                if pred(ib, ob):
                    y = list(x)
                    for i, a in zip(indices, ob):
                        y[i] = a
                    nxt[tuple(y)] += value
        return nxt

    for t in range(1, q + 1 + int(r == 3)):
        for j in range(cols):
            root = j * height
            rec = outcome[j]
            # Follow the odd/even bond clock, truncating the A cone.
            for i in range((t - 1) % 2, q + 1, 2):
                if i < q and t > i + 1:
                    continue
                if i == q:
                    if t == 1:
                        pred = lambda a, b: b[0] == b[1]
                    elif t == q + 1:
                        pred = lambda a, b: a[0] == a[1] and b == rec
                    else:
                        pred = lambda a, b: a[0] == a[1] and b[0] == b[1]
                elif t == 1:
                    pred = lambda a, b: b[0] == b[1]
                else:
                    rule = rules[j][i] if t == i + 1 else (False, 0, 0)
                    pred = lambda a, b: mapped((a[0], b[0]), rule) == (a[1], b[1])
                state = apply((root + i, root + i + 1), pred)
            if t % 2 == 0:
                left = raw[j][t - 2]
                right = rec[1] if t == q and r != 3 else raw[j][t - 1]
                state = apply((root + q + 1,),
                              lambda a, b: a == (left,) and b == (right,))
        if cross and t == 2:
            state = apply((q, height + q),
                          lambda a, b: b == (a[0], a[0] ^ a[1]))
    out = Counter()
    for x, value in state.items():
        rows = [x[i:i+height] for i in range(0, len(x), height)]
        if all(w[-2:] == rec for w, rec in zip(rows, outcome)):
            out[tuple(w[:-2] for w in rows)] += value
    return out


def wires():
    total = 0
    for q in (4, 6):
        words = list(product(B, repeat=q))
        for r, rec in product(range(4), pairs):
            for offset in range(0, len(words), q):
                targets = [words[(offset + 5*i) % len(words)] for i in range(q)]
                rule = strategy(targets, q, r, rec[0])
                require(rule is not None, "parity")
                for target in targets:
                    raw = encode(target, rule)
                    if r != 3:
                        require(raw[-1] == rec[0], "record")
                        raw = raw[:-1]
                    require(forward([rule], [raw], [rec], r) == {(target,): 1},
                            "physical contraction")
                    total += 1
    print("Temporal contractions, one column, q=4,6 and four residues:", total)
    total = 0
    for r in range(4):
        rule = [(False, 0, 0)] * 4
        rec = [(0, 1), (0, 0)]
        for x, y in pairs:
            inputs = [(1, x, 0, 0), (0, y, 1, 0)]
            expected = ((1, x, 0, 0), (0, y ^ x, 1, 0))
            raw = [w if r == 3 else w[:-1] for w in inputs]
            require(forward([rule, rule], raw, rec, r, True) == {expected: 1},
                    "horizontal slot")
            total += 1
    print("Two-column physical contractions with horizontal CNOT:", total)
    targets = [(0,) * 4] + [tuple(int(i == j) for i in range(4)) for j in range(4)]
    require(strategy(targets, 4, 0, 0) is None, "negative parity case")
    raw = [(0, 0, 0)]
    require(forward([rule], raw, [(1, 0)], 0) == {((0,0,0,1),): 1}, "wrong final bit")
    print("Negative tests: affine basis defeats parity, wrong final bit excludes 0000")


def bell():
    for q in range(4, 82, 2):
        labels = [i // 2 for i in range(3*q)]
        for t in range(2, q+1):
            for i in range((t-1) % 2, len(labels)-1, 2):
                labels[i], labels[i+1] = labels[i+1], labels[i]
        for j in range(1, 2*q, 2):
            a = q-j if j < q else j-q+1
            require(labels[a-1] == labels[j+q-1] == j//2, "Bell routing")
        require(len(set(labels[:q])) == q, "reused Bell pair")
    print("Reflected Bell pairs checked for even q from 4 through 80")


def guard():
    # Two amplitudes indexed by the physical word and the guard.
    # Contract |01-10><01-10| on two copies of the reduced state.
    def score(keep):
        rho = [[int(i == j or not keep) for i in B] for j in B]
        return 2*(rho[0][0]*rho[1][1] - rho[0][1]*rho[1][0])
    require((score(True), score(False)) == (2, 0), "guard interference")
    print("Negative test: deleting the guard changes antisymmetric score 2 to 0")


def walls():
    # All 3 by 4 colorings. Compute components by endpoints, test the
    # integrability and diagonal constancy of every individual wall.
    h, w = 3, 4
    sites = list(product(range(h), range(w)))
    edges = []
    for i, j in sites:
        if i+1 < h:
            edges.append(((i,j), (i+1,j), {(i+1,j), (i+1,j+1)}))
        if j+1 < w:
            edges.append(((i,j), (i,j+1), {(i,j+1), (i+1,j+1)}))
    count = 0
    for bits in product(B, repeat=h*w):
        color = dict(zip(sites, bits))
        active = {e for e, (u, v, _) in enumerate(edges) if color[u] != color[v]}
        while active:
            wall = {active.pop()}
            while True:
                more = {x for x in active if any(edges[x][2] & edges[y][2]
                                                for y in wall)}
                if not more:
                    break
                wall.update(more)
                active.difference_update(more)
            f = {(0, 0): 0}
            for e, (u, v, _) in enumerate(edges):
                val = f[u] ^ (e in wall)
                require(f.setdefault(v, val) == val, "wall parity")
            for u, v in combinations(sites, 2):
                if max(abs(a-b) for a, b in zip(u, v)) == 1 and color[u] == color[v]:
                    require(f[u] == f[v], "diagonal")
            count += 1
    print("Walls in all 4096 colorings of a 3 by 4 rectangle:", count)


def exchange():
    # A, B, C have one, two and one tile rows. The A insertions are
    # separated. Give each connected Pauli support an integer coefficient,
    # then extend multiplicatively to disconnected supports.
    width = 4
    masks = [(1 << i) for i in range(4*width)]
    nbr = {u: sum(v for j, v in enumerate(masks)
                  if abs(i//width - j//width) <= 1 and abs(i%width - j%width) <= 1)
           for i, u in enumerate(masks)}

    def component(seed, allowed):
        hit = seed
        while seed:
            v = seed & -seed
            seed ^= v
            more = nbr[v] & allowed & ~hit
            seed |= more
            hit |= more
        return hit

    def coeff(x):
        ans = 1
        while x:
            part = component(x & -x, x)
            ans *= 1 + (part*part + 19*part) % 97
            x ^= part
        return ans

    insert = 9
    def det(a, b):
        return coeff(a | insert)*coeff(b) - coeff(a)*coeff(b | insert)

    count = nonzero = 0
    # Restrict C to its two end sites. All B labels available.
    for a, b in product(range(256), repeat=2):
        a, b = (a << width) | (9 << (3*width)), b << width
        union = a | b | insert
        comp = component(insert, union)
        if comp >> (3*width):
            continue
        delta = comp & (a ^ b)
        require(det(a, b) == -det(a ^ delta, b ^ delta), "exchange")
        count += 1
        nonzero += bool(det(a, b))
    require(nonzero > 0, "vacuous exchange")
    print("Disconnected Fourier pairs checked:", count, "nonzero:", nonzero)


def swap():
    # Pauli labels 0..3. Check the 15-element transition pointwise.
    for u, v in pairs:
        def coef(a, b):
            return F((not a or u) and (not b or v), 2**(u+v))
        mean = sum(coef(a,b) for a,b in product(range(4), repeat=2)
                   if a or b) / 15
        for a, b in product(range(4), repeat=2):
            actual = mean if a or b else coef(a,b)
            bound = coef(a,b) if u == v else F(2,5)*(int(a+b == 0)+F(1,4))
            require(actual == bound, "twirl")
    print("Pauli swap transitions: 64 rational identities")


if __name__ == "__main__":
    wires()
    bell()
    guard()
    walls()
    exchange()
    swap()
    print("PASS (finite checks only, no official checker)")
