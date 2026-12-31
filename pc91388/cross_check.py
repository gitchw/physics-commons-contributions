"""Second checks. A local path to Kang's pinned JSON is optional."""
from itertools import combinations, product
import json
import sys
import verify as v


def rank(words):
    pivots = {}
    for w in words:
        while w and w.bit_length() in pivots:
            w ^= pivots[w.bit_length()]
        if w:
            pivots[w.bit_length()] = w
    return len(pivots)


def check_titov():
    """Reconstruct the comparison from [T], Section 4. No external code."""
    # Numerical parameters of Denis Titov, PCR-15478, in our pattern order.
    multipliers = (12, 4, 4, 11, 3, 10, 15, 15, 5, 1)
    masks, sizes = {}, []
    for (blocks, _), scale in zip(v.PATTERNS, multipliers):
        start = len(masks)
        for parts in product(*(range(1, 1 << v.WIDTH[i]) for i in blocks)):
            x = sum(t << v.OFFSET[j] for j,t in zip(blocks, parts))
            w = scale * (-1)**(len(parts) + x.bit_count())
            if len(parts) == 3:
                # Contract the tensor in [T] by its first index.
                a, b, c = [[(t >> j) & 1 for j in range(3)] for t in parts]
                r0 = b[0]*(c[1]-c[2]) + b[1]*(c[2]-c[0]) + b[2]*c[0]
                r1 = b[0]*c[0] + b[2]*c[1]
                r2 = b[0]*(c[2]-c[0]) + b[1]*c[0]
                w *= 1 - (a[0]*r0 + a[1]*r1 + a[2]*r2)
            if w:
                masks[x] = w
        sizes.append(len(masks) - start)
    v.require(sizes == [9,9,9,7,7,105,105,105,182,182], "Titov patterns")
    v.require(sum(masks.values()) == 80 and sum(w % 2 for w in masks.values()) == 534,
              "Titov weights")
    base, basis, rows = v.frame(masks)
    target, sites = v.target_and_sites(rows)
    v.require((len(masks), len(rows), len(target)) == (720, 694, 5), "Titov sizes")
    v.require(all(rank(x for x in rows if x != z) == 25 for z in rows), "Titov rank")
    # The same mod-eight dual applies since 6 and -2 agree mod eight.
    coeff = v.dual(base, basis)
    v.require(all(sum(c for s,c in coeff.items() if x & s == s) % 8 == 0
                  for x in rows), "Titov dual values")
    v.require(4 * sum(coeff.get(p,0) for p in target) % 8 == 4, "Titov pairing")
    check_expansion(rows, target, sites)
    print("Titov counts in pattern order:", *sizes)
    print("Titov rows, sites, order, changed edges:", len(rows), v.M,
          len(rows)+v.M, len(target))
    current = v.raw()
    delta = []
    for (blocks, _), n in zip(v.PATTERNS, sizes):
        count = sum(tuple(i for i,k in enumerate(v.WIDTH)
                          if (x >> v.OFFSET[i]) & ((1 << k)-1)) == blocks
                    for x in current)
        delta.append(n - count)
    v.require(delta == [0,0,0,0,0,76,56,56,19,19], "comparison")
    print("savings in triple patterns, patterns ending in 8, total:",
          sum(delta[8:]), sum(delta[5:8]), sum(delta))


def check_again():
    data = v.raw()
    base, basis, rows = v.frame(data)
    changes, sites = v.target_and_sites(rows)
    v.require(all(rank(x for x in rows if x != z) == 25 for z in rows), "deletion")
    print("direct rank checks:", len(rows))
    check_expansion(rows, changes, sites)
    # Track the integer charge before deleting a frame.
    v.require(sum(w*v.charge(x) for x,w in data.items()) % 16 == 8, "initial charge")
    print("weighted initial charge mod 16: 8")


def check_expansion(rows, changes, sites):
    # Expand each row over its own subsets, independently of the bit planes.
    moments = {}
    for x,w in rows.items():
        bits = [1 << j for j in range(25) if x >> j & 1]
        for d in range(1,6):
            for test in combinations(bits,d):
                key = sum(test)
                moments[key] = moments.get(key,0) + w
    for key, value in moments.items():
        d = key.bit_count()
        if d == 1:
            v.require((value+sites[key.bit_length()-1]) % 32 == 0, "local phase")
        elif d == 2:
            v.require(value % 16 == 8*int(key in changes), "pair phase")
        else:
            v.require(value % (1 << (6-d)) == 0, "higher phase")
    v.require(changes.issubset(moments), "missing target")
    print("row expansion passed for order", len(rows)+v.M)


def compare(path):
    # Only local JSON is read. The original checker is never imported.
    with open(path,encoding="utf-8") as stream:
        obj = json.load(stream)
    rows = dict(obj["operation"])
    b = obj["pair_coefficients"]
    v.require(obj["sites"] == 18 and len(b) == 9 and
              len(rows) == len(obj["operation"]) == 2194, "comparison size")
    v.require(all(1 < x < 2**18 and 0 < w < 16 for x,w in rows.items()), "input")
    v.require(all(rank(list(rows)[i::2]) == 18 for i in (0,1)), "comparison ranks")
    pairs = {3 << (2*i): c for i,c in enumerate(b)}
    v.require(all(sum(c for p,c in pairs.items() if x & p == p) % 8 == 0
                  for x in rows), "comparison dual")
    target = set()
    for d in range(2,6):
        for js in combinations(range(18),d):
            p = sum(1 << j for j in js)
            s = sum(w for x,w in rows.items() if x & p == p)
            v.require(s % (8,8,4,2)[d-2] == 0, "comparison incidence")
            if d == 2 and s % 16:
                target.add(p)
    v.require(target == {192} and 4*pairs[192] % 8 == 4, "comparison residue")
    print("Kang comparison passed: 2212 vertices, changed pair {6,7}, dual 4 mod 8")


if __name__ == "__main__":
    check_again()
    check_titov()
    if len(sys.argv) == 2:
        compare(sys.argv[1])
    print("PASS")
