"""Exact certificate for PC-91388. Python 3.10+ standard library."""
from itertools import combinations, product
from collections import Counter

WIDTH = (2,2,2,3,3,3,3,3,4)
CHARGE = (1,1,1,2,2,-2,-2,-2,4)
M = sum(WIDTH)
OFFSET = tuple(sum(WIDTH[:i]) for i in range(len(WIDTH)))
PATTERNS = (
    ((0,1),4), ((0,2),4), ((1,2),4),
    ((3,),-1), ((4,),-1),
    ((5,8),-2), ((6,8),-1), ((7,8),-1),
    ((3,4,5),1), ((5,6,7),1),
)


def require(ok, name):
    if not ok:
        raise ValueError(name)


def forms(x):
    return tuple((m & x).bit_count() % 2 for m in (1,2,4,3,5))


def raw():
    data = {}
    for blocks, lam in PATTERNS:
        for pieces in product(*(range(1, 1 << WIDTH[i]) for i in blocks)):
            x = sum(a << OFFSET[i] for i, a in zip(blocks, pieces))
            sign = (-1)**(x.bit_count()+len(blocks))
            weight = lam
            if len(blocks) == 3:
                columns = zip(*(forms(a) for a in pieces))
                weight *= 1 - sum(all(col) for col in columns)
            if blocks[-1] == 8:
                a, b = pieces
                u, v = b & 1, (b >> 1) & 1
                weight = (
                    -2*(1-u)*(1-v) - 4*u*int(a & 3 == 0),
                    -(1-u)*(1+2*v),
                    -(1-u)
                )[blocks[0]-5]
            w = (sign * weight) % 8
            if w:
                require(x not in data, "duplicate")
                data[x] = w
    return data


def charge(x):
    return -2 + sum(c for o,k,c in zip(OFFSET, WIDTH, CHARGE)
                    if (x >> o) & ((1 << k)-1))


def reduce_word(x, pivots):
    y = 0
    while x:
        i = x.bit_length()-1
        if i not in pivots:
            break
        p, tag = pivots[i]
        x ^= p
        y ^= tag
    return x, y


def frame(data):
    base = min(data)
    pivots, basis, rows = {}, [], {}
    for x in sorted(data):
        left, y = reduce_word(x ^ base, pivots)
        if left:
            unit = 1 << len(basis)
            pivots[left.bit_length()-1] = left, y ^ unit
            basis.append(x ^ base)
            y = unit
        if y.bit_count() >= 2:
            rows[y] = data[x]
    require(len(basis) == M and len(rows) == len(data)-M-1, "frame")
    return base, basis, rows


def inverse(y, base, basis):
    x = base
    while y:
        bit = y & -y
        x ^= basis[bit.bit_length()-1]
        y ^= bit
    return x


def subsets(d):
    for js in combinations(range(M), d):
        yield sum(1 << j for j in js)


def dual(base, basis):
    # Boolean-cube finite differences, evaluated as integers.
    table = {}
    for d in range(5):
        for mask in subsets(d):
            table[mask] = charge(inverse(mask, base, basis))
    for j in range(M):
        bit = 1 << j
        for mask in table:
            if mask & bit:
                table[mask] -= table[mask ^ bit]
    return {s: v % 8 for s, v in table.items() if v % 8}


def check_rank(rows):
    # No coloop in the row configuration. Each pivot belongs to a
    # dependence with some nonpivot. Deleting any row preserves rank.
    pivots = {}
    covered = 0
    for x in sorted(rows):
        left, y = reduce_word(x, pivots)
        if left:
            pivots[left.bit_length()-1] = left, y ^ (1 << len(pivots))
        else:
            covered |= y
    require(len(pivots) == M and covered == (1 << M)-1, "axis rank")


def target_and_sites(rows):
    site = tuple(-sum(w for x,w in rows.items() if (x >> i) & 1) % 32
                 for i in range(M))
    changes = frozenset(p for p in subsets(2)
                        if sum(w for x,w in rows.items() if x & p == p) % 16 == 8)
    return changes, site


def check(rows, changes, site, coeff):
    require(len(site) == M and all(0 <= s < 32 for s in site), "site gates")
    require(all(0 <= x < 1 << M and x.bit_count() >= 2 and
                0 < w < 8 for x,w in rows.items()), "row labels")
    check_rank(rows)
    require(all(p.bit_count() == 2 and 0 < p < 1 << M for p in changes), "targets")
    # Columns of the incidence matrix and binary planes of its weights.
    cols = [sum(1 << j for j,x in enumerate(rows) if (x >> i) & 1)
            for i in range(M)]
    planes = [sum(1 << j for j,w in enumerate(rows.values()) if (w >> i) & 1)
              for i in range(3)]
    counts = Counter()
    for d in range(1,6):
        for js in combinations(range(M),d):
            col = cols[js[0]]
            for j in js[1:]:
                col &= cols[j]
            total = sum((v & col).bit_count() << i for i,v in enumerate(planes))
            mask = sum(1 << j for j in js)
            goal = (-site[js[0]] if d == 1 else 16 * int(mask in changes))
            require(((-2)**(d-1)*total - goal) % 32 == 0, "phase degree "+str(d))
            counts[d] += 1
    require(all(0 < s < 1 << M and 2 <= s.bit_count() <= 4 and
                a % (1 << (s.bit_count()-2)) == 0 for s,a in coeff.items()), "dual form")
    for x in rows:
        require(sum(a for s,a in coeff.items() if x & s == s) % 8 == 0, "dual row")
    residue = 4 * sum(coeff.get(p,0) for p in changes) % 8
    require(residue == 4, "dual residue")
    return tuple(counts.values()), residue


def reject(reason, func, *args):
    try:
        func(*args)
    except ValueError as err:
        require(str(err) == reason, "wrong failure mode: "+str(err))
        print("negative test passed:", reason)
    else:
        raise ValueError("accepted corrupt certificate")


def main():
    data = raw()
    require(all(charge(x) % 8 == 0 for x in data), "charge")
    block_counts = Counter(tuple(i for i,k in enumerate(WIDTH)
                                 if (x >> OFFSET[i]) & ((1 << k)-1)) for x in data)
    sizes = tuple(block_counts[block] for block, _ in PATTERNS)
    require(sizes == (9,9,9,7,7,29,49,49,163,163), "pattern counts")
    print("counts in pattern order:", *sizes)
    base, basis, rows = frame(data)
    require(all(inverse(y,base,basis) in data and data[inverse(y,base,basis)] == w
                for y,w in rows.items()), "roundtrip")
    coeff = dual(base, basis)
    changes, site = target_and_sites(rows)
    require((len(data),len(rows),len(changes)) == (494,468,95), "size")
    print("masks before frame deletion:", len(data))
    print("frame origin and differences:", base, *basis)
    print("rows, sites, order:", len(rows), M, len(rows)+M)
    print("site exponents mod 32:", *site)
    print("changed edges:", len(changes))
    print("target pair masks:", *sorted(changes))
    print("dual terms by degree:", *(sum(s.bit_count()==d for s in coeff) for d in (2,3,4)))
    counts, residue = check(rows, changes, site, coeff)
    print("phase checks by degree 1..5:", *counts)
    print("rank after any row deletion:", M)
    print("dual residue mod 8:", residue)
    bad = rows.copy()
    x = min(rows)
    bad[x] = rows[x] % 7 + 1
    reject("phase degree 1", check, bad, changes, site, coeff)
    reject("phase degree 1", check, rows, changes, ((site[0]+1)%32,)+site[1:], coeff)
    reject("phase degree 2", check, rows, changes ^ {3}, site, coeff)
    reject("dual row", check, rows, changes, site, {3:1})
    reject("dual residue", check, rows, changes, site, {})
    reject("axis rank", check_rank, [1 << j for j in range(M)])
    print("PASS")


if __name__ == "__main__":
    main()
