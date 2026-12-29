"""Independent integer checks downstream of enumerate.cpp. Python 3.9+, stdlib."""
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import accumulate, product
from math import comb, gcd
from pathlib import Path
import sys

WITNESS = (
    "ABBBABAAABABABABBBABAAABBBABABABBBABAABBABAABBABBAABABBABBABA",
    "BBAAAABBBABABAABBABBBABAAABABABBBABABABABABBABBABABABABBAABAB",
)
TESTS = (((1, 1, 1), (2, -1, 3)), ((1, 2, 0), (3, 2, 1)))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def signature(w):
    # One target at a time. Update longer prefixes before shorter ones.
    for k in range(1, 6):
        for target in product("AB", repeat=k):
            a = [1] + [0] * k
            for letter in w:
                for j in range(k, 0, -1):
                    if letter == target[j-1]:
                        a[j] += a[j-1]
            yield a[k]


def primitive(p):
    while p and not p[-1]:
        p.pop()
    if p:
        d = gcd(*p) * (1 if p[-1] > 0 else -1)
        p = [a // d for a in p]
    return p


def polynomial_gcd(p, q):
    # Pseudo-division over Z, removing contents. Ascending coefficients.
    p, q = primitive(p[:]), primitive(q[:])
    while q:
        while len(p) >= len(q):
            offset = len(p) - len(q)
            a, b = p[-1], q[-1]
            p = [x*b for x in p]
            for j, x in enumerate(q):
                p[offset+j] -= a*x
            p = primitive(p)
        p, q = q, p
    return p


def certify(pair):
    u, v = pair
    require(len(u) == len(v) == 61 and set(u+v) == set("AB"), "word format")
    p = [(a == "A") - (b == "A") for a, b in zip(u, v)]
    require(abs(sum(p[::2])-sum(p[1::2])) == 32, "alternating sum")
    require(list(signature(u)) == list(signature(v)), "subsequence mismatch")
    require(polynomial_gcd(p, p[::-1]) == [-1, 5, -10, 10, -5, 1], "gcd")


def orbit():
    out = set()
    for swap, flip, rev in product((False, True), repeat=3):
        u, v = WITNESS
        if swap:
            u, v = v, u
        if flip:
            u, v = (w.translate(str.maketrans("AB", "BA")) for w in (u, v))
        if rev:
            u, v = u[::-1], v[::-1]
        out.add((u, v))
    return out


def columns(c):
    # Column i has entries sum_{j != i} c_j C(n-2-min(i,j),k), k=1,2,3.
    # Prefix moments and suffix mass give all columns in linear time.
    n = len(c)
    z, a, b, d = 0, 0, 0, 0
    for i, x in enumerate(c):
        m = n-2-i
        v, w = m*(m-1)//2, m*(m-1)*(m-2)//6
        if x:
            z += x
            a += m*x
            b += v*x
            d += w*x
        else:
            yield a-m*z, b-v*z, d-w*z   # sum c_j = 0


def signed_sums(cols):
    ans = [(0, 0, 0, 0)]
    for k, (x, y, z) in enumerate(cols):
        ans = [(a+s*x, b+s*y, d+s*z, bits | (int(s > 0) << k))
               for a, b, d, bits in ans for s in (-1, 1)]
    return ans


def completions(c):
    cols = list(columns(c))
    mid = len(cols)//2
    table = defaultdict(list)
    for a, b, d, mask in signed_sums(cols[:mid]):
        table[-a, -b, -d].append(mask)
    for a, b, d, mask in signed_sums(cols[mid:]):
        for low in table.get((a, b, d), ()):
            bits = low | (mask << mid)
            u, v = [], []
            for x in c:
                if x:
                    u.append("A" if x > 0 else "B")
                    v.append("B" if x > 0 else "A")
                else:
                    u.append("BA"[bits & 1])
                    v.append(u[-1])
                    bits >>= 1
            yield "".join(u), "".join(v)


def jet(word, delays):
    # Coefficients of X at x=0. Simultaneous update, no floating point.
    a = b = c = d = e = 0
    for symbol in word:
        h, l, q = delays[symbol == "B"]
        a, b, c, d, e = (a-h, b-l*a, c-l*b-q*a*a, d-l*c-2*q*a*b,
                         e-l*d-q*(b*b+2*a*c))
    return a, b, c, d, e


def blind(c):
    # Return k,l and integer evaluations certifying a root with x in [k/3,l/3].
    require(len(c) % 2 == 0 and c == [-a for a in reversed(c)], "not anti")
    h = list(accumulate(c))[:-1]
    m = len(h)//2
    require(h == h[::-1], "quotient")
    samples = []
    for k in range(-6, 6):  # includes -2, excludes +2
        # T_i = 3^i (z^i + z^-i), z + z^-1 = k/3.
        prev, curr, value = 2, k, h[m]
        for a in h[m+1:]:
            value = 3*value + a*curr
            prev, curr = curr, k*curr - 9*prev
        if value == 0:
            return k, k, 0, 0
        if samples and value*samples[-1] < 0:
            return k-1, k, samples[-1], value
        samples.append(value)
    raise ValueError("no sign certificate")


def digest(lines):
    return sha256("".join(s+"\n" for s in sorted(lines)).encode("ascii")).hexdigest()


def check_rows(rows, n):
    require(len(set(rows)) == len(rows), "duplicate row")
    stats = Counter()
    survivors, hits, certificates = set(), set(), {}
    for row in rows:
        require(len(row) == n and set(row) <= set("+-0"), "row format")
        require(n == 60 or row[0] != "0" != row[-1], "common endpoint")
        c = ["-0+".index(x)-1 for x in row]
        require(sum(c[::2]) == 16 and sum(c[1::2]) == -16, "parity")
        require(sorted(sum(c[j::3]) for j in range(3)) == [-9, 0, 9], "thirds")
        require(all(sum(x*comb(i,k) for i,x in enumerate(c)) == 0
                    for k in range(1,5)), "moment")
        for u, v in completions(c):
            stats["linear"] += 1
            if jet(u, TESTS[0]) != jet(v, TESTS[0]):
                continue
            stats["first"] += 1
            if jet(u, TESTS[1]) != jet(v, TESTS[1]):
                continue
            stats["second"] += 1
            short = row.strip("0")
            survivors.add(short)
            if n == 60:
                if short not in certificates:
                    certificates[short] = blind(["-0+".index(x)-1 for x in short])
            else:
                certify((u, v))
                hits.add((u, v))
    print(n, "rows", len(rows), "sha256", digest(rows))
    print(n, "linear", stats["linear"], "first", stats["first"],
          "second", stats["second"], "distinct_trimmed", len(survivors))
    if n == 60:
        require(len(certificates) == len(survivors), "missing exclusion")
        for p in sorted(certificates):
            print("blind", p, *certificates[p])
    else:
        normalized = {(u, v) for u, v in orbit()
                      if sum((1 if a=="A" else 0)-(1 if b=="A" else 0)
                             for a,b in zip(u[::2], v[::2])) == 16}
        require(hits == normalized and len(hits) == 4 and len(orbit()) == 8,
                "orbit mismatch")
        for u, v in sorted(hits):
            print("valid", u, v)
    return len(rows), stats["linear"], stats["first"], stats["second"], len(survivors)


# Independent fresh enumeration reconciled with a second (binomial) join.
# The digest checks transfer integrity. Completeness comes from regeneration.
EXPECTED = {
    60: ((9818, 2442, 1048, 1048, 73),
         "314f6ace12975dcb3758ab8e7c5f7c20d6064743940fed3d911dad48885d0fd6"),
    61: ((44626, 1408, 8, 4, 2),
         "b34d8824f6e3c42a40aede2b3938565069c48c6fb4813ef5c6fd67ac8e6707af"),
}


def validated_groups(data):
    require(all(len(x) in EXPECTED for x in data), "unexpected row length")
    groups = {}
    for n, (counts, fingerprint) in EXPECTED.items():
        rows = [s for s in data if len(s) == n]
        require(len(rows) == counts[0], f"{n} missing or extra rows")
        require(len(set(rows)) == len(rows), f"{n} duplicate row")
        require(digest(rows) == fingerprint, f"{n} wrong digest")
        groups[n] = rows
    return groups


def negative_tests(data):
    def reject(bad, expected):
        try:
            validated_groups(bad)
        except ValueError as exc:
            require(str(exc) == expected, "unexpected rejection")
            return
        raise ValueError("invalid rows accepted")

    reject([s for s in data if len(s) == 61], "60 missing or extra rows")
    for n in EXPECTED:
        i, j = [k for k, s in enumerate(data) if len(s) == n][:2]
        bad = data.copy()
        del bad[i]
        reject(bad, f"{n} missing or extra rows")
        bad = data.copy()
        bad[i] = bad[j]
        reject(bad, f"{n} duplicate row")
        bad = data.copy()
        # A character outside the alphabet gives a same-length distinct row.
        bad[i] = "?" + bad[i][1:]
        reject(bad, f"{n} wrong digest")
    print("rejected missing group and deletion, duplication, mutation at both lengths")


def main(path):
    certify(WITNESS)
    print("witness length 61, 62 counts match, monic gcd (z-1)^5")
    data = Path(path).read_text(encoding="ascii").splitlines()
    groups = validated_groups(data)
    negative_tests(data)
    for n, rows in groups.items():
        counts = check_rows(rows, n)
        require(counts == EXPECTED[n][0], f"{n} unexpected stage counts")
        print("counts", n, *counts)
    print("PASS: minimum 61, eight ordered pairs, one orbit")


if __name__ == "__main__":
    main(sys.argv[1])
