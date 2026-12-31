"""Exact finite tests for the coding argument in proof.md, using only stdlib."""

from collections import Counter
from fractions import Fraction as Q
from math import ceil
from itertools import product

R = 8
COPIES = 12


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def excess(word, q):
    """Isolated block. Compute the roof change by running u backwards."""
    u = cost = Q(0)
    for bit in reversed(word):
        u = int(bit) + q * u
        cost -= int(bit) * u / q
    return cost


def cyclic_period(word, q):
    """Independent integer cyclic convolution for the infinite periodic future."""
    # u_i = sum_{j>=0} q^j s_{i+j}, q = 1/base.
    base = int(1 / q)
    size = len(word)
    power = base ** size
    denom = power - 1
    num = 0
    for bit in word:
        num = base * num + int(bit)
    num *= base
    original = num
    total = R * size * denom
    for bit in word:
        if bit == "1":
            total -= base * num
            num -= denom
        num *= base
    require(num == original, "cyclic boundary condition")
    return Q(total, denom)


def slot(n, q):
    pair = "1" + "0" * (n - 1) + "10"
    other = "1" + "0" * n + "1"
    lo, hi = sorted((pair, other), key=lambda w: excess(w, q))
    return lo, hi, excess(hi, q) - excess(lo, q)


def exhaustive(q):
    # Cross-check the cyclic recurrence using a separate O(n^2) formula.
    prime = 0
    for bits in product((0, 1), repeat=8):
        word = "".join(map(str, bits))
        expect = len(bits) * R - sum(
            bits[i] * bits[(i + k) % len(bits)] * q ** k
            for i in range(len(bits)) for k in range(len(bits))
        ) / (q * (1 - q ** len(bits)))
        require(expect == cyclic_period(word, q), "independent period formula")
        least = next(k for k in range(1, len(bits) + 1) if word[k:] + word[:k] == word)
        primitive = word not in (word + word)[1:-1]
        require(primitive == (least == len(bits)), "proper-power equivalence")
        prime += int(primitive)
    require(prime == 240, "primitive word count")
    print(f"PASS q={q} all 256 words of length 8, 240 primitive")


def quadrilaterals(q):
    # The section map is ((u-s)/q, q*v+s), beta = -v du.
    # Its roof is R - s*u/q. Compute the oriented line integral directly.
    for n in range(2, 19):
        k = n // 2
        a, b = (0, 0), (0, q ** (k - 1))
        d, f = (q ** (n - k), 0), (q ** (n - k), b[1])
        corners = [a, b, f, d, a]
        area = sum(-Q(v + y, 2) * (x - u)
                   for (u, v), (x, y) in zip(corners, corners[1:]))
        mixed = excess("1" + "0" * (n - 1) + "1", q) - 2 * excess("1", q)
        require(area == mixed == -(q ** (n - 1)), "area sign or scale")
        require(slot(n, q)[2] == abs(1 - q) * abs(q) ** (n - 1), "pair cost")


def digits(residual, steps, copies=COPIES):
    counts = []
    for step in steps:
        num = residual // step
        require(0 <= num <= copies, "digit capacity")
        residual -= num * step
        counts.append(num)
    require(0 <= residual < steps[-1], "greedy remainder")
    return counts, residual


def recover(word, length):
    hits = [i for i, bit in enumerate(word) if bit == "1"]
    gaps = [((i - hits[j-1] - 1) % len(word), i) for j, i in enumerate(hits)]
    longest, start = max(gaps)
    require(sum(g == longest for g, _ in gaps) == 1, "ambiguous marker")
    require(word not in (word + word)[1:-1], "proper power")
    return (word + word)[start:start + length]


def run_window(q, depth):
    options = [slot(n, q) for n in range(1, depth + 1)]
    steps = [o[2] for o in options]
    require(COPIES * steps[0] >= R, "initial capacity")
    require(all(COPIES * b >= a for a, b in zip(steps, steps[1:])), "scale ratio")
    for residual in (0, steps[0], R - Q(1, 1000003)):
        digits(residual, steps)
    gap = "0" * (2 * depth)
    target = 40000 + Q(3, 7)
    width = 8 * abs(q) ** (depth - 1)
    midpoint = target + width / 2
    seen = set()
    for bits in product("01", repeat=4):
        payload = "1" + "".join(bits) + "1"
        cheap = [payload] + [lo for lo, _, _ in options for _ in range(COPIES)]
        baseline = sum(R * (len(w) + len(gap)) + excess(w, q) for w in cheap)
        pad, residual = divmod(midpoint - baseline, R)
        require(pad > 2 * depth + len(payload) + depth + 2, "insufficient pad")
        counts, error = digits(residual, steps)
        blocks = [payload]
        for (lo, hi, _), count in zip(options, counts):
            blocks.extend([hi] * count + [lo] * (COPIES - count))
        word = "".join(block + gap for block in blocks) + "0" * pad
        period = cyclic_period(word, q)
        # All omitted interactions cross at least 2*depth zeros.
        bound = len(blocks) * abs(q) ** (2 * depth) / (1 - abs(q)) ** 2
        require(abs(period - (midpoint - error)) <= bound, "cross-block bound")
        require(target < period < target + width, "missed open window")
        rotated = word[37:] + word[:37]
        require(recover(rotated, len(payload)) == payload, "cyclic decoding")
        seen.add(payload)
    require(len(seen) == 16, "multiplicity")
    print(f"PASS q={q} depth={depth} width={width} primitive cyclic words={len(seen)}")


def blocks(word, k):
    return Counter((word + word)[i:i+k] for i in range(len(word)))


def retime(q):
    # One fixed family. Use the larger initial allocation of Section 5.
    depth, first = 8, 2
    opts = [slot(n, q) for n in range(first, depth + 1)]
    steps = [x[2] for x in opts]
    caps = [ceil(2 * R / steps[0])] + [4] * (len(opts) - 1)
    gap, payload = "0" * (2 * depth), "110101"
    cheap = [payload] + [o[0] for o, cap in zip(opts, caps) for _ in range(cap)]
    target, width = Q(40001), Q(1, 2048)
    base = sum(R * (len(w) + len(gap)) + excess(w, q) for w in cheap)
    pad, start = divmod(target + width / 2 - base, R)
    require(pad > 4 * depth, "family marker")
    initial = gap.join(cheap) + gap + "0" * pad
    mask = set()
    pos = len(payload) + len(gap)
    for (lo, hi, _), cap in zip(opts, caps):
        for _ in range(cap):
            mask.update(pos+i for i in range(len(lo)) if lo[i] != hi[i])
            pos += len(lo) + len(gap)
    require(len(mask) == 2 * sum(caps), "fixed sites")
    for i in range(17):
        offset = Q(i * R, 16)
        nums, _ = digits(start + offset, steps, max(caps))
        words = [payload]
        for (lo, hi, _), num, cap in zip(opts, nums, caps):
            require(num <= cap, "local capacity")
            words.extend([hi] * num + [lo] * (cap - num))
        w = gap.join(words) + gap + "0" * pad
        require(len(w) == len(initial), "return count")
        require(all(x == y or j in mask for j, (x, y) in enumerate(zip(w, initial))),
                "unplanned edit")
        for k in range(1, first + 1):
            require(blocks(w, k) == blocks(initial, k), "block counts")
        require(recover(w, len(payload)) == payload, "fixed prefix")
        require(target + offset < cyclic_period(w, q) < target + offset + width,
                "offset window")
    print(f"PASS q={q} 17 offsets including 0 and R, common sites, counts and return number")


def powers():
    # Enumerate all bridges shorter than an eight-symbol reference block.
    count = 0
    for bits in product("01", repeat=8):
        ref = "".join(bits)
        for m in range(1, len(ref)):
            bad = {}
            for tail in product("01", repeat=m):
                w = ref + "".join(tail)
                if w in (w + w)[1:-1]:
                    d = (w + w).find(w, 1)
                    require(d < len(ref) and d not in bad, "power exclusion")
                    bad[d] = tail
                count += 1
    print(f"PASS {count} reference/bridge pairs, at most one power per fixed reference, m, d")


def negative_tests():
    for label, func in [
        ("missing marker / repeated word", lambda: recover("100100", 3)),
        ("insufficient copies", lambda: digits(Q(7), [Q(3, 4)], copies=1)),
    ]:
        try:
            func()
        except AssertionError:
            print("REJECT", label)
        else:
            raise AssertionError("negative test accepted")
    require(blocks("110000", 2) != blocks("101000", 2), "short spacing went undetected")
    print("REJECT identical two-block counts with insufficient spacing")
    q = Q(1, 4)
    actual = abs(cyclic_period("11", q) - 2 * (R + excess("1", q)))
    require(actual > 2 * q ** 8 / (1 - q) ** 2, "unguarded blocks went undetected")
    print("REJECT unbuffered blocks under the buffered error bound")
    require(all(not (8001 < j * R < 8002) for j in range(1002)), "constant roof")
    print("REJECT arbitrary short-window coverage for a constant roof")


if __name__ == "__main__":
    for ratio in (Q(1, 4), Q(-1, 4)):
        exhaustive(ratio)
        quadrilaterals(ratio)
        print(f"PASS q={ratio} signed area and spacing increments n=2..18")
        for level in (4, 6, 8):
            run_window(ratio, level)
        retime(ratio)
    powers()
    negative_tests()
    print("Finite model checks only. No official checker or proof certification.")
