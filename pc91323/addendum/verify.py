"""Small, self-contained certificate for the PC-91323 overlap construction."""
from fractions import Fraction
from itertools import product
from math import comb
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_seed():
    words = Path(__file__).with_name("seed.txt").read_text(encoding="ascii").splitlines()
    require(len(words) == 2, "expected two seed words")
    return tuple(words)


def filter_coeffs(u, v):
    require(len(u) == len(v), "unequal lengths")
    return [(a == "A") - (b == "A") for a, b in zip(u, v)]


def alternating(p):
    return sum(p[::2]) - sum(p[1::2])


def count_target(word, target):
    # A subsequence may skip letters. Update long prefixes first.
    a = [1] + [0] * len(target)
    for letter in word:
        for i in range(len(target), 0, -1):
            if target[i-1] == letter:
                a[i] += a[i-1]
    return a[-1]


def all_counts(word, r):
    # Independently compute the whole binary prefix tree in heap order.
    a = [1] + [0] * (2**(r+1)-2)
    for letter in word:
        bit = int(letter == "B")
        for j in range(2**r-2, -1, -1):
            a[2*j+1+bit] += a[j]
    for k in range(1, r+1):
        require(sum(a[2**k-1:2**(k+1)-1]) == comb(len(word), k), "count total")
    return a[1:]


def check_pair(u, v, r, length, independent=False):
    require(len(u) == len(v) == length and set(u+v) == set("AB"), "word format")
    require(alternating(filter_coeffs(u, v)) == 2**r, "alternating value")
    a, b = all_counts(u, r), all_counts(v, r)
    require(a == b, "subsequence mismatch")
    if independent:
        targets = [t for k in range(1, r+1) for t in product("AB", repeat=k)]
        for w in (u, v):
            require([count_target(w, t) for t in targets] == a, "second count")
    return len(a)


def overlap(u, v):
    require(len(u) >= 8 and len(u) % 2 == 1 and u[:4] == u[-4:] == "ABBA",
            "missing border")
    return u[:-4] + v, v + u[4:]


def shifted_difference(p, b):
    a = p + [0]*b
    for j, x in enumerate(p):
        a[b+j] -= x
    return a


def reject(action, expected):
    try:
        action()
    except ValueError as exc:
        require(str(exc) == expected, "wrong failure mode")
        return
    raise ValueError("negative control passed")


def negative_tests(u, v):
    reject(lambda: check_pair(u[:-1], v, 6, 85), "word format")
    reject(lambda: overlap("B"+u[1:], v), "missing border")
    reject(lambda: check_pair(u, u, 6, 85), "alternating value")
    # Preserve the border, each letter total, palindromicity and P(-1).
    w = list(u)
    i, j = next((i, j) for i in range(4, 42) for j in range(i+2, 42, 2)
                if w[i] != w[j])
    w[i], w[j] = w[j], w[i]
    w[-1-i], w[-1-j] = w[-1-j], w[-1-i]
    reject(lambda: check_pair("".join(w), v, 6, 85), "subsequence mismatch")
    print("Rejected truncation, damaged border, equal words and interior mutation")


def main():
    u, v = read_seed()
    require(u == u[::-1] and v == v[::-1], "seed symmetry")
    negative_tests(u, v)
    for j in range(3):
        r = 6+2*j
        n = (248*4**j+7)//3
        count = check_pair(u, v, r, n, independent=(j == 0))
        print("order", r, "length", n, "P(-1)", 2**r, "matching counts", count)
        x, y = overlap(u, v)
        require(filter_coeffs(x, y) == shifted_difference(filter_coeffs(u, v), n-4),
                "overlap filter")
        require(x == y[::-1], "reversal")
        count = check_pair(x, y, r+1, 2*n-4, independent=(j == 0))
        print("order", r+1, "length", len(x), "P(-1)", 2**(r+1), "matching counts", count)
        u, v = x+"A"+y, y+"A"+x
        require(len(u) == 4*n-7 and u[:4] == u[-4:] == "ABBA", "recurrence")
        require(filter_coeffs(u, v) == shifted_difference(filter_coeffs(x, y), len(x)+1),
                "second filter")
    bound = (85-Fraction(7, 3))/2**6
    require(bound == Fraction(31, 24) and Fraction(4, 3)-bound == Fraction(1, 24),
            "arithmetic")
    print("PASS: seed and finite checks. The proved recurrence gives", bound)


if __name__ == "__main__":
    main()
