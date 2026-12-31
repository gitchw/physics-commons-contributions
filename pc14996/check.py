"""Finite diagnostics for the paper, using only the Python standard library."""
import cmath
import itertools
import math


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def visit_records(word):
    seen = set()
    records = []
    for j, k in enumerate(word):
        if k not in seen:
            records.append((j, k))
            seen.add(k)
    return records


def valid_prefix(word, n, k):
    # A pullback to time zero requires that no earlier iterate is in U(k).
    return word[n] == k and all(word[m] != k for m in range(n))


def compatible(intervals):
    # For finite address tests fix the length. The intersection must be nonempty.
    return max(a for a, b in intervals) <= min(b for a, b in intervals)


def finite_tests():
    entries = rejected = 0
    for word in itertools.product(range(3), repeat=6):
        actual = set(visit_records(word))
        for n, k in enumerate(word):
            require(((n, k) in actual) == valid_prefix(word, n, k), "first hit")
            entries += int((n, k) in actual)
            rejected += int((n, k) not in actual)
    print(f"first visits: {entries} accepted, {rejected} repeat visits rejected")

    alphabet = (-1, 0, 1)
    words = list(itertools.product(alphabet, repeat=5))
    tests = 0
    for w in words:
        boxes = []
        for n in range(1, len(w)):
            lo = w[:n] + (-1,) * (5 - n)
            hi = w[:n] + (1,) * (5 - n)
            boxes.append((lo, hi))
            for v in words:
                require((lo <= v <= hi) == (w[:n] == v[:n]), "prefix order")
                tests += 1
        require(compatible(boxes), "consistent prefixes")
        wrong = ((0 if w[0] else 1),) + w[1:]
        require(not compatible(boxes + [(wrong, wrong)]), "bad first digit")
    print(f"address order: {tests} comparisons passed, {len(words)} corruptions rejected")

    # A shift can follow either the previous ray or a reset to the same t.
    histories = 0
    for choices in itertools.product((0, 1), repeat=10):
        source, index = "r", 0
        for step, reset in enumerate(choices, 1):
            if reset:
                source, index = "t", 0
            else:
                index += 1
            expected = ("t", choices[:step][::-1].index(1)) if any(choices[:step]) else ("r", step)
            require((source, index) == expected, "ray bookkeeping")
        histories += 1
    print(f"surrounded-ray rule: {histories} shift/reset histories passed")

    # Agreeing on the first two digits does not bound the third one.
    # Test the proposed common F^2(2) bound for two eventually zero words.
    small, large = (0, 0, 1, 0), (0, 0, 1000, 0)
    bound = math.expm1(math.expm1(2))
    require(small[:2] == large[:2] and 2*math.pi*small[2] < bound
            < 2*math.pi*large[2], "a prefix does not bound later entries")
    print("common-growth control: one prescribed bound fails after a shared prefix")


def inverse_checks():
    # Independent direct evaluation of the one-step inequalities in sections 3, 5.
    count = 0
    for x in (32, 40, 80, 160, 320, 640):
        big = math.exp(x)
        for c in (0j, complex(1, -0.5), complex(-0.4, 0.6)):
            for mesh in range(-80, 81):
                w = big + 1j * big * mesh / 80
                for h in range(-4, 5):
                    z = cmath.log(w - c) + 2j * math.pi * h
                    require(x - 1 <= z.real <= x + 1, "real bound")
                    require(abs(z.imag) <= x and abs(z) <= 2*x + 1, "upper bound")
                    require(abs(cmath.exp(z) + c - w) <= 2e-13 * abs(w), "round trip")
                    count += 1
    # Without the logarithm branch bound the same point has a very tall lift.
    wrong = 32 + 2j * math.pi * 100
    require(abs(wrong) > 2*32 + 1, "large branch must violate upper bound")
    require(abs(cmath.exp(wrong) / math.exp(32) - 1) < 2e-13, "same image")
    print(f"binary64 log lifts: {count} checks passed, oversized branch rejected")


def attracting_control():
    # E(z)=exp(z)-2.  For real x<=-1 the image stays in [-2,-1].
    # The whole line Im z=pi maps below -2, while 3 and 3+2*pi*i
    # escape on opposite sides since exp(x)-2>x+1 for x>=3.
    require(math.exp(-1) < 1 and math.exp(3)-2 > 4, "real barriers")
    for j in range(-50, 51):
        a = complex(j / 10, math.pi)
        require((cmath.exp(a) - 2).real < -2, "control line")
    print("attracting control c=-2: separating line verified analytically, 101 samples consistent")


if __name__ == "__main__":
    finite_tests()
    inverse_checks()
    attracting_control()
    print("PASS: finite diagnostics only. No official checker or proof certification.")
