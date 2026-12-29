"""Exact checks for the explicit-radius proof.

This script checks arithmetic identities and rational inequalities used in the
proof. It does not replace the analytic argument.
"""

from fractions import Fraction


class Failed(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Failed(label)


def reject(label, operation):
    try:
        operation()
    except Failed:
        print("REJECT", label)
    else:
        raise Failed("negative control escaped: " + label)


def frequency_norm():
    tested = 0
    for k1 in range(-20, 21):
        for k2 in range(-20, 21):
            if not (k1 or k2):
                continue
            norm = k1 * k1 - 2 * k2 * k2
            check(norm != 0, "sqrt(2) rational independence")
            tested += 1
    return tested


def proof_constants():
    check(Fraction(40, 3871) < Fraction(1, 96), "small-disk b bound")
    check(Fraction(5, 234) < Fraction(1, 46), "large-disk b bound")
    check(Fraction(767, 109440) < Fraction(1, 140), "small-disk phi bound")
    check(Fraction(367, 24840) < Fraction(1, 65), "large-disk phi bound")
    check(Fraction(19, 700) < Fraction(1, 2), "inverse derivative bound")
    check(Fraction(1, 200) < Fraction(139, 140) * Fraction(1, 100),
          "claimed action radius is inside the Rouche image")
    check(Fraction(3, 8) > 0, "quartic twist coefficient")


def main():
    n = frequency_norm()
    proof_constants()
    print("PASS exact norm nonzero on", n, "integer pairs")
    print("PASS all rational bounds for |I| < 1/(200 epsilon)")
    reject("resonant frequency mutation", lambda: check(1 - 1 != 0,
                                                        "mutated frequency"))
    reject("unsafe radius mutation", lambda: check(Fraction(1, 100) <
                                                    Fraction(1, 200),
                                                    "mutated radius"))
    reject("wrong twist sign mutation", lambda: check(Fraction(3, 8) < 0,
                                                       "mutated twist"))
    print("PASS all negative controls")


if __name__ == "__main__":
    main()
