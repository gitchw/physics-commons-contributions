"""Small independent checks of the model in sections 5 and 6. No file I/O."""
from math import isclose, pi, sin, sqrt


def require(test, message):
    if not test:
        raise AssertionError(message)


def lift(x, strength=0.5):
    return x + strength * sin(2 * pi * (x - round(x))) / (2 * pi)


def scaled_pair(n, s, h=1 / 3, strength=0.5, label_shift=0):
    # Leading model: y = n - F(x), J - J0 = 1/x^2 + 1/y^2.
    x1 = round(n * s) - 1 / 6
    x2 = x1 + h
    y1 = n - lift(x1, strength)
    y2 = n - lift(x2, strength)
    require(0 < x1 <= x2 and 0 < y2 <= y1, "invalid pair")
    label = n + label_shift
    levels = [label**2 * (x**-2 + y**-2) for x, y in ((x1, y1), (x2, y2))]
    signed = label * (levels[1] - levels[0])
    return signed, levels


def main():
    q = 5 / 4
    s = 1 / (1 + q ** (1 / 3))
    height = s**-2 + (1 - s)**-2
    k = 2 / (1 - s)**3
    area = sqrt(3) / (4 * pi) - 1 / 12
    prediction = k * area
    require(s < 0.5 and height > 8 and area > 0, "wrong macroscopic branch")
    require(isclose(lift(1/6) - lift(-1/6) - q/3, area, abs_tol=1e-14),
            "positive integral")
    print(f"q={q:.2f} height={height:.8f} predicted rise={prediction:.8f}")
    print("n     scaled signed rise    with label n+7")
    for n in (1000, 10000, 100000, 1000000):
        rise, zz = scaled_pair(n, s)
        shifted, _ = scaled_pair(n, s, label_shift=7)
        print(f"{n:7d}   {rise:12.7f}   {shifted:12.7f}")
        require(max(abs(z - height) for z in zz) < 20 / n, "height")
        require(abs(rise - prediction) < 160 / n, "rise")
        require(abs(shifted - prediction) < 200 / n, "shifted rise")
        # Negative controls: no modulation and one redundant turn.
        require(scaled_pair(n, s, strength=0)[0] < 0, "translation control")
        require(scaled_pair(n, s, h=4/3)[0] < 0, "long interval control")
    print("PASS: signs for a rigid translation and an extra full period")
    print("PASS: model checks only, not a verification of the dynamical theorem")


if __name__ == "__main__":
    main()
