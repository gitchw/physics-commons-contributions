"""Independent floating-point diagnostics for (5) and (27). No PDE claim is certified here."""

from mpmath import mp


def terms(dps, q, field_k=5):
    """Use the exact one-frequency hull of Zhang & Cui [Z1, §3] with h=1."""
    with mp.workdps(dps):
        k, q = mp.mpf(field_k), mp.mpf(q)
        a2 = k / (k + 2)
        a = mp.sqrt(a2)

        def rad(y):
            return mp.sqrt(a2**2 + 8 * a2 * y / k)

        def potential(x, y):
            z = mp.mpc(x, y)
            return mp.im(a2 / z + mp.j * a2 / (k * z**2))

        # y=1-t^2 removes the square root at the keel. Rationalize
        # f(y)^2 = (1-y) * (1+y - 4a^2/(k*(rad(1)+rad(y)))).
        def body(t, part):
            y = 1 - t**2
            w = mp.sqrt(1 + y - 4 * a2 / (k * (rad(1) + rad(y))))
            x = t * w
            # Signed dx in the direction of increasing depth, using
            # Q = (a^2 + rad(y))/2. Reversal gives (Q'(y)-2y) dt / w.
            dx = (2 * a2 / (k * rad(y)) - 2 * y) / w
            dy = 2 * t
            angle = q * (x - a)
            if part == "load":
                return mp.exp(-q * y) * mp.cos(angle) * dx
            dsine = q * mp.exp(-q * y) * (mp.cos(angle) * dx - mp.sin(angle) * dy)
            return potential(x, y) * dsine

        def axis(y):
            return potential(0, y) * q * mp.exp(-q * y) * mp.sin(q * a)

        points = [0, mp.mpf("0.5"), 1]
        return (
            mp.quad(lambda t: body(t, "load"), points),
            mp.quad(lambda t: body(t, "field"), points),
            mp.quad(axis, [1, 2, mp.inf]),
        )


def require(condition, name):
    if not condition:
        raise RuntimeError("failed: " + name)


def strip_test(dps):
    """Check (27) and its centered derivative on a lower arc of a unit circle.

    The mixed complex potential is 1/(x+i*y). Only the region below
    (c,z)=(3/5,4/5) enters this local identity. The upper hull is irrelevant.
    """
    with mp.workdps(dps):
        c = mp.mpf(3) / 5
        z = mp.mpf(4) / 5
        q = mp.mpf(5) / 2

        def integrand(x, y, dx, dy, u, derivative):
            g = x - c
            co, si = mp.cos(q * g), mp.sin(q * g)
            weight = mp.exp(-q * (y - z))
            base = co * dx / q + u * (co * dx - si * dy)
            if derivative:
                db = -dx * (g * si / q + co / q**2)
                db -= u * g * (si * dx + co * dy)
                base = db - (y - z) * base
            return weight * base

        for derivative in (False, True):
            def arc(theta):
                x, y = mp.cos(theta), mp.sin(theta)
                return integrand(x, y, -y, x, -y, derivative)

            def axis(y):
                return integrand(0, y, 0, 1, -1 / y, derivative)

            def vertical(y):
                w = c - c / (c**2 + y**2)
                factor = z - y if derivative else 1
                return mp.exp(-q * (y - z)) * factor * w

            left = mp.quad(arc, [mp.acos(c), mp.pi / 2])
            left += mp.quad(axis, [1, 2, mp.inf])
            comparison = mp.quad(vertical, [z, 1, 2, mp.inf])
            tol = mp.mpf(10) ** (8 - dps)
            label = "centered derivative" if derivative else "centered strip"
            require(abs(left + comparison) < tol, label)
            require(abs(left - comparison) > mp.mpf("1e-4"), "wrong strip sign")
            print(f"  PASS {label}: contour = {mp.nstr(left, 16)}, "
                  f"|sum| < 1e-{dps - 8}, reversed sign rejected")


def main():
    mp.dps = 80
    print("Auxiliary diagnostic only. No official checker or numerical proof.")
    for dps in (40, 65):
        load, field, axis = terms(dps, 5)
        residual = load + field + axis
        print(f"dps={dps}, k=q=5, h=1, a^2=5/7")
        for name, val in (("load", load), ("side", field), ("axis", axis)):
            print(f"  {name} = {mp.nstr(val, 18)}")
        tol = mp.mpf(10) ** (8 - dps)
        require(abs(residual) < tol, "full residual")
        print(f"  PASS |residual| < 1e-{dps - 8}")
        mutations = {
            "omit axis": load + field,
            "reverse field term": load - field - axis,
            "use q=4 with the k=5 field": sum(terms(dps, 4)),
        }
        for name, val in mutations.items():
            require(abs(val) > mp.mpf("1e-6"), name)
            print(f"  rejected ({name}), |residual| = {mp.nstr(abs(val), 12)}")
        strip_test(dps)
    print("PASS. These checks test two identities on specified analytic fields only.")


if __name__ == "__main__":
    main()
