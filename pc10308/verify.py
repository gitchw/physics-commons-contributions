from __future__ import annotations

import sympy as sp


def check_divergence_identity() -> None:
    p, q, px, qx, qy = sp.symbols("p q p_x q_x q_y")
    # p_y = q_x because p and q are the two components of a gradient.
    s1 = 2 * p * (1 - q**2 - p**2 / 3)
    s2 = -2 * q * (1 - p**2 - q**2 / 3)
    divergence = (
        sp.diff(s1, p) * px
        + sp.diff(s1, q) * qx
        + sp.diff(s2, p) * qx
        + sp.diff(s2, q) * qy
    )
    expected = 2 * (1 - p**2 - q**2) * (px - qy)
    assert sp.factor(divergence - expected) == 0


def check_hessian_identity() -> None:
    px, qx, qy = sp.symbols("p_x q_x q_y")
    determinant = px * qy - qx**2
    hessian_sq = px**2 + qy**2 + 2 * qx**2
    lhs = (px - qy) ** 2
    rhs = hessian_sq - 2 * determinant - 4 * qx**2
    assert sp.factor(lhs - rhs) == 0


def check_jump_density() -> None:
    # Rotation invariance lets us set the jump normal to e_0. C and S
    # denote cos(alpha) and sin(alpha), so C^2+S^2=1.
    c, s, C, S = sp.symbols("c s C S", real=True)

    def normal_flux(sign: int) -> sp.Expr:
        # m^sign = c e_0 + sign*s R e_0. R^T m is the gradient variable.
        gx, gy = sign * s, -c
        p = gx * C + gy * S
        q = -gx * S + gy * C
        return sp.expand(
            2 * p * (1 - q**2 - p**2 / 3) * C
            - 2 * q * (1 - p**2 - q**2 / 3) * (-S)
        )

    jump = sp.expand(normal_flux(1) - normal_flux(-1))
    expected = sp.Rational(8, 3) * s**3 * (C**2 - S**2)
    reduced = sp.expand((jump - expected).subs(c**2, 1 - s**2).subs(C**2, 1 - S**2))
    assert sp.factor(reduced) == 0


if __name__ == "__main__":
    check_divergence_identity()
    print("divergence identity: PASS")
    check_hessian_identity()
    print("Hessian identity: PASS")
    check_jump_density()
    print("jump density: PASS")
