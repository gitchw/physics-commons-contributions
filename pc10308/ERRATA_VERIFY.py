from __future__ import annotations

import sympy as sp

r, s = sp.symbols("r s", positive=True)
sech4 = (1 - sp.tanh(r) ** 2) ** 2
integral = sp.integrate(sech4, (r, -sp.oo, sp.oo))
assert sp.simplify(integral - sp.Rational(4, 3)) == 0
energy_per_length = sp.simplify(2 * s**3 * integral)
assert energy_per_length == sp.Rational(8, 3) * s**3
ell = 2 * s
assert sp.simplify(energy_per_length - ell**3 / 3) == 0
print("integral sech(r)^4: 4/3 PASS")
print("single-wall energy: 8*s^3/3 = ell^3/3 PASS")
