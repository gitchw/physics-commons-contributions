"""Exploratory sampling only. The last column omits an additive constant in H.

The variable w below is four times w in equation (1) of proof.md.
"""
import numpy as np
from scipy.integrate import solve_ivp


def sample(beta):
    def rhs(x, state):
        u, p, w, g = state
        s = np.exp(x)
        return [s*p, w/4-p, g/(2*u**3), s/u]

    start = np.exp(-28)
    result = solve_ivp(
        rhs, (-28, 30), [1+beta*start/4, beta/4, beta, start],
        rtol=1e-10, atol=1e-13, method="DOP853",
    )
    if not result.success:
        raise RuntimeError(result.message)
    _, _, w, g = result.y[:, -1]
    return w, g*w/4 - 30 - 5/3*np.log(w)


if __name__ == "__main__":
    grid = [-20, -10, -6, -5, -4, -3, -2.5, -2, -1.5, -1, -.8, -.6,
            -.4, -.2, 0, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1, 1.2,
            1.4, 1.6, 1.8, 2, 2.5, 3, 4, 6, 10, 20, 100, 1000]
    for value in grid:
        print(value, *sample(value))
