"""Optional floating-point diagnostic for side 8. No proof depends on this file."""
import numpy as np
from scipy.optimize import minimize

L = 8
V = L**2
grid = np.arange(V).reshape(L, L)
i = np.tile(grid.ravel(), 2)
j = np.concatenate([np.roll(grid, -1, axis=ax).ravel() for ax in (0, 1)])
x, y = np.indices((L, L))


def energy(a):
    H = np.zeros((V, V), complex)
    H[i, j] = np.exp(1j*a)
    H[j, i] = np.conj(H[i, j])
    w, U = np.linalg.eigh(H)
    occupied = U[:, :V//4]
    grad = -2*np.imag(H[i, j]*np.sum(occupied[j]*occupied[i].conj(), axis=1))
    return w[:V//4].sum(), grad


if __name__ == '__main__':
    rng = np.random.default_rng(2913)
    uniform = np.stack((0*x, np.pi*x/2)).ravel()+np.pi/L
    base = energy(uniform)[0]
    print("optimal twists", base, "zero twists", energy(uniform-np.pi/L)[0])
    for k in range(15):
        a = rng.uniform(-np.pi, np.pi, 2*V)
        if k > 9:
            a = uniform+a*(k-9)/10
        result = minimize(energy, a, jac=True, method='L-BFGS-B',
                          options=dict(maxiter=400, ftol=1e-14, gtol=1e-9))
        print(k, result.fun-base, result.nit)