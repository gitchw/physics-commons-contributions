"""Finite-dimensional variational cross-check. No orbit certification."""
from math import cos, pi, sqrt


def solve_banded(rows, rhs):
    # Lower triangle of a positive definite matrix with half-bandwidth three.
    n = len(rhs)
    for i in range(n):
        for j in range(max(i-3, 0), i+1):
            s = rows[i][i-j] - sum(rows[i][i-k]*rows[j][j-k]
                                    for k in range(max(i-3, 0), j))
            rows[i][i-j] = sqrt(s) if i == j else s/rows[j][0]
        rhs[i] = (rhs[i]-sum(rows[i][i-j]*rhs[j]
                             for j in range(max(i-3, 0), i)))/rows[i][0]
    for i in reversed(range(n)):
        rhs[i] = (rhs[i]-sum(rows[j][j-i]*rhs[j]
                             for j in range(i+1, min(n, i+4))))/rows[i][0]
    return rhs


def half(m, n, prescribed=None):
    # Ordered bodies. Gaps x,y and last endpoint y_T, with x_T=0.
    # Eliminate translation via sum over pairs of squared relative velocities.
    p, q, r = m
    pairs = ((p*q, 1, 0), (q*r, 0, 1), (p*r, 1, 1))
    total = sum(m)
    grid = [(1-cos(pi*i/n))/2 for i in range(n+1)]
    data = []
    for t in grid[1:-1]:
        data.extend([((1-t)*t)**(2/3)*(p+q)**(1/3), t**(2/3)*total**(1/3)])
    data.append(1. if prescribed is None else prescribed)
    free = len(data) - int(prescribed is not None)

    def evaluate(values, derivatives=True):
        gradient = [0.]*len(values)
        rows = [[0.]*4 for _ in values]
        kin, pot, mid = 0., 0., 0.
        for j in range(n):
            dt = grid[j+1]-grid[j]
            idx = [2*j-2, 2*j-1, 2*j, 2*j+1]
            if j == n-1:
                idx[-2:] = [-1, 2*n-2]
            for weight, a, b in pairs:
                left = 0. if j == 0 else a*values[idx[0]]+b*values[idx[1]]
                right = b*values[-1] if j == n-1 else a*values[idx[2]]+b*values[idx[3]]
                avg, delta = (left+right)/2, right-left
                w1, w2 = weight/(dt*total), dt*weight
                kin += w1*delta**2/2
                pot += w2/avg
                if j in (n//2-1, n//2):
                    mid += (w1*delta**2/2-w2/avg)/(2*dt)
                if not derivatives:
                    continue
                jac = [(k, u, v) for k, u, v in zip(idx, (-a, -b, a, b),
                                                     (a/2, b/2, a/2, b/2)) if k >= 0 and v]
                for k, u, v in jac:
                    gradient[k] += w1*delta*u-w2*v/avg**2
                    for l, z, t in jac:
                        if l <= k:
                            rows[k][k-l] += w1*u*z+2*w2*v*t/avg**3
        return kin+pot, (mid, kin-pot), gradient, rows

    for _ in range(45):
        action, energy, g, h = evaluate(data)
        step = solve_banded(h[:free], [-x for x in g[:free]])
        if max(abs(x)/v for x, v in zip(step, data)) < 2e-10:
            return data[-1], energy, g[-1]
        factor = 1.
        while factor > 1e-10:
            trial = data.copy()
            trial[:free] = [v+factor*x for v, x in zip(data, step)]
            if min(trial) > 0 and evaluate(trial, False)[0] <= action*(1+2e-14):
                data = trial
                break
            factor *= 0.5
        else:
            raise AssertionError('step length')
    raise AssertionError('Newton iteration')


def test():
    # Contrast an interior energy estimate with the cancellation-prone
    # whole-interval quadrature of kinetic minus potential at singular ends.
    for masses in ((1., .012, .008), (.008, .012, 1.), (1., 1., 1.)):
        for n in (48, 96, 192):
            y, energies, p = half(masses, n)
            if not (max(energies) < 0 and abs(p) < 1e-8):
                raise AssertionError('free endpoint')
            samples = [half(masses, n, y*(1+sign*1e-4)) for sign in (-1, 1)]
            slopes = []
            for i, h in enumerate(energies):
                points = []
                for z, e, momentum in samples:
                    scale = e[i]/h
                    points.append((scale*z, momentum/sqrt(scale)))
                dy, dp = [v-u for u, v in zip(*points)]
                if i == 0 and not (dy > 0 and dp > 0):
                    raise AssertionError('interior energy crossing')
                slopes.append(dp/dy)
            print(f'masses={masses} N={n} slope interior={slopes[0]:.5g} '
                  f'whole-grid={slopes[1]:.4g}')
            if masses[2] == 1. and masses[0] < 1. and n in (48, 192):
                if (slopes[1] < 0) != (n == 48):
                    raise AssertionError('coarse-grid diagnostic')


if __name__ == '__main__':
    test()
