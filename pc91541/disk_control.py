"""Optional numerical sign control, outside the FF hypotheses. NumPy, one thread."""
import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
             "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np


def pump(n, mass):
    # QWZ lower band in the convention of the linked lecture notes.
    k = np.arange(n)*2*np.pi/n
    kx, ky = np.meshgrid(k, k, indexing="ij")
    x, y, z = np.sin(kx), np.sin(ky), mass + np.cos(kx) + np.cos(ky)
    h = np.empty((n, n, 2, 2), complex)
    h[:, :, 0, 0], h[:, :, 1, 1] = z, -z
    h[:, :, 0, 1], h[:, :, 1, 0] = x-1j*y, x+1j*y
    p = (np.eye(2)-h/np.sqrt(x*x+y*y+z*z)[:, :, None, None])/2
    g = np.fft.ifft2(p, axes=(0, 1))
    xx, yy, orb = np.indices((n, n, 2)).reshape(3, -1)
    xx, yy = xx-n//2, yy-n//2
    a = (xx+n/8)**2+yy**2 <= (n/4)**2
    b = (xx-n/8)**2+yy**2 <= (n/4)**2
    # Compute only the outside-to-inside block for disk B. The reverse
    # block contributes minus its complex conjugate to the commutator.
    i, j, t = (np.flatnonzero(mask) for mask in (~b, b, a))

    def block(u, v):
        return g[xx[u, None]-xx[v], yy[u, None]-yy[v], orb[u, None], orb[v]]

    wij = block(i, j)
    ka = (a[i, None].astype(float)+a[j])*wij - 2*block(i, t)@block(t, j)
    dy = (yy[j]-yy[i, None]+n//2) % n - n//2
    midpoint = (2*yy[i, None]+dy+n) % (2*n) - n
    lower = midpoint <= 0
    both = np.conj(wij)*ka
    if abs(both.sum().imag) > 1e-9:
        raise AssertionError("full boundary did not cancel")
    return 4*np.pi*both[lower].sum().imag  # 2 pi times the finite pump


if __name__ == "__main__":
    for n in (16, 24, 32):
        a, b = pump(n, -1), pump(n, -3)
        print(f"L={n}   2*pi*disk pump   mass -1: {a:.6f}   mass -3: {b:.6f}")
    if abs(1-a) > 0.01 or abs(b) > 0.01:
        raise AssertionError("large-volume sign or normalization")
    print("PASS: numerical disk control only, outside the theorem.")
