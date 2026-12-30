"""Optional NumPy search. The standard-library verifier does not import this file."""
import gzip
import json
from pathlib import Path
import numpy as np

from verify import B_LO, E_HI, Q, Q0, LOCAL, anchors, replay

i, j = np.triu_indices(6, 1)
D = np.eye(6)[j] - np.eye(6)[i]
edges = (D[:, :, None]*D[:, None, :]).reshape(15, 36)
axes = np.arange(5)
inc = ((i[:, None] <= axes) & (axes < j[:, None])).astype(float)
q = np.array(Q0, dtype=float)


def suggest(mid, rad):
    """Projected Gram and axial updates are heuristics to find good tangents."""
    z, r = mid @ inc.T, rad @ inc.T
    gram = np.zeros((len(mid), 6, 6))
    x = mid.copy()
    best = np.full(len(mid), -np.inf)
    result = np.zeros(z.shape, dtype=np.int64)
    for step in range(23):
        dy2 = gram[:, i, i] + gram[:, j, j] - 2*gram[:, i, j]
        arg = z*z + r*r + 2*z*((x-mid) @ inc.T) + dy2
        a = 1/np.sqrt(np.maximum(arg, .75**2))
        L = (a**3 @ edges).reshape(-1, 6, 6)
        if step in (0, 2, 5, 9, 14, 22):
            top = np.linalg.eigvalsh(L)[:, -1]
            scale = np.minimum(1, ((float(B_LO)-2e-12)/top)**(1/3))
            coeff = np.floor(a*scale[:, None]*Q).astype(np.int64)
            t = coeff/Q
            w = 1/15 - t**3
            bound = .5*np.sum(3*t+w*z*z+np.minimum(0, w)*r*r, axis=1)
            bound -= np.sum(np.abs((w*z) @ inc)*rad, axis=1)
            use = bound > best
            result[use], best[use] = coeff[use], bound[use]
        ev, vectors = np.linalg.eigh(gram+.038*L)
        factors = np.maximum(0, ev-.038*float(B_LO))
        gram = (vectors*factors[:, None, :]) @ vectors.swapaxes(1, 2)
        x = np.clip(x-.055*(((1/15-a**3)*z) @ inc), mid-rad, mid+rad)
    return best, result


def build():
    # Search by levels, then serialize in preorder. No search code is trusted.
    active = [1]
    mid = np.full((1, 5), 2.)
    rad = mid.copy()
    nodes = {}
    level = 0
    while active:
        if level >= 120 or len(active) > 30000:
            raise RuntimeError("search budget exhausted")
        local = (np.abs(mid-np.diff(q))+rad).max(axis=1) < float(LOCAL)-1e-10
        for a in np.flatnonzero(local):
            nodes[active[a]] = 0
        ids = [active[a] for a in np.flatnonzero(~local)]
        mid, rad = mid[~local], rad[~local]
        if not ids:
            break
        bound, coeff = suggest(mid, rad)
        split = bound < float(E_HI) + 6e-12
        for a, key in enumerate(ids):
            nodes[key] = -1 if split[a] else coeff[a].tolist()
        parents = [ids[a] for a in np.flatnonzero(split)]
        active = [2*k for k in parents] + [2*k+1 for k in parents]
        mid, rad = mid[split], rad[split]
        axis = level % 5
        rad[:, axis] *= .5
        left, right = mid.copy(), mid.copy()
        left[:, axis] -= rad[:, axis]
        right[:, axis] += rad[:, axis]
        mid = np.vstack((left, right))
        rad = np.vstack((rad, rad))
        level += 1
    todo, tree = [1], []
    while todo:
        k = todo.pop()
        tree.append(nodes[k])
        if nodes[k] == -1:
            todo.extend([2*k+1, 2*k])
    return tree


if __name__ == "__main__":
    tree = build()
    print("exact checks", replay(tree, anchors())[:4])
    raw = json.dumps(tree, separators=(",", ":")).encode("ascii")
    Path(__file__).with_name("tree.json.gz").write_bytes(gzip.compress(raw, mtime=0))
