"""Negative controls. Each mutation must fail for the stated mathematical reason."""
import gzip
import json
from fractions import Fraction as F
from pathlib import Path
import verify as v


def reject(label, reason, action):
    try:
        action()
    except v.Invalid as error:
        if str(error) != reason:
            raise RuntimeError(f"{label}: expected {reason}, got {error}") from error
        print(f"PASS rejected {label} ({error})")
        return
    raise RuntimeError(f"{label}: invalid input accepted")


def run():
    gaps = v.anchors()
    tree = json.loads(gzip.decompress(Path(__file__).with_name("tree.json.gz").read_bytes()))
    reject("displaced anchor", "axial residual",
           lambda: v.anchors(q=[v.Q0[0]-F(1, 1000)] + v.Q0[1:]))
    reject("coordinate mode", "Rayleigh", lambda: v.anchors(v=[F(1), 0, 0, 0, 0, 0]))
    reject("zero projection witness", "projection residual", lambda: v.anchors(w=[F(0)]*6))
    reject("singular matrix", "nonpositive pivot", lambda: v.positive([[1, 1], [1, 1]]))
    reject("indefinite matrix", "nonpositive pivot", lambda: v.positive([[2, 3], [3, 2]]))
    reject("local tag at root", "local inclusion", lambda: v.replay([0], gaps))
    reject("pruned final leaf", "missing nodes", lambda: v.replay(tree[:-1], gaps))
    reject("extra node", "trailing nodes", lambda: v.replay(tree+[0], gaps))
    pos = next(i for i, node in enumerate(tree) if isinstance(node, list))
    for label, replacement, why in (
        ("negative tangent", [-1]+tree[pos][1:], "tangent format"),
        ("float tangent", [float(tree[pos][0])]+tree[pos][1:], "tangent format"),
        ("excess curvature", [v.Q]*15, "nonpositive pivot"),
        ("weak support", [1]*15, "axial lower bound"),
    ):
        mutant = tree.copy()
        mutant[pos] = replacement
        reject(label, why, lambda: v.replay(mutant, gaps))
    print("PASS 12 negative controls")


if __name__ == "__main__":
    run()
