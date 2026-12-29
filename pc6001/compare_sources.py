"""Optional provenance check. Read local data files. No downloads or HTML execution."""
from fractions import Fraction
from itertools import product
from math import isqrt
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

from verify import require, WINNERS


def normalize(ys):
    normals = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    dots = [[sum(a*b for a, b in zip(y, q)) for q in normals] for y in ys]
    minimum = list(map(min, zip(*dots)))
    raw = [[a-b for a, b in zip(row, minimum)] for row in dots]
    require(all(t % 2 == 0 for row in raw for t in row), "parity mismatch")
    x = [tuple(t//2 for t in row) for row in raw]
    width = tuple(map(max, zip(*x)))
    if 2*sum(x[0]) > sum(width):
        x = [tuple(b-a for a, b in zip(row, width)) for row in x]
    s = sum(x[0])
    whole = {z for z in product(*(range(w+1) for w in width)) if sum(z) == s}
    require(len(x) == len(whole) == 56 and set(x) == whole, "incomplete slice")
    return tuple(sorted(width)), s


def archive(z, name):
    entry = z.getinfo(name)
    require(entry.file_size == 128+56*24, "unexpected NPY size")
    data = z.read(entry)
    require(data[:10] == b"\x93NUMPY\x01\x00v\x00" and data[10:128].strip() ==
            b"{'descr': '<i8', 'fortran_order': False, 'shape': (56, 3), }",
            "expected pinned integer NPY format")
    rows = list(struct.iter_unpack("<qqq", data[128:]))
    require(all(t % 3 == 0 for row in rows for t in row), "non-FCC record")
    return normalize([tuple(t//3 for t in row) for row in rows])


def gallery(path):
    lines = path.read_text(encoding="utf8").split("snap.data=\x6056")[1]
    lines = lines.split("\x60;")[0].strip().splitlines()[3:]
    printed = [[Fraction(t) for t in row.split()[:3]] for row in lines]
    require(len(printed) == 56, "expected 56 printed centers")
    scale = 10**18
    root = Fraction(isqrt(2*scale**2), scale)
    out = []
    for row in printed:
        coords = []
        for x, y in zip(row, printed[0]):
            diff = x-y
            v = round(diff*root)
            require(abs(diff*root-v)+abs(diff)/scale < Fraction(2, 10**6),
                    "ambiguous gallery identification")
            coords.append(v)
        out.append(coords)
    return normalize(out)


def main(npz, html):
    with ZipFile(npz) as z:
        for i in (0, 1):
            name = f"w_n56_{i}.npy"
            key = archive(z, name)
            require(key == WINNERS[1-i], "unexpected published tie")
            print(name, "exact", key)
    key = gallery(Path(html))
    require(key == WINNERS[1], "unexpected rounded gallery")
    print("TT56 rounded-coordinate identification", key)


if __name__ == "__main__":
    main(*sys.argv[1:])
