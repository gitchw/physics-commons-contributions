"""Exact diagonal penalty check for PC-91379 (Python 3.10+, standard library).
Use the unmodified ancillary files of Falconi v3 as read-only inputs.
The transformations below are the complete mathematical changes to his
second verifier. The retrieved source is pinned before compilation.
"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from types import ModuleType
import sys

PROGRAM = 'verify_five_pairs_second.py'
SOURCE_HASH = '9358fc16d54805bca1c8f9185a7e55cc31c2ba67cf68bdaf02c8f153cf605fc6'
CERTIFICATE = 'five_pairs.json'
DATA_HASH = '0f19fdeecb1de687e0ae87cff54ccae433dedcafea929f40a38781984d71cb9c'
SCALE = Fraction(1, 2**36)


def pinned(file, expected):
    buf = file.read_bytes()
    if sha256(buf).hexdigest() != expected:
        raise ValueError(f"unexpected SHA-256 for {file.name}")
    return buf


def build(folder):
    src = pinned(folder / PROGRAM, SOURCE_HASH).decode('utf-8')
    edits = [
        # Each occurrence on E_+ of D(-b) has N = PN[0] + b PN[1].
        ('Z.PN[0] + b * Z.PN[1]', 'Z.PN[0] + b * Z.PN[1] - loss_at(b)', 2),
        # D(-b) on E_0 is minus/V, including the singleton lower bound.
        ('B.Rn * minus - V *', 'B.Rn * (minus - V * loss_at(B.b)) - V *', 1),
        ('minus * B.Ph - V *', '(minus - V * loss_at(B.b)) * B.Ph - V *', 1),
        # On E_- the criterion of Lemma 28 uses 4 f d (q - tau^2/d - g2).
        ('Z.m4[0] - side - B.g2 * Z.D4', 'Z.m4[0] - side - (B.g2 + loss_at(b)) * Z.D4', 1),
        # All three versions of Lemma 27(5) use 4 f q.
        ('Z.q4[0] - B.b * Z.q4[1]', 'Z.q4[0] - B.b * Z.q4[1] - 4 * Z.f * loss_at(B.b)', 3),
        # Uniform lower bound on the first diagonal.
        ('positive("Lemma 27: p > 0", cell, p)', 'positive("27 floor", cell, p - FLOOR)', 1),
        ('positive(f"Lemma 28: p_{i} > 0", cell, p)', 'positive("28 floor", cell, p - (FLOOR if i == 1 else 0))', 1),
    ]
    for before, after, count in edits:
        if src.count(before) != count:
            raise ValueError("unexpected source structure")
        src = src.replace(before, after)
    v = ModuleType("penalty")
    v.FLOOR = Fraction(1, 64)
    v.loss_at = lambda b: SCALE * (b**2 - Fraction(3, 4))**2
    exec(compile(src, PROGRAM, 'exec'), vars(v))
    return v


def controls(v, families):
    global SCALE
    # At the exact qubit point the permitted penalty is zero. Forcing a
    # positive constant there must invalidate at least one determinant.
    saved = v.loss_at
    try:
        v.loss_at = lambda b: saved(b) + Fraction(1, 2**36)
        task = (families[0], 'left', 0, 1)
        _, _, failure = v.run(task)
        if not failure or "27(5)" not in failure:
            raise RuntimeError("constant-penalty control did not fail as expected")
        print("REJECTED constant penalty at the tie (27(5))")
    finally:
        v.loss_at = saved
    try:
        SCALE = Fraction(4)
        task = (families[0], 'low', 0, 1)
        _, _, failure = v.run(task)
        if not failure or "28(" not in failure:
            raise RuntimeError("large-penalty control did not fail as expected")
        print("REJECTED oversized penalty on low cell (28)")
    finally:
        SCALE = Fraction(1, 2**36)
    try:
        v.check_fit(families[1:2])
    except v.Rejected as ex:
        if "no family fits" not in str(ex):
            raise
        print("REJECTED incomplete cover")
    else:
        raise RuntimeError("missing-family control accepted")


def main(folder):
    v = build(folder)
    families = v.read_file(pinned(folder / CERTIFICATE, DATA_HASH))
    if len(families) != 32:
        raise ValueError("expected 32 families")
    print(f"{PROGRAM} SHA256 {SOURCE_HASH}")
    print(f"{CERTIFICATE} SHA256 {DATA_HASH}")
    controls(v, families)
    m, count = v.check_fit(families)
    print(f"Coverage: {count} multisets of five among {m} closed intervals.")
    if (m, count) != (29, 237336):
        raise RuntimeError("unexpected coverage")
    print(f"D(-b) penalty: {SCALE} times (b^2-3/4)^2. D(b) floor: {v.FLOOR}.")
    totals = [0, 0, 0]
    for f in families:
        parts = v.tasks_of(f)
        checks = pieces = 0
        for job in parts:
            number, stats, error = v.run(job)
            if number != f.number or error or not stats['conditions']:
                raise RuntimeError(error or "missing checks")
            checks += stats['conditions']
            pieces += stats['pieces']
        totals = [x + y for x, y in zip(totals, [len(parts), checks, pieces])]
        print(f"f{f.number:02}: {len(parts)} parts, {checks} conditions, {pieces} pieces", flush=True)
    if totals[1] != 275835:
        raise RuntimeError("unexpected condition count")
    print(f"PASS: {len(families)} families, {totals[0]} parts, {totals[1]} conditions, {totals[2]} pieces.")


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit("usage: python -B -I verify.py PATH_TO_ANCILLARY_DIRECTORY")
    main(Path(sys.argv[1]))
