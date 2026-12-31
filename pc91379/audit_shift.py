"""Differential checks on representative cells, separate from the proof run."""
from fractions import Fraction as Q
from pathlib import Path
from types import ModuleType
import sys

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import verify


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def sample(v, data):
    """Collect pre-Bernstein polynomials on a small fixed set of cells."""
    records = {}
    families = v.read_file(data)
    for family_index, region in [(0,'low'), (0,'mid'), (0,'left'), (0,'right'),
                                 (0,'high'), (2,'zero')]:
        F = families[family_index]
        low = region in ('low','zero')
        bs = v.b_cells(F, region)
        zs = v.z_cells(F)
        active = [z for z in zs if z.kind == 'active']
        passive = [z for z in zs if z.kind == 'passive']
        for j in sorted({0, len(bs)-1}):
            B = bs[j]
            cell = v.Cell('sample', None, B.ends)
            v.prove = lambda *args, **kwargs: None
            (v.numbers_28 if low else v.numbers_27)(F, B, cell)
            # D(-b) has denominators 1 or 4 w. Only their scaling is relevant here.
            for k, Z in enumerate([active[0], active[-1]] + [z for z in active if z.tight]
                                  + passive[:1] + [None]):
                args = {}
                def capture(what, cell, J, C=None, roots='', strict=False):
                    require(what not in args, 'duplicated condition')
                    args[what] = (J, C, roots, strict)
                v.prove = v.prove_tight = capture
                if Z is None or Z.kind == 'passive':
                    V = v.ONE if Z is None else 4*Z.w
                    u = Q(3,4) - B.b/2
                    (v.rest_28 if low else v.rest_27)(B,cell,V,V*u,V*u,'sample')
                else:
                    V = None
                    (v.active_28 if low else v.active_27)(F,B,Z,cell)
                records[region,j,k] = B,Z,V,args
    return records


def main(folder):
    base = ModuleType('original')
    source = verify.pinned(folder / verify.PROGRAM, verify.SOURCE_HASH)
    exec(compile(source, verify.PROGRAM, 'exec'), vars(base))
    v = verify.build(folder)
    data = verify.pinned(folder / verify.CERTIFICATE, verify.DATA_HASH)
    before, after = sample(base, data), sample(v, data)
    require(before.keys() == after.keys(), 'sample sets')
    tested = changed = 0
    for key, (B,Z,V,terms) in after.items():
        region = key[0]
        old = before[key][3]
        require(old.keys() == terms.keys(), 'condition lists')
        # Expand the penalty independently.
        b = B.b
        e = (16*b**4-24*b**2+9)/2**40
        for label, (J,C,roots,strict) in terms.items():
            J0,C0,roots0,strict0 = old[label]
            require(roots0 == roots and strict0 == strict and (C is None) == (C0 is None), 'metadata')
            def convert(f):
                return v.Poly(f.u, f.v, f.den)
            if C is not None:
                require((convert(C0)-C).is_zero(), 'root coefficient')
            factor = 0
            if label.startswith('27(2):'):
                factor = B.Rn*(V if V is not None else Z.S**2)
            elif label == v.FIRST:
                if region == 'mid':
                    o = Z.o
                    eps_num = o-Z.root**2
                    E = B.k*B.lam - B.mu**2*B.p**2
                    W = B.beta*E*eps_num + B.SigmaK*o
                    Pn = (B.p*o+B.delta*eps_num)*W + B.lam*E*eps_num*o
                    factor = 4*Z.f*Pn
                else:
                    factor = 4*Z.f*B.p
            elif label == v.LAST:
                factor = 4*Z.f*terms[v.SECOND][0]
                if region in ('left','high'):
                    factor = factor*B.p
            elif label.startswith('28(2): N'):
                factor = B.Ph*Z.S**2*Z.T2*B.U2
            elif label.startswith("28(2)': N"):
                factor = B.Ph*Z.S**2
            elif label.startswith('28(3): (p_1'):
                factor = 4*Z.D*(B.p1*Z.o+B.D1*(Z.o-Z.root**2))
            elif label.startswith('28(4): D(-b)'):
                factor = V*B.Ph
            diff = convert(J0)-J
            require((diff-e*factor).is_zero(), f'wrong change on {key}, {label}')
            tested += 1
            changed += int(not diff.is_zero())
    require(changed > 0, 'ineffective check')
    print(f"PASS: {tested} polynomial comparisons on {len(after)} test cases, {changed} changes as predicted")


if __name__ == '__main__':
    main(Path(sys.argv[1]))
