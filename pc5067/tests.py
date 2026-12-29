"""Fast negative controls and a nonlinear analytic calibration."""
import contextlib
import io
import subprocess
from verify import (arb, acb, EXE, Z, identity, symplectic, nonres,
                    compose, inverse, normal, inclusion, check, spectrum, integrate,
                    test_result, rotate, contains_map)


def reject(label, why, fn, *args):
    try:
        fn(*args)
    except ArithmeticError as exc:
        check(why in str(exc), 'unexpected failure at '+label+': '+str(exc))
        print('rejected',label)
        return
    raise AssertionError('missed '+label)


def model(singular=False):
    # Two exact action-dependent planar rotations. Mix both modes so
    # projecting e_1 reaches each one. Conjugate by a nonlinear shear.
    q1,q2,p1,p2=Z
    acts=[(q1*q1+p1*p1)/2,(q2*q2+p2*p2)/2]
    D=[[2,1],[1,arb(1)/2 if singular else -3]]
    F=[None]*4
    for i,(q,p) in enumerate(zip(Z[:2],Z[2:])):
        a=arb(['1.13','0.39'][i])
        c,s=a.cos(),a.sin()
        delta=(acts[0]*D[i][0]+acts[1]*D[i][1])*(2*arb.pi())
        u,w=q*c-p*s,q*s+p*c
        F[i],F[i+2]=u-w*delta,w+u*delta
    S=[q1,q2,p1+2*q1*q2,p2+q1*q1]
    B=rotate(S,1)
    H=compose(inverse(B),compose(F,B))
    symplectic(H)
    return H


def main():
    F=model()
    with contextlib.redirect_stdout(io.StringIO()):
        D,modes=normal(F)
    for i,row in enumerate([[2,1],[1,-3]]):
        for j,d in enumerate(row):
            check(d in D[i,j] and D[i,j].rad()<arb('1e-100'),'calibration')
    check(contains_map(rotate(rotate(Z,1),-1),Z),'rotation inverse')
    print('calibration passed: conjugated nonlinear map, D = [[2,1],[1,-3]]')
    reject('zero twist determinant','singular or unresolved',normal,model(True))
    reject('symplectic defect','symplectic defect',symplectic,[2*Z[0]]+Z[1:])
    reject('fourth-order resonance','order-four resonance',nonres,[acb(0,1),modes[1]])
    reject('double eigenvalue','multiple trace roots',spectrum,identity(4))
    reject('false shooting residual','inclusion',inclusion,[1,0,0],identity(3))
    A=identity(3)
    A[1,1]=arb(1,arb('0.1'))
    reject('wide Jacobian','contraction',inclusion,[0,0,0],A)
    reject('different orbit','cosine mismatch',test_result,D,modes)
    reject('oversized integration step','step too long',integrate,0,32,192,0,150)
    reject('underresolved flow','tube failure',integrate,3,8,192,7,72)
    for case,data,reason in [
            ('collision','0 0 12 192 0 50\n1\n'+'0\n'*12,'distance'),
            ('bad ball','0 0 12 192 0 50\ninvalid\n','bad input')]:
        proc=subprocess.run([str(EXE)],input=data,text=True,capture_output=True)
        check(proc.returncode==1 and reason in proc.stderr,case)
        print('rejected',case)
    print('PASS: calibration and 11 negative controls')


if __name__=='__main__':
    main()
