"""Rigorous HHT #5 certificate. No input catalogue or cached orbit required."""
import itertools as it
import subprocess
import sys
from pathlib import Path
from flint import arb, acb, arb_mat, acb_mat, ctx

ctx.prec = 640
ctx.threads = 1
HERE = Path(__file__).resolve().parent
EXE = HERE / ('flow.exe' if sys.platform == 'win32' else 'flow')
# Hristov, Hristova and Tanikawa, ics_971_100_num.txt, row 5.
X0 = arb('0.4112926909475769692346616018165529341284062949001034498752764258410151050613195940016498069926511132')
Y0 = arb('0.2607551013599079916844306926958979154347443706195869617648590101255928071106748092162219055497411279')
T0 = arb('20.74906500893344501968952686375541887701768899783737528288838649432092454931191438500857291082607782')
RADIUS = arb('1e-85')
CENTER = [X0, Y0, T0/4]
BOX = [arb(x, RADIUS) for x in CENTER]
ZERO = (0, 0, 0, 0)
IND = sorted([a for a in it.product(range(4),repeat=4) if sum(a)<=3],key=sum)
UNITS = [tuple(int(i==j) for j in range(4)) for i in range(4)]

def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)

def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))

PAIRS = [(a,b,plus(a,b)) for a in IND for b in IND if sum(a)+sum(b)<=3]
class J:
    """Four indeterminates modulo total degree four."""
    def __init__(self,x=0):
        self.c = x if isinstance(x,dict) else {ZERO: arb(x) if isinstance(x,int) else x}
    def __getitem__(self,a):
        return self.c.get(a,arb(0))
    def __add__(self,y):
        if not isinstance(y,J):
            y=J(y)
        return J({k:self[k]+y[k] for k in self.c.keys()|y.c.keys()})
    __radd__=__add__
    def __neg__(self):
        return J({k:-v for k,v in self.c.items()})
    def __sub__(self,y):
        return self+(-y)
    def __rsub__(self,y):
        return y+(-self)
    def __mul__(self,y):
        if not isinstance(y,J):
            return J({k:v*y for k,v in self.c.items()})
        r={}
        for a,b,c in PAIRS:
            if a in self.c and b in y.c:
                r[c]=r.get(c,0)+self.c[a]*y.c[b]
        return J(r)
    __rmul__=__mul__
    def part(self,n):
        return J({k:v for k,v in self.c.items() if sum(k)==n})
    def tail(self):
        return J({k:v for k,v in self.c.items() if k!=ZERO})
    def power(self,p):
        a=self[ZERO]
        check(a>0,'power domain')
        u=self.tail()*(1/a)
        h=arb(p)/2
        return (1+u*h+u*u*(h*(h-1)/2)+u*u*u*(h*(h-1)*(h-2)/6))*(a.sqrt()**p)
    def __truediv__(self,y):
        return self*y.power(-2) if isinstance(y,J) else self*(arb(1)/y)
    def __rtruediv__(self,y):
        return self.power(-2)*y

Z = [J({e:arb(1)}) for e in UNITS]

def lift():
    x,y,t=BOX
    a,b,p,q=Z[0]+2,Z[1],Z[2],Z[3]-2*x
    H=3*(x*x+y*y)-arb(5)/2
    U=1/a+1/(a/2+b)+1/(a/2-b)
    s=-((H+U-p*p-3*q*q/4)/(b*b/(a*a)+arb(3)/4)).power(1)
    l=-b*s/a
    check(s[ZERO].overlaps(-2*y),'energy lift')
    return [a/2+b,J(),a/2-b,J(),-a,J(),
            p+3*q/2,l+3*s/2,p-3*q/2,l-3*s/2,-2*p,-2*l]

def initial(order):
    if order==3:
        return lift()
    x,y,t=BOX if order else CENTER
    x,y=J(x),J(y)
    if order:
        x,y=x+Z[0],y+Z[1]
    return [J(1),J(),J(1),J(),J(-2),J(),-3*x,-3*y,3*x,3*y,J(),J()]

def rotate(z, sign):
    # Orthogonal 3-4-5 rotation on all six pairs of components.
    out=[]
    for u,v in zip(z[::2],z[1::2]):
        out.extend([(3*u-4*sign*v)/5,(4*sign*u+3*v)/5])
    return out

def integrate(order, n, prec, scale, step, verbose=False, rotated=False):
    dim={0:0,1:2,3:4}[order]
    keys=[a for a in IND if sum(a)<=order and not any(a[dim:])]
    start=initial(order)
    if rotated:
        start=rotate(start,1)
    values=[(BOX if order else CENTER)[2]]+[z[a] for z in start for a in keys]
    check(all(arb(x.str(210)).contains(x) for x in values),'input conversion')
    data=f'{dim} {order} {n} {prec} {scale} {step}\n'+'\n'.join(
        x.str(210) for x in values)+'\n'
    res=subprocess.run([str(EXE)],input=data,text=True,stdout=subprocess.PIPE,
                       stderr=None if verbose else subprocess.PIPE)
    if res.returncode:
        raise ArithmeticError('flow failed '+str(res.stderr))
    lines=res.stdout.splitlines()
    if order==1:
        quarter=lines.pop(0)
        half='2'+quarter+quarter[::-1].translate(str.maketrans('13','31'))
        word=half*2
        check(word=='2123123213212312321231232132123123','crossing word')
        check(all(word!=word[:k]*(34//k) for k in (1,2)),'possible odd cover')
        print('syzygies',word)
    check(len(lines)==3+12*len(keys),'wrong flow length')
    count=int(lines[0])
    clearance,err=map(arb,lines[1:3])
    check(clearance>arb('0.004') and 0<count<=5000 and err.is_finite(),'clearance')
    coeffs=list(map(arb,lines[3:]))
    check(all(x.is_finite() for x in coeffs),'nonfinite flow')
    print('flow',order,'N',n,'bits',prec,'steps',count,'clearance > 0.004',
          'max weighted velocity error',err.str(5),flush=True)
    out=[J(dict(zip(keys,coeffs[i:i+len(keys)]))) for i in range(0,len(coeffs),len(keys))]
    return rotate(out,-1) if rotated else out


def dot(a,b):
    return a[0]*b[0]+a[1]*b[1]

def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]

def jacobi(z):
    return [-z[4],-z[5]],[(z[i]-z[i+2])/2 for i in range(2)]

def forces(x,v):
    # Pair accelerations, jerk and fourth derivative of position.
    g=[[],[],[]]
    for i in (0,2,4):
        u,w=x[i:i+2],v[i:i+2]
        d=dot(u,u)
        f=d.power(-3)
        fp=-3*dot(u,w)*d.power(-5)
        for j in range(2):
            g[0].append(u[j]*f)
            g[1].append(w[j]*f+u[j]*fp)
    def combine(a):
        return [a[(i+2)%6]+a[(i+4)%6]-2*a[i] for i in range(6)]
    acc,jerk=map(combine,g[:2])
    for i in (0,2,4):
        u,w,a=x[i:i+2],v[i:i+2],acc[i:i+2]
        d=dot(u,u)
        f=d.power(-3)
        fp=-3*dot(u,w)*d.power(-5)
        fpp=15*dot(u,w)*dot(u,w)*d.power(-7)-3*(dot(w,w)+dot(u,a))*d.power(-5)
        for j in range(2):
            g[2].append(a[j]*f+2*w[j]*fp+u[j]*fpp)
    return acc,jerk,combine(g[2])

def shooting(z):
    A,B=jacobi(z)
    V,W=jacobi(z[6:])
    return [dot(A,B),dot(A,V),cross(A,W)]

def slope(z):
    A,B=jacobi(z)
    V,W=jacobi(z[6:])
    L,M=jacobi(forces(z[:6],z[6:])[0])
    return [dot(V,B)+dot(A,W),dot(V,V)+dot(A,L),cross(V,W)+cross(A,M)]

def identity(n):
    return arb_mat([[int(i==j) for j in range(n)] for i in range(n)])

def inclusion(f,Jx):
    mid=arb_mat([[Jx[i,j].mid() for j in range(3)] for i in range(3)])
    inv=mid.inv()
    C=arb_mat([[inv[i,j].mid() for j in range(3)] for i in range(3)])
    g=C*arb_mat([[x] for x in f])
    M=identity(3)-C*Jx
    for i in range(3):
        norm=sum(abs(M[i,j]) for j in range(3))
        check(norm<arb('1e-20'),'contraction')
        check(abs(g[i,0])+RADIUS*norm<RADIUS/10,'inclusion')
    print('shooting contraction < 1e-20, image radius about center < 1e-86')
    print('Jacobian determinant',Jx.det().str(15))

def certify_root(verbose=False):
    z0=integrate(0,194,608,0,72,verbose)
    z1=integrate(1,112,384,6,72,verbose)
    f=[p[ZERO] for p in shooting(z0)]
    print('center residual',*[u.str(4) for u in f])
    Jx=arb_mat([[u[UNITS[0]],u[UNITS[1]],v[ZERO]] for u,v in zip(shooting(z1),slope(z1))])
    inclusion(f,Jx)
    check(slope(z1)[0][ZERO]>1,'second section transversality')
    x,y,t=BOX
    E=3*(x*x+y*y)-arb(5)/2
    check(E<0 and y>0 and x>0,'Euler data')
    check(abs(4*t-arb('20.74906500893344501969'))<arb('1e-19'),'period')
    check(abs(4*t*(-E)*(-E).sqrt()-arb('49.63006055168278598274'))<arb('1e-19'),'scaled period')
    print('period',(4*t).str(28),'scaled',(4*t*(-E)*(-E).sqrt()).str(28))
    print('energy',E.str(25),'event derivative',slope(z1)[0][ZERO].str(18))
    return z1


def quarter_map(z):
    x,v=z[:6],z[6:]
    acc,jerk,snap=forces(x,v)
    check(all(0 in u[ZERO] for u in shooting(z)),'incompatible quarter point')
    sigma=slope(z)[0][ZERO]
    check(sigma>1,'grazing event')
    def shift(dt):
        return [r+w*dt+a*dt*dt/2+j*dt*dt*dt/6 for r,w,a,j in
                zip(x+v,v+acc,acc+jerk,jerk+snap)]
    dt=J()
    for degree in range(1,4):
        dt=dt-shooting(shift(dt))[0].part(degree)/sigma
    end=shift(dt)
    check(all(0 in shooting(end)[0][i] for i in IND),'implicit time residual')
    A,B=jacobi(end)
    V,W=jacobi(end[6:])
    a=dot(A,A).power(1)
    return [u.tail() for u in [a,cross(A,B)/a,dot(A,V)/(2*a),2*cross(A,W)/(3*a)]]

def apply(M,F):
    return [sum((F[j]*M[i,j] for j in range(4)),J()) for i in range(4)]

def compose(F,G):
    # All substitutions here have zero constant term.
    check(all(g[ZERO]==0 for g in G),'uncentered substitution')
    powers={ZERO:J(1)}
    for k in IND[1:]:
        i=next(i for i in range(4) if k[i])
        a=list(k)
        a[i]-=1
        powers[k]=powers[tuple(a)]*G[i]
    return [sum((powers[k]*v for k,v in f.c.items()),J()) for f in F]

def linear(F):
    return arb_mat([[f[e] for e in UNITS] for f in F])

OMEGA=arb_mat([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]])

def diff(f,i):
    c={}
    for k,v in f.c.items():
        if k[i]:
            a=list(k)
            a[i]-=1
            c[tuple(a)]=v*k[i]
    return J(c)

def symplectic(F):
    D=[[diff(f,i) for f in F] for i in range(4)]
    for i in range(4):
        for j in range(i+1,4):
            s=sum((D[i][k]*D[j][k+2]-D[i][k+2]*D[j][k] for k in (0,1)),J())
            check(all(0 in (s-OMEGA[i,j])[k] for k in IND if sum(k)<=2),'symplectic defect')

def contains_map(F,G):
    return all(0 in (f-g)[k] for f,g in zip(F,G) for k in IND)

def inverse(F):
    B=linear(F).inv()
    g=apply(B,Z)
    for d in (2,3):
        v=apply(B,compose(F,g))
        g=[x-y.part(d) for x,y in zip(g,v)]
    check(contains_map(compose(g,F),Z) and contains_map(compose(F,g),Z),'inverse')
    return g

def signed(F,signs):
    return [x*s for x,s in zip(F,signs)]

def returns(F):
    symplectic(F)
    h=signed(compose(inverse(F),signed(F,[1,1,-1,-1])),[1,-1,-1,1])
    symplectic(h)
    full=compose(h,h)
    symplectic(full)
    return h,full

def spectrum(A):
    a=sum(A[i,i] for i in range(4))
    b=(a*a-sum((A*A)[i,i] for i in range(4)))/2
    disc=a*a-4*(b-2)
    check(disc>0,'multiple trace roots')
    c=[(a+s*disc.sqrt())/4 for s in (-1,1)]
    check(all(abs(x)<1 for x in c),'nonelliptic')
    return [acb(x,(1-x*x).sqrt()) for x in c]

def nonres(lam):
    gaps=[]
    for i,j in it.product(range(-4,5),repeat=2):
        if 0<abs(i)+abs(j)<=4:
            gaps.append(abs(lam[0]**i * lam[1]**j - 1))
    check(len(gaps)==40 and all(g>arb('0.001') for g in gaps),'order-four resonance')
    return min(g.lower() for g in gaps)

def normalize(A,lam):
    res=[]
    eig=[]
    for idx,l in enumerate(lam):
        v=acb_mat([[1],[0],[0],[0]])
        for j,m in enumerate(lam+[u.conjugate() for u in lam]):
            if j!=idx:
                v=acb_mat(A)*v-v*m
        v=[v[j,0] for j in range(4)]
        k=sum((v[j]*v[j+2].conjugate()-v[j+2]*v[j].conjugate() for j in (0,1)))
        check(0 in k.real and 0 not in k.imag,'Krein normalization')
        if k.imag<0:
            v=[x.conjugate() for x in v]
            l=l.conjugate()
        res.append([x/abs(k.imag).sqrt() for x in v])
        eig.append(l)
    V=acb_mat([list(row) for row in zip(*(res+[[x.conjugate() for x in v] for v in res]))])
    eig+= [x.conjugate() for x in eig]
    form=V.transpose()*acb_mat(OMEGA)*V-acb_mat(OMEGA)*acb(0,1)
    AV=acb_mat(A)*V
    for i,j in it.product(range(4),repeat=2):
        check(0 in form[i,j] and 0 in AV[i,j]-V[i,j]*eig[j],'eigenbasis')
    return V,eig

def mon(lam,k):
    out=acb(1)
    for v,n in zip(lam,k):
        out*=v**n
    return out

def normal(F):
    A=linear(F)
    lam=spectrum(A)
    gap=nonres(lam)
    V,eig=normalize(A,lam)
    S=apply(V.inv(),compose(F,apply(V,Z)))
    Q=[J({k:v/(mon(eig,k)-eig[i]) for k,v in s.part(2).c.items()}) for i,s in enumerate(S)]
    R=[s.part(3)+sum((diff(s.part(2),j)*Q[j] for j in range(4)),J()) for s in S]
    D=arb_mat(2,2)
    for i,j in it.product(range(2),repeat=2):
        k=plus(UNITS[i],plus(UNITS[j],UNITS[j+2]))
        t=R[i][k]/eig[i]
        check(0 in t.real,'nonimaginary resonance')
        D[i,j]=t.imag/(2*arb.pi())
    check(D[0,1].overlaps(D[1,0]),'asymmetric twist')
    check(D.det().is_finite() and 0 not in D.det(),'singular or unresolved twist')
    print('cosines',*[l.real.str(22) for l in lam])
    print('signed angles (turns)',*[(l.arg()/(2*arb.pi())).str(21) for l in eig[:2]])
    print('lower endpoint for minimum chordal gap',gap.str(11))
    print('D (turns/action)',*[D[i,j].str(16) for i,j in it.product(range(2),repeat=2)])
    print('det D',D.det().str(19))
    return D,lam


def test_result(D,lam):
    check(nonres(lam)>arb('0.00843'),'gap target')
    for z,c in zip(lam,['0.47747420692879228857','0.99996446664489576886']):
        check(abs(z.real-arb(c))<arb('1e-19'),'cosine mismatch')
    for (i,j),c in zip(it.product(range(2),repeat=2),
                       ['-1.998273995187','-0.303754267519','-0.303754267519','-185.893161297389']):
        check(abs(D[i,j]-arb(c))<arb('1e-11'),'twist entry target')
    check(abs(D.det()-arb('371.37320344864327'))<arb('1e-12'),'determinant target')


def evaluate(z):
    F=quarter_map(z)
    h,full=returns(F)
    print('reflected half-period map')
    E,_=normal(h)
    print('full-period map')
    D,lam=normal(full)
    test_result(D,lam)
    check(all(D[i,j].overlaps(2*E[i,j]) for i,j in it.product(range(2),repeat=2)),
          'iteration inconsistency')
    print('PASS: full twist is negative definite, det in 371.37320344864327 +/- 1e-12')
    return D


def main():
    check(sys.argv[1:] in ([],['--replay']),'pass only --replay or no arguments')
    certify_root()
    D=evaluate(integrate(3,126,352,7,72))
    if sys.argv[1:]:
        print('independent mesh and rotated axes',flush=True)
        E=evaluate(integrate(3,120,416,7,64,rotated=True))
        check(all(D[i,j].overlaps(E[i,j]) for i,j in it.product(range(2),repeat=2))
              and D.det().overlaps(E.det()),'replay mismatch')
        print('PASS: both enclosures overlap entrywise and in determinant')

if __name__ == '__main__':
    main()
