from pathlib import Path
from fractions import Fraction as F
from math import comb
import json

# Independent check of the energy bins using clamped double primitives.
if not __debug__:
    raise RuntimeError("Run without -O")
pub = Path(__file__).resolve().parent
B = 2**158
EPS = F(1, 2**136)


def integ(p):
    return [F(0)]+[x/F(i+1) for i,x in enumerate(p)]


def atminus(p):
    p[0]=-sum((-1)**i*z for i,z in enumerate(p[1:],1))
    return p


def div(p,r):
    out=[p[-1]]
    for z in p[-2:0:-1]:
        out.append(z+r*out[-1])
    assert p[0]+r*out[-1]==0
    return out[::-1]


def integral(p):
    return sum(2*z/F(k+1) for k,z in enumerate(p) if k%2==0)


def L(n,x):
    return sum(comb(n,j)**2*(x-1)**(n-j)*(x+1)**j for j in range(n+1))/2**n


for case in json.loads((pub/'witnesses.json').read_bytes()):
    j=case['J']
    n=2*j
    c=[F(1,2),F(3,4)]+[F(z,B) for z in case['coefficients']]
    # Rebuild Legendre polynomials with a coefficient recurrence.
    P=[[F(1)],[F(0),F(1)]]
    for l in range(1,n):
        P.append([((2*l+1)*x-l*y)/(l+1) for x,y in zip([F(0)]+P[l],P[l-1]+[F(0),F(0)])])
    for x in [F(-1),F(-2,3),F(0),F(1,4),F(1),F(11,10)]:
        for i in range(n+1):
            assert sum(a*x**k for k,a in enumerate(P[i])) == L(i,x)
    f=[sum(c[i]*P[i][k] for i in range(k,n+1)) for k in range(n+1)]
    b=[sum(P[j][i]*P[j][k-i] for i in range(max(k-j,0),min(k,j)+1)) for k in range(n+1)]
    b[0]+=F(5,16)-F(1,2*j+1)
    b[1]+=F(12,16)
    b[2]+=F(9,16)
    f=[(1-EPS)*x+EPS*y for x,y in zip(f,b)]
    assert integral(f)==1 and integral([F(0)]+f)==F(1,2)
    f[0]-=F(1,2)
    f[1]-=F(3,4)
    # The two primitives vanish at -1 and the moments clamp them at 1.
    # Remove (1-x^2)^2, then restore one factor before squaring.
    y=atminus(integ(atminus(integ(f))))
    for root in [-1,-1,1,1]:
        y=div(y,root)
    u=[F(0)]*(len(y)+2)
    for i,z in enumerate(y):
        u[i]+=z
        u[i+2]-=z
    E=sum(a*b*F(2,i+k+1) for i,a in enumerate(u) for k,b in enumerate(u) if (i+k)%2==0)
    atoms = [(F(x,B), F(w,B)) for x,w in case['interior']]
    for t,w in case['exterior']:
        x = F(B,t)
        atoms.append((x,F(w,B)/(2*x)**n))
    assert all(w>0 for x,w in atoms)
    low=-2*sum(w*(F(1,2)+F(3,4)*x) for x,w in atoms)
    for l in range(2,n+1):
        z=sum(w*sum(a*x**i for i,a in enumerate(P[l])) for x,w in atoms)
        low-=F((2*l+1)*(l-1)*l*(l+1)*(l+2),2)*z*z
    assert 0<E-low<F(1,10**41)
    print(j,int(low*10**18),int(E*10**18),'0 < upper-lower < 1e-41')
