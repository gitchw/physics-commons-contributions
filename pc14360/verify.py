"""PC-14360. Integer enclosures for a collision-limit shooting arc.
Python 3.10+, standard library. Floats only choose trial frames and steps.
"""
import math


P = 160
S = 1 << P
D = 52
L = 23
def up(a,b=S): return -(-a//b)
def need(c,msg):
    if not c: raise ValueError(msg)
def norm(a): return sum(map(abs,a))
def dot(a,b): return sum(map(int.__mul__,a,b))
def convolution(a,b):
    # Exact, unscaled. Zero-pad implicitly.
    n,m=len(a),len(b)
    br=b[::-1]
    return [dot(a[max(0,i-m+1):i+1],br[max(0,m-1-i):m+n-1-i]) for i in range(m+n-1)]
def add(a,b): return [x+y for x,y in zip(a,b)]
def sub(a,b): return [x-y for x,y in zip(a,b)]
def scale(a,k): return [v*k for v in a]
def roots(q,n):
    # Approximate q^(-1/2), scaled by S
    r=math.isqrt(S**3//q[0])
    out=[r]
    for i in range(1,n):
        out.append(-sum((2*i-j)*q[j]*out[i-j] for j in range(1,i+1))//(2*i*q[0]))
    return out

class Poly:
    # Real polynomial plus uniform error on [0,1]. All coefficients in units 1/S.
    def __init__(self,c,e=0):
        self.c=c
        self.e=e
    def __add__(self,b):return Poly(add(self.c,b.c),self.e+b.e)
    def __sub__(self,b):return Poly(sub(self.c,b.c),self.e+b.e)
    def __mul__(self,b):
        a=self.c
        if type(b)==int:return Poly(scale(a,b),self.e*abs(b))
        w=convolution(a,b.c)
        e=norm(w[len(a):])+self.e*(norm(b.c)+b.e)+norm(a)*b.e
        return Poly([v>>P for v in w[:len(a)]],up(e)+len(a))
    def half(self):
        return Poly([v//2 for v in self.c],up(self.e,2)+len(self.c))
    def rsqrt(self):
        c=self.c
        g=Poly(roots(c,len(c)))
        d=g*g*self
        R=abs(d.c[0]-S)+norm(d.c[1:])+d.e
        need(g.low()>0 and self.low()>0 and R<S//2,'inverse square root')
        return Poly(g.c,up(2*R*norm(g.c)))
    def low(self):return self.c[0]-norm(self.c[1:])-self.e
    def integral(self,v,h):
        n=len(self.c)
        return Poly([v]+[h*x//(S*i) for i,x in enumerate(self.c[:-1],1)],
                    n+up(h*(self.e+abs(self.c[-1]))))
    def bound(self):return norm(self.c)+self.e

def constant(v,n):return Poly([v]+[0]*(n-1))
en,ed=-2898386105950281,2251799813685248
E=en*S//ed
def lc_rhs(z):
    u,v,du,dv,a,b,p,q=z
    r=u*u+v*v
    X=(u*u-v*v).half()
    Y=u*v
    A,B,C,H=a+X,b+Y,a-X,b-Y
    i=(A*A+B*B).rsqrt()
    j=(C*C+H*H).rsqrt()
    f,g=i*i*i,j*j*j
    U,V,W,Z=A*f,B*f,C*g,H*g
    l=constant(E,len(u.c))+i+j-((p*p+q*q)*3).half().half()
    return [du,dv,l*u+(r*(u*(W-U)+v*(Z-V))).half(),
            l*v+(r*(u*(Z-V)-v*(W-U))).half(),(r*p*3).half(),(r*q*3).half(),
            r*(constant(0,len(u.c))-U-W),r*(constant(0,len(u.c))-V-Z)]

def seed():
    # h = tan(theta/2), exact rational direction.
    h=TH
    b=10**16
    return [0,0,S*(b*b-h*h)//(b*b+h*h),S*(2*h*b)//(b*b+h*h),
            S*16045226927958356//10**16,0,-S*7912769131696473//10**18,0]

def rbound(u,v):return up(u.bound()**2+v.bound()**2)

def regular():
    Z=seed()
    err=2
    # Trial series, then interval Picard inclusion
    N=32
    h=S//32
    for j in range(16):
        c=[[v] for v in Z]
        for k in range(1,N):
            f=lc_rhs([Poly(t) for t in c])
            for row,s in zip(c,f): row.append(h*s.c[-1]//(k*S))
        e=err*2
        for _ in range(40):
            f=lc_rhs([Poly(t,e) for t in c])
            pic=[s.integral(v,h) for s,v in zip(f,Z)]
            bound=max((s-Poly(t)).bound() for s,t in zip(pic,c))+err
            if bound<e:break
            e=2*bound
        else:
            raise ValueError('Picard inclusion failed')
        need(bound<e and e*10**19<S,'regularized enclosure')
        u,v,du,dv,a,b,p,q=[Poly(t,e) for t in c]
        need(du.low()>0 and dv.low()>0 and a.low()>0,'ejection')
        need(min(du.low(),dv.low())>S//2 and a.low()>S and
             rbound(u,v)<S and 4*q.bound()<S,'initial sector')
        Z=list(map(sum,c))
        err=e
    u,v,du,dv,a,b,p,q=[Poly([t],err) for t in Z]
    r=u*u+v*v
    i=r.rsqrt()
    X=u*u-v*v
    Y=u*v*2
    vx=(u*du-v*dv)*2*i*i
    vy=(v*du+u*dv)*2*i*i
    z=[a+X.half(),b+Y.half(),X,Y,(p*3+vx).half(),(q*3+vy).half(),vx,vy]
    return [w.c[0] for w in z],max(w.e for w in z)

TH=4742339622619320

def orbit_poly(z,h):
    X=[[v] for v in z[:4]]
    V=[[v] for v in z[4:]]
    C=[[] for _ in range(2)]
    pairs=[X[:2],X[2:],C]
    qs=[[],[],[]]
    fs=[[],[],[]]
    for k in range(D):
        for l in range(2):C[l].append(X[l+2][k]-X[l][k])
        forces=[]
        for (x,y),q,f in zip(pairs,qs,fs):
            q.append((dot(x,x[::-1])+dot(y,y[::-1]))>>P)
            if not k:
                r=math.isqrt(S**3//q[0])
                f.append(r**3//(S*S))
            else:
                f.append(-sum((2*k+i)*q[i]*f[k-i] for i in range(1,k+1))//(2*k*q[0]))
            t=f[::-1]
            forces.append((dot(x,t)>>P,dot(y,t)>>P))
        for i,(a,b,c) in enumerate(zip(*forces)):
            V[i].append(h*(c-2*a-b)//((k+1)*S))
            V[i+2].append(h*(-c-a-2*b)//((k+1)*S))
        for x,v in zip(X,V):x.append(h*v[k]//((k+1)*S))
    return X,V

def cut(a):
    return Poly(a.c[:L],a.e+norm(a.c[L:]))

def dynamics(X,V,h):
    a,b,c,d=map(Poly,X)
    F=[]
    J=[]
    low=10*S
    for x,y in [(a,b),(c,d),(c-a,d-b)]:
        q=x*x+y*y
        low=min(low,q.low())
        i=q.rsqrt()
        f=i*i*i
        F.append((x*f,y*f))
        x,y,f,i=map(cut,(x,y,f,i))
        k=f*i*i*3
        xy=constant(0,L)-x*y*k
        J.append((f-x*x*k,xy,f-y*y*k))
    acc=[w-u*2-v for u,v,w in zip(*F)]+[constant(0,D+1)-u-v*2-w for u,v,w in zip(*F)]
    residual=0
    for p,dot_p in zip(X+V,list(map(Poly,V))+acc):
        residual=max(residual,(dot_p.integral(p[0],h)-Poly(p)).bound())
    blocks=[[],[],[],[]]
    for a,b,c in zip(*J):
        for t,s in zip(blocks,[constant(0,L)-a*2-c,c-b,c-a,constant(0,L)-b*2-c]):
            t.append(s)
    A,B,C,H=blocks
    rows=[[a[i],a[i+1],b[i],b[i+1]] for a,b in [(A,B),(C,H)] for i in [0,1]]
    return rows,residual,math.isqrt(low*S)

def suffix(v):
    a=[0]
    for x in v[::-1]:a.append(a[-1]+x)
    return a[::-1]

def tangent(rows,Q,h):
    # Matrix row time series. Index the polynomial degree before the column.
    X=[[r] for r in Q[:4]]
    V=[[r] for r in Q[4:]]
    for k in range(L):
        for x,v in zip(X,V):
            x.append([h*t//((k+1)*S) for t in v[k]])
        for row,v in zip(rows,V):
            w=[0]*8
            for j,col in zip(row,X):
                for a,b in zip(j.c,col[::-1][1:]):
                    for m in range(8):w[m]+=a*b[m]
            v.append([h*t//((k+1)*S*S) for t in w])
    # Residual of the matrix integral equation, in the maximum row sum norm.
    sums=[suffix([norm(t) for t in x]) for x in X]
    tail=max(norm(v[-1])*S for v in V)
    for row in rows:
        tail=max(tail,sum(j.e*w[0]+dot(list(map(abs,j.c)),w[L:0:-1]) for j,w in zip(row,sums)))
    res=8*L+up(h*tail,S*S)
    M=[list(map(sum,zip(*v))) for v in X+V]
    return M,res,max(w[0] for w in sums),max(sum(map(norm,v)) for v in V)

def qr_update(M,B,e):
    mt=list(zip(*M))
    frame=[]
    for c in mt:
        y=[v/S for v in c]
        for v in frame:
            z=sum(a*b for a,b in zip(y,v))
            y=[a-z*b for a,b in zip(y,v)]
        size=math.sqrt(sum(a*a for a in y))
        frame.append([a/size for a in y])
    # Verify the proposed basis with integers. No assumption on floating point.
    U=[[round(t*S) for t in v] for v in frame]
    eps=max(sum(abs(dot(a,b)-(S*S if i==j else 0)) for j,b in enumerate(U)) for i,a in enumerate(U))
    need(2*eps<S*S,'rank')
    bounds=[up(sum(abs(dot(a,b))*v for b,v in zip(mt,B))+S*norm(a)*e,S*S) for a in U]
    extra=up(eps*max(bounds),S*S-eps)
    return list(map(list,zip(*U))),[b+extra for b in bounds]

def step(z,Q,B,h):
    X,V=orbit_poly(z,h)
    rows,r,d=dynamics(X,V,h)
    M,l,mx,mv=tangent(rows,Q,h)
    b=max(B)
    e0=r+up(l*b)
    u0=up(mx*b)
    # Sup norm bounds on residual, displacement, and Jacobian.
    d=d*99//100
    need(20*d>S,'pair clearance')
    C=up(15*S**4,d**3)
    H=up(200*S**5,d**4)
    need(2*h*h*C<S**3,'step size')
    U=2*(u0+4*e0)
    ev=2*(e0+up(h*(C*e0+up(H*U*U)),S*S))
    ex=e0+up(h*ev)
    need(u0+ex<U and 400*U<d,'tube')
    Q,B=qr_update(M,B,max(ex,ev))
    return list(map(sum,X+V)),Q,B,X+V,U,up(mv*b)+ev,d,l,r

def choose(z):
    a,b,c,d,u,v,w,r=[x/S for x in z]
    h=.16
    for x,y,s,t in [(a,b,u,v),(c,d,w,r),(c-a,d-b,w-u,r-v)]:
        m=math.hypot(x,y)
        h=min(h,.102*m**1.5,.158*m/max(.01,math.hypot(s,t)))
    return round(h*S)

def value(c,x):
    y=0
    for v in c[::-1]:y=v+(y*x>>P)
    return y

def sign(c,x,e):
    a=value(c,x)
    t=e+len(c)
    if abs(a)<=t:return 0
    return 1 if a>0 else -1

def crossing(W,ex,ev,s):
    # scaled polynomial cross product and physical-time derivative
    a,b,c,d,u,v,w,t=[Poly(p,err) for p,err in zip(W,[ex]*4+[ev]*4)]
    area=a*d-b*c
    need(sign(area.c,0,area.e)==s,'left orientation')
    if abs(area.c[0])>norm(area.c[1:])+area.e:return None
    ds=u*d-v*c+a*t-b*w
    end=sign(area.c,S,area.e)
    need(end!=0,'ambiguous grid endpoint')
    need(abs(ds.c[0])>norm(ds.c[1:])+ds.e,'nonmonotone step')
    if s==end:return None
    need(ds.c[0]*s<0,'direction')
    return area

def section(W,ex,ev,s,area):
    lo,hi=0,S
    for i in range(50):
        m=(lo+hi)//2
        sg=sign(area.c,m,area.e)
        if sg==s:lo=m
        elif sg==-s:hi=m
        else:break
    need((hi-lo)*10**9<S,'section isolation')
    y=[]
    for j,p in enumerate(W):
        e=(ex if j<4 else ev)+len(p)+up((hi-lo)*sum(k*abs(v) for k,v in enumerate(p)))
        y.append(Poly([value(p,lo)],e))
    a,b,c,d,u,v,w,t=y
    r=a*a+b*b
    i=r.rsqrt()
    q1=r*i
    q2=(a*c+b*d)*i
    # Physical time reversed
    U=(u*a+v*b)*i
    V=(w*a+t*b)*i
    p1=V-U*2
    p2=U-V*2
    q=[q1,q2]+[Poly([p.c[0]//3],up(p.e,3)+1) for p in [p1,p2]]
    return q

DEN=10**12
# Rounded frame and center, from the pinned figure-eight certification
T=[[1364987860415,52322180673,0,407917269621],
   [682493930208,1616275423449,483012836091,0],
   [-534934378020,1186136850446,1111189620133,-629076163227],
   [1069868756040,120369190469,0,938429379112]]
O=[2*DEN,DEN,347116888119,-694233776238]

def modes(q):
    need(all(x.e*10**8<S for x in q),'coordinate width')
    need(q[1].low()>0 and (q[0]-q[1]).low()>0,'section component')
    v=[p.c[0]-o*S//DEN for p,o in zip(q,O)]
    need(max(map(abs,v))<2*S,'coordinate range')
    # T^{-1} = -J T^t J for the exact frame
    y=[v[2],v[3],-v[0],-v[1]]
    w=[dot(y,col)//DEN for col in zip(*T)]
    z=[-w[2],-w[3],w[0],w[1]]
    e=up(S,10**7)
    radius=math.isqrt(sum((abs(t)+e)**2 for t in z))+1
    lo=sum(max(0,abs(z[j])-e)**2 for j in (1,3))
    hi=sum((abs(z[j])+e)**2 for j in (1,3))
    return (up(radius*10**7*SCALE_NUM,S*SCALE_DEN),
            lo*10**9*SCALE_DEN//(2*S*S*SCALE_NUM),
            up(hi*10**9*SCALE_NUM,2*S*S*SCALE_DEN))


# Accommodate the final scale change to |x2-x1|=2.
SCALE_DEN=10**10
SCALE_NUM=SCALE_DEN+1

def validate(rows,count):
    need(count==480 and len(rows)==80,'crossing count')
    need(rows[-1][0]<=87000,'initial radius')
    need(rows[0][1]-rows[-1][2]>61_000_000,'gain')
    need(all(a[1]-b[2]>200 for a,b in zip(rows,rows[1:])),'monotonicity')
    need(all(0<=a[1]<=a[2]<100_000_000 for a in rows),'action range')

def negatives(rows,z0):
    def reject(name,fn):
        try:fn()
        except ValueError:
            print('Rejected:',name)
            return
        raise ValueError('negative control accepted')
    reject('one lap omitted',lambda:validate(rows[:-1],474))
    reject('radius too large',lambda:validate(rows[:-1]+[(87001,*rows[-1][1:])],480))
    bad=rows.copy()
    bad[19],bad[20]=bad[20],bad[19]
    reject('reversed intermediate laps',lambda:validate(bad,480))
    bad=rows.copy()
    bad[0]=(bad[0][0],61_000_000,bad[0][2])
    reject('insufficient gain',lambda:validate(bad,480))
    reject('wrong initial orientation',lambda:crossing([[x] for x in z0],0,0,-1))
    reject('singular distance enclosure',lambda:Poly([S,2*S]).rsqrt())

def run():
    z,e=regular()
    z0=z[:]
    need(e*10**36<S,'seed width')
    print('Regularization passed. Cartesian entry error < 1e-36.')
    print('laps remaining | radius upper (1e-7) | I2 lower, upper (1e-9)',flush=True)
    B=[e]*8
    Q=[[int(i==j)*S for j in range(8)] for i in range(8)]
    s,count=1,0
    Ttotal=0
    rows=[]
    for n in range(12000):
        h=choose(z)
        if Ttotal<9*S:h=h*2//3
        need(h>0,'positive step')
        z,Q,B,W,ex,ev,d,l,r=step(z,Q,B,h)
        Ttotal+=h
        area=crossing(W,ex,ev,s)
        if area is None:continue
        count+=1
        s=-s
        if count%6:continue
        q=section(W,ex,ev,-s,area)
        rows.append(modes(q))
        print('%3d %9d %10d %10d'%(count//6,*rows[-1]),flush=True)
        if count==480:break
    validate(rows,count)
    print('480 simple crossings. Pair distances > 1/20 at the working scale on the Cartesian leg.')
    print('PASS: radius <= 0.00870, I2 gain > 0.061 after 79 laps, each increase > 2e-7.')
    negatives(rows,z0)
    print('All six negative controls rejected.')

if __name__=='__main__':run()
