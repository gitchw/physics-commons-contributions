"""Additional local numerical cross-checks, separate from the exact verifier."""
import numpy as np
rng=np.random.default_rng(91562)
Y=np.array([[0,-1j],[1j,0]])
YY=np.kron(Y,Y)
Z=np.array([0,3,5,6])
def delta(v):
    a,b,c,d,e,f,g,h=v
    return (a*h+d*e-b*g-c*f)**2-4*(a*d-b*c)*(e*h-f*g)
def direct(v):
    v=v.reshape(2,8)
    T=4*np.linalg.det(v@v.conj().T).real
    c,r=[],[]
    for i in range(3):
        m=v.reshape(2,2,2,2).swapaxes(1,i+1).reshape(4,4)
        lam=np.linalg.svd(m.T@YY@m,compute_uv=False)
        pair=max(0,2*lam.max()-sum(lam))
        rho=m@m.conj().T
        q=np.sqrt(abs(np.linalg.eigvals(rho@YY@rho.conj()@YY)))
        assert abs(pair-max(0,2*q.max()-q.sum()))<1e-6
        c.append(pair)
        u,w=m.reshape(2,2,4).swapaxes(0,1).reshape(2,8)
        A,D=delta(u),delta(w)
        if abs(A)<abs(D):
            A,D,u,w=D,A,w,u
        B=delta(u+w)-A-D
        assert abs(delta(u+1j*w)-(A-B+D))<1e-10
        roots=np.roots([A,B,D])
        z1,z2=sorted(roots,key=abs,reverse=True)
        h,k=abs(z1),abs(z2)
        def zero(z):
            return np.array([[np.sqrt(z),1],[-np.sqrt(z),1]])/np.sqrt(2)
        if h<1:
            frame=np.vstack([zero(z1),[np.sqrt(1-h),0]])
        else:
            wt=(1-k)/(h-k)
            frame=np.vstack([np.sqrt(wt)*zero(z1),np.sqrt(1-wt)*zero(z2)])
        assert np.linalg.norm(frame.conj().T@frame-np.eye(2))<1e-9
        estimate=2*np.sqrt(abs(A))*max(0,1-h)
        price=sum(2*np.sqrt(abs(delta(s*u+t*w))) for s,t in frame)
        assert abs(price-estimate)<2e-7
        assert estimate <=2*abs(np.sqrt(abs(A))-np.sqrt(abs(D)))+1e-10
        for s,t in rng.normal(size=(4,2))+1j*rng.normal(size=(4,2)):
            assert 2*np.sqrt(abs(delta(s*u+t*w)))>=2*np.sqrt(abs(A))*(abs(s)**2-h*abs(t)**2)-1e-8
        r.append(estimate)
    return T,np.array(c),np.array(r)
count=1200
maxerr=0
near=1
for _ in range(count):
    v=np.zeros((2,8),complex)
    v[0,Z]=rng.normal(size=4)+1j*rng.normal(size=4)
    v[1,7-Z]=rng.normal(size=4)+1j*rng.normal(size=4)
    v/=np.linalg.norm(v,axis=1)[:,None]*np.sqrt(2)
    L=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))
    f=L@v
    d=abs(np.linalg.det(L))/np.linalg.norm(f)**2
    f/=np.linalg.norm(f)
    T,c,r=direct(v)
    tf,cf,rf=direct(f)
    gap=tf-sum(cf**2)-sum(rf**3)/np.sqrt(tf)
    assert gap>=-1e-9
    near=min(near,gap)
    err=max(abs(tf-d**2),max(abs(cf-d*c)),max(abs(rf-d*r)))
    maxerr=max(maxerr,err)
    assert err<1e-9
print('seed 91562, complex states and focus filters:',count)
print('max covariance error %.4g, smallest filtered gap %.6g'%(maxerr,near))
print('PASS (diagnostic only)')
