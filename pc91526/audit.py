"""Auxiliary checks. Run with Python -B, without -O."""
import numpy as np
from verify import stabilizers, vectors, representatives, LR, T
import itertools
if not __debug__:
    raise RuntimeError('enable Python assertions')
from math import comb
v = vectors(stabilizers())
def encode(a):
    k = np.argmax(a != 0, axis=1)
    unit = a[np.arange(len(a)),k]
    u = a * unit[:,None].conj()
    signs = np.sign(u.real).astype(np.int64)+3*np.sign(u.imag).astype(np.int64)
    assert np.all((u.real*u.imag)==0)
    assert np.all((u==0)|(abs(u)==np.max(abs(u),axis=1)[:,None]))
    return np.sum((signs+3)*(7**np.arange(16,dtype=np.int64)),axis=1)
h=np.sort(encode(v))
for i in [1,2,4,8]:
    x = np.arange(16)
    hgate = (v[:,x & ~i]+v[:,x | i]*np.where(x&i,-1,1))
    assert np.array_equal(h,np.sort(encode(hgate)))
    assert np.array_equal(h,np.sort(encode(v*np.where(x&i,1j,1))))
    for j in [1,2,4,8]:
        if j!=i: assert np.array_equal(h,np.sort(encode(v[:,x^np.where(x&i,j,0)])))
print("Closed under 4 H, 4 S, 12 CNOT gates")
# independently check change of basis via an identity at nine points
V=np.array([[comb(8,j)*i**j*(8-i)**(8-j) for j in range(9)] for i in range(9)],dtype=object)
P=np.array([[(2*i-8)**k*8**(8-k) for k in range(9)] for i in range(9)],dtype=object)
assert np.array_equal(V@T.T,280*P)
for d in [0,1]:
 B=np.array([[comb(8,j)*(i+8*d)**j*(16-i-8*d)**(8-j) for j in range(9)] for i in range(9)],dtype=object)
 assert np.array_equal(V@LR[:,9*d:9*d+9].astype(np.int64).T,B)
print("Basis transform and both subdivision matrices match 9-point degree-eight interpolation")
# Kronecker product Paulis on arbitrary states
ops=[np.eye(2),np.array([[0,1],[1,0]]),np.diag([1,-1]),np.array([[0,-1j],[1j,0]])]
P=np.array([np.kron(np.kron(x,y),np.kron(z,u)) for x,y,z,u in itertools.product(ops,repeat=4)])
rng=np.random.default_rng(91526)
c=-.7873715369435099
a=c+1j*np.sqrt(1-c*c)
minimum=16.
cases=0
for group,n,r,vs in representatives():
 for tri in vs:
    coeff=rng.normal(size=(32,3))+1j*rng.normal(size=(32,3))
    if group=='N4':
        coeff[0]=[a, 1., 0.]
    W=coeff@tri
    W/=np.linalg.norm(W,axis=1)[:,None]
    scores=((W@(P.reshape(4096,16).T)).reshape(len(W),256,16)*W.conj()[:,None,:]).sum(axis=-1).real
    assert np.allclose((scores**2).sum(axis=1),16,rtol=1e-13,atol=0)
    values=(scores**4).sum(axis=1)
    minimum=min(minimum,values.min());cases+=len(W)
    if group=='N4': assert abs(values[0]-2.15052015471394)<1e-13
print(cases,'direct evaluations, minimum',minimum)
