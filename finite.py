import numpy as np, itertools, sys
from moments import *

def lam_from_phi(phi,n):
    L=np.zeros((n,n,n,n),complex)
    for a in range(n):
        for c in range(n):
            E=np.zeros((n,n));E[a,c]=1
            L[a,:,c,:]=phi(E)
    return L

def bal(e,b,s): return 1.0 if sum(1 if e[r]==1 else -1 for r in b)%s==0 else 0.0

def check(L,s,pmax=4,name=''):
    dm=0;dt=0;dmt=0
    for p in range(1,pmax+1):
        g=perm_of([list(range(p))],p)
        for sigp in NC(p):
            sig=perm_of(sigp,p)
            for e in itertools.product([1,2],repeat=p):
                A=genmom(L,sig,g,e);B=genmom(L,sig,sig,e)
                T=np.prod([bal(e,b,s) for b in sigp])
                dm=max(dm,abs(A-B)); dt=max(dt,abs(A-T)); dmt=max(dmt,abs(B-T))
    print(f'{name:28s} multiplicativity defect {dm:.4f} | |gamma-moment - target| {dt:.4f} | |sigma-moment - target| {dmt:.4f}')

if __name__=='__main__':
    s=3;n=6
    w=np.exp(2j*np.pi/s); D=np.diag([w**(a%s) for a in range(n)])
    F=lam_from_phi(lambda X:X.T,n)
    check(F,2,name='flip (Aubrun), s=2')
    check(lam_from_phi(lambda X:np.trace(D@X)*np.eye(n),n),s,name='Tr(DX)1')
    check(lam_from_phi(lambda X:D@X,n),s,name='DX (easy case paper)')
    check(lam_from_phi(lambda X:X.T@D,n),s,name='X^t D vs pi^s (exploratory, limit is pi^2s)')
    check(lam_from_phi(lambda X:D@X.T@D,n),s,name='D X^t D')
    check(lam_from_phi(lambda X:D@X.T@D.conj(),n),s,name='D X^t D*')
