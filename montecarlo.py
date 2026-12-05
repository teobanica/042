import numpy as np
from finite import lam_from_phi
from triality import tri
rng=np.random.default_rng(1)
def model(L,d,n,M):
    Y=(rng.standard_normal((d*n,M))+1j*rng.standard_normal((d*n,M)))/np.sqrt(2)
    W=(Y@Y.conj().T).reshape(d,n,d,n)
    Wt=np.einsum('cadb,icjd->iajb',L,W).reshape(d*n,d*n)/d
    return Wt
def mom(X):
    N=X.shape[0]; Xs=X.conj().T; X2=X@X; XXs=X@Xs
    tr=lambda A: np.trace(A).real/N
    return dict(m1=abs(np.trace(X))/N, m11=abs(np.trace(X2))/N, m1s=tr(XXs), m111=np.trace(X2@X)/N,
                m1s1s=tr(XXs@XXs), m11ss=tr(X2@X2.conj().T), m111111=np.trace(X2@X2@X2)/N)
n,d,t=7,350,1.0
print('triality n=7, t=1  [pi^3_1 predicts m1=0 m11=0 m1s=1 m111=1 m1s1s=3 m11ss=2 m111111=4]')
for k,v in mom(model(tri(n),d,n,int(d*t/n))).items(): print(' ',k,np.round(v,3))
s=3; n=6; w=np.exp(2j*np.pi/s); D=np.diag([w**(a%s) for a in range(n)])
print('twisted transposition X^t D, s=3, n=6, t=1  [pi^6_1 predicts m111=0 m111111=1, others as above]')
for k,v in mom(model(lam_from_phi(lambda X:X.T@D,n),400,n,int(400*t/n))).items(): print(' ',k,np.round(v,3))
