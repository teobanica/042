# theta in GL_{2h}(Z) acting on F_N^h x F_N^h, n = N^h; leading exponent (in powers of N) = dim V - h(|sigma|+1)
import itertools, numpy as np, sys
from moments import NC, perm_of, ncyc
def expo(th,h,sig,tau,e,p):
    rows=[]; nv=2*p*h
    I=lambda r,k: r*h+k; J=lambda r,k: p*h+r*h+k
    for r in range(p):
        for k in range(2*h):
            x=np.zeros(nv)
            src=[I(sig[r],q) for q in range(h)]+[J(tau[r],q) for q in range(h)]
            dst=[I(r,q) for q in range(h)]+[J(r,q) for q in range(h)]
            if e[r]==1: x[dst[k]]+=1; x[src]-=th[k]
            else: x[src[k]]+=1; x[dst]-=th[k]
            rows.append(x)
    return nv-np.linalg.matrix_rank(np.array(rows),tol=1e-8)-h*(ncyc(sig)+ncyc(tau))
def run(th,h,s,P,name):
    for p in range(1,P+1):
        g=perm_of([list(range(p))],p); bad=0; mx=-99
        for sigp in NC(p):
            sig=perm_of(sigp,p)
            for e in itertools.product([1,-1],repeat=p):
                ex=expo(th,h,sig,g,e,p); mx=max(mx,ex)
                bad+=((ex==0)!=all(sum(e[r] for r in b)%s==0 for b in sigp))
        print(f'{name}: p={p} max exponent {mx} mismatches with pi^{s}: {bad}',flush=True)
def companion(coeffs):  # monic poly x^d + c_{d-1}x^{d-1}+...+c_0, coeffs=[c_0..c_{d-1}]
    d=len(coeffs); C=np.zeros((d,d))
    for i in range(1,d): C[i,i-1]=1
    C[:,-1]=-np.array(coeffs); return C
if __name__=='__main__':
    P=int(sys.argv[1])
    C5=companion([1,1,1,1]); assert np.allclose(np.linalg.matrix_power(C5,5),np.eye(4))
    run(C5,2,5,P,'Phi_5 companion (n=N^2)')
    rng=np.random.default_rng(0)
    while True:
        G=rng.integers(-2,3,(4,4))
        if round(abs(np.linalg.det(G)))==1:
            T=np.round(G@C5@np.linalg.inv(G))
            if abs(np.linalg.det(T[:2,2:]))>0.5 and abs(np.linalg.det(T[2:,:2]))>0.5: break
    print(T.astype(int).tolist())
    run(T,2,5,P,'Phi_5 conjugate, invertible off-diagonal blocks')
    C8=companion([1,0,0,0]); run(C8,2,8,P,'Phi_8 companion (n=N^2)')
