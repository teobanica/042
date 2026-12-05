# Lambda = permutation of the basis e_c (x) e_d of C^n (x) C^n, (c,d) -> theta(c,d), theta linear on F_n^2.
# Large prime n: (M^sigma (x) M^gamma)(Lambda) -> [2p - rank - |sigma| - 1 = 0], rank over the number field.
import itertools, numpy as np, sys
from moments import NC, perm_of, ncyc
def expo(th,sig,tau,e,p):
    rows=[]
    for r in range(p):
        for k in range(2):
            x=np.zeros(2*p)
            if e[r]==1:   # (i_r, j_r) = theta (i_sig(r), j_tau(r))
                x[[r,p+r][k]]+=1; x[sig[r]]-=th[k][0]; x[p+tau[r]]-=th[k][1]
            else:         # (i_sig(r), j_tau(r)) = theta (i_r, j_r)
                x[[sig[r],p+tau[r]][k]]+=1; x[r]-=th[k][0]; x[p+r]-=th[k][1]
            rows.append(x)
    return 2*p-np.linalg.matrix_rank(np.array(rows),tol=1e-8)-ncyc(sig)-ncyc(tau)
def run(th,s,P,name):
    for p in range(1,P+1):
        g=perm_of([list(range(p))],p); bad=0; mx=-99
        for sigp in NC(p):
            sig=perm_of(sigp,p)
            for e in itertools.product([1,-1],repeat=p):
                ex=expo(th,sig,g,e,p); mx=max(mx,ex)
                bad+=((ex==0)!=all((sum(e[r] for r in b)%s==0) if s else (sum(e[r] for r in b)==0) for b in sigp))
        print(f'{name}: p={p} max exponent {mx} mismatches with pi^{s or "infty"}: {bad}',flush=True)
if __name__=='__main__':
    P=int(sys.argv[1])
    run([[0,1],[1,0]],2,P,'flip')
    for s in [3,4,5,6,7,8,12]:
        tau=2*np.cos(2*np.pi/s); run([[0,1],[-1,tau]],s,P,f'companion s={s}')
    run([[2,1],[1,1]],0,P,'cat map, s=infinity')
    run([[0,1],[1,0]],3,P,'control: flip tested against pi^3')
    run([[1,0],[0,-1]],2,P,'control: diag(1,-1), degenerate, tested against pi^2')
