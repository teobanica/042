# monomial transpositions U e_v = w^{lam.v} e_{theta v}, h=1, r | N (r is called q in the paper): exact check
# Phi = prod_b delta(|e_b| = 0(s)) when theta^{|e_b|}=1 for all blocks, |Phi|<=1/N otherwise, with degenerate controls
import itertools, numpy as np
from moments import NC, perm_of, genmom
def U_power_is_one(th,lam,r,k):
    th=np.array(th); I=np.eye(2,dtype=int)
    T=I if k>=0 else None
    A=np.linalg.matrix_power(th,abs(k)) if k>=0 else np.round(np.linalg.inv(np.linalg.matrix_power(th,abs(k)))).astype(int)
    if not np.array_equal(A,I): return False, False
    S=sum(np.linalg.matrix_power(th,m) for m in range(abs(k))) if k!=0 else 0*I
    lk=np.array(lam)@S
    return bool(np.all(lk%r==0)), True
def build(th,lam,r,N):
    w=np.exp(2j*np.pi/r); L=np.zeros((N,N,N,N),complex)
    for c in range(N):
        for d in range(N):
            a,b=(th[0][0]*c+th[0][1]*d)%N,(th[1][0]*c+th[1][1]*d)%N
            L[a,b,c,d]=w**((lam[0]*c+lam[1]*d)%r)
    return L
def test(th,lam,r,N,P,name):
    L=build(th,lam,r,N); bad=0; worst=0
    for p in range(1,P+1):
        g=perm_of([list(range(p))],p)
        for sp in NC(p):
            sig=perm_of(sp,p)
            for e in itertools.product([1,2],repeat=p):
                A=genmom(L,sig,g,e); ee=[1 if x==1 else -1 for x in e]
                Es=[sum(ee[r_] for r_ in b) for b in sp]
                info=[U_power_is_one(th,lam,r,E) for E in Es]
                if all(tb for _,tb in info):
                    T=float(all(u for u,_ in info)); bad+=abs(A-T)>1e-9
                else: worst=max(worst,abs(A))
    print(f'{name}: theta-balanced mismatches {bad}, max other term {worst:.4f} (1/N={1/N:.4f})')
test([[0,1],[1,0]],(1,0),3,6,4,'flip, lam=(1,0), r=3 [S=6, nondegenerate]')
test([[1,0],[0,1]],(1,2),4,8,4,'identity, lam=(1,2), r=4 [S=4, nondegenerate]')
test([[0,1],[-1,-1]],(1,0),2,10,4,'order 3, lam=(1,0), r=2 [S=3]')
test([[1,0],[0,1]],(2,1),4,8,4,'identity, lam=(2,1), r=4 [DEGENERATE (ii)]')
test([[-1,0],[0,1]],(1,1),3,9,4,'diag(-1,1), lam=(1,1), r=3 [DEGENERATE (ii)]')
test([[1,0],[0,1]],(0,1),3,9,4,'identity, lam=(0,1), r=3, phi(A)=Tr(A)D [DEGENERATE]')
