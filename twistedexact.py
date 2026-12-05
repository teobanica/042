# twisted transposition phi(A)=A^t D, D=diag(w^a), s|n: exact check at finite n of the formula
# Phi = prod_b delta(|e_b|=0(2s)) when all blocks are even, and |Phi|<=1/n otherwise
import itertools, numpy as np
from moments import NC, perm_of, genmom
from finite import lam_from_phi
for s,n in [(2,4),(3,6),(4,8)]:
    w=np.exp(2j*np.pi/s); D=np.diag([w**a for a in range(n)])
    L=lam_from_phi(lambda X:X.T@D,n); worst=0; bad=0
    for p in range(1,5):
        g=perm_of([list(range(p))],p)
        for sp in NC(p):
            sig=perm_of(sp,p)
            for e in itertools.product([1,2],repeat=p):
                A=genmom(L,sig,g,e); ee=[1 if x==1 else -1 for x in e]
                if all(len(b)%2==0 for b in sp):
                    T=float(all(sum(ee[r] for r in b)%(2*s)==0 for b in sp)); bad+=abs(A-T)>1e-9
                else: worst=max(worst,abs(A))
    print(f's={s}, n={n}, p<=4: even-block mismatches {bad}, max odd-block term {worst:.4f}, 1/n={1/n:.4f}')
