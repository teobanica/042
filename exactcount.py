# exact count over Z_N of the solutions v_r = theta^{e_r}(i_sigma(r), j_{r+1}), all sigma in NC(p), all e
# checks: the normalized count is exactly 1 when all blocks are balanced, and small otherwise
import itertools
from fractions import Fraction
from moments import NC, perm_of, ncyc
def mpow(th,k,N):
    a,b,c,d=th[0][0],th[0][1],th[1][0],th[1][1]
    if k<0: inv=pow((a*d-b*c)%N,-1,N); a,b,c,d=d*inv,-b*inv,-c*inv,a*inv; k=-k
    R=[[1,0],[0,1]]
    for _ in range(k): R=[[(R[0][0]*a+R[0][1]*c)%N,(R[0][0]*b+R[0][1]*d)%N],[(R[1][0]*a+R[1][1]*c)%N,(R[1][0]*b+R[1][1]*d)%N]]
    return R
def count(th,sig,e,N):
    p=len(e); P=[mpow(th,x,N) for x in e]; c=0
    for ij in itertools.product(range(N),repeat=2*p):
        i,j=ij[:p],ij[p:]
        if all((P[r][0][0]*i[sig[r]]+P[r][0][1]*j[(r+1)%p]-i[r])%N==0 and (P[r][1][0]*i[sig[r]]+P[r][1][1]*j[(r+1)%p]-j[r])%N==0 for r in range(p)): c+=1
    return c
def run(th,s,N,P,name):
    worst=0
    for p in range(1,P+1):
        for sp in NC(p):
            sig=perm_of(sp,p)
            for e in itertools.product([1,-1],repeat=p):
                val=Fraction(count(th,sig,e,N),N**(ncyc(sig)+1))
                bal=all((sum(e[r] for r in b)%s==0) if s else sum(e[r] for r in b)==0 for b in sp)
                if bal: assert val==1
                else: worst=max(worst,val)
    print(f'{name}, N={N}, p<={P}: balanced terms exactly 1, max unbalanced term {worst}')
if __name__=='__main__':
    run([[0,1],[1,0]],2,5,3,'transposition')
    run([[0,1],[-1,-1]],3,5,3,'order 3')
    run([[0,1],[-1,0]],4,5,3,'order 4')
    run([[0,1],[-1,1]],6,5,3,'order 6')
    run([[2,1],[1,1]],0,7,3,'cat map, s=infinity')
