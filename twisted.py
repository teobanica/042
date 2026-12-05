# exact leading-order check: phi(X)=X^t D, D uniform on s-th roots (s | n), n -> infinity, m=t/n
# gamma-moment = n^{|sigma gamma|-|sigma|-1} * prod_{cycles c of sigma gamma} [charge(c)=0 mod s]
import itertools
from moments import NC, perm_of, ncyc
def cycles(s):
    seen=set();out=[]
    for x in range(len(s)):
        if x not in seen:
            c=[];y=x
            while y not in seen: seen.add(y);c.append(y);y=s[y]
            out.append(c)
    return out
def run(s,P):
    for p in range(1,P+1):
        g=perm_of([list(range(p))],p); bad=0; tot=0
        for sigp in NC(p):
            sig=perm_of(sigp,p); st=[sig[g[r]] for r in range(p)]
            expo=ncyc(st)-ncyc(sig)-1
            assert expo<=0
            for e in itertools.product([1,-1],repeat=p):
                where={}
                for c in cycles(st):
                    for x in c: where[x]=tuple(c)
                ch={}
                for r in range(p):
                    pos=r if e[r]==1 else sig[r]
                    ch[where[pos]]=ch.get(where[pos],0)+e[r]
                lead=1 if expo==0 and all(v%s==0 for v in ch.values()) else 0
                targ=1 if all(sum(e[r] for r in b)%(2*s)==0 for b in sigp) else 0
                tot+=1; bad+=(lead!=targ)
        print(f's={s} p={p}: {tot} (sigma,e) pairs, mismatches with pi^{2*s}: {bad}')
for s in [1,2,3,5]: run(s,8)
