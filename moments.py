import numpy as np, itertools
from functools import lru_cache

def set_partitions(p):
    if p==0: yield []; return
    for part in set_partitions(p-1):
        for k in range(len(part)):
            yield part[:k]+[part[k]+[p-1]]+part[k+1:]
        yield part+[[p-1]]

def noncrossing(part):
    blk={x:k for k,b in enumerate(part) for x in b}
    p=len(blk)
    for a,b,c,d in itertools.combinations(range(p),4):
        if blk[a]==blk[c]!=blk[b]==blk[d]: return False
    return True

def NC(p): return [sorted(sorted(b) for b in P) for P in set_partitions(p) if noncrossing(P)]

def perm_of(part,p):
    s=list(range(p))
    for b in part:
        for k in range(len(b)): s[b[k]]=b[(k+1)%len(b)]
    return s

def ncyc(s):
    seen=set();c=0
    for x in range(len(s)):
        if x not in seen:
            c+=1;y=x
            while y not in seen: seen.add(y);y=s[y]
    return c

letters='abcdefghijklmnopqrstuvwxyz'
def genmom(L,sig,tau,e):
    # L[a,b,c,d]=Lambda_{ab,cd}; Lstar_{ab,cd}=conj(L_{cd,ab})
    n=L.shape[0]; p=len(e)
    Ls=np.conj(L.transpose(2,3,0,1))
    I=letters[:p]; J=letters[p:2*p]
    terms=[];ops=[]
    for r in range(p):
        terms.append(I[r]+J[r]+I[sig[r]]+J[tau[r]]); ops.append(L if e[r]==1 else Ls)
    val=np.einsum(','.join(terms)+'->',*ops,optimize='greedy')
    return val/n**(ncyc(sig)+ncyc(tau))
