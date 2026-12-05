# *-moments (as polynomials in t) of the free Bessel laws pi^s_t, via M_e = sum over NC(p) of t^|sigma| prod_b delta(|e_b|=0(s))
from moments import NC
def M(e,s):
    c=[0]*(len(e)+1)
    for sig in NC(len(e)):
        if all(((sum(e[r] for r in b)%s==0) if s else sum(e[r] for r in b)==0) for b in sig): c[len(sig)]+=1
    return '+'.join((f'{a}' if a>1 else '')+(f't^{k}' if k>1 else 't') for k,a in enumerate(c) if a) or '0'
words={'a':[1],'aa*':[1,-1],'aa':[1,1],'aaa':[1,1,1],'aaaa':[1,1,1,1],'aa*aa*':[1,-1,1,-1],'aaa*a*':[1,1,-1,-1]}
for s in [1,2,3,4,0]:
    print('s =',s or 'infinity',' '.join(f'{w}: {M(e,s)}' for w,e in words.items()))
