from finite import *
def tri(n):
    # phi(e_ac) = e_{-a-c, a}  (rotation of the triple (a,c,-a-c) in Z_n)
    L=np.zeros((n,n,n,n),complex)
    for a in range(n):
        for c in range(n):
            L[a,(-a-c)%n,c,a]=1   # Lambda_{ab,cd}=phi(e_ac)_{bd}
    return L
