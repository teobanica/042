# Arnold's cat map theta=[[2,1],[1,1]]: orders over Z_N, and det(theta^k-1) via Fibonacci and Lucas numbers
import numpy as np
th=np.array([[2,1],[1,1]],dtype=object)
def order(N):
    A=th%N; k=1
    while not (A==np.eye(2,dtype=object)%N).all(): A=A.dot(th)%N; k+=1
    return k
F=[0,1]; L=[2,1]
for i in range(40): F.append(F[-1]+F[-2]); L.append(L[-1]+L[-2])
A=np.eye(2,dtype=object)
for k in range(1,16):
    A=A.dot(th); d=(A[0,0]-1)*(A[1,1]-1)-A[0,1]*A[1,0]
    assert d==(-5*F[k]**2 if k%2==0 else -L[k]**2)
print('det(theta^k-1) = -5F_k^2 (k even), -L_k^2 (k odd): checked for k<=15')
for N in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]: print('N =',N,' order of cat map over Z_N:',order(N))
