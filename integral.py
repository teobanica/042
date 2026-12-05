# integral matrices theta_s = [[0,1],[-1,T]], T = companion of the minimal polynomial of 2cos(2pi/s):
# phi(e_ac) = e_{Ta-c,a}, order s, h = deg; large N check via ranks, as in blocks.py
# usage: python3 integral.py (prints the minimal polynomials), or python3 integral.py 5:8 7:8 8:8 9:8 10:8 12:8   (s:maximal order p)
import numpy as np, sys, time
from blocks import run
from math import gcd
def minpoly2cos(s):
    roots=[2*np.cos(2*np.pi*k/s) for k in range(1,(s+1)//2) if gcd(k,s)==1]
    c=np.poly(roots); return [int(round(x)) for x in c]   # monic, highest first
def theta_int(s):
    c=minpoly2cos(s); h=len(c)-1
    T=np.zeros((h,h),dtype=int)
    for i in range(1,h): T[i,i-1]=1
    T[:,-1]=-np.array(c[1:][::-1])
    I=np.eye(h,dtype=int); Z=np.zeros((h,h),dtype=int)
    return np.block([[Z,I],[-I,T]]),h
if len(sys.argv)==1:
    for s in range(3,13): print('s',s,'minimal polynomial of 2cos(2pi/s), highest first:',minpoly2cos(s))
for s,P in [(int(a),int(b)) for a,b in (x.split(":") for x in sys.argv[1:])]:
    th,h=theta_int(s)
    A=np.eye(2*h,dtype=int); k=0
    while True:
        A=A@th; k+=1
        if np.array_equal(A,np.eye(2*h,dtype=int)): break
    t0=time.time()
    print('s',s,'h',h,'order',k,'minpoly',minpoly2cos(s),flush=True)
    run(th,h,s,P,f'integral theta, s={s}')
    print('time',round(time.time()-t0,1),flush=True)
