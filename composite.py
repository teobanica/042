# triality map at composite N: the limit is the same, primes are only a convenience
from finite import check
from triality import tri
for n in [8,9,10,12,15,16]: check(tri(n),3,name=f'triality, N={n}')
