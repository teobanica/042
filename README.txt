Computations for "The free Bessel problem for complex Wishart matrices".

moments.py     generalized *-moments (M^sigma_e x M^tau_e)(Lambda) and noncrossing partitions
finite.py      exact multiplicativity tests at finite n (cheap answer Tr(DX)1, transposition, twisted maps)
triality.py    the order 3 linear transposition phi(e_ac) = e_{-a-c,a}
linear.py      large N limit for theta in GL_2, via numerical ranks, including the cat map and 2 controls: python3 linear.py 7
blocks.py      same for theta in GL_{2h}, cyclotomic companions: python3 blocks.py 6
twisted.py     twisted transposition phi(X) = X^t D, giving pi^{2s}, via the large n limit
montecarlo.py  direct simulation of the block-modified Wishart matrices
composite.py   the order 3 model at composite N (N divisible by 3 or not)
exactcount.py  exact counts over Z_N: balanced terms are exactly 1, as in the proof
twistedexact.py  exact check at finite n of the twisted transposition formula
monomial.py    monomial transpositions e_v -> w^{lam.v} e_{theta v}: exact formula, and degenerate controls
besselmoments.py  first *-moments of the free Bessel laws, as polynomials in t
integral.py    integral matrices theta_s = [[0,1],[-1,T]] of order s, phi(e_ac) = e_{Ta-c,a}: python3 integral.py 5:8 7:8
catmap.py      orders of the cat map over Z_N, and det(theta^k-1) via Fibonacci and Lucas numbers
