# The free Bessel problem for complex Wishart matrices

**Claude 5.5 and Teo 2.0**, December 2026

We show that the free Bessel laws π^s_t, with s ∈ {1, 2, ..., ∞}, can be modeled in *-moments by block-modified complex Wishart matrices (id ⊗ φ)W. The modification maps are linear transpositions, obtained by replacing the transposition (a,c) → (c,a) of the index set by a linear map of order s of Z_N^h × Z_N^h. At h = 1 this covers s ∈ {1, 2, 3, 4, 6, ∞}, with s = ∞ coming from Arnold's cat map, and the general case uses the minimal polynomial of 2cos(2π/s). This answers a question raised in the book Normal random variables, see Cat 16.15 there.

## Summary

- **Moment formula.** The *-moments of a block-modified Wishart matrix as a sum over permutations, and over noncrossing partitions in the limit d → ∞, with numbers Φ_n(σ,e) depending only on the modification map.
- **Free Bessel laws.** Their free cumulants and first *-moments, the cheap answer Tr(DA)1, and the law Π_t at s = ∞, with an operator model, a time-lagged covariance matrix model, and its Brown measure.
- **Linear transpositions.** The maps φ_θ associated to θ ∈ GL_2h(Z), with the numbers Φ_n becoming counts of solutions of linear systems over Z_N, and the nondegeneracy condition on θ.
- **Main theorem.** For θ nondegenerate of order s, the balanced terms are exactly 1 and the others are O(N^-h), at any N, and so (id ⊗ φ_θ)W/d → π^s_t, with d → ∞, then N → ∞, with mn = t.
- **Examples.** The transposition, the maps of order 3, 4, 6, the cat map, and for any s ≥ 3 the maps e_ac → e_(Ta−c,a), with T the companion matrix of the minimal polynomial of 2cos(2π/s), which permute the matrix units.
- **Monomial transpositions.** Versions with phases, covering the cheap answer and the twisted transposition A → A^tD, which produces π^2q_t.

## Contents

- `042.pdf`, `042.tex`: the paper.
- 14 Python programs, as follows.

## Programs

| File | Content | Section |
|------|---------|---------|
| `moments.py` | Generalized *-moments and noncrossing partitions, used by the other programs | all |
| `besselmoments.py` | First *-moments of the free Bessel laws, as polynomials in t | 2 |
| `finite.py` | Exact multiplicativity tests at finite n: cheap answer, transposition, twisted maps | 2, 6 |
| `triality.py` | The order 3 linear transposition e_ac → e_(−a−c,a) | 3 |
| `exactcount.py` | Exact counts over Z_N: the balanced terms are exactly 1 | 4, 5 |
| `composite.py` | The order 3 map at composite N | 4, 5 |
| `linear.py` | Large N limit for θ in GL_2(Z), via numerical ranks, with the cat map and 2 controls | 5 |
| `blocks.py` | Same for θ in GL_2h(Z), cyclotomic companion matrices | 5 |
| `integral.py` | The integral matrices θ_s of order s, and the minimal polynomials of 2cos(2π/s) | 5 |
| `catmap.py` | Orders of the cat map over Z_N, and det(θ^k − 1) via Fibonacci and Lucas numbers | 5 |
| `montecarlo.py` | Direct simulation of the block-modified Wishart matrices | 5 |
| `monomial.py` | Monomial transpositions: exact formula, and degenerate controls | 6 |
| `twisted.py` | Twisted transposition A → A^tD, giving π^2q, via the large n limit | 6 |
| `twistedexact.py` | Exact check at finite n of the twisted transposition formula | 6 |

## Running the code

The programs need Python 3 and NumPy, and are run from the folder containing them, for instance:

```
python3 besselmoments.py
python3 exactcount.py
python3 linear.py 7
python3 blocks.py 6
python3 integral.py
python3 integral.py 5:8 7:8
python3 catmap.py
python3 monomial.py
python3 montecarlo.py
```

All the programs take from a few seconds to a few minutes.

