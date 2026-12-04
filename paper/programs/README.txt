Programs for Proposition 6.4 and Table 2

Two independent programs compute, in exact modular arithmetic, the Taylor
coefficients at the product table h_c = |1><1| (qubit chain) of the ground-state
readings of observables on k consecutive sites, along random integer directions
v on R+1 sites (points of the complexified direction space), and report the
rank of these coefficients order by order. A rank equal to 3*4^(k-1), the
number of anchored words, is certified by a non-zero minor modulo a prime and
hence over the rationals.

jets_ring.py   periodic ring of length L = k + J*R + 1; Rayleigh-Schroedinger
               perturbation theory with intermediate normalisation for the right
               and (with the transposed direction) left eigenvectors; readings on
               the anchored words in the letters I, X, Z, XZ (first letter not I); prime 536870909.
jets_open.py   open chains of lengths N = k + J*R and N - 1; Kato's expansion of
               the Riesz projection on the vacuum; difference of the sums of the
               readings of all windows; readings on all matrix units;
               prime 268435399.

The programs share no code. Each takes either

  python jets_ring.py float R k J
  python jets_ring.py mod R k J rays p seed

(and the same for jets_open.py). The float mode compares the series with exact
diagonalisation of the same finite system for a random Hermitian direction; the
error ratio between s = 0.02 and s = 0.01 should be close to 2^(J+1). The mod
mode prints one JSON line with the cumulative ranks by order, the full rank
3*4^(k-1) and the number of violations of the consistency checks (every
coefficient annihilates the identity, and its reductions to k-1 sites from the
left and from the right agree); all runs report zero violations.

Requirements: Python 3 and numpy. The k = 5, R = 1 runs take about 2 minutes
(jets_ring.py) and 5 minutes (jets_open.py) on one core; all other runs take
less than 30 seconds.

The folder results/ holds the output of every run used for Table 2, one file
per run, named after the program, the mode and the arguments R, k, J, rays:

  jets_ring  mod: R=1: (k,J,rays) = (1,3,12) (2,6,40) (3,7,100) (4,7,200) (5,9,400)
                  R=2: (1,3,12) (2,4,40) (3,5,100) (4,4,200); seeds 101-109
  jets_open  mod: R=1: (1,3,12) (2,6,40) (3,7,100) (4,7,200) (5,8,400)
                  R=2: (1,3,12) (2,4,40) (3,5,100) (4,4,200); seeds 201-209
  float validations: R=1, k=2, J=3 and R=2, k=2, J=2 for both programs.

The final ranks are exact. The intermediate ranks in each profile are lower
bounds for the ranks of the corresponding rational matrices. The floating-point
runs are validations only. The identification of these coefficients with
those of the infinite-volume ground state is proved in the paper (Lemma 6.2
and Section 6.1).
