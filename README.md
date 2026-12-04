# Translation-invariant ground states of generic quantum chains are locally faithful, and no onsite quantity is protected without symmetry

Seth Douglas and Nidhal Mghirbi. Preprint, version 1.0.0, December 2026. [Archive DOI](https://doi.org/10.5281/zenodo.24843305) (all versions); version 1.0.0: [10.5281/zenodo.24843307](https://doi.org/10.5281/zenodo.24843307).

## Abstract

Can a local ground-state expectation of a translation-invariant quantum spin system stay constant on an open set of all finite-range interactions, without symmetry? On a chain with any local dimension and range, for each interval length, every translation-invariant stationary state, in particular every such ground state, has positive-definite marginals on intervals of that length, off a proper real algebraic set of interactions; in the plane the same holds on finite subsets of two parallel horizontal, vertical or diagonal lines. In every dimension, for every local dimension and range, the ground-energy density is never affine along a non-scalar onsite direction on an open set, without a gap or uniqueness assumption; a translation-invariant state invariant under all uniform onsite unitaries and translation-invariant two-site evolutions is tracial. On the nearest-neighbour qubit chain the ground-energy density is never affine along a non-trivial nearest-neighbour direction on an open set, and no non-trivial nearest-neighbour observable stays constant on an open set of such interactions; for the Heisenberg exchange, the interactions admitting a translation-invariant ground state stationary under it form a closed nowhere dense set. Near the product ground state, where Yarotsky's convergent expansion applies, constancy is excluded for observables on at most five consecutive sites (by two independent exact programs), sums of one- and two-site terms, and few-body particle-conserving observables.

## Results

- **Theorem A (generic local faithfulness).** For every local dimension q >= 2 and finite range R >= 1 on a chain, and for each interval length k, a nonzero real polynomial on the interaction space vanishes at every interaction with a translation-invariant stationary state singular on k sites. Outside its zero set, all such stationary states, including all translation-invariant ground states, have positive-definite marginals. In the plane the same conclusion holds for every finite subset of two parallel horizontal, vertical or diagonal lattice lines, at any separation.
- **Theorem B (no flat onsite direction).** In every dimension d >= 1, for every q >= 2 and R >= 1, no non-scalar onsite observable is a flat direction of the ground-energy density on a nonempty open set of all range-R interactions. In particular it has no plateau. The flat-direction assertion assumes no gap, uniqueness or purity of ground states.
- **Theorem C (nearest-neighbour qubit chain).** For the nearest-neighbour qubit chain, every nearest-neighbour observable flat on a nonempty open subset of the full nearest-neighbour interaction space is trivial. Thus no non-trivial nearest-neighbour observable has a plateau on such an open set. The flat-direction assertion requires neither a gap nor uniqueness.
- **Theorem D (near the product state).** On a qubit chain at every R >= 1, suppose the plateau set meets the small ball around the product table where Yarotsky's convergent expansion applies. Then the observable is trivial if it is supported on at most five consecutive sites, is a finite sum of one- and two-site observables at arbitrary separations, or conserves particle number with at most b creation operators in each Jordan--Wigner normal-ordered term and R >= 2 max(b+1, 3). Lemma 6.1 supplies the analyticity input. The five-site assertion uses the exact modular ranks from both shipped programs.
- **Theorem E (no flat exchange direction).** On the nearest-neighbour qubit chain, the interactions admitting at least one translation-invariant ground state stationary under Heisenberg exchange form a closed nowhere dense set in the full nearest-neighbour interaction space. Consequently the exchange is flat on no nonempty open set and has no plateau there. Mixed minimizers are allowed; no gap or uniqueness assumption is used.
- **Corollary 3.6.** In every dimension d >= 1, a translation-invariant state invariant under every uniform onsite unitary and stationary under every translation-invariant two-site Hamiltonian at every displacement is the tracial state.
- **Scope.** Interactions vary over the full finite-range interaction space without imposed symmetry. A plateau requires gapped-unique interactions to be dense in its open set; a flat direction is an assertion about the ground-energy density. The local-faithfulness claim covers chains and the stated two-line supports in the plane. Theorem D applies only when the plateau set meets the small product-state ball. The general plateau question remains open for q >= 3, for R >= 2, for observables outside the range-R interaction space, and in d >= 2. Theorems C and E concern R = 1, with both the open set and the observable in the nearest-neighbour interaction space on the qubit chain.

## Archive contents

- `paper/` contains the manuscript PDF (`main.pdf`), the LaTeX sources (`main.tex` and its section files), the abstract (`abstract.txt`), the build script `build.py` and a plain-text description (`README.txt`).
- `paper/programs/` contains the two programs `jets_open.py` and `jets_ring.py`, their `README.txt`, and all 22 output files in `results/`.
- The root contains citation metadata, licensing information and `SHA256SUMS`, the SHA-256 digest of every distributed file except the checksum list itself. Verify it from the archive root with `sha256sum -c SHA256SUMS`.

## Build the paper

From `paper/`, with Python 3.8 or later and an existing pdfLaTeX installation:

```sh
python build.py
```

The script runs pdfLaTeX three times in a new temporary directory, stops on any LaTeX warning, undefined reference, or overfull or underfull box, and copies the result to `main.pdf`. Without Python, run three pdfLaTeX passes from `paper/`:

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error main.tex
```

MiKTeX users may add `-disable-installer`. No bibliography program, external images or shell escape is required; the figure is drawn with TikZ.

## Run the programs

From `paper/programs/`, with Python 3 and numpy installed, run the commands below. numpy is a third-party dependency and is not included in the archive.

```sh
python jets_open.py float 1 2 3
python jets_open.py float 2 2 2
python jets_open.py mod 1 1 3 12 268435399 201
python jets_open.py mod 1 2 6 40 268435399 203
python jets_open.py mod 1 3 7 100 268435399 205
python jets_open.py mod 1 4 7 200 268435399 207
python jets_open.py mod 1 5 8 400 268435399 209
python jets_open.py mod 2 1 3 12 268435399 202
python jets_open.py mod 2 2 4 40 268435399 204
python jets_open.py mod 2 3 5 100 268435399 206
python jets_open.py mod 2 4 4 200 268435399 208
python jets_ring.py float 1 2 3
python jets_ring.py float 2 2 2
python jets_ring.py mod 1 1 3 12 536870909 101
python jets_ring.py mod 1 2 6 40 536870909 102
python jets_ring.py mod 1 3 7 100 536870909 105
python jets_ring.py mod 1 4 7 200 536870909 107
python jets_ring.py mod 1 5 9 400 536870909 109
python jets_ring.py mod 2 1 3 12 536870909 103
python jets_ring.py mod 2 2 4 40 536870909 104
python jets_ring.py mod 2 3 5 100 536870909 106
python jets_ring.py mod 2 4 4 200 536870909 108
```

These are all the runs listed in `paper/programs/README.txt`: nine modular computations and two floating-point validations per program. The modular mode prints cumulative ranks and consistency violations as one JSON line. The full ranks for k = 1, 2, 3, 4, 5 are 3, 12, 48, 192, 768; the range R = 2 computations stop at k = 4. The ring uses prime 536870909, and the open chains use prime 268435399. A non-zero maximal minor modulo a prime certifies full rank over the rationals (Proposition 6.4, Table 2). The intermediate ranks are lower bounds. The float validations compare Taylor series against exact diagonalisation and are numerical validations only; their error ratios should be close to 2^(J+1).

The k = 5, R = 1 runs take about two minutes for the ring and five minutes for the open chains on one core; the other runs take less than thirty seconds. The outputs are distributed in `paper/programs/results/`. The identification with infinite-volume coefficients is proved in Lemma 6.2 and Section 6.1. See `paper/programs/README.txt` for the methods and scope.

## Note on AI assistance

The language models Claude Opus 5.5, Claude Fable 5.2, GPT-6.2 Sol and GPT-6.2 Astra assisted with this work; the authors take responsibility for every claim (see "How this work was done" in the paper).

## Citation and license

Douglas, Seth, and Nidhal Mghirbi (2026). *Translation-invariant ground states of generic quantum chains are locally faithful, and no onsite quantity is protected without symmetry*. Version 1.0.0. Zenodo. https://doi.org/10.5281/zenodo.24843307. [Citation metadata](CITATION.cff)

Paper and documentation are licensed under CC BY 4.0; `paper/build.py` and the contents of `paper/programs/` under MIT or Apache-2.0, at your option. [Licensing details](RIGHTS.md)
