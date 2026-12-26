# The modularity of preferential attachment graphs

Zenodo: [doi:10.5281/zenodo.25627201](https://doi.org/10.5281/zenodo.25627201) (all versions).

Yitzchak Shmalo

Let G(n,h) be the preferential attachment graph with n vertices in which every new vertex sends h edges. The
paper shows that for every h >= 2 its modularity is, with probability tending to one as n grows, at most r_h +
o(1), where r_h solves (1+r)ln(1+r) + (1-r)ln(1-r) = (2 ln 2)/h. Since r_h < sqrt(2 ln 2 / h), and since
Prokhorenkova, Prałat and Raigorodskii proved a lower bound of the same order, the modularity has order
h^(-1/2). They expected this order, and Rybarczyk and Sulkowska (arXiv:2501.06771, Conjecture 4) conjectured
it. For affine attachment the sign of the additive constant decides whether the modularity has order h^(-1/2)
or stays near a positive constant as h grows.

## Contents

- `paper.tex`: the paper.
- [`paper.pdf`](paper.pdf): the compiled paper.
- `check.py`: numerical checks of the formulas and tables.

## Running the check

The program needs Python 3 and no other package.

```
python check.py
```

An optional argument sets the random seed. The program checks the condition on the conditional probabilities for all
models in exact arithmetic on random graphs. In floating point it checks the identity for D(S) with its error bound,
the equation g' = 2c, the one-step identity and the one-step inequality for negative delta on grids, both tables, and
simulated scores of a split by age. It runs in under a minute and stops with an error if a check fails. The checks
test the formulas and prove nothing.
