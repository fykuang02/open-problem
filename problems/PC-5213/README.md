# PC-5213 · A high-activity uniqueness region for saturated Strauss repulsion

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005213/) · [Saturation and the unresolved Strauss case, pp. 5 and 12](https://arxiv.org/pdf/2602.11078) · [Simulations and the high-activity reference process, Ch. 1](https://pepite-depot.univ-lille.fr/LIBRE/EDMADIS/2024/2024ULILB016.pdf)

**Partial result.** For every fixed $d,K,R,A,\beta$ the specifications in the question admit at most one Gibbs measure at all sufficiently large $z$. There is an explicit range with exponentially small sensitivity to arbitrary exteriors. It includes activities of order $(1+\beta A)e^{\beta AK}/R^d$ with a sufficiently large constant depending only on $d,K$. This leaves the possible existence of density coexistence at intermediate activity open.

## Criterion

Tile space with half-open cubes of side $a=R/\sqrt d$. Put
$$
\theta=\beta A,\qquad u=za^d e^{-\theta K},\quad m=1+\lfloor\sqrt d\rfloor,\quad
B=(2m+1)^d,\qquad D=(4m+1)^d-1.
$$
Put $k=\lceil K\rceil$. For integer $K$ set $b=\lfloor(K+1)^2/4\rfloor$. More generally for real $K\ge1$ take $b=\max_{0\le n\le k,\ n\in\mathbb Z}n(K+1-n)$. Define
$$
p=\exp(\theta bB)\,\mathbb P\{\mathrm{Poisson}(u)\le k\}.
$$
Then **$2Dp<1$ suffices**. Indeed $\log p=\theta bB-u+O_K(\log u)$ as $u\to\infty$, which gives the claimed scale. For $d=2,K=R=\theta=1,z=80e$, the contraction factor is $6560e^{-15}<0.0021$.

## A uniform bound including exterior costs

Use the Poisson reference intensity $ze^{-\theta K}$ in a cell. Calling the number of neighbors of a point $x$ within $R$ by $n_x$, the interaction left in its density is a reward for deficits $(K-n_x)_+$. Let $F_i$ sum those deficits for points in cell $i$. Cells of index distance greater than $m$ in the supremum norm cannot interact. A cell with $n$ occupants has $F_i\le n(K+1-n)_+\le b$ because its diameter is $R$. In particular $F_i=0$ whenever $n>k$.

Given all other cells, the single-cell law at $i$ therefore has density proportional to
$$
\exp\!\left(\theta\sum_{j:\|i-j\|_\infty\le m} F_j\right)
$$
against the reference Poisson law. This includes the exterior cells whose deficits can change. Constants depending only on the exterior have been dropped. The displayed weight is between one and $\exp(\theta bB)$. The conditional probability of a deficient cell, defined here by count at most $k$, is bounded by $p$ uniformly. Iterating the conditional bound gives $p^j$ for any $j$ specified distinct interior cells to be deficient.

## Exchange across a saturated layer

Take independent draws from two finite-volume laws on the same box of whole cells with arbitrary, possibly different exteriors. Call an interior cell bad when deficient in either draw. A given set of $j$ cells is all bad with probability at most $(2p)^j$ by a union bound over assignments to the two independent copies.

Connect cell indices at distance at most $2m$ in the supremum norm. Start from the finite set $S$ supporting any local event. Include all seeds in $S$, then recursively annex every bad interior neighbor of the current set. Denote the result by $C$. Work first on the event that $C$ stays at index distance greater than $2m$ from the exterior. Exchange between copies the entire configurations in the cells at distance at most $m$ from $C$.

This involution preserves the good and bad designations and therefore its own exchange region. For fixed region the product Poisson reference law is invariant. Each deficit term centered in $C$ sees its whole neighborhood exchanged. Any bad cell outside $C$ is farther than $2m$ from it, so sees no exchange. All remaining interior cells have zero deficit in both copies before and after exchange, whatever the neighbors do. No exterior cell sees a change. Thus the joint density is invariant as well. In particular, the difference of the two event indicators integrates to zero on this part of the sample space.

If the graph distance from $S$ to the exterior is $L+1$, failure requires a simple path from some seed with at least $L$ subsequent bad interior vertices, by taking the last seed on such a path. The probability is at most $|S|(2Dp)^L$. This bounds total variation on $S$ uniformly over the two exteriors. Apply the conditional Gibbs equations to any two infinite-volume laws and let the box grow to prove uniqueness.

The same deficit estimate also quantifies the reference-process limit. If all other cells in the $m$-neighborhood have counts above $k$, the conditional law differs from reference Poisson only by tilting on counts at most $k$. Their total variation distance is then at most $p$ by agreement of the conditional laws above $k$. The probability that some other cell in that neighborhood is deficient is at most $(B-1)p$. The single-cell marginal is consequently within $Bp$ of the reference law.

## Checks

Run `python -I -B -X utf8 check.py` for the numerical example and finite-geometry checks of the exchange and deficit bound. The proof uses no independence assumption about deficient cells within a single Gibbs sample.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
