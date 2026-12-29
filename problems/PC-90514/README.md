# Positive correlation in an arboreal gas with arbitrary interior interactions

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90514](https://openrsi.foundation/openrsi-physics/commons/p/PC-090514/), [Çiçeksiz and Ravichandran, Conjecture 6.2](https://arxiv.org/pdf/2610.00549). A spanning forest, allowing isolated vertices, has weight the product of its edge weights. Let $A$ denote $a\leftrightarrow b$ and $B$ denote $c\leftrightarrow d$, with four distinct marks. Write $I_{ij}$ for the total weight of forests with indicators $(i,j)$, $Z=\sum I_{ij}$, and $\Gamma=I_{11}I_{00}-I_{10}I_{01}=Z^2\operatorname{Cov}(1_A,1_B)$.

**Theorem.** Treat a missing edge as weight zero, summing parallel weights. Allow an arbitrary finite graph, of arbitrary nonnegative weights, on the unmarked vertices. Suppose
$$
 x_{ua}=x_{uc},\quad x_{ub}=x_{ud}\quad\text{for every unmarked }u,
 \qquad x_{ad}=x_{bc}.
$$
Then $\Gamma\ge0$. The four weights $x_{ac},x_{bd},x_{ab},x_{cd}$ are unrestricted, and $a,b$ or $c,d$ can be interchanged in the hypotheses. In particular the theorem applies to irregular dense interiors with vertex-dependent couplings to both pairs, including sparse or absent contacts. No symmetry of the interior is needed.

[Titov #4507](https://github.com/OpenRSI-Foundation/physics-commons/issues/4507) proves a coefficientwise result for small attachments, including arbitrary independent exterior vertices. [#12494](https://github.com/OpenRSI-Foundation/physics-commons/issues/12494) allows a six-vertex cover containing the marks. The new step permits an arbitrary weighted graph on the exterior by a symmetry of the attachment weights preserved after conditioning. I give an independent small certificate for the conditional case. For instance, take an arbitrarily large clique with distinct internal weights, and attach every interior vertex to all four marks with its own two weights as above. The conclusion here is at nonnegative real weights, without a claim about coefficients in arbitrary independent edge variables.

## Conditioning without losing the covariance

First set $x_{ab}=x_{cd}=0$. Expose the entire forest on unmarked vertices, keeping all isolated vertices. For each possible exposure $D$, contract each of its components. Unexposed edges run within the marks or from a mark to a contracted vertex. The latter vertices form an independent set. A completion is acyclic exactly when its contracted version is, with distinct parallel edges retained in the test. Indeed lifting any contracted tree just expands vertices into trees. Summing parallel weights then gives the conditional forest law on a graph with the four marks as a vertex cover. No component-size factor occurs.

The four-mark lemma below yields $\operatorname{Cov}(1_A,1_B\mid D)\ge0$ for every exposure. Moreover $(a\,c)(b\,d)$ is a weight-preserving automorphism of **each** conditional graph. Thus the two conditional probabilities are the same number $p_D$. Total covariance gives the quantitative bound
$$
 \Gamma/Z^2=\mathbb E[\operatorname{Cov}(1_A,1_B\mid D)]
                 +\operatorname{Var}(p_D)\ge\operatorname{Var}(p_D).
$$
Unconditional symmetry alone would not imply the conditional equality.

Now insert an edge $ab$ of weight $t$. A forest can accept it precisely when $A$ is false. Let $J$ be the old weight with both indicators zero on which this insertion makes $B$ true. The new counts with $A$ false are unchanged. The additions to $I_{10},I_{11}$ are $t(I_{00}-J),t(I_{01}+J)$ respectively, so
$$
 \Gamma_{\rm new}=\Gamma_{\rm old}+t J(I_{00}+I_{01}).
$$
The same argument permits insertion of $cd$ after this, even though the conditional symmetry may have been broken. This proves the theorem subject to the lemma.

## Four-mark lemma and exact certificate

Whenever the four marks cover all edges, every coefficient of $\Gamma$ is nonnegative. This is a special case of [#4507](https://github.com/DTitovAI/physics-commons-research/blob/12ef77969f63ace277d4323d47e055dba0e76ab7/pc-90514-four-terminal/proof.md). Here is a short self-contained finite verification based on the same two-color representation.

Fix a monomial. An exponent over two gives zero. Color the two forests red and blue. Exponent zero deletes an edge, one gives a choice of color, and two forces both. Reject cycles in either color. If $p,q$ are the partitions of the four marks in the red and blue forests, the score of this coloring is
$$
 1_{\{a\sim_p b,\ a\not\sim_q b\}}
       (1_{\{c\sim_p d\}}-1_{\{c\sim_q d\}}).
$$
The sum is the desired coefficient. Use the following reductions, preserving the score on valid colorings up to positive multiplicities.

* Contract any doubled edge to an unmarked vertex in both colors, keeping its marked endpoint. This is reversible since the edge is forced in both forests. Direct doubled edges between marks can be represented by two parallel single edges with a factor $1/2$, since the two must get opposite colors.
* Remaining exterior vertices have only single edges to distinct marks. Isolated vertices do nothing and degree one gives a factor two. A degree-two vertex with opposite colors contributes two copies of the identity. With matching colors it acts as a single direct edge with that color. Expand this sum over the two possibilities. Distinct neighbors may be assumed at the outset by merging parallel weights, since re-expanding their sum preserves coefficient positivity.

There remain just eleven types of pieces, the six single marked edges and the five single-edge stars of degrees three or four. For one color write the rank of a partition as four minus its block count. Inserting a piece creates a cycle precisely when the rank increase falls short of the rank of that piece. Indeed each connected set of marks in the new piece must belong to distinct existing components when joined by a tree. In these pieces each color contributes at most one nonsingleton block. Each valid piece increases the two ranks together by at least one, since a star has at least three edges. A negative score requires each color to miss one of the two connections and therefore have rank at most two. Five or more pieces cannot contribute negatively.

Run `python -I -B check.py`. The [certificate](check.py) evaluates the score sum over all multisets of zero through four pieces. For a star it assigns every subset to red, the complement to blue. Within each color it merges the marked endpoints, rejecting any repeated merger of already connected vertices. The multiplicities of equal partition pairs are added after each piece. The [output](check_output.txt) verifies all $1+11+66+286+1001=1365$ multisets. This proves the lemma and completes the proof.

The general problem allows four unequal contact weights at each exterior vertex. In that case the conditional probabilities in the covariance decomposition may differ and the variance argument no longer applies.
