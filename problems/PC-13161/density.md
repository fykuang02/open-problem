# Positive density on both sides of a deep residual interface

Use the spin, plaquette and residual-field conventions of [the gas construction](lowT.md), §§1–2. Throughout $\beta\ge10^5$. A cube $B_r$ has integer radius $r$ in maximum norm with any lattice centre. Count a residual face in $B_r$ if both endpoints of its primal edge belong to the cube. No translation invariance, tail assumption or fixed orientation is used in the first assertion.

**Density lemma.** For some absolute $\kappa>0$ and constants $C,c>0$, every Gibbs law satisfies, for each choice of sign $s$,
$$
 \Pr\left\{\exists u\in B_{\lfloor R/3\rfloor}:\alpha_u\ne s,\,
            |\{v\in B_R:\alpha_v\ne s\}|<\kappa R^3\right\}
       \le C e^{-cR}.                                              \tag{D1}
$$
Here $\alpha$ is the spin configuration after erasing finite components of broken faces. It is essential that the event uses these residual spins.

## 1. A cut of small cost

Write $v_r$ for the number of wrong residual spins and $a_r$ for the number of residual faces in $B_r$. Suppose the event in (D1) holds. Unless there is a residual edge in $B_{\lfloor 2R/5\rfloor}$ the smaller cube with a wrong site is surrounded by a constant wrong cube, immediately contradicting the volume bound for small enough $\kappa$. A path on the infinite face component then shows $a_r\ge R/20$ for all integers $R/2\le r\le R$ when $R$ is large. Adjacent face centres are at most one apart in maximum norm.

For all but $O((\log R)^2)$ radii in this interval,
$$
 a_r-a_{r-3}\le a_r/\log R .                                     \tag{D2}
$$
Indeed each failure multiplies the count by at least $(1-1/\log R)^{-1}$, and we can work separately on three residue classes. The final count is at most $3(2R+1)^3$. Every component of the restricted residual faces at radius $r$ contains a face counted by $a_r-a_{r-3}$, since the original component continues outside.

At one radius satisfying (D2) we must have
$$
 v_r-v_{r-1}\le a_r/12 .                                         \tag{D3}
$$
To see this, take $\kappa$ small enough that $v_r\le(2r+1)^3/8$ throughout. One of the three coordinate projections of the wrong set has size at least $v_r^{2/3}$ by the discrete Loomis–Whitney inequality. For completeness the product of the three projection indicators dominates the indicator of the set. Sum first in one coordinate using Cauchy–Schwarz on the two factors depending on it, then use Cauchy–Schwarz in the remaining two coordinates to bound the sum by the square root of the product of projection sizes. Of the lines counted by the large projection at most $v_r/(2r+1)$ are full. Each other such line contributes a residual face, giving $a_r\ge v_r^{2/3}/2$. Failure of (D3) gives
$$
 v_r^{1/3}-v_{r-1}^{1/3}
 \ge (v_r-v_{r-1})/(3 v_r^{2/3})>1/72.
$$
There are at least $R/3$ good radii for large $R$. This contradicts $v_R<\kappa R^3$ if, for instance, $\kappa=300^{-3}$.

## 2. Count and flip

Fix this radius and $a=a_r$. A list of all the internal residual faces, together with one residual sign, determines the whole residual spin pattern inside, by integration on the connected cube. The number of lists with (D2) is at most $e^{30a}$ for large $R$. Indeed the number $j$ of components is at most $a/\log R$. Order their roots from the boundary strip in any fixed total order. The choices are bounded by $(1000 R^3)^j$ even allowing roots throughout the cube. Sum over compositions of $a$ and use at most $48^{2l}$ animals for each size $l$ with a specified root.

For this list and sign, in the **original** spins flip the prescribed set of wrong residual sites inside $B_r$. Every internal edge changed is a residual edge, and was broken before the flip. There are exactly $a$ of them. The boundary cost is at most $6(v_r-v_{r-1})\le a/2$. The map on the original spins is injective at fixed list and sign and has log weight gain at least $\beta a$. By the finite-volume Gibbs kernel the probability of the specified event is at most $e^{-\beta a}$. This argument does not require the new residual field to be the flipped one. In particular no assumption is made about detachment of new finite bubbles. Sum over signs, lists, $a\ge R/20$ and radii. This proves (D1), enlarging the leading constant for bounded $R$.

## 3. How to obtain a clear slab from mean spins

Let $m=\pi^+(\sigma_0)$ and put $d_s(v)=m-s\mu(\sigma_v)\ge0$. For any $l\ge1$,
$$
 \Pr_\mu(\alpha_v\ne s)\le Ce^{-cl}
                 +\tfrac12\sum_{u\in v+B_{4l}(0)} d_s(u).          \tag{D4}
$$
Couple $\mu$ monotonically to the homogeneous phase of sign $s$. That phase has residual spins identically $s$, as obtained by the finite plus or minus boxes in [§8](lowT.md). Flipping the finite bubbles enclosing $v$ of size at most $l$ is a local test on the cube shown. The root count, one layer of neighbouring faces and the bounding box for a filling suffice. Omitting larger bubbles in either law costs $Ce^{-cl}$ by the uniform Peierls bound.

In particular suppose $R\to\infty$ and the sum of $d_s$ in $B_{2R}$ is $O(R^2)$. Then (D4) with $l=\lceil C_1\log R\rceil$ for large $C_1$, Markov's inequality and (D1) give
$$
 \Pr\{\alpha\ne s\text{ somewhere in }B_{\lfloor R/3\rfloor}\}
          \le C (1+\log R)^3/R .                                  \tag{D5}
$$
The estimate is uniform for any family with the same constant in the deficit bound. A fixed number of translated cubes proves the same conclusion on a larger region with a fixed relative buffer. No assertion about the physical spins being constant is needed.
