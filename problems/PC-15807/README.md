# PC-15807 · A sharp gap threshold at every square injectivity length

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015807/) · [Cirac, Garre-Rubio and Pérez-García, Question 1](https://arxiv.org/pdf/1903.09439#page=10)

I give a family with physical dimension **16** and virtual dimension $2^r$ for every prescribed integer $r\ge1$. Its first injective square has side $r$. The exact answer for the minimum working side of the canonical parent in the question is
$$
 n_*=\begin{cases}
 r+1,&\cosh(2J)<1+\sqrt2,\\
 \infty,&\cosh(2J)\ge1+\sqrt2,
 \end{cases}\qquad 0\le J<\infty .
$$
All fixed sides $n\ge r+1$ have a unique ground state for sufficiently large tori, including on the gapless side. In fact their gaps are comparable, up to size-independent factors, to the single-spin heat-bath gap of an ordinary square Ising model of side $L/\gcd(L,r)$ and coupling $K=\tfrac12\log\cosh(2J)$.

[Denis Titov, #8578](https://github.com/OpenRSI-Foundation/physics-commons/issues/8578) gives a general obstruction and an [injective range reduction in Sections 4–6](https://github.com/DTitovAI/physics-commons-research/blob/b65f9061418493392362b8b1ac13cef8352cf5dd/pc-15807-square-parent-range/proof.md). Here the reduction becomes an exact classification for an explicit family. Related methods include [Kastoryano, Section 4](https://arxiv.org/abs/2609.27993) on Ising PEPS and [Daegeon Kang, Section 3](https://raw.githubusercontent.com/d3741141-arch/m7-peps-gap-bounds/76ce65d692310e4f84e369baed511174b8ff6e61/paper/manuscript.pdf) on high-temperature bounds for edge interactions. The construction below uses a four-spin weight, a delay in both directions and a two-sided comparison through an auxiliary spin layer. It does not classify general normal tensors.

## 1. A single-site tensor

Each virtual index is a word of $r$ signs. In the horizontal direction the allowed transitions from left to right are
$$
 (u_1,\ldots,u_r)\longrightarrow(u_2,\ldots,u_r,v).
$$
Record $(u_1,v)$ in the physical symbol. Do the same independently from bottom to top. If the resulting four physical signs form $x$, the tensor entry for this symbol is
$$
 W(x)=\sqrt{2\cosh(J\textstyle\sum_{i=1}^4 x_i)}.
$$
All other entries vanish. Use the usual matching of neighbouring virtual words. The weights are strictly positive.

To describe a row of an open square of side $n$, write a string $u_1,\ldots,u_{n+r}$. The exterior words are its first and last $r$ signs, and the physical pairs are $(u_i,u_{i+r})$ for $1\le i\le n$. The same description holds for columns. For $n\le r$, any assignment of the physical signs can be realized by a string and fixed endpoints determine all recorded signs. Hence the image is the full physical space. When $n<r$, some boundary words are incompatible, so injectivity fails.

For $n\ge r$, every boundary word choice is admissible and recoverable from physical signs. Its image column is a weighted sum over precisely the free internal signs. Different boundary choices give disjoint supports, proving injectivity. In particular the canonical term is zero at $n=r$. On a large torus the string rule says exactly that the second sign of each pair agrees with the first sign $r$ steps ahead along the same axis. The virtual history is unique for each matching assignment.

## 2. Canonical projectors and one-edge updates

Use the graph connecting sites at displacement $r$ along each positive axis. For fixed $n>r$ take $L>2(n+r)$ to avoid accidental identifications. A physical sign at a site is a half-edge sign of this graph. Inside an $n$-square the internal matched edges are exactly the pairs whose two endpoints are inside. Every other sign of the patch is an independent boundary label. At fixed boundary labels the image is one line, with amplitudes $\prod_v W(x_v)$ over internal matchings.

For an edge $e$ define $Q_e$ on its endpoints as the bad projector for just that edge. At fixed values of the other six signs its good line on the two facing registers has entries proportional to
$$
 \sum_{t=\pm1} W(x_v(t))W(x_{v'}(t))\,|t,t\rangle ,
$$
where $t$ fills the facing position at both sites. Consider $\mathcal K=\sum_e Q_e$. On every patch, the kernel of the internal sum of $Q_e$ is exactly the stated image. Indeed a common zero vector vanishes on mismatches, and single-edge flips fix the amplitude ratios to be those of the product of weights. These flips connect all internal assignments at fixed exterior labels. The same argument globally gives a unique ground state, the torus PEPS.

Let $s=2n(n-r)$ count internal edges and $\mu>0$ be the first positive eigenvalue of the fixed internal sum on one square. Thus that sum lies between $\mu$ and $s$ times the bad square projector in operator order. Each torus edge occurs in $n(n-r)$ squares, giving
$$
 \mu H_L(A,n)\le n(n-r)\mathcal K\le s H_L(A,n).
$$
The comparison is uniform in $L$ at each fixed $n,r,J$.

The mismatch sectors are invariant under every $Q_e$, which leaves all other registers fixed. A sector with a mismatch has energy at least one. In the matched sector, label an assignment by the edge spins $\tau$ and define
$$
 \nu(\tau)\ \propto\ \prod_v 2\cosh\left(J\sum_{e\ni v}\tau_e\right).
$$
Under the unitary $f\mapsto\sum_\tau\sqrt{\nu(\tau)} f(\tau)|\tau\rangle$ from $L^2(\nu)$, conditional expectation resampling $\tau_e$ is the good projection $I-Q_e$ by the displayed line formula. Therefore the gap of $\mathcal K$ equals the heat-bath gap $\gamma_\tau$ with rate one at each edge. This gap is at most one by testing a function of just one spin.

## 3. Passing through an auxiliary layer

Introduce site spins $\sigma$ with joint law
$$
 \pi(\sigma,\tau)\ \propto\
 \exp\left(J\sum_{e=vv'}\tau_e(\sigma_v+\sigma_{v'})\right).
$$
The edge marginal is $\nu$. Summing over $\tau_e$ gives factors $2\exp(K(1+\sigma_v\sigma_{v'}))$ with $K$ as above. The site marginal is therefore ordinary ferromagnetic Ising on the displacement graph.

Here is the uniform dynamical comparison. Let $U$ be either layer and $V$ the other. Write $\gamma_U$ for the single-coordinate heat-bath gap of the $U$ marginal, and $\gamma$ for the joint-law single-coordinate gap. For each law the Dirichlet form is the sum of expected conditional variances at single coordinates. Testing only functions of $U$ and using that additional conditioning decreases expected variance gives $\gamma\le\gamma_U$.

Conversely, decompose the joint variance into the conditional part given $U$ and the variance of $g(U)=\mathbb E[f\mid U]$. The first part is bounded by the single-site costs on $V$ by conditional independence and product variance tensorization. Bound the second by $1/\gamma_U$ times the marginal Dirichlet form of $g$. For a coordinate $i$ of $U$, let $B_i$ consist of $i$ and its neighbours in $V$. Then
$$
 \mathbb E\operatorname{Var}(g\mid U_{\ne i})
 \le \mathbb E\operatorname{Var}(f\mid B_i^c).
$$
Indeed at fixed $U_{\ne i}$ the variables in $V$ outside $B_i$ have a common law independent of $U_i$ and its neighbours. Apply Jensen to the average over these outside variables, then use total variance inside the block. Each block has at most five binary coordinates, with finitely many possible conditional Gibbs laws at fixed $J$. All are strictly positive. The conditional block variance is thus bounded by a uniform constant times the sum of the within-block single-coordinate costs by finite-state irreducibility. Overlap multiplicities are bounded by four. Since $\gamma_U\le1$, this proves $\gamma\ge c_J\gamma_U$. Applying the comparison to both layers gives $\gamma_\tau\asymp_J\gamma_\sigma$.

## 4. The exact boundary

The displacement graph is a disjoint union of $\gcd(L,r)^2$ square tori of side $m=L/\gcd(L,r)$, by stepping through the residue classes in each coordinate. Product dynamics has the common component gap by variance tensorization and single-component tests. In particular $m\to\infty$ even along nonmultiples of $r$.

Below $K_c=\tfrac12\log(1+\sqrt2)$ the two-dimensional periodic Ising heat-bath gap is bounded below uniformly, by the strong-mixing results recalled in [Lubetzky and Sly, Section 1.1](https://arxiv.org/pdf/1001.1613#page=5) and [their periodic gap comparison, Theorem 4](https://arxiv.org/pdf/0909.4320#page=4). At and above $K_c$ use the magnetization test. At criticality the free square has two-point correlation at least $c m^{-1/4}$ for central sites by the FK connection estimate [Lubetzky and Sly, (4.1)](https://arxiv.org/pdf/1001.1613#page=20) and the zero-field spin-cluster correspondence. Adding periodic bonds and raising $K$ can only increase these correlations by ferromagnetic monotonicity. Thus the central half-square magnetization has variance at least $c' m^{15/4}$ by spin reversal symmetry, while its rate-one Dirichlet cost is at most $m^2$. The resulting gap is at most $C m^{-7/4}$. This proves the threshold and the stated least side.

[Checks](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with the standard library.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
