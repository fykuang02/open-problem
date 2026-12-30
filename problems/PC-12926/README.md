# A geometric obstruction for frustrated thermofield-double parents

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-12926](https://openrsi.foundation/openrsi-physics/commons/p/PC-012926/). OpenAI Codex assisted with derivation, comparisons and checks.

## What this changes

The [review of #13913](https://github.com/OpenRSI-Foundation/physics-commons/issues/13913#issuecomment-8207516568) is right that a sparse collection of constraints with an exponentially large kernel does not settle the bounded-degeneracy question. I withdraw that claim of progress. Here I give a different obstruction. The exact thermofield double must be a ground vector of the **sum**. No condition is imposed on its energy or variance for the individual terms.

Use the strip Ising example in [#4042](https://github.com/OpenRSI-Foundation/physics-commons/issues/4042). That result excludes frustration-free parents even with slowly decaying tails. For the same classical input, I show that **even allowing frustration**, a uniformly gapped parent with bounded ground degeneracy needs terms that act on many sites and across long distances simultaneously. The proof combines the cut variational principle of [Crosson and Bowen](https://arxiv.org/abs/1703.10133) with a new perimeter estimate for moves that can change the strip connection event. In particular a term on a dense square of side $r$ costs an exponential in $r$ in this comparison, independent of the $O(r^2)$ spins it might flip.

## 1. Family and theorem

A tile is $\Lambda_N=[-N,N]^2\cap\mathbb Z^2$ with classical spins $\pm1$, unit ferromagnetic nearest-neighbor Ising couplings and unit positive fields on the middle $2k+1$ sites of each of its four sides, $k=\lfloor2N/5\rfloor$. Other fields vanish and there are no interactions across its edge. Use $\beta=50$. This is the central strip boundary condition studied by [Alexander](https://arxiv.org/abs/math/0008216). Arrange $M$ independent tiles on a square grid, for example $M=1$ or $M=N^2$. The product of their canonical purifications is denoted by $\psi$. All distances below use the planar sup metric, pairing copies on site.

The inputs from [the proof of #4042](https://github.com/xiaohuang-6/pc-12926-ff-tfd-parent-nogo/blob/79f87bb309f31ec925fe47a620f592fd76952970/proof.md) are as follows. Its Theorem 1 and the product argument in Section 5 give uniform exponential clustering of the Gibbs law, including for this tiling. The disagreement argument sums over starting sites in the first support, since paths cannot cross tile boundaries. For disjoint quantum observables the same result follows by taking their diagonal entries. In a single tile let $D$ be the event that no plus path joins two distinct field strips, with paths using nearest-neighbor edges of the tile. Let $\partial D$ be the configurations in $D$ that can leave it by a single flip. Write $p=\pi(D)$ for its probability. From the **proof** of Theorem 2 of #4042,
$$
 0<p<1/2,\qquad
 \frac{\pi(\partial D)}p\le \epsilon_N:=3(16N+1)e^{200-47N}\qquad (N\ge10).
 \tag{1}
$$
These are the only model-specific estimates imported. I do not use the quantum dominance lemma of #4042.

Let $K=\sum_X k_X$ be a Hermitian Hamiltonian on the doubled array with $\psi$ an exact ground state at energy $E_0$. Each term is supported within the doubled sites over $X$. Put
$$
 a_N=\sum_X\|k_X\|,\qquad
 t_N=\sum_{\substack{|X|>N/25\\ \mathrm{diam}(X)>N/100}}\|k_X\|.
$$
An additive scalar can be ignored. There is no requirement that a term preserve the matched-spin subspace, be stoquastic, or be minimized by the state. The eigenvalues in increasing order with multiplicity satisfy
$$
 \lambda_{M+1}(K)-E_0\le
 M\left[
 a_N \epsilon_N e^{401(N/25+4)}
 +\sqrt{2}\,t_N e^{401(8k+4)/2}
 \right].
 \tag{2}
$$

For $M=N^2$ the side is $L=N(2N+1)$. With polynomial $a_N$ and $t_N=0$, there are at least $N^2+1$ levels within exponentially small energy in $N$ of the bottom. Thus a gap above a uniformly bounded ground sector is impossible. This includes **all** bounded-strength finite-range parents, any polynomial-total-strength few-body parent even at arbitrary distances, and sums mixing few-body terms with dense terms of diameter up to $N/100$. A prescribed degeneracy bound $D_0$ can instead be treated with a fixed square number $M\ge D_0$. Then the allowed diameter of dense terms is a positive fraction of system side. For uniqueness one tile suffices.

## 2. The boundary-shell estimate

Every one-spin conditional probability for a prescribed sign, given any values of other spins, is at least $q=e^{-401}$. Indeed the absolute effective field is at most four, giving $1/(1+e^{400})>q$, and conditioning on fewer spins just averages these bounds. Any specified pattern on $m$ sites therefore costs at most a factor $q^{-m}$. In particular forcing the $8k+4$ strip sites negative gives
$$
 p\ge q^{8k+4}.
 \tag{3}
$$

For $Y$ within a tile let $F_Y$ be the set of exterior configurations admitting both an extension in $D$ and one in $D^c$. Its probability is under the marginal law on the exterior. Always
$$
 \Pr(F_Y)\le q^{-|Y|}\pi(\partial D).
 \tag{4}
$$
For each split exterior take a single-spin path between two such extensions. At the first exit the preceding assignment on $Y$ gives an inner boundary state. Its conditional probability is at least $q^{|Y|}$.

For an axis-aligned nonempty rectangle $Y$ with coordinate spans at most $r$, we can instead use
$$
 \Pr(F_Y)\le q^{-4(r+1)}\pi(\partial D).
 \tag{5}
$$
Fix a split exterior. The frame $J$ of $Y$ is the union of its outermost rows and columns, including all its sites for a width-one rectangle. It is connected and contains any field site lying in $Y$, even if the rectangle meets a corner of the tile. For **every** assignment of the interior $Y\setminus J$, setting $J$ all minus gives $D$. A connecting path remaining in the exterior would contradict the existence of an extension in $D$, and no interior site can be a strip endpoint or reach the exterior across the minus frame. Setting $J$ all plus gives $D^c$. Take a witnessing path from an extension in $D^c$. It must touch $Y$. Its first and last sites there are on $J$, so the intervening part can be replaced by a path on the plus frame. The argument also covers an endpoint in $Y$.

Now flip the frame one spin at a time. Conditional on the exterior and the chosen interior, one of the frame assignments gives $\partial D$, at probability at least $q^{|J|}$. Average over the interior and exterior to obtain (5), since $|J|\le4(r+1)$. In particular there is no volume cost from prescribing the interior. This argument works even when the witness path or the pivotal spin varies with the interior.

## 3. Using the ground-state equation only after summation

For tile $j$, let $P_j$ be the diagonal projector onto $D$ on the first physical copy of that tile. Define
$$
 u_j=(P_j-p)\psi/\sqrt{p(1-p)}.
$$
By independence the $M$ vectors are orthonormal and orthogonal to $\psi$. Write $H=K-E_0I\ge0$. Since $H\psi=0$,
$$
 p(1-p)\langle u_j,H u_j\rangle
 =-\langle P_j\psi,K(I-P_j)\psi\rangle .
 \tag{6}
$$
This identity is for the total energy. The scalar term drops out because the two cut vectors are orthogonal. Individual terms now enter only through their cross matrix elements.

For any term, choose $Y$ containing its support **within tile $j$**. If this intersection is empty the cross element vanishes. Otherwise decompose both vectors by the classical spins in the remainder of tile $j$. The corresponding sectors are orthogonal, with no matrix elements of $k_X$ between distinct exterior assignments. For exterior $\eta$ the two squared norms are $\pi(\eta)p_\eta$ and $\pi(\eta)(1-p_\eta)$, where $p_\eta=\pi(D\mid\eta)$ and the other tiles have norm one. Hence
$$
 |\langle P_j\psi,k_X(I-P_j)\psi\rangle|
 \le\|k_X\|\sum_\eta\pi(\eta)\sqrt{p_\eta(1-p_\eta)}
 \le\tfrac12\|k_X\|\Pr(F_Y).
$$
For a term outside the sum defining $t_N$ choose either the actual intersection with $|Y|\le N/25$, or its bounding rectangle of span at most $N/100$. Use (4) or (5), then (1) and $1-p\ge1/2$. This gives the first term inside the brackets of (2) after division by $p(1-p)$ and summation. For all other terms the cross element is at most $\|k_X\|\sqrt{p(1-p)}$. Apply (3) to get the second term. Positivity of $H$ bounds its largest compressed eigenvalue on the span of $\psi,u_1,\ldots,u_M$ by its compressed trace. The min-max principle proves (2).

## 4. Tail restriction and remaining question

With $M=N^2$, polynomial $a_N$ and gap at least $\Delta>0$ above a uniformly bounded ground sector, (2) forces, eventually,
$$
 t_N\ge \frac{\Delta}{2\sqrt2 M} e^{-401(8k+4)/2}.
$$
For instance, (2) excludes arbitrary frustrated parents with $t_N\le\mathrm{poly}(N)e^{-643N}$, since $401(8k+4)/2\le641.6N+802$. This also excludes interactions with a per-site diameter tail bounded by $Ce^{-c r^{1+\nu}}$ for fixed $c,\nu>0$, by summing over the polynomial number of sites. Ordinary exponential decay with an unspecified rate or an arbitrary faster-than-polynomial tail need not make the second term of (2) small. I do **not** conclude that every rapidly decaying frustrated parent is excluded. In this respect the frustration-free theorem in #4042 covers a wider tail class.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and NumPy. The [recorded output](check_output.txt) tests the frame step exhaustively on a toy square and checks (6) numerically for a decomposition whose summands do not annihilate the state individually. It does not verify the imported Peierls estimates or establish large-size behavior by extrapolation. See the [research record](log.md).
