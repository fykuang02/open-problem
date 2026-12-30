# Recovering the exterior estimate from spin kernels alone

This is a second route to [(P)](slab.md). It avoids all energy-dimension, thermal and energy-prediction assertions in the Goel preprints. It still uses unrefereed **spin** results listed below. The conclusion is stronger than the sufficiency condition (P). The proof does not identify a field in a conformal spectrum.

## 1. Inputs and conclusions

Use the notation of [the bubble bound](bubble.md), $Q_s=[-s,s]^3\cap\mathbb Z^3$ and $O_s=\{x:\|x\|_\infty\ge s\}$. We use the spin scale estimates (2) there, Griffiths, spin Wick domination, lattice reflection positivity and the analytic interpolation result [W, Lemma 4.2(b)](https://github.com/wwwbxy123/physics-commons-solutions/blob/fb54f634ea744f66d525a4c361557495300e6956/pc-90688/proof.md).

The additional inputs are the following parts of [Huang 2612.02399v2](https://hexagonmath.org/pdf/2612.02399v2).

* **Spin convergence.** In the notation of [(1.1) and the opening of Theorem 1.1](https://hexagonmath.org/pdf/2612.02399v2#page=4), $X_r(f)=s_r^{-1}\sum_x f(x/r)\sigma_x$ converges jointly on Schwartz tests, including second moments. Here $s_r^2$ is the variance of the same unnormalized sum for $f(x)=e^{-\|x\|_2^2}$. Only dyadic $r$ are used.
* **Odds bounds.** The assignment density of an interior set given an exterior is bounded relative to its marginal for a fixed positive relative gap. The absolute log density ratio for a singleton at the center is at most $C\sqrt{g(r)}$ at separation $r$. See [Corollary 14.10, (14.21)](https://hexagonmath.org/pdf/2612.02399v2#page=78) with the cube-average comparison [(3.9)](https://hexagonmath.org/pdf/2612.02399v2#page=21). For the singleton use the first line with inner radius one. For the annular comparison use the final bounded-diameter, positive-gap statement of that corollary, valid also for infinite sets. The annulus ratio $2/(3/2)$ need not meet the large-ratio requirement of the first line.
* **Strong kernel convergence at one ratio.** Use [Theorem 16.5, (16.16)](https://hexagonmath.org/pdf/2612.02399v2#page=98) at radii $3r/2,2r$, including measurability of the limiting centered density kernel on arbitrarily thin collars in the two open regions. Its exact role in §2 is a uniform approximation by finite sums of products of bounded cylinder functions.

Write $M(s)=\|\mathbb E[\varepsilon_0\mid\sigma_{O_s}]\|_\infty$. Under these inputs there exist $D\in(2,12/5)$ and $C<\infty$ such that for $4\le s\le R$,
$$
 M(s)\le C (R/s)^D\sqrt{h(R)}.                                  \tag{1}
$$
In particular (P) holds at **all large radii**, even with bounded $K_R$. For spins the odds estimate gives $C\sqrt{g(s)}$ immediately, since the two marginal probabilities are $1/2$, and (2) of the bubble bound compares spin scales. In the energy case replace $s$ by $s+1$ to match the complement convention in (P), using monotonicity of $M$ at $s=R$. Bounded smaller radii follow from $h(R)\gtrsim R^{-4}$. We obtain the full conclusion of [the rotation theorem](rotation.md) under the listed spin inputs. In particular no universal numerical margin below two for an energy dimension is used.

## 2. An asymptotically compact sequence of conditional expectations

For integers $j\ge3$ let $r_j=2^j$ and
$$
 A_j=\{x:r_j\le|x|\le3r_j/2\},\qquad
 f_j=\mathbb E[\varepsilon_0\mid\sigma_{A_j}],\qquad a_j=\|f_j\|_2.
$$
The Gibbs property on the finite inside of the shell gives $f_j=\mathbb E[\varepsilon_0\mid\sigma_{O_{r_j}}]$. Thus $a_j$ is nonincreasing. For the two centers $0,2r_je_1$ condition off the interiors of their disjoint cubes of radius $r_j-1$. The interiors are nonadjacent. The two conditional means are copies of $f_j$ and the fields are conditionally independent. Hence the bubble bound gives
$$
 a_j\ge\sqrt{h(2r_j)}\ge c r_j^{-2}.                            \tag{2}
$$
By the odds bound, conditioning $f_j$ on $O_{2r_j}$ has essential supremum at most $C\mathbb E |f_j|$, so $M(2r_j)\le C a_j$.

Let $\mathcal H_j$ be the real $L^2$ space of the marginal law on $A_j$. Define $T_j:\mathcal H_j\to\mathcal H_{j+1}$ by prediction on $A_{j+1}$ minus the original mean. It is a contraction and
$$
 f_{j+1}=T_j f_j .                                               \tag{3}
$$
Indeed $f_j$ also conditions on the whole exterior, which contains $A_{j+1}$. A kernel for $T_j$ in the two marginal laws is the joint density minus one. This equals the centered kernel for $Q_{3r_j/2}$ against $O_{2r_j}$, as a function on those larger sets. To see this, condition the inside of the first box on its outermost layer, separating it from the second set. In the other direction the innermost layer of the exterior separates its further spins from the box. Both layers lie in the annuli. These finite-domain Markov statements identify the density on cylinder tests, hence almost surely.

Let $\mathcal H$ be $L^2$ of the limiting spin field restricted to the open annulus $U=\{x:1<|x|<3/2\}$ in the maximum norm. Bounded continuous functions of finitely many smooth compact tests in $U$ form a dense linear class, called cylinders. Write $C_j$ for the same formula as a cylinder $C$ but evaluated on $X_{r_j}$. For fixed cylinders, inner products converge. Use any countable linear generating family dense in $\mathcal H$ (a countable rational span suffices). We may enlarge this family countably throughout.

There is a Hilbert–Schmidt operator $T$ on $\mathcal H$ with the following approximation property. For any $\epsilon>0$ there is a finite sum of cylinder products $D(u,v)=\sum_\nu B_\nu(u)C_\nu(v)$ such that
$$
 \|T-D\|_{\rm HS}<\epsilon,\qquad
 \limsup_{j\to\infty}\|T_j-D_{j,j+1}\|_{\rm HS}<\epsilon,       \tag{4}
$$
where $D_{j,j+1}$ uses $B_{\nu,j}$ at the input and $C_{\nu,j+1}$ at the output. Identify the kernel and its integral operator here. Indeed (16.16) gives exactly this approximation in the product of independent marginal laws, initially using scale $r_j$ on both sides. The limiting kernel can be approximated with input tests in $U$ and output tests in $2U$ by the collar measurability. For an output test supported in $2U$ use
$$
 X_{r_j}(f)= (s_{2r_j}/s_{r_j}) X_{2r_j}\big(f(2\,\cdot)\big).
$$
The scalar ratio tends to a positive finite constant by second-moment convergence applied to the Gaussian at twice the length scale and $s_r\asymp r^3\sqrt{g(r)}$. This comparability follows by restricting both summed sites to $Q_r$ for the lower bound. For the upper bound use the Gaussian convolution bound $Cr^3e^{-c\|z\|_2^2/r^2}$ on the sum of paired weights at separation $z$ and sum (2) of the bubble bound over shells. Joint convergence and bounded continuous tests allow the ratio to be replaced by its limit in $L^2$. This identifies the output law with the same annular law in the new units, and gives (4). No symmetry or self-adjointness of $T$ is asserted.

We record a consequence for varying spaces. Along any $j_i\to\infty$, a sequence $u_i\in\mathcal H_{j_i}$ of uniformly bounded norms has a subsequence converging weakly on cylinders to some $u\in\mathcal H$. Use a diagonal extraction on a countable dense family and extend by the uniform bound and convergence of norms of differences of cylinders. Along that subsequence $T_{j_i}u_i$ converges **strongly** to $Tu$, meaning it can be approximated in norm, uniformly in the limit superior, by the evaluations at $j_i+1$ of cylinders approximating $Tu$. For finite sums in (4) the assertion follows by convergence of scalar products, and the errors are controlled by $\epsilon\sup_i\|u_i\|$ in operator norm. In particular norms converge. These statements apply simultaneously to countably many fixed integer shifts by subsequence extraction.

## 3. A bound on the gaps between records

Choose $D\in(2,12/5)$ so that $q=2^{-D}$ is not the modulus of any nonzero spectral value of the complexification of $T$. Such a choice is possible by compactness. Set $b_j=q^{-j}a_j$ and call $j$ a record if $b_j=\max_{3\le i\le j} b_i$. By (2), $b_j\to\infty$. Consider any sequence of records $j\to\infty$. For fixed $m\ge0$,
$$
 \|f_{j-m}/a_j\|_2\le q^{-m},\qquad \|f_{j+m}/a_j\|_2\le1.
$$
The convergence assertion of §2 and (3) give, on a subsequence, a two-sided orbit $u_t\in\mathcal H$, $t\in\mathbb Z$, with
$$
 u_{t+1}=Tu_t,\qquad \|u_0\|=1,\qquad \|u_{-m}\|\le q^{-m}.
$$
Each convergence is strong since the vector at every fixed index is the image of the preceding weakly convergent vector. This prevents loss of norm at zero.

For completeness take the Riesz projection $\Pi$ of $T$ onto the finite sum of generalized eigenspaces of modulus greater than $q$. The complementary restriction has spectral radius strictly below $q$. By the spectral radius formula, for some $\eta>0$ and finite $C$,
$$
 \|(I-\Pi)T^m\|\le C(q-\eta)^m,\qquad
 \|(T|_{\operatorname{ran}\Pi})^{-m}\|\le C(q+\eta)^{-m}
$$
when the second space is nonzero. Hence $(I-\Pi)u_0=(I-\Pi)T^m u_{-m}\to0$. The finite-dimensional space is necessarily nonzero and contains $u_0$. Choose a fixed $L\ge1$ so large that $C^{-1}(q+\eta)^L>2q^L$. Every such limit orbit then satisfies $\|u_L\|>2q^L$. It follows that every sufficiently large record has $b_{j+L}>b_j$, since a sequence violating this has a subsequence giving a contradictory orbit.

Thus there is another record within $L$ steps of every sufficiently large record. For any large $k$ take the latest record $j\le k$, so $k-j<L$. Monotonicity gives $a_k\ge a_{j+L}>q^L a_j$, whence $b_k\ge q^L b_j$. Absorbing the finite initial segment proves
$$
 a_i\le C 2^{D(j-i)} a_j\qquad(3\le i\le j).                  \tag{5}
$$
Consequently $M(s)\le C(r_j/s)^D a_j$ for $4\le s\le r_j$, by using $M(2r_i)\le C a_i$ at a comparable smaller dyadic radius. At bounded $s$ use (2). For any fixed $c>0$ we therefore have $M(\lfloor c r_j\rfloor)\le C_c a_j$ for large $j$.

## 4. A half-space detects the annular state

We now prove
$$
 a_j\le C\sqrt{h(r_j)} .                                       \tag{6}
$$
Suppose otherwise. On a sequence $r=r_j\to\infty$ let $\sqrt{h(r)}/a_j\to0$. Since $a_{j-1}/a_j$ is bounded by (5), (3) and §2 give a subsequence on which $f_j/a_j$ converges strongly on annular cylinders to a vector $u$ of norm one.

For each fixed $k\ge1$ consider the normalized lattice function
$$
 L_j(x_0,\ldots,x_k)=
 \frac{\langle\varepsilon_{x_0}\sigma_{x_1}\cdots\sigma_{x_k}\rangle}
      {a_j g(r)^{k/2}} .
$$
It has analytic charts of uniformly bounded size on every compact set of separated real configurations at mesh $1/r$. In detail, any list containing one or two energy marks and any fixed number of spins, separated by $c r$, is bounded after division by $a_j$ per energy and $\sqrt{g(r)}$ per spin. Condition off disjoint cubes of sufficiently small radius proportional to $r$. For an energy use §3, and for a spin use the singleton odds estimate and spin scale comparison. To verify the cut condition of W, Lemma 4.2(b), shift the two lists towards the mirror and pair each with its reflection as in [the chart argument](rotation.md#1-uniform-analytic-charts). The reflected lists are still separated and the squared norms use at most two energy marks. This gives the uniform charts, with rounded values differing from chart values by $O(1/r)$ on smaller neighborhoods.

For $x_0=0$ and $x_i/r$ in compact separated sets with first coordinates above $1$, reflection in the plane at $r/2$ gives
$$
 |L_j(0,x_1,\ldots,x_k)|\le C\sqrt{h(r)}/a_j.
$$
Indeed the energy norm is $\sqrt{h(r)}$ and all sites in the doubled spin list are separated by a constant times $r$, so Wick domination bounds the other norm by $C g(r)^{k/2}$. This proves convergence to zero on an open set. It extends to every compact subset of the connected configuration space of $k$ distinct points avoiding the origin. To justify this, restrict the charts to first point zero. On a countable cover by smaller balls any subsequence has a further subsequence converging locally by normal families. On real overlaps the limits agree by the mesh approximation. The limiting real analytic function vanishes on the given open set and hence everywhere. The space is connected because one can move one point at a time through the complement of finitely many sites, using auxiliary sites if necessary. The same subsequence argument gives uniform convergence on compact subsets.

In particular for smooth tests $F_1,\ldots,F_k$ supported in $U$,
$$
 \lim_{j\to\infty}
 \mathbb E\!\left[(f_j/a_j)\prod_{i=1}^k X_r(F_i)\right]=0.    \tag{7}
$$
For tuples at mutual distance at least $\rho r$, $\rho>0$ fixed, this follows from the uniform convergence just proved, using $s_r\asymp r^3\sqrt{g(r)}$ and the defining projection of $f_j$. For the remaining tuples, apply Cauchy–Schwarz with $\|f_j/a_j\|_2=1$. The $L^2$ norm of the part of the product supported on tuples with a close pair goes to zero uniformly in the limit $r\to\infty$, then $\rho\downarrow0$. To see this, expand its square, using absolute test weights and Wick domination on $2k$ labelled sites, including repeats. For each pairing the integrand relative to counting measure scaled by $r^{-3}$ per site is bounded up to a constant by
$$
 \prod_{\{b,c\}}\max(1,r/(1\vee|x_b-x_c|))^2 .
$$
This has bounded $L^{5/4}$ norm on the fixed support by the disjoint pairing and $5/2<3$. The scaled measure of tuples with a close pair is $O_k((\rho+1/r)^3)$. Hölder proves the assertion.

The field polynomials in (7), including constants, are dense in $\mathcal H$. For any fixed finite set of tests, linear combinations have uniformly bounded subgaussian tails by Wick domination applied with absolute weights and the spin scale estimates. This passes to their limit. The exponentials of imaginary linear combinations can thus be approximated in $L^2$ by their Taylor polynomials. Their span is dense by uniqueness of finite-dimensional characteristic functions and generation of the annular sigma field. Also polynomial tests may be used in the strong convergence of §2 by truncation, since all fixed moments are uniformly bounded. Since $f_j$ is centered, (7) would make $u$ orthogonal to this dense class, contradicting $\|u\|=1$. This proves (6).

## 5. Conclusion

For arbitrary $R$ take the first dyadic $r_j\ge R$. By §3 and (6),
$$
 M(s)\le C (r_j/s)^D a_j
       \le C' (R/s)^D\sqrt{h(r_j)}
       \le C' (R/s)^D\sqrt{h(R)}
$$
for $4\le s\le R$, using the axial monotonicity of $h$. This proves (1). Conversely conditional independence as in (2) bounds $\sqrt{h(2s)}$ by the $L^2$ prediction at radius $s$. Thus the argument also gives a uniform reverse scale bound for the energy pair, with a constant times $(R/s)^{2D}$, by applying (1) at $\lfloor s/2\rfloor$ and using monotonicity.

The implication uses the three specified spin inputs. In particular, convergence of finitely many spin correlations alone would not supply (4). We have not independently audited the entire spin construction asserted in the preprint.
