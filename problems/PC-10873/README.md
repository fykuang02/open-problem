# Moving shared powers in Heisenberg correlation inequalities

Partial result for [PC-10873](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10873). Let $X_e=s_u\cdot s_v$ for a pair $e=uv$ of distinct sites, with unit three-component spins. Use zero field and density proportional to $\exp(\sum_e J_e X_e)$ for any finite nonnegative couplings. We combine parallel interactions into one. A measured pair may have coupling zero. Write $X^p=\prod_e X_e^{p_e}$ for nonnegative integer exponents. We ask when
$$
 \langle X^{p+q}\rangle\ \ge\ \langle X^p\rangle\langle X^q\rangle .
 \tag{1}
$$

## 1. Results and prior work

Here is an example in exactly the free-boundary lattice model. Take **any** $2\times n$ rectangular grid, $n\ge2$, all nearest-neighbor couplings equal to $K$. Test products on arbitrary subsets of the perimeter edges, so the two rails and the two end rungs can all be used. The two sets may overlap in arbitrary patterns.

* With no repetitions within either product, (1) holds simultaneously at **every** $K\ge12$, independently of $n$. More generally allow up to $m$ repetitions per edge in each product when $e^K>72(3K+4m+2)^2$.
* At **all** $K\ge0$, allow unlimited powers provided each edge used by both products has even multiplicity in each. The other powers can be odd. This also holds for a single shared edge with odd powers in both if all other powers are even.

The graph theorem below includes cycles, ladders, and many combinations. It gives a reduction from overlapping unshifted powers to disjoint tests. The single-edge reduction itself applies on arbitrary finite graphs.

**Inputs.** [Zhang, #774, Theorem B](https://github.com/OpenRSI-Foundation/physics-commons/issues/774) gives (1) for disjoint powers on a common simple cycle in each shared nontrivial block of a graph without a $K_4$ minor. See the [fixed paper](https://github.com/powerofjinbo/rotor-series-parallel/blob/de7de5e5f9599f33ade7e65949206d4a1f9158b6/paper.pdf). Its allowance of shared powers in **shifted** variables does not directly apply to the powers here. For disjoint powers on cycles and cactus graphs there is also [#371](https://github.com/OpenRSI-Foundation/physics-commons/issues/371). Compare [Tomar](https://hexagonmath.org/pdf/2611.01234v2) on two individual bond observables and [Herbst](https://arxiv.org/abs/2209.11850) at zero coupling.

[Titov, #3924](https://github.com/OpenRSI-Foundation/physics-commons/issues/3924) gives a low-temperature threshold on each fixed graph uniformly over powers. [#3957](https://github.com/OpenRSI-Foundation/physics-commons/issues/3957) concerns four-component spins and gives, in particular, a result on a forest of spin pairs. See also the [high-temperature theorem #1024](https://github.com/OpenRSI-Foundation/physics-commons/issues/1024). My low-temperature result trades generality in the graph and powers for a local, explicit threshold independent of total volume. The even-overlap reduction needs no small or large coupling hypothesis.

### Graph theorem

Form the augmented graph using all positive interactions and all measured pairs. Assume it has no $K_4$ minor and in each nontrivial biconnected block touched by **both** products, all the measured edges there lie on a common simple cycle. A bridge is unrestricted. Put $r=p+q$ and call a shared edge one with $p_e q_e>0$. For such an edge in a nontrivial block put
$$
 H_e=J_e+r_e+\min_{u\in e}
 \sum_{\substack{f\ni u\\ f\ne e}}
 \big[r_f+\mathbf1_{\{J_f>0\}}(J_f+1)\big].
$$
A sufficient condition for (1) is that on each such shared edge, either

1. both powers are even, or
2. $e^{J_e}>72 H_e^2$.

There is one further option per block. A single shared edge with odd powers in both may be exempted from the second test if all other powers in that block are even. These statements extend termwise to nonnegative-coefficient polynomials when each cross pair of monomials meets the assumptions.

Indeed a ladder has the required graph property. One may remove an end column by eliminating degree-two vertices, adding the edge between their neighbors when absent. This exhibits a partial 2-tree, which excludes the $K_4$ minor. In its perimeter test, each endpoint has at most two other incident interactions and at most one other measured edge. Thus $H_e\le3K+4m+2$. When $m=1$, the displayed exponential condition holds at 12 and its left-to-right ratio increases thereafter.

## 2. One-edge marginal with a monomial insertion

Fix an edge $e=uv$ and multiply the weight by a monomial $W$ on the other pairs with powers $w_f$. No sign restriction on the values of $W$ is needed. The resulting unnormalized moments of $X_e$ are
$$
 m_j(W)=\frac12\int_{-1}^1 t^j e^{J_e t} g(t)\,dt,
 \qquad g(t)=\sum_{k\ge0} b_k t^k,\qquad b_k\ge0 .
 \tag{2}
$$
Here $g$ integrates the inserted weight over all other spins while keeping $s_u,s_v$ fixed and omitting the $e$ interaction. The density of $t$ under two independent sphere spins is $1/2$. Expand the remaining exponentials in nonnegative powers. Integration of a vertex spin annihilates odd degrees, and at degree $2m$ gives the sum over pairwise contractions divided by $3\cdot5\cdots(2m+1)$, by Gaussian polar coordinates. Every contraction leaves only nonnegative coefficients of powers of $t$, with self-pairs equal to one. A fixed term has degree at most its original number of factors incident to $u$, and likewise for $v$. For example each surviving $t$ must use one index at each endpoint. Absolute convergence follows by evaluation at $t=1$ and the exponential series.

We need a quantitative fact **uniform in the rest of the graph**. If $g(1)>0$, for either endpoint $u$,
$$
 \frac{g'(1)}{g(1)}
 \le \sum_{\substack{f\ni u\\ f\ne e}}
 \big[w_f+\mathbf1_{\{J_f>0\}}(J_f+1)\big].
 \tag{3}
$$
For the proof, normalize the nonnegative Taylor weights at $t=1$ to total mass one. Let $N_f$ count occurrences from the interaction exponential at $f$. The degree bound just proved gives the right side with $\mathbb E N_f$ in place of the term involving $J_f$. When $J_f>0$,
$$
 \mathbb E[N_f(N_f-1)]=J_f^2\frac{g_{W X_f^2}(1)}{g_W(1)}\le J_f^2 .
$$
Indeed evaluation at one identifies $u$ and $v$ and allows their common spin to be integrated by rotation invariance. On this fused graph, inserting $X_f^2$ decreases or preserves the integral even with the signed insertion $W$. To see it expand **all** interactions and condition on the two endpoints of $f$ in each monomial. The remaining polynomial in their dot product again has nonnegative coefficients. The odd powers integrate to zero and the even powers have moments $1/(j+1)$ decreasing in the even index $j$. A loop gives equality. This proves the inequality without treating the signed insertion as a probability weight. Jensen now bounds $\mathbb E N_f$ by $J_f+1$. If $J_f=0$, $N_f=0$. This proves (3).

## 3. Log-convexity at finite powers

The numbers $m_j$ are nonnegative by (2). For the even subsequence $m_{2j}$ log-convexity follows immediately from the nonnegative folded weight on $[0,1]$, since $e^{J_e t}g(t)$ has nonnegative power-series coefficients. In general the full weight on $[-1,1]$ can change sign. Nevertheless, if $w_f\le r_f$ and $e^{J_e}>72 H_e^2$, we have
$$
 m_j^2\le m_{j-1}m_{j+1}\qquad(1\le j<r_e).
 \tag{4}
$$
Suppose $g(1)>0$, since otherwise there is nothing to prove. Write $J=J_e$. Ignore the factor $1/2$ and split the measure $t^{j-1}e^{Jt}g(t)\,dt$ at zero. On the positive half it has mass $M>0$. The total variation on the negative half is at most $e^{-J} M$. Indeed $|g(-t)|\le g(t)$ on $[0,1]$, and
$$
 \frac{\int_0^1 t^{j-1} g(t)e^{-Jt}\,dt}{\int_0^1 t^{j-1} g(t)e^{Jt}\,dt}
 \le \frac{\int_0^1 e^{-Jt}\,dt}{\int_0^1 e^{Jt}\,dt}=e^{-J}.
$$
This is the covariance inequality for the increasing function $t^{j-1}g(t)$ and decreasing $e^{-2Jt}$ against the positive density proportional to $e^{Jt}$, with the inequality in the decreasing direction.

The positive-half density normalized by $M$ has supremum at most $H_e$. Indeed it is increasing with maximum $e^Jg(1)/M$. Interpret $b_k/g(1)$ as probabilities and apply Jensen to get $g(t)\ge g(1)t^{g'(1)/g(1)}$ for $0<t<1$. Together with $e^{Jt}\ge e^J t^J$ and (3), this gives
$$
 M\ge\frac{e^J g(1)}{j+J+g'(1)/g(1)}\ge\frac{e^J g(1)}{H_e}.
$$
Any probability density bounded by $H$ has variance at least $1/(12H^2)$. Indeed the mass within distance $a$ of the mean is at most $2aH$, so integrate $2a(1-2aH)$ up to $1/(2H)$.

Denote the signed measure on both halves by $\nu$. The determinant in (4), multiplied by four, is $\tfrac12\iint (t-s)^2\,d\nu(t)\,d\nu(s)$. The positive-positive part is at least $M^2/(12H_e^2)$. All other parts together cost at most $(4e^{-J}+2e^{-2J})M^2$ in absolute value. This proves (4).

## 4. Eliminate the shared powers

Products formed inside different blocks (including bridges) are independent as far as their dot products are concerned. Integrate a leaf block first. Its unnormalized invariant moments with the articulation spin fixed are independent of that spin by rotation invariance. Repeat, factoring the partition function as well. Since every monomial expectation is nonnegative, proving (1) in each shared block suffices. On a bridge one may apply (2) with $g=1$, so even and odd powers of a single pair have nonnegative covariance for the exponential tilt. Indeed the conditional mean of $t^j$ given $|t|=x$ is $x^j$ for even $j$, $x^j\tanh(Jx)$ for odd $j$. Both increase, and their conditional covariance is nonnegative by the two possible signs.

In a nontrivial shared block, consider a shared edge $e$. Write the two monomials as $X_e^a W$ and $X_e^b V$, so $a+b=r_e=r$. Let $Z$ be the original unnormalized partition function in this block. If the two powers are even, the even log-convexity argument gives
$$
 m_a(W)m_b(V)
 \le [m_r(W)m_0(V)]^{a/r}[m_0(W)m_r(V)]^{b/r}.
 \tag{5}
$$
If the second condition holds, use (4) to get the same statement for arbitrary powers. The interpolation also holds when some moments vanish. For (4), any positive interior term forces both neighbors positive and then all terms positive. For even log-convexity one may also use Hölder directly. For the optional odd-odd exception, eliminate this edge first. Then $W,V$ are pointwise nonnegative, $r$ is even, and (5) follows by taking absolute values and using Hölder.

Both bracketed terms correspond to assigning **all** powers of $e$ to one product. Each switch preserves $r_f$ at every pair and retains the full augmented graph. In particular all required local bounds remain valid at later steps. Continue until no edges are shared. In every resulting allocation the two products either have zero covariance because one is constant, or satisfy the disjoint-powers theorem of [#774](https://github.com/OpenRSI-Foundation/physics-commons/issues/774) on the original cycle of measured edges. Thus each final product of two unnormalized expectations is at most $Z$ times the unnormalized expectation of the unchanged total monomial. Equation (5) propagates this inequality back to the original allocation. This proves (1).

The local interpolation does not solve the disjoint-edge case on arbitrary lattices. Shared odd powers outside the stated conditions also remain open. The threshold above is sufficient and has not been optimized.

## Checks

Run `python -B -I -X utf8 check.py` with the standard library. The [exact checks](check.py) verify the threshold at 12, folded moments, a signed obstruction to unrestricted log-convexity, and the endpoint-allocation inequality on finite weights. [Output](check_output.txt) · [Research record](log.md).
