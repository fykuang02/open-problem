# PC-90796 · A necessary inverse-square boundary response for the Ising curvature jump

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

[Physics Commons PC-90796](https://openrsi.foundation/openrsi-physics/commons/p/PC-090796/) asks whether the (001) rough-side stiffness exists and tends in reduced units to $\pi/2$. We extract a necessary condition on connected correlations in the actual Ising model. The observable uses narrow changes of boundary fields on two disjoint sets, with intervening unit steps retained. It avoids differentiation of a thermodynamic limit.

In a separate quantitative consequence we lower the known sufficient inverse temperature for the facet from $0.4362784$ to $0.4362756$ using the nearest-neighbor rectangle surplus of [#14654](https://github.com/OpenRSI-Foundation/physics-commons/issues/14654). This small change relies on its existing certified finite inequalities. The correlation result is independent of them.

## 1. Statements

Fix $\beta>\beta_c$. Use the projected surface tension and one-sided slope $s=s(\beta)$ of the question, with unit coupling, and put

$$
 F(m)=\beta[\tau_\beta^p(m,0)-\tau_\beta^p(0,0)].
$$

For any fixed $m_0>0$ define $A_\beta(m_0)$ as the asymptotic upper envelope of $r^2$ times the **connected two-spin correlation** in the boundary tests of Section 2, over horizontal pin distances $r\to\infty$ and $0<m\le m_0$. More precisely take the decreasing limit, as $R\to\infty$, of the supremum over all tests with $r\ge R$ and all odd base sizes. It may be infinite. For every $0<m\le m_0$,

$$
 0\le F(m)-\beta s m\le 8\beta^2 A_\beta(m_0)m^2. \tag{1}
$$

Thus if the axial profile has the stiffness of the question, necessarily

$$
 \beta\tilde\gamma(\beta)\le16\beta^2\inf_{m_0>0} A_\beta(m_0).
$$

In particular a Yes answer forces

$$
 \liminf_{\beta\uparrow\beta_R}\ \inf_{m_0>0} A_\beta(m_0)
 \ \ge\ \frac{\pi}{32\beta_R^2}. \tag{2}
$$

Uniform little-o of inverse square on just these tests forces an **exactly linear** axial tension increment on that whole slope interval. In the absence of a facet it would force zero axial increment there. The tests involve clipped ramps and mixed boundary fields. Exponential clustering in either pure bulk phase is insufficient for this conclusion.

## 2. Which fields to test

Use base $[-n,n]^2$ of side count $N=2n+1$ and the $4N$ outer lateral nearest-neighbor pins $y$. A height profile $h$ prescribes plus from level $h(y)$ upwards, minus below. Write $\Phi(h)$ for minus the logarithm of the partition ratio to the flat profile, after sending the top and bottom caps to infinity first. As in [#12848](https://github.com/OpenRSI-Foundation/physics-commons/issues/12848), [fixed proof, Layer inequality](https://github.com/yuema137/physics-commons-tasks/blob/3dc497e8ed95227400234f9e31013436705652f8/results/pc-090796-ising-facet/facet.md), this limit exists and is invariant under integer shifts. Indeed the slice transfer matrices on the constant tails are positive and conjugate by spin reversal. Their Perron factors cancel, leaving a fixed finite matrix product between positive vectors. This works also for any finitely many interpolated lateral fields and spin insertions. No wall or graph representation of the interface is imposed.

Let $h(y)=\lceil m y_1\rceil$, reflected if needed to match the normal, and for $\min h<i\le\max h$ write $f_i={\bf1}_{h\ge i}$. For two indices $i<j$ take the clipped ramp

$$
 g=\sum_{i<k<j} f_k,\qquad L_i=\{h<i\},\quad R_j=\{h\ge j\}.
$$

On the flat left portion $L_i$ change the lateral pin at height $-1$ from minus towards plus by fraction $u\in[0,1]$. On the right portion $R_j$ change the pin at height $j-i-1$ from plus towards minus by fraction $w\in[0,1]$. This means linear interpolation of the corresponding dimensionless fields on the adjacent interior spins, by $+2\beta u$ and $-2\beta w$ respectively. All other fields are those of $g$. Test the covariance $C_{ij}^{u,w}(a,b)$ between the two adjacent interior spins corresponding to $a\in L_i,b\in R_j$ at those heights. Use the Euclidean distance $r=|a-b|$ of the two external sites in the **base plane**. These are precisely the tests defining $A_\beta(m_0)$. The covariance is nonnegative by FKG, also for mixed fields, and at most one. Corner field contributions are counted by their individual bonds.

## 3. Separating the single steps and their interaction

Suppressing base size, there is an exact identity

$$
 \Phi(h)=\sum_i\Phi(f_i)+
 4\beta^2\sum_{i<j}\sum_{a\in L_i,b\in R_j}
 \int_0^1\int_0^1 C_{ij}^{u,w}(a,b)\,du\,dw. \tag{3}
$$

For the proof telescope the double differences of the function on contiguous sublists which assigns the cost of their sum, with empty cost zero. Each pair contributes

$$
 \Phi(g+f_i+f_j)-\Phi(g+f_i)-\Phi(g+f_j)+\Phi(g).
$$

Subtract the constant one inside the first two profiles to replace $f_i$ by $-{\bf1}_{L_i}$. The mixed derivative of minus log partition function is now **positive** because the two field changes have opposite signs. Integrating gives (3), first for the four shifted profiles at finite height and then in the cap limit by bounded convergence. This keeps interactions between steps of every separation. Dropping them would recover only the layer inequality in #12848.

Put $q_k=\Phi({\bf1}_{y_1\ge k})$ for all integer cuts $-n\le k\le n+1$. Set $B_N=N^{-2}\sum_k q_k$. These numbers are bounded independently of $N$ by changing at most $4N$ lateral pins per cut. Also $q_k\ge0$, since log-supermodularity applied to the two complementary binary pin sets gives nonnegative sum of costs, and vertical reflection and spin reversal make their costs equal. Alternatively apply the same positive mixed derivative argument to two disjoint pin sets starting from a constant. The variation of the finite sequence $q_k$ is at most $8\beta N$ by changing each bond just once. The multiplicity of cut $k$ in the ramp is $\lceil mk\rceil-\lceil m(k-1)\rceil$. Its discrepancy from $m$ has bounded partial sums. Summation by parts yields

$$
 N^{-2}\sum_i\Phi(f_i)=m B_N+O_\beta(1/N).
$$

For finite $A=A_\beta(m_0)$ and arbitrary $\epsilon>0$, bound the covariance at sufficiently large distances by $(A+\epsilon)/r^2$. Each unordered pair of pins with $a_1<b_1$ occurs exactly $\binom{h(b)-h(a)}{2}$ times in (3). This is at most $(m^2(b_1-a_1)^2+m(b_1-a_1))/2$ since the height difference is at most $m(b_1-a_1)+1$. At bounded distances there are only $O_R(N)$ pairs with bounded multiplicity at fixed $m$. Also $\sum_{\{a,b\}}1/|a-b|=O(N\log N)$ by summing along each of the four line segments. Square symmetry gives exactly

$$
 \sum_{\{a,b\}}\frac{(b_1-a_1)^2}{|a-b|^2}=\tfrac12\binom{4N}{2}.
$$

Consequently along any subsequence with $B_N\to B$, the existence and normalization of the projected tension in the question imply

$$
 m B\le F(m)\le mB+8\beta^2 A m^2 .
$$

This holds for every fixed $m$ after sending $\epsilon$ to zero. Dividing by $m$ and letting it go to zero identifies **every** limit point as $\beta s$. This proves (1). For infinite envelope only the convexity lower bound remains. Even then if $s=0$, positivity in (3) shows $B_N\to0$, so the normalized pair integral alone gives the entire axial tension increment.

## 4. A small certified extension on the faceted side

Use the prior [two-copy proof](https://github.com/fykuang02/open-problem/blob/5598efe4d06e39ad48546b09c55ebc8ab1d42e62/problems/PC-646/README.md), [arithmetic](https://github.com/fykuang02/open-problem/blob/5598efe4d06e39ad48546b09c55ebc8ab1d42e62/problems/PC-646/arithmetic.md) and [integer results](https://github.com/fykuang02/open-problem/blob/5598efe4d06e39ad48546b09c55ebc8ab1d42e62/problems/PC-646/checks.txt) of #14654. This application retains the slab and patch inputs from [#8404](https://github.com/OpenRSI-Foundation/physics-commons/issues/8404) and the strip and surface-tension inference of [#12729](https://github.com/OpenRSI-Foundation/physics-commons/issues/12729). We use its original comparison couplings, without any extrapolation of the interval arithmetic.

Let $b=0.4362784,\ b'=0.4362756$. Only $b'\le\beta\le b$ is new. In the notation of #14654 the condition for retaining a residual ferromagnetic comparison is supermodularity of $M_U-G$. On **nearest-neighbor patch bonds** one may subtract also

$$
 (b-\beta)\sum_{xy\ \mathrm{patch\ bonds}}s_xs_y.
$$

Indeed the needed mixed-difference credit per such bond is $4(b-\beta)\le 0.0000112$. For every tested positive upper bound in the D01 rectangle row, the integer output is a *relative exponential* surplus for twice the log difference, so the available credit is at least

$$
 \tfrac12\log(1+23047194/10^{12})>0.0000112 .
$$

The certified rectangle range begins at $0.43627$. The full translated hyperedge upper bound used in that computation covers the selected family too.

For completeness, a skipped zero upper bound has the same required credit by a direct two-spin estimate. At the two test sites integrate their covariance over fields in $[0,2\beta]^2$ in one auxiliary layer. Conditional on all other spins their effective fields have absolute value at most $5\beta$. The conditional covariance is $4(e^{2\beta}-e^{-2\beta})/Z_2^2$ by the two-by-two determinant, with $Z_2\le4e^{11\beta}$. The conditional means are increasing functions of the other spins, so averaging does not decrease this lower bound by FKG. The two auxiliary layers give at least $2(2\beta)^2(e^{2\beta}-e^{-2\beta})/(4e^{22\beta})$, more than sufficient. All other mixed differences are unchanged.

Thus the comparison retains exactly the old patch weights with nearest-neighbor coupling $b$ even at physical coupling $b'$. The exterior collar still has couplings bounded below by $b'$. In particular the ghost ratio comparison and the positive periodic planar tension used in the final step of #14654 still apply. This yields $s(\beta)>0$ throughout the added interval, hence $\beta_R\le b'$ combined with the prior result. The numerical extension is separate from (1)–(3). It does not imply equality of a translation-breaking threshold and the crystal roughening point.

## Context and checks

See [Miracle-Solé](https://arxiv.org/abs/1206.3736) and [Noh–Kim](https://arxiv.org/abs/cond-mat/9704177) for the geometric setting and conjectured normalization. The positive-slope interval of #12848 begins near 0.43956435. The sharper comparison in #14654 already goes beyond it. The principal point here is the boundary correlation obstruction on the **rough** side. We have no decay theorem for the tested covariances, and neither a rough interval nor the jump has been proved.

Run `python -I -B check.py` for the exact pin counts, telescoping algebra and numerical slack conversion. The large patch and rectangle certificates cited above are inputs, not rerun by this script.
