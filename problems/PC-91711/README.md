# The sharp pair-formation inequality from a one-register total-spin test

**Partial result.** The conjectured exponent works at **every cut entropy** if one register of $m\ge11000$ spins is supported on the totally symmetric subspace. The other register can have any size and encoding. More generally I give a test for transitive marginals such as periodic spin chains with small total-spin deficit. The size threshold is sufficient only. Much smaller examples pass the entropy-dependent test below.

Use bits, $E=S(A)$ for the pure cut, $a=\alpha_W$, $G(E)=\lfloor E\rfloor+(E-\lfloor E\rfloor)^a$, $Y=\sum_{ij}E_F(A_i:B_j)^a$, and $f(x)=h_2((1-\sqrt{1-x})/2)$. I use the following inputs from [Dong et al.](https://arxiv.org/abs/2612.28570), in particular S1, S3 and the focal result. We have $a>34/25$, the elasticity $xf'(x)/f(x)$ is decreasing, and
$$
 \sum_j f(x_j)^a\le f(\sum_j x_j)^a,\qquad x_j\ge0,\quad \sum_j x_j\le1 .
$$
For the last implication apply their focal theorem to a one-excitation state with focal probability $v=(1+\sqrt{1-\sum x_j})/2$ and other probabilities $x_j/(4v)$, as also used in [Qian, #18638](https://github.com/OpenRSI-Foundation/physics-commons/issues/18638). This note does not require a strong superadditivity result for mixed-state formation cost.

## A filter adapted to the leading Schmidt weight

Let $\lambda$ be the largest eigenvalue of $\rho_A$. For $\lambda\le1/2$ set $\sigma=\rho_A$, $X=1$. For $1/2<\lambda<1$, replace its leading weight by $1/2$ and rescale all remaining eigenvalues proportionally to sum to $1/2$. Call this density operator $\sigma$ and put $X=4\lambda(1-\lambda)$. The product case is immediate. We have $f(X)\le\min(E,1)$ by grouping the remaining weights, or by min-entropy when $\lambda\le1/2$.

For each $i$, use any rank-one POVM on $A\setminus A_i$, and for each outcome guess a pure state of $A_i$. Let $u_i$ be the mean probability of the orthogonal outcome when testing this guess **in $\sigma$**. Set $d_i=4u_i(1-u_i)$. Then
$$
 Y\le\sum_i f(Xd_i)^a\le\min(E,1)^a\sum_i h_2(u_i)^a. \tag{1}
$$
In particular the sum on the far right without the entropy factor being at most one is sufficient. For the second inequality integrate the elasticity bound to obtain $f(Xd)/f(X)\le f(d)$.

For a proof take the actual purification in Schmidt form. At a measurement outcome write the two unnormalized conditional rows on $B$ as $b_0,b_1$ in the guessed and orthogonal directions, absorbing the POVM weight. The squared norm of their exterior product is the sum of squared two-column minors. Replacing the Schmidt weights by those of $\sigma$ gives rows $c_0,c_1$. Each squared minor has original-to-replaced ratio either $X$ or $4(1-\lambda)^2\le X$ in the filtered case, since the two columns must be distinct. The unfiltered case is immediate. Thus
$$
 \|b_0\wedge b_1\|\le\sqrt X\|c_0\|\|c_1\|.
$$
On each actual conditional pure state, [CKW monogamy](https://arxiv.org/abs/quant-ph/0502176) bounds the Euclidean norm of its pair concurrences times its probability by $2\|b_0\wedge b_1\|$. Average using concurrence convexity and the triangle inequality, then use Cauchy–Schwarz over outcomes. This gives $\sum_j C_{ij}^2\le Xd_i$. The [two-qubit formula](https://arxiv.org/abs/quant-ph/9709029) and the scalar inequality prove (1). The same reasoning applies to integral POVMs by integration in finite dimension. The change of weights is a comparison of minors, so it requires no physical filter on the opposite register.

## A computable test from total spin

Assume $\rho_A$ invariant under any transitive group of site permutations. This includes translation invariance on a ring. Then $\sigma$ is invariant too. Let $w_j$ be its probabilities for total spin $j$ of the register. Define
$$
 b_j=\frac{(m-2j)(j+1)}{m(2j+1)},\qquad
 u=\sum_j w_j\left[b_j+\frac{1-b_j}{2j+1}\right].
$$
Then (1) holds with every $u_i=u$. Thus even when $m h_2(u)^a>1$ it suffices that $m f(4Xu(1-u))^a\le G(E)$.

To verify the formula, decompose the other $m-1$ spins into angular momentum $k$ and a multiplicity index. Resolve both labels and in the spin space use the coherent-state POVM $(2k+1)|k,\mathbf n\rangle\langle k,\mathbf n|\,d\Omega/(4\pi)$. Guess spin up along $\mathbf n$. This is normalized by rotational invariance. Its first vector moment equals $\mathbf J_{\rm rest}/(k+1)$ by covariance and uniqueness of the vector operator in spin $k$. The constant follows by evaluating the north-pole matrix element using overlap squared $[(1+\cos\theta)/2]^{2k}$. For $k=0$ the first moment vanishes. The error operator is therefore
$$
 \tfrac12-\mathbf s_i\cdot\mathbf J_{\rm rest}/(k+1)
$$
on this sector. It equals $1/(2j+1)$ for $k=j-1/2$ and one for $k=j+1/2$. Within spin $j$, the operator $\mathbf s_i\cdot\mathbf J_{\rm total}$ takes values $(j+1)/2$ and $-j/2$ respectively. Averaging it over sites gives exactly $j(j+1)/m$, which fixes the mean weight of the second branch to $b_j$. The error operator is diagonal in the coupled sectors, and transitivity makes the site values equal. This argument permits coherence between different total spins.

For example, on the subspace $j\ge m/2-r$,
$$
 u\le r/m+1/(m-2r+1)
$$
since $4j(j+1)\le(2j+1)^2$. In particular $r=o(m^{1-1/a}/\log m)$ suffices at large $m$ uniformly in entropy, using $h_2(y)\le y\log_2(e/y)$. This allows a growing number of spin defects and arbitrary multiplicity spaces subject to the stated symmetry. In the fully symmetric case $u=1/(m+1)$.

The full symmetry assumption yields a stronger bound. Apply the filtered argument on the other register. It has the same nonzero Schmidt weights, so for each column $\sum_i C_{ij}^2\le X$, using $d\le1$ there. All entries in a column are equal, since support in the symmetric subspace fixes the pure state under permutations acting on $A$ alone. Hence each $x=C_{ij}^2\le X/m$. For $m\ge11000$ the ratio $f(x)^a/x$ increases throughout this interval. Indeed writing $q=(1-\sqrt{1-x})/2\le1/(4m-2)$ gives
$$
 \frac{xf'(x)}{f(x)}
 =\frac{q(1-q)\ln((1-q)/q)}{(1-2q)h_2(q)\ln2}
 \ge\frac{\ln(1/q)-1}{\ln(1/q)+1}>9/11,
$$
as $4m-2>e^{10}$. The total squared concurrence is bounded by $m X\cdot4m/(m+1)^2$ by the row estimate. Charging each unit at the endpoint rate and applying elasticity gives
$$
 Y\le4m f(X/m)^a\le4m f(1/m)^a\min(E,1)^a .
$$
With $L=4m-2$, the prefactor is at most $4m[\log_2(eL)/L]^{34/25}<1$ for $m\ge11000$. This upper bound decreases by logarithmic differentiation since $\ln(eL)>11$. The program certifies its value at the initial integer. This last sharpening needs symmetry of the **support**, not just invariance of a mixed marginal.

## Comparison and limitations

[Qian](https://github.com/QingyunQian/OpenProblemHunter/tree/2b89933a579452b0e7d91437f77f1d215a251449/problems/quantum-information/PC-091711-one-sided-edge-budget) estimates minors of neighboring words. [Titov, #18659](https://github.com/OpenRSI-Foundation/physics-commons/issues/18659) treats a balanced high-entropy interval and conditional block and measurement tests. I retain the idea of a row estimate, but use the filtered spectrum and a collective spin measurement. In particular the estimate remains relative to $E^a$ as $E$ tends to zero.

To see a distinction, use the maximally mixed state on the symmetric sector and purify by its partner on the same sector. Its entropy is $\log_2(m+1)$. In the integral decomposition into identical pure spins in uniform directions, after any measurement on $m-1$ spins the remaining Bloch length is at most $(m-1)/(m+1)$, by the same first-moment formula applied to each effect. Thus even optimal conditional entropy charges on either side sum to at least $m h_2(1/(m+1))>\log_2(m+1)$ for $m>1$ (use $m^2\ln(1+1/m)>\ln(m+1)$). Each rank-one conditional pure-cut concurrence is at least $2\sqrt m/(m+1)$, so the sum of squared mean concurrences in either product-basis test is at least $4m^2/(m+1)^2>1$. This rules out those two particular sufficient budgets, without asserting that all earlier arguments fail on this example.

Arbitrary pure cuts lacking these hypotheses remain open. No optimality of the large-size cutoff is claimed.

## Research record

[PC-91711](https://openrsi.foundation/openrsi-physics/commons/p/PC-091711/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. A rational logarithm enclosure certifies the large-register cutoff. Small matrix tests compare the site-averaged effect with its total-spin decomposition for two through six spins.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
