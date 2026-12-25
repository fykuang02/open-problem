# The first transfer into the upper half of the FPUT spectrum

**Partial solution of [PC-6273](https://openrsi.foundation/openrsi-physics/commons/p/PC-006273/).** We obtain the onset of the specified **phase-ensemble mean of the entropy indicator**, with no restriction relating system size and observation time. Its coefficient interpolates explicitly through intermediate interaction. The two contributing trees, their interference, and the phase fluctuations of the modal energies all survive in the answer. We do not continue this expansion to the threshold 0.9.

## Statement

Set $N=10K$, $M=N+1$. Absorb $\sqrt\beta$ into positions and momenta so the total energy is $Ng$ and the quartic coefficient one. Use orthonormal fixed-end sine coordinates $Q_k,P_k$, $\omega_k=2\sin(\pi k/(2M))$. Before the common rescaling to total energy, take
$$
 (\omega_k Q_k,P_k)=\sqrt{2N/K}\,(\cos\phi_k,\sin\phi_k),\qquad 1\le k\le K,
$$
with independent uniform phases and other modes empty. Thus the bare harmonic energy is $N$. Write $B_k$ for the time average of $(\omega_k^2Q_k^2+P_k^2)/2$ over $[2t/3,t]$, $U=\sum_{k>N/2}B_k$, $B=\sum_k B_k$. Our indicator is
$$
 I_N(t)=\frac{4U}{NB}\exp\left[-\sum_{k>N/2}(B_k/U)\log(B_k/U)\right]
$$
with value zero at $U=0$. The energy fraction here uses the same averaged harmonic energies in both sums, as in the [finite-grid submission in issue 4370](https://github.com/QingyunQian/OpenProblemHunter/blob/c76824c34a4c3e0a30a421414fcc85cc90d72b87/problems/PC-006273-fput-crossover/proof.md).

For fixed $g>0$ let $u=2g/(1+\sqrt{1+3g})$. Then
$$
 \boxed{\displaystyle
 \lim_{N\to\infty,\ t\downarrow0}\frac{\mathbb E I_N(t)}{t^{10}}
   =4 A^2 e^{-D/A}\,u^6 .}
$$
In fact the normalized random indicator converges in $L^1$. Here $A,D$ are universal, convergent low-dimensional integrals given below. In particular, there is a strictly positive lower bound on the first crossing time at each fixed $g$, uniform in all sufficiently large $N$. For **small** target $h\downarrow0$ the first time the ensemble mean reaches $h$ is asymptotic to $(h e^{D/A}/(4 A^2 u^6))^{1/10}$ jointly with $N\to\infty$. This follows by bounding the mean above and below for every sufficiently small time and using continuity. If the conserved energy is used in the fraction instead, replace $u^6$ by $u^7/g$.

The logarithmic slope in $g$ of the onset coefficient is $6(1+3u/4)/(1+3u/2)$, decreasing from 6 to 3. This variation comes entirely from the normalization of the initial ensemble. Applying the small-target result to the 90% time would require a separate dynamical argument.

## Kernel and coefficient

Let $\lambda(z)=4\sin^2(\pi z/2)$, $q=\sum_{a=1}^7 x_a$, and $s_J=\sum_{a\in J} x_a$. Write $G$ for the average over all permutations of the arguments of
$$
 \frac{3\sqrt{\lambda(q)}}{40}\,
 \lambda(s_{123})\big[\lambda(s_{12345})+2\lambda(s_{456})\big].
$$
For $1/2\le q\le1$, integrate over $|x_i|\le1/10$ with $x_7=q-\sum_{i=1}^6x_i$ also in that interval. Define
$$
 V(q)=2\cdot5^7\cdot7!\int G^2\,d^6x,\qquad
 a(q)=\frac3{22}\big[1-(2/3)^{11}\big]V(q).
$$
The support ends at $7/10$. The integral is continuous by dominated convergence and positive inside $(1/2,7/10)$ by taking all arguments near $q/7$. Set
$$
 A=\int_{1/2}^1 a(q)\,dq,\qquad
 D=\int_{1/2}^1 a(q)\,[\log a(q)+2-\gamma_{\rm E}-\log 2]\,dq .
$$
Use $0\log0=0$. The constant in the bracket is $\mathbb E[Z^2\log Z^2]$ for a standard real Gaussian $Z$, by differentiating its power moment. Omitting it would compute a different entropy.

## 1. Which processes appear first?

Write $r_b=x_{b+1}-x_b$ for $0\le b<M$ with endpoints fixed. Then
$$
 r_b=\sqrt{2/M}\sum_{k=1}^N \omega_k Q_k\cos(\pi k(b+1/2)/M),\quad
 \ddot r=\Delta(r+r^3).
$$
Here $\Delta$ acts by $-\lambda(k/M)$ in this cosine basis, with reflection at the endpoints. For now take the common rescaling equal to one. Expand in time with ordinary Taylor coefficients $r_j=[t^j]r(t)$ (the subscript here denotes order). The support at order $j$ is bounded by $(2\lfloor j/2\rfloor+1)K$ through order six, by the cubic recurrence and the cosine product rule. Neither aliasing nor wrapping occurs in these orders.

Only the top-degree pieces at orders 2, 4, 6 can feed the upper half at order 6. They are
$$
 b_2=\Delta r_0^3/2,\qquad b_4=\Delta(r_0^2 b_2)/4,\qquad
 b_6=\Delta(r_0^2 b_4+r_0 b_2^2)/10.
$$
All terms involving initial velocities or a linear step have bandwidth at most $5K$ at this last even order. The sequential and branched trees add with like signs in the kernel. They arise from three quartic-force vertices without imposing a frequency resonance. For an upper mode $k$, $P_k$ begins at order five since $\dot r$ has coefficient $\omega_k P_k$. Put $X_i=\sqrt2\cos\phi_i$ and $c=\sqrt{N/(2KM)}$. The signed exponential expansion of $r_0$ has coefficients $c X_{|j|}$ for $1\le |j|\le K$. Consequently the fifth coefficient of $P_k$ is
$$
 T_k=-\sqrt{2M}\,c^7
 \sum_{\substack{j_1+\cdots+j_7=k\\1\le |j_i|\le K}}
 G(j_1/M,\ldots,j_7/M)\prod_i X_{|j_i|}.
$$
A common scaling by $s$ multiplies this by $s^7$. The next two sections justify passage to the nonlinear entropy and control all higher terms uniformly.

## 2. Statistics of the leading coefficients

For any sequence $k/M\to q$ in the upper half, $T_k$ converges to $\sqrt{V(q)}Z$. For two distinct modes along any such sequences the limits are independent, even if their limiting wave numbers coincide.

First, no tuple can contain opposite copies of an index, since that would force $k\le5K$. The repeated-absolute-index terms are negligible in $L^2$. Indeed, a contributing pair of tuples in their squared norm has every absolute index of even multiplicity, by symmetry. With at most six distinct indices, one nonzero sum equation leaves $O(M^5)$ choices. With seven distinct indices, each occurs twice and a repetition forces one index to occur only in the first tuple. The two equations are then independent and again give $O(M^5)$. The squared prefactor is $O(M^{-6})$. All counting constants here are uniform in the output labels.

After removing repetitions the polynomial is multilinear. The sum of squared monomial coefficients is bounded and the sum involving any fixed input is $O(M^{-1})$, since assigning it leaves at most five free labels and combining permutations and signs costs only a constant. The same bounds hold for fixed linear combinations of two outputs. Replace the independent inputs one by one by standard Gaussians. For a multilinear polynomial $F=U+X_i W$, Taylor expansion against a smooth test with bounded third derivative costs at most $C\mathbb E|W|^3$. In a mixed family the $L^4$ norm of a degree-$d$ multilinear polynomial is at most $3^{d/2}$ times its $L^2$ norm. Indeed symmetry, variance one and fourth moment at most three give
$\|U+X_iW\|_4^2\le\|U\|_4^2+3\|W\|_4^2$
by Cauchy–Schwarz, and iteration proves the bound. The total replacement error is $O(M^{-1/2})$.

For Gaussian inputs expand moments by pairing. In a connected pairing component of $m$ tuples every edge joins distinct vertices and carries one positive integer label. The vertex equations have rank at least $m-1$, by retaining a spanning tree and deleting one row. Thus the component costs
$O(M^{7m/2-(m-1)-3m})=O(M^{1-m/2})$.
Coincident labels on unrelated edges only reduce the available choices. Components of size exceeding two disappear. A pair with proportional rows must have identical signs after matching the slots, since both output labels are positive. Hence it contributes at leading order only for identical output labels. The $7!$ matching permutations and the six-dimensional Riemann sum give exactly $V(q)$, since $M^6(2M)c^{14}\to2\cdot5^7$. Repeated labels remove a set of vanishing volume. This proves convergence of Gaussian-input moments and hence convergence in distribution, completing the replacement argument.

We will use uniform integrability as well as weak convergence. The next estimates supply all fixed moments, including those of the terms with repeated indices.

## 3. Uniform Taylor bounds for the actual nonlinear chain

Here and below $C$ may depend on $g$, a fixed time horizon $T$ and the finite derivative and moment orders. Denote the unscaled initial bonds by $r^*$. The scale $s$ satisfies
$$
 s^2+s^4 b=g,\qquad b=(4N)^{-1}\sum_i(r_i^*)^4 .
$$
It is bounded by $\sqrt g$ and $s^{-1}$ has bounded moments of all fixed orders. Indeed every bare initial bond and momentum is a bounded-variance sub-Gaussian sum, uniformly in the site and volume, by independence and bounded summands of size $O(M^{-1/2})$. Also $b\to3/4$ in probability. To see this, the bond variances are $N/M$ plus a constant times $K^{-1}\sum_{k\le K}\cos(2\pi k(i+1/2)/M)$, whose spatial mean square is $O(1/K)$ by orthogonality. The fourth cumulant at each site is $O(M^{-1})$. The torus Poincaré inequality bounds $\operatorname{Var} b$ by $\mathbb E\|\nabla_\phi b\|^2=O(1/N)$, since the bare initial map has bounded derivative operator norm and $\sum_i\mathbb E|r_i^*|^6=O(N)$. Consequently $s^2\to u$. The actual initial map has derivative operator norm bounded by $C(1+\sqrt N\|\nabla_\phi b\|)$, with uniformly bounded moments.

We show for $0\le m\le6$, every mode and every finite $p$,
$$
 \sup_{|t|\le T}\big(\|\partial_t^m P_k(t)\|_{L^p}+
 \|\partial_t^m(\omega_k Q_k(t))\|_{L^p}\big)\le C .
$$
The expectation is over phases. A bound on total energy alone would lose a power of the volume.

**Local energy estimate.** Index sites by $0,\ldots,N$, put $p_0=p_{N+1}=0$, and use
$e_i=1+p_i^2/2+V_{\rm bond}(r_i)$,
where $V_{\rm bond}(r)=r^2/2+r^4/4$. For any center $z$ define
$$
 H=\max_i e_i(0)/(1+|i-z|)^{1/10},\qquad R=(C_T H)^{10/11},\quad d_i=R+|i-z|.
$$
Uniformly in $z,N$, $\Pr(H>h)\le C\exp(-c\sqrt h)$ for $h\ge1$, by the initial bounds and a summable union bound over distances. We claim $e_i(t)\le D_0 H d_i^{1/2}$ up to $T$, with deterministic constants.

Assume this estimate until first exit. At any observation site $i$ use weights $w_j=\exp(-|\int_i^j (R+|x-z|)^{-2/5}dx|)$. Neighbor weights are comparable and their difference is at most $C w_j d_j^{-2/5}$. The exact continuity equation has edge flux of magnitude $|p_{j+1}V'_{\rm bond}(r_j)|\le C(e_j+e_{j+1})\max(e_j,e_{j+1})^{1/4}$ and no exterior flux. Thus
$$
 \left|\partial_t\sum_j w_j e_j\right|
 \le C (D_0 H)^{1/4} R^{-11/40}\sum_j w_j e_j.
$$
Initially the sum is at most $C_0 H d_i^{1/2}$. Indeed distances $\ell\le d_i$ give weights at most $\exp[-c\ell/d_i^{2/5}]$, greater distances at most $\exp[-c\ell^{3/5}]$. Choose $D_0>3 C_0$ and then $C_T$ so the growth factor is at most two. This prevents exit and proves the claim in either time direction.

**Column estimate for the flow derivative.** Perturb a single initial coordinate at $z$ by a unit tangent vector. With $v_i=|\delta p_i|+d_i^{2/5}|\delta r_i|$ the linearized equations give the upper differential bound
$$
 D^+v_i\le C d_i^{2/5}\sum_{|j-i|\le1}v_j.
$$
Indeed $1+3r_j^2\le C H^{1/2}d_j^{1/4}\le C d_j^{4/5}$. Any fixed time derivative of $p_i,r_i$ is a fixed local polynomial by the nearest-neighbor equations. Its variation is therefore bounded by a polynomial in $d_i$ times the sum of $v_j$ over a fixed neighborhood. Iterating the linear majorant, the absolute column sum for each such variation is bounded by
$$
 C R^{2/5}\sum_{n\ge0}\frac{(CT)^n}{n!}(R+n)^{2n/5+C}
 \le C'\exp(C'R^{2/5}).
$$
The factor counting paths is absorbed into $C^n$. Split at $n=R$ and use factorial growth for the tail. Finite-dimensional comparison justifies the expansion for each volume. This estimate has all finite moments because $R^{2/5}=C_T' H^{4/11}$.

**Passage to Fourier modes.** Each orthonormal sine or cosine entry is bounded by $C/\sqrt M$. Thus the gradient of each mode derivative with respect to the actual initial coordinates has Euclidean norm bounded in every $L^p$ by the column estimates and the triangle inequality applied to the squared norm. Composition with the initial phase map preserves these bounds by Hölder. The mode derivatives have mean zero by global phase shift by $\pi$. The torus Poincaré inequality now proves the asserted moment estimate for $p=2$. Applying it to $|F|^m$ gives
$\|F\|_{2m}^{2m}\le\|F\|_m^{2m}+m^2\|F\|_{2m}^{2m-2}\|\nabla F\|_{2m}^2$
for $m\ge2$, giving all higher moments. This also controls $T_k$ by division by $s^7$.

## 4. Entropy and the joint limit

Let $Y_k=B_k/(s^{14}t^{10})$ in the upper half. The time Taylor remainder through order five, bounded in every fixed $L^p$ by the preceding result and integration, gives uniformly in the modes
$$
 Y_k=\tfrac3{22}(1-(2/3)^{11})T_k^2+O_{L^p}(t),\qquad
 B/N=s^2+O_{L^p}(t).
$$
The high displacement contributes only at order twelve to the energy. From the one- and two-mode limits,
$$
 A_N=N^{-1}\sum_H Y_k\ \to A,\qquad
 D_N=N^{-1}\sum_H Y_k\log Y_k\ \to D
$$
in mean square, where $H$ now denotes the upper half. In detail, expectations converge along every sequence of scaled labels by continuity and uniform moment bounds, giving convergent Riemann sums. Covariances off the diagonal tend uniformly to zero by compact subsequence extraction and pair independence. Diagonal terms cost $O(1/N)$.

For $A_N>0$ the normalized indicator equals
$4s^{14} A_N^2\exp(-D_N/A_N)/(B/N)$, giving the claimed convergence in probability. On $B/N\ge s^2/2$ it is bounded by $4s^{12}A_N$ by the entropy bound. The exceptional event has probability $O(t^p)$ for any fixed $p$ by the estimate on $B/N$ and the inverse moments of $s$. Since $I_N\le2$, this proves convergence in mean too.

## Context and reproduction

[Wang et al.](https://ctp.itp.ac.cn/EN/10.1088/1572-9494/ad696d) and [Fu et al.](https://arxiv.org/pdf/2603.23347) discuss redistribution times via separation of oscillations and relaxation. [Issue 4370](https://github.com/OpenRSI-Foundation/physics-commons/issues/4370) treats finite-size crossings and integrated work. Here the computation concerns the actual onset, with no kinetic or dephasing assumption. The degree-seven kernel identifies the earliest transfer, leaving the dominant processes at crossing and the large-system crossing law open.

Run `python -I -B -X utf8 check.py` with NumPy. The test evolves **all** Taylor coefficients including velocity and harmonic terms, then compares the fifth high momentum with a direct signed-tuple enumeration. The output also shows the analytic interaction factor. These checks do not approximate a crossing time.
