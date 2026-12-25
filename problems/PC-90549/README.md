# The half-period endpoint for the step-controlled oscillator

**Partial result on PC-90549.** At $T=3\pi/2$ the local assertion **holds**, with the phase included. More strongly, in the physical unit sphere one can cover a neighborhood in $X=D(H^{3/4})$, at cost $O(\sqrt{\text{distance in }X})$ in real $L^2$ control norm.

[Qian and Yu, #4838](https://github.com/OpenRSI-Foundation/physics-commons/issues/4838) developed the weighted endpoint analysis. Their [#5400](https://github.com/OpenRSI-Foundation/physics-commons/issues/5400) gives the full-mode result for strictly longer times. [Titov, #5557](https://github.com/OpenRSI-Foundation/physics-commons/issues/5557) reports a negative answer for $\pi<T<3\pi/2$, which would already decide the universal quantifier. The present proof is independent of the negative result. I address the equality case left open in both papers. My contribution is the **critical-interval interpolation estimate** below. I use the mixed variation and control mechanism of [the pinned proof of #5400](https://github.com/QingyunQian/OpenProblemHunter/blob/4d22619a9982f587669f523a952f93c1ef185a56/problems/PC-090549-advance/proof.md), giving details of why it applies at equality.

## 1. Interpolation on an interval of length exactly $\pi/2$

Put $\theta_j=\pi\sqrt{2j+1}-j\pi/2$. Let $a=\pi/2$ and
$$
 W=\{j\ge m: |\cos\theta_{j-1}|\le\tau\}.
$$
For all sufficiently small $\tau>0$ and $m\ge m_0(\tau)$, the map
$$
 L^2_{\mathbb R}(0,a)\longrightarrow\ell^2(W;\mathbb C),
 \qquad v\longmapsto\left(\int_0^a v(t)e^{2ijt}dt\right)_{j\in W}
 \tag{1}
$$
has a real-linear right inverse of uniformly bounded norm.

Use the exponentials of signed indices $\pm W$. Within either parity their Gram matrix is $aI$. Between parities, apart from a common unit scalar the entries are $1/(j-k)$. A smooth cutoff strictly inside this interval would lose the full orthogonality length. Instead I bound the norm of this cross block by $C\tau$.

For positive $j\in W$ there is a unique positive integer $q$ of the same parity as $j$ with
$$
 |\sqrt{2j-1}-q/2|\le\arcsin(\tau)/\pi.
$$
The cluster $I_q$ is contained in $|j-c_q|\le C\tau q$ about $c_q=q^2/8+1/2$, with $n_q=|I_q|\le C\tau q$ by taking $m$ large so $\tau q\ge1$ on nonempty clusters. Empty clusters may be retained with zero weight. Opposite parities use different $q,r$. For positive indices approximate the block $I_q\times I_r$ by the constant $8/(q^2-r^2)$. Indeed the argument perturbation is at most $C\tau(q+r)$, less than half the center separation for small $\tau$. The error block has operator norm at most
$$
 C\sqrt{n_qn_r}\frac{\tau(q+r)}{(q^2-r^2)^2}
 \le \frac{C'\tau^2}{(q-r)^2}.
$$
Its total operator norm is $O(\tau^2)$ by the row and column sum test on the cluster norms.

On normalized cluster constants the leading matrix is
$$
 8\sqrt{n_q/q}\ \frac{\sqrt{qr}}{q+r}\ \frac{1}{q-r}\ \sqrt{n_r/r}.
$$
It vanishes on clusterwise zero sums. The outer diagonal factors cost $O(\sqrt\tau)$ each. On integer indices $1/(q-r)$ with diagonal zero has norm at most $\pi$ by Fourier series of the bounded sawtooth $i(\pi-x)$ on $(0,2\pi)$, up to sign convention. Restricting to opposite parities does not increase the norm. Entrywise multiplication by $\sqrt{qr}/(q+r)$ costs at most $1/2$: these numbers are inner products of $s\mapsto \sqrt q e^{-qs}$ on $s>0$. Compress the matrix tensored with the identity by sending a basis vector to itself tensored with that function. This proves the desired same-sign bound. The negative indices give the same estimate.

For opposite signs the block norms are bounded by $C\tau\sqrt{qr}/(q^2+r^2)$, with row sums $O(\tau)$ by splitting at $r=q$ and likewise for the column sums. This proves the cross estimate. Thus the Gram operator is bounded above and uniformly positive. Inverting it followed by synthesis interpolates arbitrary signed data. Extend positive-index data by conjugation and take the real part of the solution to get (1).

## 2. Applying the mixed variation at equality

Use problem notation, $J=j+1$, $K=k+1$, $M_{jk}=\langle\phi_j,\mu\phi_k\rangle$, and interaction endpoint $P=e^{iHT}\psi(T)$. In the ground-state phase chart set
$$
 F(u)=\left(\arg P_0,\ (J^{3/4}P_j)_{j\ge1}\right)
     \in\mathbb R\oplus\ell^2(\mathbb N_{>0};\mathbb C).
$$
All maps are over the reals. I recall the analytic estimates from #4838 and #5400. For background see [Boussaïd and Duca](https://arxiv.org/abs/2504.16641). The [fixed-point Hermite asymptotic](https://dlmf.nist.gov/18.15#v) and lowering recurrence give
$$
 \phi_j(\pi)=cJ^{-1/4}(\cos\theta_j+O(J^{-1/2})),\quad
 c=2^{1/4}/\sqrt\pi,\qquad
 b_j=\phi_0(\pi)\phi_{j-1}(\pi)/\sqrt{2j}\quad (j\ge1).
$$
The latter equality follows from the boundary Wronskian
$2(j-k)M_{jk}=\phi'_j(\pi)\phi_k(\pi)-\phi_j(\pi)\phi'_k(\pi)$.
Thus $J^{3/4}b_j=d\cos\theta_{j-1}+o(1)$ with $d=c\phi_0(\pi)/\sqrt2$. No $b_j$ vanishes since Hermite polynomials have algebraic roots. In particular $Y$ embeds continuously into $X$.

The Duhamel integral with source $u(s)\mu z(s)$ has $C_t X$ norm bounded by $C_T\|u\|_2\|z\|_{C_t X}$. On pairs of neighboring dyadic blocks use the ordinary bounded multiplier in physical space with comparable weights and bounded overlap. On the remaining blocks $J^{3/4}|M_{jk}|K^{-3/4}\le C/K$ by the Wronskian. For each $k$, sum the squared Fourier integrals over $j$ by Bessel on periods of length $\pi$, extending truncated intervals by zero. Sum their norms over $k$ by Cauchy–Schwarz with $1/K$. The estimates on shrinking subintervals give time continuity in interaction coordinates. The Neumann series gives analyticity near zero. The derivative $L=F'(0)$ has phase row $-b_0\int u$ and excited rows $-iJ^{3/4}b_j\int u(t)e^{2ijt}dt$.

Let $Dv$ be $v$ on $(0,a)$, $-v(t-\pi)$ on $(\pi,\pi+a)$ and zero elsewhere. Then $LD=0$. Put $h=D1$, and project by $Q$ onto the weak excited rows $W$. As in #5400, for the derivative on these rows
$$
 QF''(0)[h,Dv]_j
 =\frac{id a}2\sin\theta_{j-1}\int_0^a v(t)e^{2ijt}dt+(\mathcal R v)_j,\quad
 \limsup_{m\to\infty}\|\mathcal R\|\le C\tau .                     \tag{2}
$$
Here the folded weight is **constant** at the endpoint. To verify (2), write $A_l(t)=\int_t^{t+\pi}h(s)e^{2il(s-t)}ds$. For $0<t<a$ this equals $\int_0^a\operatorname{sgn}(s-t)e^{2il(s-t)}ds$. It is bounded by $C/(1+|l|)$. In the ordered quadratic Dyson term, subtracting the two translated $v$ insertions leaves exactly
$$
 -\int_0^a v(t)e^{2ijt}\sum_{k\ge0}J^{3/4}M_{jk}b_k
       [A_{j-k}(t)-A_k(t)]dt .
$$
Here the prefix term uses $A_k$: the difference of the two prefixes is $-\int_t^{t+\pi}h(s)e^{2iks}ds$ before factoring out $e^{2ikt}$. This corrects the negative subscript on that term in #5400 under the stated definition of $A_l$. The bounds there are unchanged since $|A_k|=|A_{-k}|$.

For $j/2\le k\le2j$ the coefficient is at most $C/(1+|j-k|)$ in modulus. The $A_k$ terms cost $O(\log J/J)$ per row, square summable. For $A_{j-k}$ the part with $|l|=|j-k|>R$ costs $O(1/R)$ in operator norm by Bessel applied separately to $v A_l$. For fixed $l\ne0$ the coefficient equals
$$
 d\frac{\sin(l\pi/2)}{\pi l}\cos(\theta_{j-1}+l\pi/2)+o(1).
$$
The diagonal costs $O(\tau)+o(1)$ by Bessel and $|M_{jj}|\le1$. The odd terms give (2) by the $L^2$ Fourier series $\sum_{l\ {\rm odd}}e^{2ilx}/l=(i\pi/2)\operatorname{sgn}(\sin 2x)$ and $\operatorname{sgn}(\sin 2(s-t))=\operatorname{sgn}(s-t)$ almost everywhere on the integration square.

For $k>2j$ the coefficient bound $C/K$ gives $O(1/J)$ row norms including both kernels. For $k<j/2$ the same bound costs $O(\log J/J)$ for $A_{j-k}$. For $A_k$ the Wronskian and lowering formula improve the coefficient bound on weak rows to $C[(\tau+J^{-1/2})/K+1/\sqrt{JK}]$. Bessel for each $v A_k$ and the extra $1/K$ make the sum $O(\tau+m^{-1/2})$ in operator norm. This proves (2).

By (1) the leading operator has a uniformly bounded right inverse, since the sine is bounded away from zero. Choose $\tau$ small, then $m$ large. Neumann inversion gives $B$ into $\ker L$ with $QF''(0)[h,Bz]=z$ and $\|B\|$ bounded independently of large $m$.

## 3. Local coverage

For clarity, the two-scale argument of #5400 now works without an endpoint loss. On the other rows $L$ has an exact right inverse $A$ with $QLA=0$ by real Fourier synthesis on $(0,\pi)$, including the constant phase coefficient. Its norm need only be finite at fixed $m$.

Write $N=F-L$ and take $u=s(h+Bz)+s^2Ay$. For target $s^2 f$, use
$$
 y=(1-Q)(f-s^{-2}N(u)).
$$
On bounded sets the right side converges in $C^1$ as $s\downarrow0$ to $(1-Q)(f-F''(0)[h+Bz,h+Bz]/2)$, independent of $y$. Thus for bounded $z,f$ it contracts a large fixed $y$ ball for sufficiently small $s$. The resulting $y(z)$ and its derivative stay bounded. Substituting into the weak equation leaves
$$
 z=Qf-QF''(0)[h,h]/2-QF''(0)[Bz,Bz]/2+o_{C^1}(1).
$$
First take a small fixed radius so the quadratic term is Lipschitz with constant below $1/4$ on the $z$ ball, uniformly in large $m$. Then fix $m$ so the constant tail at $h$ is below a quarter of the radius. Choose the bound for $\|f\|$ below a quarter and finally take $s$ sufficiently small. Another contraction gives the claimed coverage with cost $O(s)$. Norm preservation recovers the ground modulus. The phase chart is Lipschitz near the ground state, and free rotation preserves $X$. This proves the result without extra frequency control or any projected target restriction.

Run **python -I -B check.py** with NumPy. The checks compare finite signed Gram matrices, center approximation errors and the ordered-integral identity. They do not substitute for the infinite operator-norm estimates.
