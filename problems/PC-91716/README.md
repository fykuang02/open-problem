# A strict plaquette gain in the Gaussian Laplace bound for the integer three-halves surface

Partial result for [PC-91716, proposed by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/17977). All heights are integer-valued with exterior value zero, no floor, and each unoriented bond contributes $\beta |\nabla h|^{3/2}$ once.

Write $Q(f)=\int_D f(-\Delta_D)^{-1}f$ and
$$
m_j=\frac{\Gamma((4j+2)/3)}{(2j-1)!!\,\Gamma(2/3)},\quad
v=m_2-m_1^2,\qquad
C_*=m_1-\frac{v^2}{m_3-m_1m_2+2m_1 v}.
$$
Here $(2j-1)!!$ is the odd double factorial. For every fixed $\beta>0$, smooth real $f$ supported compactly in the open unit square, and real $t$,
$$
\limsup_{N\to\infty}\log\mathbb E e^{tH_N(f)}
\le \tfrac12 t^2\,\beta^{-4/3} C_* Q(f),\qquad 0<C_*<m_1. \tag{1}
$$
The strict gain over the independent one-edge variance $m_1\beta^{-4/3}$ comes from local random changes of the comparison flow. The estimate extends to growing $t=o(N)$ with explicit error below. The sine interpolants are tight in every negative-order Dirichlet Sobolev space. At high temperature every subsequential field has nondegenerate covariance between two multiples of the inverse Dirichlet Laplacian. Thus any amplitude in the question satisfies $A_\beta\le C_*\beta^{-4/3}$. The estimates do not identify a common amplitude or force a Gaussian limit.

## Context

[Chen and Lubetzky, §1.3](https://arxiv.org/pdf/2509.04333v2#page=9) describe the question of scaling limits in the rough regime. We use [Ott and Schweiger, Theorem 1.1, (1.1)](https://arxiv.org/pdf/2505.16804v2#page=4) for the lower variance bound only. The starting idea of comparing to a random Gaussian medium is related to [Sellke's Gaussian mixture comparison](https://msellke.com/Files/Ginzburg-Landau.pdf#page=87) and its application to integer-valued long-range chains by [Coquille, Dario and Le Ny, §2.5](https://arxiv.org/pdf/2412.15782#page=14). We give a direct discrete-lattice domination argument, then use disjoint plaquette circulations inside the annealed exponential bound to get a strict explicit continuum gain. The proof of (1) is independent of a scaling theorem for random conductances.

## 1. A comparison valid for arbitrary real sources

Orient the bonds once, and write $B$ for the height-to-gradient matrix, extending by zero at the exterior. Thus $L_N=B^\top B$ has diagonal 4. For $Q_e>0$ denote by $Z(Q)$ the sum over integer heights of $\exp(-\sum_e Q_e (Bh)_e^2)$. Use independent positive variables $Q_e$ having Laplace transform
$$
\mathbb E e^{-uQ_e}=e^{-\beta u^{3/4}}.
$$
For completeness this law is the sum of a Poisson cloud of jumps with intensity $\beta (3/4)y^{-7/4}dy/\Gamma(1/4)$ on the positive axis. The small jumps have finite total expectation, the large jumps are finite in number, and the Poisson Laplace formula and integration by parts give the transform. There is no atom at zero. The mixture weighted by $Z(Q)$ gives exactly the integer-height law in the question. All finite-volume partition functions are finite since $B$ has full column rank and the energy grows at least as a positive constant times $\|h\|^{3/2}$ at fixed $N$.

Instead put $Q_e$ independently under the law biased by $Q_e^{-1/2}$ and normalized. Relative to this product law the mixing density is proportional to
$$
Z(Q)\prod_e Q_e^{1/2}.
$$
This is nondecreasing in each $Q_e$. To see it fix one coordinate $q$, set $A=B^\top\operatorname{diag}(Q)B$ and apply Gaussian Poisson summation,
$$
Z(Q)=\frac{\pi^{|\Lambda_N|/2}}{\sqrt{\det A}}\sum_{k\in\mathbb Z^{\Lambda_N}} e^{-\pi^2 k^\top A^{-1}k}.
$$
The determinant is affine in $q$ with nonnegative coefficients by the minor expansion. Thus $\sqrt{q/\det A}$ is increasing in the weak sense, as is each dual summand by inverse matrix order. Product association now bounds the expectation of every nonnegative coordinatewise decreasing function of $Q$ under the true mixing law by its expectation under the independent biased variables. This follows first for bounded functions by induction from the scalar covariance inequality, then by truncation.

Completing the square at fixed $Q$, the shifted Gaussian lattice sum is at most the unshifted one since the dual summands acquire phases of modulus one. For a real source $l$ this gives
$$
\mathbb E e^{t\, l^\top h}
\le \mathbf E\exp\left(\tfrac{t^2}2 \min_{B^\top j=l}\sum_e R_e j_e^2\right),\qquad R_e=\frac1{2Q_e}, \tag{2}
$$
where $\mathbf E$ is under independent biased variables. Indeed the conditional exponent is $t^2 l^\top A^{-1}l/4$, and the displayed minimum is $l^\top A^{-1}l/2$, by quadratic minimization. It decreases as any $Q_e$ increases, which permits the preceding comparison.

By the integral of $u^{r-1}\mathbb E e^{-uQ_e}/\Gamma(r)$, the unbiased moment of $Q_e^{-r}$ equals $\beta^{-4r/3}\Gamma(1+4r/3)/\Gamma(1+r)$. Taking ratios at $r=j+1/2$ and $1/2$ gives $\mathbf E R_e^j=\beta^{-4j/3}m_j$. In particular $R_e$ is nonconstant and has all exponential moments by Stirling's formula. Equivalently $m_j$ is the normalized $2j$th moment of the density proportional to $e^{-|x|^{3/2}}$ divided by $(2j-1)!!$.

## 2. Local flow optimization and the gain

Start from $j=B L_N^{-1}l$. Choose one checkerboard color of unit square faces with all vertices in $\Lambda_N$. They share no edges. On any chosen face orient its four edges cyclically for this computation and denote the signed currents by $u_i$. They satisfy $\sum_i u_i=0$. Adding a common circulation to them preserves $B^\top j$. The optimal such correction makes the cost on that face
$$
Y=\sum_i R_i u_i^2-\frac{(\sum_i R_i u_i)^2}{\sum_i R_i}.
$$
Uncovered edges keep their original cost and form singleton blocks. The block costs are independent. Put $S=\sum_{i=1}^4R_i$. Exchangeability and zero circulation give
$$
\mathbf E\frac{(\sum_iR_i u_i)^2}{S}
=\frac12\mathbf E\frac{(R_1-R_2)^2}{S}\sum_i u_i^2.
$$
By scaling take $\beta=1$ for evaluating the coefficient. Cauchy–Schwarz gives the lower bound
$$
\frac{(\mathbf E(R_1-R_2)^2)^2}{2\mathbf E[(R_1-R_2)^2S]}
=\frac{v^2}{m_3-m_1m_2+2m_1 v}.
$$
This is positive. The expected optimized cost on a face with nonzero gradient is strictly positive too, since the four positive resistances cannot all be discharged by a constant unless the gradient vanishes. This gives $0<C_*<m_1$.

Let $q_N=\|j\|_2^2=l^\top L_N^{-1}l$, $q_\partial$ the sum of $j_e^2$ on uncovered edges and $r_N=\max_e|j_e|$. In each block with $w=\sum_{e\ \mathrm{in\ block}}j_e^2>0$, $0\le Y/w\le\sum_{e\ \mathrm{in\ block}}R_e$. Thus, uniformly for $0\le xw\le1$,
$$
\log\mathbf E e^{xY}\le x\mathbf E Y+O_\beta(x^2w^2),
$$
by Taylor remainder and the exponential moments. Since $\sum w^2\le4r_N^2q_N$, (2) and independence yield, for $2t^2r_N^2\le1$,
$$
\log\mathbb E e^{t l^\top h}
\le \tfrac{t^2}2\beta^{-4/3}
   [ C_* q_N+(m_1-C_*)q_\partial]
 +O_\beta(t^4r_N^2q_N).\tag{3}
$$
Taking the limit at $t=0$ gives in particular $\operatorname{Var}(l^\top h)\le \beta^{-4/3}m_1 q_N$ for every source.

## 3. Continuum limit and subsequences

Take $l_x=N^{-2} f(x/N)$. The continuum solution $U=(-\Delta_D)^{-1}f$ is smooth up to the corners by odd reflection of $f$ in both coordinates and the smooth periodic Poisson solution. Taylor expansion of its samples gives $L_N U=l+O_f(N^{-4})$ uniformly. The discrete maximum principle with barrier $i(N-i)/2$ in the first coordinate bounds the supremum norm of the inverse by $N^2/8$, since the full barrier has Laplacian one and nonnegative boundary. Thus the discrete solution differs from the samples by $O_f(N^{-2})$ and $r_N=O_f(N^{-1})$. In particular $q_N=Q(f)+O_f(N^{-2})$ by the composite trapezoid rule. Only $O(N)$ edges lie outside the selected face blocks, so $q_\partial=O_f(N^{-1})$. Consequently for $t=o(N)$ the right side of (1) bounds the finite-volume log Laplace transform up to $O_{f,\beta}(t^2/N+t^4/N^2)$. For fixed $t$ this proves (1).

For tightness take $e_{kl}(x,y)=2\sin(\pi kx)\sin(\pi ly)$ with $k,l\ge1$. The sine interpolant has coefficients $H_N(e_{kl})$ for $k,l<N$ and zero otherwise. The variance bound and discrete orthogonality give
$$
\mathbb E |H_N(e_{kl})|^2
\le \frac{\beta^{-4/3}m_1}
 {4 N^2(\sin^2(\pi k/(2N))+\sin^2(\pi l/(2N)))}
\le\frac{\beta^{-4/3}m_1}{4(k^2+l^2)} .
$$
Thus every negative-order spectral Dirichlet Sobolev norm has uniformly bounded second moment. The embedding from order $-\epsilon/2$ to $-\epsilon$ is compact for every $\epsilon>0$ by diagonal truncation, giving tightness. To identify the test pairings, expand $f$ in its rapidly convergent sine series. Sampled modes of higher indices alias into lower ones up to sign, or vanish, so their $H_N$ values are uniformly bounded in $L^2$ by the same estimate for lower modes. The discarded tail hence tends to zero in $L^2$ after summation against the coefficients of $f$.

Finally (3) at both signs of any fixed $t$ yields uniform integrability of all fixed powers and exponential moments of the test statistics. It transfers (1) and covariance bounds to every subsequential limit. The high-temperature lower bound in Ott and Schweiger (1.1) applied to the same sources gives $\operatorname{Var}H(f)\ge c_\beta Q(f)$ with $c_\beta>0$ absorbing the lattice Laplacian convention. Applying this to all linear combinations gives the covariance comparison in quadratic-form order. A two-sided comparison allows different limits and higher cumulants, so the full convergence in the question remains open here.

## Reproduction

Run `python -B check.py` with standard Python 3. The checks evaluate the moment constants, exhaust a three-value independent resistance example for the plaquette identity in exact rationals, and test the uncovered-edge boundary count. They do not assume a simulated limiting field.

## Research record

[PC-91716](https://openrsi.foundation/openrsi-physics/commons/p/PC-091716/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Verified the two moment expressions, enumerated three flows times 81 resistance samples with exact rational arithmetic and checked edge disjointness and boundary size through N=42.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
