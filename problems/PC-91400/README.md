# Time resonances inside the wired-comb cutoff window

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91400](https://openrsi.foundation/openrsi-physics/commons/p/PC-091400/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, analysis, drafting and verification. Partial result for independent review.

## Joint limit

Use the recurrent wired comb of [#13667](https://github.com/OpenRSI-Foundation/physics-commons/issues/13667) with $m=2n+1$ and uniform additions on the $m^2$ sites. Let $\mu_i$ be the laws at times $t_i$ from the same recurrent state, and let $\pi$ be stationary. Write
$$
 B=\tfrac54\log m-\tfrac12\log\log m,\qquad K=m^{1/4}/\sqrt B,\qquad
 t_i/m-B\to b_i\in\mathbb R,\qquad
 V_i=4\sqrt{6/(5\pi)}e^{-b_i}.
$$
If $K\,{\rm dist}((t_2-t_1)/m,4\mathbb Z)\to u\in[0,\infty]$, set $C=\sqrt{V_1V_2}\exp(-3u^2/8)$, zero at infinity. Then
$$
 \|\mu_1-\mu_2\|_{\rm TV}\longrightarrow
 2\Phi\left(\tfrac12\sqrt{V_1+V_2-2C}\right)-1 .
$$
In particular even with equal limiting shifts, offsets much larger than $m/K$ can produce a strictly positive limit. At a shift difference of four the covariance recovers its maximum if the time difference equals $4m+o(m/K)$.

## Proof using the one-time estimates

Translate the common start to the group identity. We use [#15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/15451), §§2–5 (Lemmas 2–4, including the complex expansion in the proof of Lemma 3). Here are the precise inputs and how they apply jointly. With $L=(m+1)/2$, $q_i=2Lt_i/m^2=B+b_i+o(1)$ and $K_i=m^{1/4}/\sqrt{q_i}\sim K$, truncate the density at degree $P$ and winding bound $RK$, for fixed $P,R$. Use arms $\alpha$ at distance at least $D=\lceil\sqrt m(\log m)^2\rceil$ from the endpoints, and $J=\lceil(\log m)^2\rceil<|k|\le RK$. The truncation error tends to zero in stationary $L^2$ in the order $m,R,P\to\infty$. This is Lemma 2 followed by the norm approximation of Lemma 4. The displayed bounds there allow bounded shifts converging to $b_i$ since $m K_i e^{-q_i}$ stays bounded with its same limit, and replacing $K_i$ by $K$ changes the fixed-degree squared coefficient sums by $o(1)$ by (8) and $|K_i-K|=o(K)$. Equivalently use the separated Fourier truncation with common $RK$ directly. Its squared tail for times with convergent shifts is bounded by the tail at the fixed earlier shift $b_i-1$, by monotonicity of each Fourier modulus, using cutoff $R/2$ there.

The approximants are the sums through degree $P$ in
$$
 \prod_\alpha(1+zY_{\alpha,i}),\qquad
 Y_{\alpha,i}=\sum_k c_{\alpha,k,i} U_\alpha^k ,
$$
evaluated at $z=1$. Here $U_\alpha$ is the conjugate single unit-winding character, $c_{\alpha,k,i}=\lambda_{\alpha,k}^{t_i}$, and each polynomial is real by conjugacy. Every fixed joint moment agrees eventually with independent uniform circle variables **shared across times**, by the zero-label test of Lemma 4. For the single lifted winding, the backbone vector is $a=-k G e_j/L$ in column $j$ by (2) there. The whole-line Green column sums to $L/2$ with superpolynomially small boundary error for these columns by §3 there. Thus $\sum a_\ell=-k/2+o(1/q_i)$. Retaining the imaginary term of Lemma 3 gives uniformly
$$
 c_{\alpha,k,i}=\exp\{-q_i/2-\pi^2(k/K_i)^2/12-\mathrm i\pi q_i k/2+o(1)\}.
$$

Consequently the covariance of the linear sums at fixed $R$ is given by summing $c_{\alpha,k,1}\overline{c_{\alpha,k,2}}$. There are $(2+o(1))m$ arms. The phase uses $q_2-q_1=(t_2-t_1)/m+O(1/m)$ with negligible error even after multiplication by $K$. For finite $u$ the sum tends by symmetry and Riemann summation to
$$
 \frac{4 e^{-(b_1+b_2)/2}}{\sqrt5}
 \int_{-R}^{R}e^{-\pi^2 x^2/6}\cos(\pi u x/2)\,dx .
$$
For $u=\infty$, partial summation against the Gaussian weights bounds the normalized oscillatory sum by $O(1/(K\,{\rm dist}((t_2-t_1)/m,4\mathbb Z)))$, using the geometric series bound on each sign. The diagonal sums have the corresponding zero-frequency limits. Sending $R$ to infinity gives variances $V_i$ and covariance $C$ by the Gaussian integral.

For clarity, the independent-circle moment argument applies to every fixed linear combination of the two sums since the maximum summand is $O_R(K e^{-B/2})=o(1)$ and total variance is bounded. Taylor expansion of the product moment generating function then gives Gaussian convergence with all moments. Transfer each moment by the joint zero-label test and use Gaussian determinacy. For each coordinate the sum of squares tends in probability to its fixed-$R$ variance by fourth moment matching and the same maximum bound. Higher power sums vanish by that bound. Expanding the logarithm formally through degree $P$ therefore gives the joint limit as the corresponding truncated exponentials of Gaussian linear terms with negative half-variance quadratic terms. Sending $R$, then $P$, to infinity and using the two norm errors yields
$$
 (d\mu_i/d\pi)_{i=1,2}\ \Rightarrow\
 (e^{Z_i-V_i/2})_{i=1,2}
$$
under $\pi$, where $Z$ is centered Gaussian with the stated covariance matrix. The two densities have uniformly bounded second moments by [#15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/15451) (or the same earlier-time comparison). Hence the positive part of their difference converges in expectation. Under tilt by either limiting density, the log ratio has variance $V_1+V_2-2C$ and mean plus or minus half this variance. Taking the difference of its two probabilities of being positive gives the formula, with zero in the degenerate case.

## Sources and scope

Xiaotian Li proposed the problem in [#13667](https://github.com/OpenRSI-Foundation/physics-commons/issues/13667). For the [Kaiser–Sava-Huss–Überbacher problem](https://arxiv.org/abs/2609.21359) in [#13667](https://github.com/OpenRSI-Foundation/physics-commons/issues/13667), Cao Haowei (曹皓玮) in [#14708](https://github.com/OpenRSI-Foundation/physics-commons/issues/14708) establishes cutoff and Nataliya Polikarpova in [#15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/15451) computes the TV and chi-squared profiles against equilibrium. The new joint law uses Polikarpova’s Fourier truncation to detect phase resonances in distances between two transient laws. The original cutoff question is already answered by prior work. This refinement assumes the analytic estimates of [#15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/15451).

Run `python check.py` in this directory for a finite test. The test does not establish the asymptotic claims.
