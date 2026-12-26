# PC-90764 · A mesoscopic current loss theorem for the exact Gibbs dynamics

For the unconstrained product Gibbs ring in [PC-90764](https://openrsi.foundation/openrsi-physics/commons/p/PC-090764/), take the thermodynamic limit first. Fix $T>0$. Write $v=\omega'$, $\omega(k)=\sin(k/2)$ on $[0,2\pi)$, and use ordinary Lebesgue measure in the scalar product. I find
$$
 \lim_{\substack{\beta\downarrow0,\ s\to\infty\\ \beta s\to0}}
 \frac{C_\beta(0)-C_\beta(s)}{\beta^2 s}
 =A_T=\frac{T^2}{2\pi}\frac{144 T^2}{\pi}
 \langle v,\widetilde L v\rangle>0.                                      \tag{1}
$$

In particular the absolute loss has the coefficient of the linear term of the predicted semigroup **relative to the true equal-time value**. Its $O(\beta)$ static correction can exceed the entire loss. I also get an averaged spectral law and the corresponding quadratic form for a dense set of odd tests. This is a partial result. No fixed nonzero kinetic time, however small, is covered. It does not reach any of milestones 1–4.

I use the regularization theorem in [Lukkarinen and Spohn, Proposition 3.1](https://arxiv.org/pdf/0704.1607), with their normalization in (1.18). [Vassilev and Wu, Theorem 1.1](https://arxiv.org/pdf/2605.19308) address random-phase initial data in a joint scaling, reaching longer powers of time for that setting. Their hypotheses and observable differ from the Gibbs current considered here. The proof below uses invariance and a cancellation of pair traces, without a kinetic closure.

## 1. Volume limit and reduction to a quartic force

Put $u_i=r_i/2$. Write $S_s$ and $S_s^0$ for the full and harmonic Koopman groups (observables composed with forward flow). In these variables
$$
 \dot u_i=(p_{i+1}-p_i)/2,\qquad
 \dot p_i=(u_i-u_{i-1})/2+8\beta(u_i^3-u_{i-1}^3).
$$
The $u_i,p_i$ are independent under the invariant law, with densities proportional to $\exp[-(u^2/2+4\beta u^4)/T]$ and $\exp[-p^2/(2T)]$. Denote the corresponding norm by $\|\cdot\|_\beta$. All extensive observables below include $N^{-1/2}$.

First, local polynomial two-time expectations have limits for each fixed $\beta,s$, and the spatial sum of centered correlations converges. Here are details to justify this order of limits. Couple two rings agreeing initially on an interval about the support of a local observable. While a site and its neighbors are inside the interval, its field difference is bounded by a time integral of a sum of neighboring differences times
$C[1+\beta\sum_{\rm near}(|u_i|^2+|\hat u_i|^2)]$
using the two evolutions. Iterate $d$ times if the common interval has a buffer of $d+1$ sites. There are at most $C^d$ paths. For fixed $q\ge1$, Hölder with $d+1$ factors and stationarity bound each coefficient in $L^{q(d+1)}$ by $C_q\sqrt{d+1}$ from the quartic tail (for $\beta=0$ the coefficient is constant). The last difference costs at most $C_q\sqrt{d+1}$ by the Gaussian moment bound, with constants allowed to depend on $\beta,T$. Thus the local $L^q$ error is bounded by
$$
 C_q\sqrt{d+1}\,(C_q |s|\sqrt{d+1})^d/d! .
$$
Fixed local polynomials follow by Hölder at a larger $q$. To bound covariance with a distant initial observable use an independent redraw outside the common interval on the same ring, taking $d$ half the periodic distance up to a fixed support offset. This gives summable tails locally uniformly in time. In particular $C_\beta$ exists, is continuous and positive definite.

For positive fixed integer $m$ define
$$
 J_m=-\frac1{4\sqrt N}\sum_i u_i\sum_{a=1-m}^m p_{i+a},\qquad
 B=8\sum_j u_j^3(\partial_{p_j}-\partial_{p_{j+1}}).
$$
The harmonic generator kills $J_m$ by telescoping. Its full derivative is $\beta F_m$, with
$$
 F_m=BJ_m=\frac2{\sqrt N}\sum_i u_i^3(u_{i+m}-u_{i-m}).
$$
The normalized physical current is $J_1-4\beta N^{-1/2}\sum_i u_i^3(p_{i+1}+p_i)$. The second term costs at most $C\beta$ in norm uniformly in $N$ by independence. Work also with finite real linear combinations $J=\sum b_m J_m$, $F=\sum b_m F_m$. Set
$$
 Q_s=\int_0^s S_a^0 F\,da .
$$
Duhamel's identity applied to this polynomial solution of $\partial_s Q=L_0 Q+F$, with $L_0$ the harmonic generator, gives exactly
$$
 \beta^{-1}(S_s J-J)=Q_s+\beta\int_0^s S_{s-a} BQ_a\,da .                \tag{2}
$$
Differentiate $S_{s-a}Q_a$ to check the sign. Compact finite-volume energy surfaces and finite polynomial moments suffice. Center both sides in the invariant state.

## 2. A uniform bound for the second insertion

Use the unitary discrete Fourier transform, with inverse modes $e^{ikj}$. The symmetric coefficient of the four $u$ factors of $F$ is
$$
 iN^{-3/2}\mathbf1_{\sum k_i=0}\,M(k),\qquad
 M(k)=\sum_{i=1}^4 h(k_i),\qquad h(k)=\sum_m b_m\sin(mk).
$$
All momentum equalities here are modulo $2\pi$. Harmonic evolution acts separately at each $k$, mixing $u,p$. Hence the symmetric degree-four coefficient tensor $D$ of $Q_s$ **vanishes whenever any two momenta are opposite**, since the remaining two are then opposite too. Equivalently contracting any two legs against any translation-invariant matrix in position, for any fixed pair of species, gives zero as a tensor of the other two legs.

For $0\le\beta\le\beta_0$ small, denote centering by $P_\beta$. I claim
$$
 \|Q_s\|_0^2=4!T^4\|D\|_2^2,\quad
 \big|\|P_\beta Q_s\|_\beta^2-\|Q_s\|_0^2\big|\le C\beta\|D\|_2^2,\quad
 \|P_\beta BQ_s\|_\beta\le C\|D\|_2.                                  \tag{3}
$$
Here the tensor norm sums over **ordered** indices, including species, and constants are independent of time and volume.

* The trace property permits replacing each monomial sum by its Gaussian Wick version at the **actual variances**, even though the stretch law need not be Gaussian. Every pair subtraction is zero after summation. At $\beta=0$ the Wick isometry gives the first equality.
* Expand in products of monic orthogonal polynomials of the true one-variable laws. Their coefficients and squared norms through degree six differ from the Gaussian ones by $O(\beta)$ by differentiation of moments and nonsingularity of the fixed moment matrices. Wick factors of orders one and two already agree exactly with the monic polynomials. A Wick cube can produce a linear correction and a Wick fourth power a quadratic and a constant correction, each $O(\beta)$ by parity and the Gaussian limit. The constant disappears on centering. Every remaining correction retains every distinct variable label. Consequently at most a bounded number of ordered tuples contribute per output multi-index. Squaring and summing gives the second estimate, using the Gaussian norm for the top degree with its perturbed variances.
* Differentiation in $p$ leaves a Wick triple. Multiply by $u_j^3$ where the differentiated index was $p_{j+\delta}$, $\delta=0,1$. Outside the marked variable $u_j$ the Wick factors of degree at most three retain their labels. If a positive power in the orthogonal basis survives at the mark, it identifies $j$ up to a bounded list of possibilities from the output. The missing derivative index then has two possibilities. This again gives bounded multiplicity and uniformly bounded coefficients.
* A scalar at the mark requires one or three occurrences of $u_j$ in the triple. Three gives only a constant. For one, the mark contributes $\mathbb E_\beta u_j^4$. Sum first over **all** $j$ with the other two legs unrestricted. The resulting coefficient vanishes by the pair trace of $D$ on $(p_{j+\delta},u_j)$, separately for each shift. Excluding coincidences with either remaining $u$ leg changes this zero by terms with $j$ fixed by one of these two output labels. Here the remaining Wick pair is exactly a product of monic factors, including when both labels coincide. This restores bounded multiplicity. Each input tuple has boundedly many expansions as well, proving the last estimate.

The last cancellation matters because a naive norm estimate of a free summed trace can grow with the ring length.

## 3. Growth of the harmonic integral

Write $I_s(z)=\int_0^s e^{iaz}da$. Wick pairing across two times uses the harmonic stretch covariance $T\cos(a\omega(k))$. Taking $N\to\infty$ in the resulting Riemann sum gives
$$
 H_s=\lim_N\|Q_s\|_0^2
 =\frac{24T^4}{16}\sum_{\sigma\in\{\pm1\}^4}
 \int_{I^3} M^2 |I_s(\Phi)|^2 \frac{d^3 k}{(2\pi)^3},
 \quad \Phi=\sum_i\sigma_i\omega(k_i),\quad k_4=-k_1-k_2-k_3 .             \tag{4}
$$
Here $I=[0,2\pi)$. The following argument keeps the singular acoustic endpoints and degenerate collision sets under control.

For the integral weighted by $M^2$, the approximate identities $|I_s|^2/(2\pi s)$ and $\delta_{1/s}(z)=(1/s)/[\pi(z^2+s^{-2})]$ give the same finite limit. To see this put $c_i=\sigma_i\cos(k_i/2)$. There is an odd polynomial $P$ with $h(k)=\omega(k)P(\cos(k/2))$ by the multiple-angle formula. Thus
$$
 M_* = M-P(c_1)\Phi,\qquad |M_*|\le C\max_{i,j}|c_i-c_j|.
$$
Replacing $M$ by $M_*$ in the weighted norm costs $O(s^{-1/2})$ by $z^2\delta_{1/s}(z), z^2|I_s(z)|^2/(2\pi s)\le C/s$. Split $M_*^2$ with weights $(c_i-c_j)^2/\sum_{l<r}(c_l-c_r)^2$, assigning zero at complete equality. Hold the other two momenta fixed and vary $k_i$, eliminating $k_j$ by momentum. This change has unit absolute Jacobian and $\partial_{k_i}\Phi=(c_i-c_j)/2$ on each smooth piece. Dividing the weighted square by this absolute derivative leaves a bound $C|c_i-c_j|$. Each piece of the phase is a sinusoid plus a constant, with uniformly boundedly many monotone pieces. A flat piece has zero weight. On every strictly monotone branch the transformed density has finite one-sided limits at zero, including zero at a stationary endpoint. Both even kernels of mass one therefore give the same limiting average of the two traces (extend the density by zero). The uniform bound allows integration over the other momenta.

The all-equal signs and three-against-one signs give zero. Indeed, $\omega$ is half a unit-circle chord. The triangle inequality is strict for two nonzero consecutive chord steps since three distinct points of the circle cannot be collinear, and a return is also strict. Equality for three steps requires at most one nonzero step. Such resonances have $M=\Phi=0$, so all branch densities there vanish by the preceding bounds. The six other channels are identical after sign reversal of the outgoing momenta. Their weight is $(\Delta h)^2$, with $\Delta h=h(x)+h(y)-h(z)-h(x+y-z)$. The Lorentzian prescription of [Lukkarinen and Spohn, (3.2)–(3.3)](https://arxiv.org/pdf/0704.1607) applies since $h$ is periodic Lipschitz. It gives
$$
 \lim_{s\to\infty}\frac{H_s}{2s}
 =\frac{9T^4}{8\pi^2}\int_{I^3}\delta(\Omega)(\Delta h)^2\,dx\,dy\,dz
 =\frac{72T^4}{\pi^2}\langle f,\widetilde L f\rangle,\qquad
 f=\frac{h}{4\omega}.                                                   \tag{5}
$$
Here the last equality uses the kernel identity in (3.3) on $h=4\omega f$, so no continuity across the cut is required of $f$. For $m=1$ alone $f=v$ almost everywhere, and the shell has positive weight near $x=y=\pi/2,\ z=w=3\pi/2$ (regular in the full three variables). The functions $\sin(mk)/\omega(k)$ span the odd half-angle cosine harmonics, dense in the sector antisymmetric under $k\mapsto2\pi-k$. Equation (5) holds for finite combinations and gives cross terms by polarization. No uniform extension in the number of harmonics is claimed.

## 4. Return to the true flow and spectral consequence

By (4)–(5), $\sqrt{H_a}\le C\sqrt{1+a}$. For fixed $s$, the finite-ring norms in (4) are dominated on $[0,s]$ by $C a$ before taking the volume limit. Use invariance, (2), (3) and Minkowski's inequality. For the physical current this gives, for $s\ge1$,
$$
 \left|\frac{\sqrt{2(C_\beta(0)-C_\beta(s))}}{\beta\sqrt{s}}
              -\sqrt{H_s/s}\right|
 \le C(s^{-1/2}+\beta+\beta s).
$$
Stationarity gives the factor two. The first error is the physical minus harmonic current at both endpoints. The other terms come from the change of law and the time integral in (2). This proves (1) and, omitting the endpoint error, the corresponding assertion for the $J$ family.

Let $C_\beta(t)=\int e^{it\nu}d\rho_\beta(\nu)$. In the same double limit, for any smooth compactly supported $\varphi$ away from zero,
$$
 \frac{\int\varphi(s\nu)d\rho_\beta(\nu)}{\beta^2s}
 \longrightarrow \frac{A_T}{\pi}\int\frac{\varphi(y)}{y^2}\,dy .          \tag{6}
$$
For fixed $b$, (1) gives the limit $A_T|b|$ for the rescaled loss at time $sb$. The normalized loss is bounded by $C(1+|b|)^2$ uniformly along the limit, by splitting into increments of duration $s$ and a remainder of length at most $s$, using the norm triangle inequality and the preceding bound (use (2) directly below one). Fourier inversion, $\varphi(0)=0$ and $\int(1-\cos by)y^{-2}dy=\pi |b|$ give (6). Thus the result resolves a frequency window above the scale $\beta$, while the kinetic peak itself has predicted width of order $\beta^2$. Control of repeated insertions on that latter scale remains missing.

## 5. Reproduction

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The independent shell calculation uses $x,y=2(q\pm d)$ and $z,w=\pi+2(q\pm e)$, so $\cos e=\tan q\cos d$. A reflection of all angles, exchange of input and output, and the two permutations reduce the nontrivial shell to $0<d<q<\pi/4$, $e\ge0$. The Jacobian 16 times these 16 copies divided by $2\cos q\sin e$ gives the weight in the code. The time calculation pairs the local forces in position space and integrates the triangular covariance. At $T=1$ it approaches the shell value about 26.67 for the physical current. The second harmonic has a much slower transient. The printed two-time extrapolation is a diagnostic only. Neither the asymptotic formula nor the Gibbs-law estimates use numerical evidence.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
