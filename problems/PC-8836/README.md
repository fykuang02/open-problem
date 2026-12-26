# PC-8836 · A curvature obstruction to adding resonance rates in the quintic chain

**Scope.** The reported slope does give a constraint on higher orders, but its small regression error also tests the very procedure used to infer the fractions. I find an obstruction for a sum of positive, energy-independent golden-rule channels. I also give finite-grid near-resonance paths, a time-local calculation for the original chain, a joint size–energy lower bound and a sharp initial well test. None of these measures the individual dressed rates at equipartition.

The numerical target is [Fu et al., Fig. 1(c) and §3](https://arxiv.org/pdf/2603.23347), with quintic slope $-3.426\pm0.022$. The suggested mechanism involves skewed spectra and higher orders. [Fu et al., Entropy 2025](https://www.mdpi.com/1099-4300/27/7/741) study asymmetry, including a different piecewise harmonic model. I use no measured linewidths from that model. [The study of exact five-wave normal forms](https://arxiv.org/abs/2502.21293) concerns periodic chains. Here the number $N$ counts bonds between fixed ends. This distinction affects even the existence of exact resonances. The quartic and pinned-chain arguments in the preceding research set do not address these effects.

## 1. Rate fractions and the curvature they would require

Scale displacements and momenta by $\sqrt\varepsilon$. The perturbation in the scaled Hamiltonian is $\lambda V_5$ with $\lambda=\varepsilon^{3/2}$. A connected tree made of $n$ quintic vertices has $5n-2(n-1)=3n+2$ external legs and amplitude of order $\lambda^n$. In a canonical expansion the same count follows from the Poisson bracket reducing degree by two. Thus the first two tree orders are five and eight, not five and six. Contractions, interference and singular denominators need separate consideration.

Test the specific null model
$$
 T_{\rm eq}^{-1}=R(\varepsilon)=\sum_{n\ge1} c_n\varepsilon^{3n},\qquad c_n\ge0 . \tag{1}
$$
It assumes that the inverse threshold time is proportional to one additive rate with **constant** coefficients throughout the fitted interval. Suppose the series is finite or converges in an open neighborhood. Writing $p_n=c_n\varepsilon^{3n}/R$ and $a=d\log R/d\log\varepsilon$,
$$
 a=3\sum n p_n,\qquad
 a'=9\operatorname{Var}_p(n)\ge(a-3)(6-a) ,
$$
where the prime differentiates in log energy. The inequality uses $(n-1)(n-2)\ge0$. A local exponent of 3.426 would require $\sum_{n\ge2}(n-1)p_n=0.142$, hence at most 14.2% total higher orders and exactly 14.2% if only eight-wave events supplement five-wave events. But at that point the exponent would change at a rate of at least 1.096 per unit log energy. A fitted exponent over an interval is not a local one.

**Regression test.** More sharply, $S=R/\varepsilon^3$ is convex in $x=\varepsilon^3$. Use three log energies $z_-<z_0<z_+$ from the fitted points, with gaps $d_\pm=|z_\pm-z_0|$. Let $a_*$ be the regression slope of $\log R$ on $z$, $p=a_*-3$, and $r_i$ the log residuals. Linear interpolation in $x$ yields
$$
 e^{r_0}\le w e^{-p d_-+r_-}+(1-w)e^{p d_++r_+},\qquad
 w=\frac{e^{3d_+}-1}{e^{3d_+}-e^{-3d_-}} .
$$
Consequently, for the full residual vector,
$$
 \sqrt2\|r\|_2\ \ge\
 -\log\left(w e^{-p d_-}+(1-w)e^{p d_+}\right). \tag{2}
$$
Indeed each endpoint residual minus the middle one is at most $\sqrt2\|r\|_2$. This test allows arbitrarily many higher orders.

I read five $N=8192$ quintic points in Fig. 1(c), approximately $0.00135$ to $0.005$ in energy. The following comparison is conditional on this reading and the regression convention. It requires only that the first, third and fifth have both log gaps at least 0.60 and the total log span at most 1.44. The chord ratio inside the logarithm is largest for the smallest allowed gaps because $x^{p/3}$ is concave. With both gaps 0.60 and $p=0.426$, (2) gives $\|r\|_2>0.116$. For five points an ordinary unweighted least-squares slope standard error of 0.022 implies
$$
 \|r\|_2=0.022\sqrt{3\sum_i (z_i-\bar z)^2}
 \le0.022\sqrt{15}\,(1.44/2)<0.062 .
$$
The two requirements are incompatible. The output includes a conservative slope variation as well. If the printed error denotes something else or additional points were fitted, the raw residuals are needed before applying (2). This is a quantitative rejection test for (1), not an unconditional rejection of higher-order scattering.

**What can evade it?** For positive rates $c_n(\varepsilon)\varepsilon^{3n}$ the local slope gains $\sum p_n\,d\log c_n/d\log\varepsilon$. Even a sole five-wave coefficient would need to change by a factor near $3.7^{0.426}\simeq1.75$ across the interval for a straight line with that exponent. Also a passage time $T=\int ds/R_s$ through many stages with different constant-coefficient rates is not (1). Writing $\mathbb E_T$ for weights $ds/(TR_s)$ and $a_s$ for the stage exponents gives
$$
 a=\mathbb E_T a_s,\qquad a'=\mathbb E_T a_s'-\operatorname{Var}_T a_s
 \ge(a-3)(6-a)-2\operatorname{Var}_T a_s .
$$
This follows by differentiating the normalized weights, assuming differentiation under the integral. A locally flat 3.426 would therefore require stage standard deviation at least 0.740, even in this more flexible model. Indeed a continuum of stages with $R_s=\varepsilon^3(s+\varepsilon^3)$ and measure $s^{-\theta}ds$ on $(0,1)$ gives $T\asymp\varepsilon^{-3-3\theta}$ for $0<\theta<1$, by substitution. Thus a straight fractional power need not correspond to fixed branching fractions.

## 2. Fixed-end mode kinematics and the first physical transfer

Let $B$ be the displacement-to-bond difference, $A=BB^T$, and $c_j(x)=\sqrt{2/N}\cos(\pi j(x+1/2)/N)$ for $x=0,\ldots,N-1$, $1\le j<N$. These are the orthonormal nonconstant stretch modes with $\omega_j=2\sin(\pi j/(2N))$. In the scaled stretches $U$ the equation is
$$
 U''=-A(U+\lambda U^4).
$$
Let $M=\lfloor N/10\rfloor$ and $H$ be the upper half. Products of four initial harmonics have cosine indices at most $4M$. Hence a **single** five-wave source from the initial packet has exactly zero projection on $H$, at any temporal linewidth that preserves the spatial selection rule. This statement alone does not constrain the flux after intermediate modes grow.

For fixed $N$ and bounded times expand $U=U_0+\lambda U_1+\lambda^2 U_2+\cdots$, with initial data fixed in harmonic units. The finite ODE gives analytic dependence for sufficiently small coupling. At the start,
$$
 U_1=-\tfrac12 t^2 A U_0(0)^4+O(t^3),\qquad
 \dot U_2=\tfrac23 t^3 A[U_0(0)^3 A U_0(0)^4]+O(t^4).
$$
The displacement mode has velocity $c_j^T\dot U/\omega_j$. Thus the upper harmonic energy divided by $N\varepsilon$ starts as
$$
 \frac{2\lambda^4 t^6}{9N}
 \sum_{j\in H}\omega_j^2 |c_j^T (U_0(0)^3 A U_0(0)^4)|^2
 +O(\lambda^4 t^7+\lambda^5 t^6).
$$
This is a two-vertex response. It is strictly positive at leading order for $N=8192$ almost surely. The $7M$ mode comes uniquely from the top excited harmonic seven times, with intermediate factor $\omega_{4M}^2>0$. A smooth common energy normalization at the initial time preserves this leading coefficient since it does not increase support. Higher coefficients cannot contribute at lower time order by Picard iteration. Calling the response entirely an independent eight-wave **rate** would count sequential five-wave propagation as an independent channel.

### Narrow quasi-resonances on the actual grid

In a cosine product require the spatial index $a+b+c+r=d$ and use temporal mismatch $|\omega_a+\omega_b+\omega_c-\omega_r-\omega_d|$. This realizes three incident modes and one low-frequency recoil beside the new mode. At $N=8192$, these triples give a path from initially occupied modes into $H$.

| incoming | recoil | output | absolute detuning, rounded |
|---|---:|---:|---:|
| 800, 566, 764 | 27 | 2157 | $4.435\cdot10^{-10}$ |
| 2157, 407, 492 | 60 | 3116 | $2.393\cdot10^{-9}$ |
| 3116, 584, 606 | 173 | 4479 | $7.175\cdot10^{-10}$ |

All recoil modes are initially occupied. The sums are below $N$, and the cosine interaction coefficients are nonzero. In a bare hard-cutoff model a uniform mismatch allowance $2.4\cdot10^{-9}$ is therefore sufficient to connect this band by three steps. The script checks the coefficients directly and gives another two-step path needing a larger allowance. A search can solve for the continuous recoil before rounding, using
$$
 4\cos\left(\frac{\pi S}{4N}\right)\sin\left(\frac{\pi(S+2r)}{4N}\right)
 =\omega_a+\omega_b+\omega_c,\qquad S=a+b+c .
$$
This is an existence bound, without a minimum-width or macroscopic-flux claim. Dressed frequency shifts as well as widths must be included in an experimental use of this test.

### What an order-resolved measurement would have to specify

For a concrete finite-order convention, in interaction variables $z_j=e^{i\omega_j t}(\omega_j Q_j+iP_j)/\sqrt{2}$ of the scaled system, split the exact quintic-vertex ODE into $\dot z=\lambda(f_<+f_>)$ by whether each monomial's absolute detuning is below its specified width. Include the conjugate equations. For bare frequencies or constant measured shifted carriers with their compensating linear terms treated separately, integrate each fast phase once. For clarity take the bare case. If $f_>=\partial_t G$ at frozen $z$, use $e^{i\Delta t}/(i\Delta)$ in $G$ on each fast monomial. Then
$$
 \frac{d}{dt}(z-\lambda G)=\lambda f_<-\lambda^2 D_zG(f_<+f_>).
$$
Here the derivative includes both complex variables and their conjugates. This gives an exact signed flux identity for the harmonic energy of any band by taking twice the real inner product with the dressed variable, plus the time derivative of the bare-minus-dressed energy. The second term is degree seven in the fields, thus an eight-leg contribution on pairing with the leading amplitude. One can split its summed detunings and repeat the integration by parts to any finite order, retaining both boundary terms and remainder. Changing the cut changes the partition. A pair of successive slow five-wave events is already included through the evolving arguments of $f_<$. A linewidth plot alone cannot determine the required time-dependent phase correlations or the boundary contributions. This explains why the data in a threshold-time plot are not order fractions.

## 3. A joint size and energy bound without any linewidth approximation

For $N=2^b$ every exact harmonic resonance is paired. Indeed put $\zeta=\exp(i\pi/(2N))$. Its minimal polynomial is $x^{2N}+1$, and $\omega_j=\zeta^{N-j}+\zeta^{-(N-j)}$. Replacing negative exponents using $\zeta^{2N}=-1$ gives distinct basis powers for all $j=1,\ldots,N-1$. There is no nonzero integer relation. Moreover a nonzero mismatch with $\sum_j |k_j|\le d$ is a nonzero algebraic integer in the real subfield of degree $N$. Its conjugates are bounded by $2d$, hence
$$
 |k\cdot\omega|\ge (2d)^{1-N} .
$$
The resulting small-divisor bound is deliberately crude. Nevertheless it controls **every** fixed power of time simultaneously in a joint regime.

Let $E=N\varepsilon<3/10$ and start inside the well. For integer $m\ge1$ put
$$
 u=E^{3/2},\quad d=3m+2,\quad D=(2d)^{N-1},\quad K=4d^2,\quad
 V=N(2\sqrt N)^5,\quad \rho=(4096 NKDV)^{-1},\quad B_*=8u/\rho .
$$
If $B_*\le1/2$, then
$$
 T_{\rm eq}\ge B_*^{-(m+1)} . \tag{3}
$$
In particular along dyadic sizes $N=o(\log(1/\varepsilon))$ the time grows faster than every fixed power of $1/\varepsilon$. For each fixed $m$, $\log(B_*)=-(3/2)\log(1/\varepsilon)+O_m(N+\log N)$, so (3) gives the assertion by taking $m$ large. The bound is not numerically useful at 8192 with the plotted energies.

**Proof.** This time scale normal coordinates by total energy and use $z_j=(\omega_j Q_j+iP_j)/\sqrt{2E}$ with physical coordinates. The Hamiltonian divided by $E$ is $H_0+u V_5$ with $H_0=\sum z_j\bar z_j$ and scaled bracket $\{z_j,\bar z_j\}=-i\omega_j$. The scaled bond stretch is $\sum c_j(x)(z_j+\bar z_j)/\sqrt2$, of coefficient norm at most $2\sqrt N$. Thus the coefficient norm of $V_5$ is at most $V$. Since the first bond reaching $-1$ costs $3/10$ and all others are nonnegative in the well, this cannot occur. Reaching $+1$ would cost more. Therefore $|r|<1$ throughout (also at the start by the energy bound), and $5/7\le H_0\le5/3$ by comparing each potential to $r^2/2$.

Use formal series through order $m$ in $u$ with homogeneous coefficient degree $2+3j$ at order $j$. Give these the sum of absolute coefficients weighted by $\rho^j$. The bracket, truncated modulo $u^{m+1}$, obeys a product estimate with constant $K$, by differentiating the monomials. At order $j$ remove the nonaction part by a Lie series with order-$j$ generator of weighted norm at most $D a_j$, where $a_j$ is the weighted norm removed. This follows from the mismatch bound. Higher orders cannot alter lower ones. The action part consists only of polynomials in $z_i\bar z_i$.

Here are details preventing repeated divisors from spoiling the bound. Let $S$ be the norm of the whole current positive-order part and $b_j=KD a_j$. The first bracket with $H_0$ cancels precisely the selected part. The higher brackets on $H_0$ and all brackets on the positive-order part have combined norm at most $b_j e^{b_j}(a_j+S)$. Since initially $KD S\le KD\rho V\le 1/4096$, induction gives $S_{\rm new}\le S-a_j/2$ and $\sum b_j\le2KD\rho V$.

Let $U_H=\sum_{j\in H}z_j\bar z_j$. Pull this observable back by the inverse Lie transformations in reverse order, truncating at $m$, to obtain $I$. Its bracket with the original Hamiltonian is zero through order $m$ because the transformed Hamiltonian depends only on actions through that order. The weighted norm of $I-U_H$ is at most $N(\exp(\sum b_j)-1)<1/1000$ and that of $I$ at most $2N$. Evaluate on $|z_j|\le2$. A coefficient of order $j$ acquires at most $4B_*^j$ relative to its weighted norm, hence $|I-U_H|<4/1000$. The untruncated bracket has just the order-$m+1$ remainder with $V_5$. The same derivative bound gives
$$
 |\dot I|\le 8NKV\rho B_*^{m+1}<0.002 B_*^{m+1}.
$$
Until the claimed time the initially empty upper energy is thus below $0.01$. Any positive normalized time average has upper fraction below $0.01/(5/7)$ and entropy evenness at most one. This proves (3).

## 4. A separate thermodynamic obstruction for the original quintic potential

At fixed $\varepsilon>0$, an unconditioned flat random-phase preparation eventually puts some bonds outside the well **already at time zero**. A precise scale follows. First normalize by the harmonic energy $N\varepsilon$ and use independent uniform phases $\phi_j$:
$$
 X_x=\frac{r_x(0)}{\sqrt\varepsilon}
 =\frac2{\sqrt M}\sum_{j=1}^M
 \cos(\pi j(x+1/2)/N)\cos\phi_j .
$$
With $b_N$ defined by $N\mathbb P\{Z>b_N\}=1$ for a unit normal $Z$,
$$
 \mathbb P\{\max_x(-X_x)\le b_N+s/b_N\}\ \longrightarrow\ \exp(-e^{-s}).
 \tag{4}
$$
This gives the well boundary at $\varepsilon\sim1/(2\log N)$, including a nontrivial critical window. The threshold is for the initial ensemble only. It does not bound subsequent excursions.

**Proof.** Replace the independent $\cos\phi_j$ by centered normals of variance $1/2$. For the distribution of the maximum use the smoothed maximum $\kappa^{-1}\log\sum_x e^{-\kappa X_x}$, $\kappa=(\log N)^4$, and a smooth threshold of width $h=(\log N)^{-2}$. The maximum approximation error is at most $(\log N)/\kappa$. For the smoothed threshold composed with this maximum the third derivative in any input direction $v$ on bond space is bounded by
$$
 C(h^{-3}+\kappa h^{-2}+\kappa^2 h^{-1})\|v\|_\infty^3 .
$$
This follows by differentiating the weighted mean, variance and third centered moment. Taylor comparison one variable at a time cancels the first two orders. Summing the remainder costs $O((\log N)^{10}/\sqrt N)$ since each direction has norm at most $2/\sqrt M$ and both laws have finite absolute third moment. Both smoothing widths are $o(1/b_N)$, so the Gaussian limit suffices.

For the Gaussian field put $L=\lceil(\log N)^3\rceil$ and exclude the $L$ bonds at each end. Their variance is at most two and a union bound gives negligible probability of exceeding the target. The rest have variance $1+O(1/L)$, and covariance
$$
 C_N(x-y)+C_N(x+y+1),\qquad C_N(d)=M^{-1}\sum_{j=1}^M\cos(\pi jd/N).
$$
The second term is uniformly $O(1/L)$ by the geometric sum. For $1\le d\le N$ the first is $O(1/d)$ and at each fixed $d$ tends to $\sin(\pi d/10)/(\pi d/10)$. Thus after standardization all off-diagonal correlations have modulus at most a fixed $\rho_0<1$ for large $N$. Standardization changes the thresholds by $o(1/b_N)$.

Interpolate the standardized Gaussian covariance linearly from the identity. Differentiating the Gaussian lower-orthant probability in each off-diagonal covariance gives the two-coordinate boundary density times a conditional probability, by integrating the mixed second derivative of the density. Interpolate up to the possibly singular endpoint by continuity. Hence the total comparison error for a common threshold $t=b_N+s/b_N$ is bounded by
$$
 C_{\rho_0}\sum_{x<y}|\rho_{xy}|e^{-t^2/(1+|\rho_{xy}|)} .
$$
The $O(NL)$ pairs within $L$ give $o(1)$ since $\rho_0<1$. The other correlations are $O(1/L)$, giving $O((\log N)/L)$ using $t^2=2\log N-\log\log N+O_s(1)$. The independent normal maximum has (4) by the normal tail ratio. This proves the result.

For normalization to the exact total energy, put $A_N=N^{-1}\sum X_x^5$. It has mean zero and variance $O(1/N)$. Indeed the product-circle Poincaré inequality, obtained by Fourier series, bounds the variance by the squared phase-gradient mean. The linear matrix in the display defining $X$ has bounded operator norm by cosine orthogonality, so this is at most $C N^{-2}\sum_x\mathbb E X_x^8=O(1/N)$ by the bounded independent-sum moment estimate. The common amplitude factor $a$ near one solves $a^2+\varepsilon^{3/2}A_N a^5/5=1$, and $a-1=O_{\mathbb P}(\varepsilon^{3/2} N^{-1/2})$. This preserves (4) at bounded energy density.

Conversely for harmonic normalization at the actual $N$, the sub-Gaussian bound $\mathbb E e^{s\cos\phi}\le e^{s^2/4}$ and the variance cap two give probability at most $Ne^{-1/(4\varepsilon)}$ for **any** initial failure. At $\varepsilon=0.005$ this is below $1.6\cdot10^{-18}$.

For exact total-energy normalization a weaker bound suffices. If the minimum initial stretch $\min_x \sqrt{\varepsilon}X_x$ at harmonic normalization to total energy $N\varepsilon$ is above $-\sqrt{3/5}$, the first amplitude factor at which a negative stretch reaches $-1$ exceeds $\sqrt{5/3}$. At that factor the physical energy is at least $3/5$ times the harmonic energy, since $V(r)\ge (3/5)r^2/2$ throughout the well. It therefore exceeds the target. The total energy is strictly increasing with the amplitude below that factor since $rV'(r)\ge0$ there, with strict inequality at every nonzero interior stretch. If no negative stretch exists the constraint on total stretch implies all stretches vanish and only kinetic energy is adjusted. Thus the probability of failure to normalize inside the well is at most $N e^{-3/(20\varepsilon)}$, below $7.7\cdot10^{-10}$ for the same parameters.

The large-size obstruction cannot by itself explain a measurable slope change at those finite parameters. A thermodynamic extrapolation must specify conditioning, a stabilized potential or a joint scaling consistent with the well.

## Conclusion and checks

Neither connectivity nor a total fitted slope fixes dressed transfer fractions. Equation (2) discriminates against a common quantitative version of the higher-order explanation. The true finite-energy decomposition, including evolving linewidths, and the large-size exponent for a stated well-preserving ensemble remain open. Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Output](check_output.txt) and [research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
