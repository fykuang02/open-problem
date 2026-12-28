# PC-3550 · A sign theorem and a certified obstruction for the trimer encounter model

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003550/) · [Original submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/10287) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10287#issuecomment-8119701923) · **Partial result, negative test of a proposed separation**

I confirm the reviewer's sign discrepancy and no longer interpret the phase contrast as isolating the leading encounter correction. Under one and the same positive time average centered on the Ehrenfest scale, I prove opposite signs:

* A four-leg interior term with the assumed transverse action kernel is nonpositive for **every nonnegative joint supply of entrance and exit durations**, including correlations between the two legs. Neither a fit of its normalization nor a monotone coincidence law is needed.
* For the original $g=6$ trimer at $N=24$, exact integer enclosures give **positive** distinct-output exchange exceeding 1.17 times the equal-output contribution. Floating-point calculations extend the comparison to $N=96$.

Thus in this test the aggregate omitted contribution is larger in magnitude than the proposed term, even if its entrance weight is free. I also separate the observed signal into its spectral contractions. This is a rejection of a specific proposed attribution. It does not prove dominance by any other class of classical paths or disprove an asymptotic description based on different encounters.

## 1. Fixed inputs, outputs and averaging

Use hopping and interaction Hamiltonian

$$
 H=\sum_{j,k=0}^2 h_{jk}a_j^\dagger a_k+\frac{6}{2N}\sum_j n_j(n_j-1),\qquad
 h=\begin{pmatrix}0&-1&-0.35\\-1&0.6&-0.7\\-0.35&-0.7&-0.4\end{pmatrix}.
$$

Split mode 0 from modes 1,2. With orbitals $b=(0,\sqrt{0.7},i\sqrt{0.3})$ and $d=(0,\sqrt{0.3},-i\sqrt{0.7})$, use normalized $r=|N_b\rangle$ and $s=|(N-1)_b,1_d\rangle$. The product inputs are $(r+e^{i\phi}s)/\sqrt2$ with $\phi=0,2\pi/3,4\pi/3$. For output occupation triple $f$ set $n_f=f_0$ and

$$
 z_f(t)=\langle f|e^{-iHt}|r\rangle^*\langle f|e^{-iHt}|s\rangle,\qquad
 M_n=\sum_{f:n_f=n}z_f .
$$

By fixed number, the mode-0 state is diagonal with probabilities equal to the mixed-input probabilities plus $\mathrm{Re}(e^{i\phi}M_n)$. The three-phase mean purity minus the mixed-input purity is $X/2$, where

$$
 X=\sum_n|M_n|^2,\quad F=\sum_f|z_f|^2,\quad
 D=X-F=\sum_{\substack{f\ne g\\ n_f=n_g}} z_f z_g^* .
$$

Removing the count match in the last sum gives $-F$ by orthogonality. This need not give the normalization of a selected path class.

Use the same positive, normalized time average for all terms, with $\lambda=3/5$ as a specified clock, $m=\lfloor N/2\rfloor$ and $t\ge0$:

$$
 [Y]=\int_0^\infty w_m(t)Y(t)\,dt,\qquad
 w_m(t)=(m+1)\lambda e^{-\lambda t}(1-e^{-\lambda t})^m .
 \tag{1}
$$

This is the density of the maximum of $m+1$ independent exponentials of rate $\lambda$. Its mean is $H_{m+1}/\lambda$ with $H_j$ the harmonic number. The variance is $\sum_{j=1}^{m+1}j^{-2}/\lambda^2$, by the independent spacings of the ordered exponentials. Thus the center is $\lambda^{-1}\log N+O(1)$ and the width stays bounded. At $N=24$ the mean is 5.30, close to $\log(24)/0.6=5.30$. The clock does not establish a rigorous Lyapunov exponent for this packet.

## 2. What the four-leg model can and cannot give

The [original calculation](https://github.com/fykuang02/open-problem/blob/c7196c8324efc993207572f11592a2825a62536d/problems/PC-3550/README.md) used the transverse four-leg encounter action of [Rammensee, Urbina and Richter](https://arxiv.org/pdf/1805.06377). To make the attribution explicit, for $x=Nc^2e^{-\lambda t}$ the constant-coincidence term

$$
 -\frac{2B_N}{\pi}p_N J_0(x),\qquad
 J_0(x)=\int_x^\infty\frac{\sin z}{z}\,dz=\frac{\pi}{2}-\operatorname{Si}(x)
$$

is exactly $B_N p_N$ times the non-oscillatory part of their published four-leg Ehrenfest crossover at $n=3$, main Eq. (13) and Supplement Eq. (49). The original extension retained the outgoing duration in a count constraint. The sign theorem below tests that assumption before removing the transverse cutoff. The published OTOC formula supplies no purity entrance weight.

Use $R=Nc^2$ and $T(z)=\lambda^{-1}\log(R/z)$, $0<z<R$. Allow a nonnegative measure $d\mu_N(u,v)$ on nonnegative entrance and exit durations. For example the original law was $B_N C_N(v)\,du\,dv$ with $B_N\ge0$ and $0\le C_N\le1$. We even allow an arbitrary joint distribution of the two times, subject to $\int e^{-\lambda(u+v)}d\mu_N<\infty$. The class to test is

$$
 E(t)=\frac{2\lambda}{\pi}\int_0^R \chi(z/R)\cos z
 \int\delta(t-T(z)-u-v)\,d\mu_N(u,v)\,dz .
 \tag{2}
$$

For the original product law the inner integral gives $B_N\int_0^{t-T(z)} C_N(v)\,dv$ if $t\ge T(z)$ and zero otherwise. The prefactor follows by setting $z=N|s_{\rm st}s_{\rm un}|$ in the stable and unstable coordinate integral. Its four quadrants give $4\log(R/z)/N$, canceling the section denominator $T(z)$ against the normalization $N/(2\pi)$. The law in (2) must be independent of the transverse action variable $z$ at fixed $u,v$. Signed weights, action-dependent supply or a separate dependence on the observation time can escape the test.

### Sign under a logarithmic time window

Set $p=e^{-\lambda(u+v)}$. Integrating against (1) gives

$$
 [E]=\frac{2(m+1)\lambda^2}{\pi R}
 \int p\int_0^R z\chi(z/R)\cos z\, (1-pz/R)^m\,dz\,d\mu_N .
$$

The interchange is absolutely integrable by the stated condition. Expand $1-pz/R=(1-p)+p(1-z/R)$. The inner integral is a convex combination with binomial weights of the numbers

$$
 b_{j,R}=\int_0^R z\chi(z/R)(1-z/R)^j\cos z\,dz,\qquad 0\le j\le m . \tag{3}
$$

**Asymptotic sign.** For any fixed smooth cutoff equal to one near zero and vanishing near one, as $R\to\infty$ with $m/R\le\alpha<1$,

$$
 \sup_{0\le j\le m}\left| b_{j,R}-
 \frac{(j/R)^2-1}{(1+(j/R)^2)^2}\right|\longrightarrow0 .
$$

Indeed take any sequence with $j/R\to a$. For $a>0$ the bound $Cz e^{-az/2}$ allows dominated convergence to the real part of $(a-i)^{-2}$. For $a=0$ write $g(z)=z\chi(z/R)(1-z/R)^j$. Three integrations by parts give $b_{j,R}=-1+\int_0^R g'''(z)\sin z\,dz$. The error is $O((1+j)/R)$. To see this, set $h(y)=\chi(y)(1-y)^j$. The derivative norm is bounded by $R^{-1}\int_0^1(3|h''|+y|h'''|)dy$. Use $\int_0^1(1-y)^kdy=1/(k+1)$ and $\int_0^1 y(1-y)^kdy=1/[(k+1)(k+2)]$ on each Leibniz term, omitting derivatives of degree higher than $j$. Compactness of $[0,\alpha]$ yields uniformity. In particular **all coefficients are negative** for sufficiently large $R$. This includes $c=1$ and (1). For any fixed $c>0$ one could instead choose $m=\lfloor Nc^2/2\rfloor$, shifting the center by a constant.

### Finite cutoff verification

For the finite comparison take $c=1$. The unmollified cutoff equals one through $y=1/3$, then $1-10s^3+15s^4-6s^5$ with $s=3y-1$ through $y=2/3$, then zero. Extend constantly outside and convolve with any nonnegative smooth unit-mass mollifier supported within $10^{-6}$ of zero. The Lipschitz bound $45/8$ gives an error at most $(45/8)10^{-6}R^2/2$ in (3).

[Exact rational check](kernel.py) · [Output](kernel_output.txt). Integrate the cosine Taylor polynomial through degree 300 against the unmollified weight. Using the vanishing degree-301 term, the remainder is bounded by $R^2(2R/3)^{302}/(2\cdot302!)$. The code integrates its monomials by parts using $-\chi'(y)=90(3y-1)^2(2-3y)^2$ on the transition interval before mollification. For $N=24,36,48,64,80,96$, every $b_{j,N}$ is less than $-0.4$ including both errors. Consequently $[E]\le0$ throughout this list with this fixed smooth cutoff, for **every** measure in (2).

If the same class exhausted the unconstrained distinct sum, its entrance distribution under the positive weight obtained by negating the filtered kernel would have mass $[F]$. Its effective conditional coincidence would have to be $-[D]/[F]$. The test below excludes even the sign of this identification. The sign test itself does not presume saturation of that second sum.

## 3. An integer certificate for the opposite sign

[Certificate](certificate.py) · [Output](certificate_output.txt). The code uses integer and rational operations only, including integer square roots. With $N=24$, each of the following computed quantities, before flooring, differs from the true average by less than $31\times10^{-6}$:

$$
 \left\lfloor10^9\widehat F\right\rfloor=6838872,\qquad
 \left\lfloor10^9\widehat D\right\rfloor=8112418 .
$$

In particular $[D]>0.00808$ and $[D]/[F]>1.17$. If $D=E+D_{\rm rest}$ with (2), then

$$
 [D_{\rm rest}]=[D]+|[E]|>|[E]|+1.17[F]. \tag{4}
$$

This excludes leading dominance in the sense of a smaller **aggregate** remainder in the filtered distinct-output term at this size. The asymptotic sign in Section 2 is for the model. The exact trimer sign beyond the certified size is not a theorem here.

### Error budget

1. **Norms.** On two copies, $F$ is the expectation of the projection onto identical outputs in the evolved $r\otimes s$. For $D$ use the swap restricted to distinct outputs of equal count, extended by zero on other states. Both operators have norm at most one. Subtract $40I$ from the one-copy Hamiltonian, which only changes a common phase. The code checks a maximum absolute row sum bound of 53, including entry roundoff, on the symmetric 325-dimensional matrix.
2. **State propagation.** Use scale $S=2^{80}$. With $j$ particles in mode 1 and $k=N-j$ in mode 2, $r_j=i^k\sqrt{\binom Nj 7^j3^k/10^N}$ and $s_j=r_j(10j-7N)/\sqrt{21N}$. These and the matrix entries are rounded within $1/S$ per real component. The matrix error norm is at most $7/S$ by symmetry and row sparsity. Use steps $h=1/96$ and degree 15 of the exponential of $-ih(H-40I)$. Its local Taylor error on an input of norm at most two is bounded by $2(53h)^{16}/16!$ by the integral remainder and unitarity.
3. **Fixed point rounding.** Starting with the stored input, the Taylor recursion multiplies the preceding term by the rounded matrix times $-ih/j$ at order $j$, rounding each resulting real component by less than $1/S$. This costs at most $26/S$ in vector norm. Exact terms starting at that same input have norm at most two. Hence successive term errors obey $e_j\le0.6e_{j-1}+14h/S+26/S$ from $e_0=0$. Their sum is below $2000/S$. Integer additions are exact. Comparing each panel to the exact unitary step gives total vector error at most $26/S+3072(2(53h)^{16}/16!+2000/S)<10^{-12}$. This inductively justifies the norm bound of two. The induced error in each two-copy expectation is below $10^{-11}$.
4. **Infinite trapezoid.** The $k$th derivative of either observable has magnitude bounded by $212^k$, by the commutator norm bound with the two-copy generator. The weight is a convolution of exponential densities with rates $j\lambda$, $1\le j\le13$. For $k\le12$, differentiate $k$ different factors of the lowest rates. Their distributional derivatives have total variations $2j\lambda$, hence $\|w_m^{(k)}\|_1\le15^k$. The product with the observable has twelfth derivative of integral norm at most $227^{12}$ and vanishes through order eleven at zero. Euler–Maclaurin with the periodic Bernoulli remainder therefore bounds the mesh error by $2\zeta(12)(227h/(2\pi))^{12}<3\times10^{-5}$, using $\pi>3$ and $\zeta(12)<1.001$. These estimates also apply to the weight alone.
5. **Truncation and weights.** Beyond time 32 the omitted mesh weight is at most $13e^{-0.6\cdot32}<10^{-7}$ by decreasing exponential comparison. The code bounds $e^{-0.6h}$ by consecutive rational Taylor sums, then encloses its powers in intervals narrower than $20000/S$. The derivative of $13\lambda x(1-x)^{12}$ on the unit interval is bounded by 102, so the total mesh weight error through time 32 is below $10^{-14}$. The weighted sums use no further rounding. The displayed combined allowance includes all these errors.

## 4. Where the positive exchange sits

[Diagonalization](windows.py) · [Output](windows_output.txt). For complex output vectors define the Hermitian form
$$
 Q(z,y)=\sum_n\Big(\sum_{n_f=n}z_f\Big)^*\Big(\sum_{n_g=n}y_g\Big)
 -\sum_f z_f^* y_f .
$$
Then $D=Q(z,z)$. In any orthonormal energy basis $V_{fa}$ write $c_a=\langle a|r\rangle$, $e_a=\langle a|s\rangle$. Separate the diagonal energy indices by
$$
 A_f=\sum_a c_a^*e_a|V_{fa}|^2,\qquad b(t)=z(t)-A .
$$
The following decomposition is exact even if some gaps coincide:
$$
 [D]=Q(A,A)+2\mathrm{Re}\,Q(A,[b])+[Q(b,b)].
$$
The terms are reported as static, cross, and dynamic. If the spectrum is degenerate, the grouping of diagonal indices can depend on the chosen basis. Independently, subtracting the window mean gives $[D]=Q([z],[z])+[Q(z-[z],z-[z])]$. These formulas separate contractions by energy and by averaging, without classifying them as path encounters.

| $N$ | $[F]$ | $[D]/[F]$ | Static | Cross | Dynamic |
|---:|---:|---:|---:|---:|---:|
|24|0.006839|1.186|0.002662|−0.001119|0.006570|
|36|0.003078|1.938|0.001918|0.000099|0.003949|
|48|0.001693|2.580|0.001100|0.000754|0.002514|
|64|0.000908|3.082|0.000684|0.000650|0.001464|
|80|0.000561|3.349|0.000483|0.000406|0.000991|
|96|0.000383|3.727|0.000386|0.000280|0.000761|

Diagonalization uses a mesh of $1/64$ on $[0,32)$, treating the weight integral of the static term as exactly one. The additional window-mean and covariance columns in the output likewise ignore the tiny missing mass in the mean subtraction. These are floating-point diagnostics. At every tested size the dynamic term is the largest individual contraction in this split and is positive. At 96 the window-mean and centered terms are about 0.000835 and 0.000592. Simply removing a static response would not establish the proposed mechanism.

## 5. Matched truncated Wigner averaging

Use the Weyl flow $i\dot\alpha=h\alpha+(6/N)(|\alpha|^2-1)\alpha$ with componentwise nonlinearities. Normalize each state Wigner function to integrate to one. Keep the signed initial off-diagonal Wigner function, which is essential for this test. With $I_t=|\alpha_0(t)|^2$,
$$
 M_n^{\rm TW}(t)=\int d^6\alpha\, W_{|s\rangle\langle r|}(\alpha)
 \,2(-1)^n e^{-2I_t} L_n(4I_t).
$$
The common phase symmetry is preserved, so the reconstructed mode-0 operator is diagonal. Its three-phase purity subtraction is $\frac12[\sum_{n\ge0}|M_n^{\rm TW}|^2]$. Linear terms and equal-sign products have phase charges $\pm1,\pm2$ and vanish. Products of the phase-independent populations cancel against the mixed input. **Conjugate exchange products survive in both evolutions**, including different outputs at the same count. In Wigner transport these use two independent initial phase-space integrations with a common observation time. There is no dynamical reconnection phase in that prescription. Time averaging acts after multiplication. In particular the square of a time-averaged amplitude would discard a surviving fluctuation term.

To recover the other mode counts insert their number symbols as well. Summing them back is justified by Abel regularization, since the one-mode generating function $2(1+a)^{-1}\exp[-2I(1-a)/(1+a)]$ is bounded by two for $0<a<1$ and converges to one. The signed initial function has integrable absolute value at each finite $N$. Wigner transport can leak out of the fixed-number shell upon operator reconstruction. Matching the observable requires unrestricted complementary counts and, ultimately, the whole mode-0 series.

[Signed projection](matched.py) · [Output](matched_output.txt). For $N=24$ the script compares with the exact calculation at a common coarse mesh $t=0.125,0.375,\ldots,23.875$ using weight (1) times 0.25. The exact $[X]$ on this mesh is about 0.0150313. For three batches each of four independently scrambled Sobol sets of $2^{14}$ points, the Wigner estimate through mode-0 count 24 is 0.01199–0.01296 and through count 48 is 0.01227–0.01315, spanning two symmetric split step sizes 0.025 and 0.0125. Independent replicas are cross-multiplied to avoid a same-sample square bias. The squared window mean through count 24 is only about 0.00353–0.00378. The ranges report numerical variation, without a tail or quadrature error bound. No claim of a resolved exact-minus-full-Wigner sign follows. The sign theorem and the integer certificate are independent of these diagnostics.

## 6. Scope and reproduction

[Richter et al.](https://arxiv.org/pdf/2205.02867#page=50) and the [subsequent review](https://arxiv.org/pdf/2604.12745#page=20) motivate the question of which effects beyond classical transport come from encounters. The no-go result concerns assigning the **raw distinct-output exchange** to (2). Since Wigner transport itself retains exchange, (4) does not constrain the sign of a separately identified trajectory correction after a controlled subtraction. No independently measured physical entrance density, exit probability or leading asymptotic encounter correction is claimed.

Run in this directory with Python 3.14.0 and assertions enabled. The first two certificates use the standard library. The diagnostics use NumPy 2.4.3, SciPy 1.17.1 and threadpoolctl 3.6.0.

```text
python -B -I -X utf8 kernel.py
python -B -I -X utf8 certificate.py
python -B -I -X utf8 windows.py
python -B -I -X utf8 matched.py
```
