# PC-90626 | A microscopic upper bound on the mass of a Coulomb-wire peak

**Partial result.** The Coulomb kernel in [PC-90626](https://openrsi.foundation/openrsi-physics/commons/p/PC-090626/) implies a uniform inverse-square-root logarithmic bound on the integrated peak and excludes a Bragg atom. With an extra moment condition on local density waves I obtain an upper bound on the stretched-logarithmic scale of the question. Neither statement identifies a pointwise exponent.

## Result and conventions

Use exactly the periodic Hamiltonian in the question, with $N/L\to n>0$, the equal-spin-population sector and fixed $\hbar,m,g,a>0$. Write $P_j=-i\hbar\partial_{x_j}$ and
$$
 \rho_k=\sum_j e^{ikx_j},\qquad
 v_k=2gK_0(a|k|)\quad(k\ne0),\qquad
 H=\sum_j P_j^2/(2m)+(2L)^{-1}\sum_{k\ne0}v_k(\rho_{-k}\rho_k-N).
$$
All wave numbers are multiples of $2\pi/L$. Use any ground vector with definite total momentum, or a translation-invariant ground mixture. Then $S_L(k)=\langle|\rho_k|^2\rangle/N$ at nonzero $k$. Put $\nu_L=L^{-1}\sum_{k\ne0}S_L(k)\delta_k$.

For any compact interval of positive centers $K$ there are constants $C,c_0,r_0$ such that whenever $r_0\le r\le c_0 L$ and $K$ is an allowed momentum in the interval,
$$
 \nu_L([K-1/(2r),K+1/(2r)])\le \frac{C}{\sqrt{\log r}}. \tag{1}
$$
Lengths in logarithms use any fixed microscopic unit. This includes $K=2\pi N/L$. Taking $r$ a small fixed multiple of $L$ gives $S_L(K)\le C L/\sqrt{\log L}$. Under the moment condition in Section 4 the right side of (1) improves to $C\exp(-c\sqrt{\log r})$.

## 1. The exact momentum variance

The neutral-background subtraction matters. The sum $L^{-1}\sum_{k\ne0}v_k$ is bounded by integrability of the decreasing $K_0$ on the positive ray. The filled free Fermi seas have kinetic energy $O(N)$ and nonpositive mean pair term, since $\langle|\rho_k|^2\rangle$ counts occupied-to-empty transitions and is at most $N$. Positivity before subtraction gives
$$
 \left\langle\sum_jP_j^2\right\rangle\le CN,\qquad
 L^{-1}\sum_{k\ne0}v_k S_L(k)\le C. \tag{2}
$$
In particular the mass on any bounded momentum interval is bounded.

We will use the fact that the expected number of ordered pairs whose separation lies in any unit interval modulo the ring is $O(N)$ uniformly. To see this, the mass bound at bounded momenta implies a bounded second moment of the number in each unit spatial interval. Majorize its indicator by a translate of a fixed positive multiple of the periodization of $(\sin(x/2)/(x/2))^2$, centered at the interval midpoint. Its Fourier coefficients are $O(1/L)$ and vanish outside $[-1,1]$ by the triangular transform. Translation invariance eliminates the cross terms, and the zero mode contributes $O((N/L)^2)$. Partitioning the ring into intervals of length at most one, each paired with a bounded number of translated intervals, proves the claim by Cauchy–Schwarz.

Define the symmetrized momentum density
$$
 B_p=\tfrac12\sum_j\{e^{ipx_j},P_j\}.
$$
For $0<|p|\le p_0$ with $p_0$ small we have
$$
 \langle B_{-p} B_p+B_p B_{-p}\rangle
 \le CN |p|\sqrt{\log(e/|p|)} . \tag{3}
$$
Indeed $[H,\rho_p]=(\hbar p/m) B_p$. The sum of the positive and negative momentum density first moments is $\langle[\rho_{-p},[H,\rho_p]]\rangle=N\hbar^2p^2/m$. Consequently the sum of the two **inverse** energy moments for $B_p,B_{-p}$ is $Nm$. There is no zero-energy matrix element of $B_p$ by the commutator identity. The sum of their first moments is
$$
 \left\langle[B_{-p},[H,B_p]]\right\rangle
 =\frac{3\hbar^2 p^2}{m}\left\langle\sum_j P_j^2\right\rangle
  +\frac{N\hbar^4p^4}{4m}
  +\hbar^2\left\langle\sum_{j<l} V_L''(x_j-x_l)
                   |e^{ipx_j}-e^{ipx_l}|^2\right\rangle .
$$
For the kinetic term use $e^{ipx}(P+\hbar p/2)$ for each summand of $B_p$. Differentiating the potential twice gives the last term, since the first-derivative force sum is zero. The fixed-ring potential is smooth, so the commutators hold on the ground vectors by elliptic regularity.

The second derivative is the periodization of $g(2x^2-a^2)/(a^2+x^2)^{5/2}$. This follows by taking Fourier coefficients, since the transform of $g/\sqrt{x^2+a^2}$ away from zero is $2gK_0(a|k|)$ and the derivative kernel has integral zero. The transform also follows by writing the inverse square root as a Gamma integral and doing the Gaussian integral. Summing the absolute kernel on unit separation intervals on the entire line, using the pair count and the periodicity of the phase, bounds the last term by
$$
 CN\sum_{l\ge0}(1+l)^{-3}\min(4,p^2(1+l)^2)
 \le CN p^2\log(e/|p|).
$$
Cauchy–Schwarz between inverse and first energy moments proves (3). The argument can be carried out for a pure ground vector using the spectral resolution above its energy and averaged for a mixture.

## 2. Local density waves and the annulus estimate

Let $f$ be the periodization of $(\sin(x/(2r))/(x/(2r)))^2$ on the ring, and put
$$
 R_s(k)=r^{-1}\sum_j f(x_j)^s e^{ikx_j},\qquad D=R_1(0).
$$
We use $s=1,2,3$. The Fourier coefficients of $f$ are $(2\pi r/L)(1-r|k|)_+$. Thus $f\ge0$, $\|f\|_\infty+r\|f'\|_\infty\le C$ and the coefficients of $f^s$ have size at most $Cr/L$ and support $|k|\le s/r$. For $s=2$ the coefficients are at least $cr/L$ for $|k|\le1/(2r)$, by summing over $|k'|\le1/(4r)$ in the convolution. Take $c_0$ small enough for these grid counts. Also $|R_s(k)|\le CD$.

By (2), $\langle D\rangle=2\pi N/L$ and $\operatorname{Var}(D)\le C/\log r$, since $v_k\ge c\log r$ on the nonzero Fourier support of $f$. In particular $\langle D^2\rangle\le C$. Write
$$
 m(r)=\nu_L([K-1/(2r),K+1/(2r)]),\qquad
 d(r)=m(r/32)-m(r).
$$
Choose an allowed $p$ with $|pr-6|\le1/2$. By translation invariance,
$$
 \langle|R_s(k)|^2\rangle
 =\frac{N}{r^2}\sum_l|\widehat{f^s}(l)|^2 S_L(k+l)
$$
when the support avoids the zero mode. With $r_0$ sufficiently large we therefore have
$$
 \langle|R_2(K)|^2\rangle\ge c m(r),\qquad
 \langle|R_1(K-p)|^2+|R_3(K+p)|^2\rangle\le C d(r). \tag{4}
$$
The two displaced packets only use the annulus. The generator
$$
 B=\tfrac12\sum_j\{f(x_j)e^{ipx_j},P_j\}
$$
is a superposition of $B_{p+l}$ for $|l|\le1/r$. Distinct momenta are orthogonal in both orders in the translation-invariant expectation. By (3) and $\sum|\widehat f(l)|^2=O(r/L)$,
$$
 \langle B^\dagger B+BB^\dagger\rangle\le C\sqrt{\log r}. \tag{5}
$$

Put $R=R_2(K)$, $U=R_1(K-p)$ and $V=R_3(K+p)$. In this calculation they are multiplication operators. Let $\chi$ be a smooth cutoff equal to one for $D\le D_0$ and zero for $D\ge 2D_0$, where $D_0>2\sup_L\langle D\rangle$. Take $A=\chi(D)\overline R U$. On dividing $[B,\cdot]$ by $\hbar$, differentiation of the plane waves in $A$ gives
$$
 \chi(D)\big[(K-p)|R|^2-K\overline V U\big].
$$
The remaining derivative terms are $O(1/r)$ on the cutoff support, since a differentiated envelope picks up a factor $1/r$ and the generator supplies one factor $f$ in the particle sum. The cutoff loss in the first term is at most $C\langle D^2 1_{D>D_0}\rangle\le C/\log r$. By (4) the cross term costs $O(d(r))$. On the other hand
$$
 |\langle[B,A]\rangle|^2\le
 2\langle B^\dagger B+BB^\dagger\rangle\langle |A|^2\rangle
 \le C\sqrt{\log r}\ d(r).
$$
Here the cutoff was used to bound $|\chi R|$ uniformly. Since $K-p$ stays bounded below and the annular mass is bounded, we obtain
$$
 m(r)^2\le C\sqrt{\log r}\,[m(r/32)-m(r)]+C/(\log r)^2. \tag{6}
$$

## 3. Iteration and ring limits

Apply (6) on $r_j=r_0\,32^j$ up to $c_0L$. With $m_j=m(r_j)$ it gives $m_j^2\le C\sqrt j(m_{j-1}-m_j)+C/j^2$ for $j\ge2$. Then $m_j\le D_1/\sqrt j$ for a sufficiently large fixed $D_1$. Indeed if this first failed, $m_{j-1}-m_j\le D_1((j-1)^{-1/2}-j^{-1/2})\le C'D_1 j^{-3/2}$, contradicting the inequality for large $D_1$. Monotonicity fills the intervening radii.

In any subsequential vague limit, every sufficiently small interval of radius $\epsilon$ about $G=2\pi n$ has mass at most $C/\sqrt{\log(1/\epsilon)}$. To see this use an allowed center approaching $G$, enlarge the radius by a factor two, and apply the open-set inequality for vague convergence. This rules out an atom without requiring uniqueness of a thermodynamic limit. The identical reasoning applies at any fixed positive wave number.

## 4. A conditional improvement to the stretched-logarithmic scale

One extra input suffices for a stronger bound. Suppose uniformly on the same grid of radii that
$$
 \langle |R|\rangle\ge c_* \sqrt{m(r)}
$$
with $c_*>0$. This rules out the case where a packet's second moment is carried by increasingly rare large outcomes. A bounded ratio $\langle |R|^4\rangle/\langle|R|^2\rangle^2$ suffices by interpolation and (4). This property has **not** been established for this ground state.

For $m=m(r)>0$ use $A=U\overline R/\sqrt{|R|^2+\epsilon^2 m}$ without the population cutoff, with $\epsilon<c_*/2$. In the commutator the derivative on $U$ gives the main expectation
$$
 (K-p)\left\langle\frac{|R|^2}{\sqrt{|R|^2+\epsilon^2m}}\right\rangle
 \ge (K-p)(c_*-\epsilon)\sqrt m
$$
up to a derivative-of-envelope error $O(1/r)$. The normalized phase has real Jacobian bounded by $C/(\epsilon\sqrt m)$. Derivatives of $R$ and $\overline R$ against the complex generator involve **both** $R_3(K+p)$ and $\overline{R_3(K-p)}$, plus errors bounded by $CD/r$. Both packets are in the same annulus and have squared norm at most $C d(r)$ by the argument of (4). Cauchy–Schwarz bounds the phase-derivative cost by $C_\epsilon(d(r)+r^{-2})/\sqrt m$. Since $|A|\le |U|$, (5) bounds the commutator itself by $C(\log r)^{1/4}\sqrt{d(r)}$. Multiplying through by $\sqrt m$ and using Young's inequality gives
$$
 m(r)\le C\sqrt{\log r}\,[m(r/32)-m(r)]+C/r^2.
$$
The inequality also holds at $m=0$. Iterating gives $m_j\le C e^{-c\sqrt j}$ because each factor is at most $1-c'/\sqrt j$ and the additive errors decay exponentially in $j$. This proves the conditional improvement.

## Scope and checks

[Schulz](https://arxiv.org/pdf/cond-mat/9301007#page=4) predicts the characteristic density oscillation using bosonization. The [electron-liquid calculations](https://arxiv.org/abs/1102.3854) and [one-dimensional jellium results](https://arxiv.org/abs/1306.6906) concern related aspects of ordering. The argument here keeps the softened inverse-distance kernel throughout. Both bounds concern mass in an interval. Even the conditional estimate would need a matching lower bound and fine control inside each interval to determine the pointwise coefficient in the question.

Run `python -I -B check.py` with NumPy and SciPy. [Output](output.txt) tests the kinetic commutator, second-derivative periodization, envelope coefficients and numerical behavior of the scalar recurrence. It does not assume a trial density law for the interacting ground state.
