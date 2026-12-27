# What the odd and even Lanczos products must do for a nonzero transfer coefficient

[Jacobi construction](../further/jacobi.md) · [Unconditional chain estimates](lanczos/README.md) · [Two growth exponents](spatial/README.md) · [Arithmetic checks](check.py)

We give the converse to the earlier amplitude criterion and exponent bounds that do not assume a power law. The converse is an application of classical string uniqueness, not a claim of a new inverse spectral theorem. For related uses of odd/even products and subleading staggering in different settings see [finite-size plateaus, arXiv:2507.17424](https://arxiv.org/abs/2507.17424) and [operator dynamics, arXiv:2504.18311](https://arxiv.org/abs/2504.18311). Neither finite-volume saturation nor random-matrix asymptotics are inputs here.

## 1. Exact dictionary

Start at the single physical current $j=J_0^z$ with mass $m_0=1/8$ and positive off-diagonal Lanczos coefficients $b_j$ of the full Liouvillian. The subscript on $b$ in this note denotes depth, not spatial position. Define
$$
 w_n=\prod_{i=1}^n\frac{b_{2i-1}^2}{b_{2i}^2},\quad
 \ell_n=\frac1{b_{2n+1}^2 w_n},\quad
 x_n=\sum_{j<n}\ell_j,\qquad \mathcal M(x)=\sum_{x_n\le x}w_n .
$$
Indices start at zero and $w_0=1$. Both $x_n$ and the mass diverge as shown in [the construction](../further/jacobi.md). For the spectral measure $\mu_j$ of the unnormalized current, write
$$
 m(s)=\int\frac{s^2}{s^2+\lambda^2}\,d\mu_j(\lambda),\qquad
 R_J(s)=\frac{m(s)}{m_0s^2}.
$$
The reciprocal of $R_J(s)$ is the infimum over compactly supported continuous piecewise smooth $g$ with $g(0)=1$ of
$$
 \int_0^\infty |g'|^2 dx + s^2\int_{[0,\infty)} |g|^2\,d\mathcal M .
$$
The discrete and continuous formulations agree by interpolation between nodes. Let $V(t)=\|\int_0^t U_vj\,dv\|_2^2$ be the derivative of the sharp-wall transfer at zero bias.

For $0<c<\infty$ we have the **equivalence**
$$
 \lim_{t\to\infty}\frac{V(t)}{t^{2/3}}=c
 \quad\Longleftrightarrow\quad
 \lim_{x\to\infty}\frac{\mathcal M(x)}{x^2}
 = A = \frac12\left(\frac{1}{4\Gamma(5/3)c\Lambda}\right)^3,
 \qquad
 \Lambda=-\frac{\mathrm{Ai}'(0)}{\mathrm{Ai}(0)}.                 \tag{1}
$$
Equivalently the two quantities
$$
 \frac{\sum_{j<n}w_j}{(\sum_{j<n}\ell_j)^2},\qquad
 \frac{\sum_{j\le n}w_j}{(\sum_{j<n}\ell_j)^2}                    \tag{2}
$$
must converge to the same strictly positive finite $A$. The two sides of each atom matter. Between successive atoms the numerator is constant, and approaching every node on the left gives the first test.

## 2. Proof of necessity in (1)

Sufficiency is the [forward Airy calculation](../further/jacobi.md). Suppose the transfer limit exists as stated. The exact Laplace identity gives $m(s)\sim c\,\Gamma(5/3)s^{4/3}/2$. Hence
$$
 R_J(s)^{-1}\sim d s^{2/3},\qquad d=\frac{1}{4c\Gamma(5/3)} .
$$
The [two elementary trial inequalities](lanczos/README.md) are
$$
 1/R_J(s)\le 1/x+s^2\mathcal M(x),\qquad
 R_J(s)\le x+1/(s^2\mathcal M(x)).                               \tag{3}
$$
Taking $s$ equal to a large and a small constant times $x^{-3/2}$ in the first and second inequalities, respectively, gives $c_1 x^2\le\mathcal M(x)\le c_2 x^2$ for large $x$.

Along any sequence $r\to\infty$ extract a locally weakly convergent subsequence of the measures with cumulative masses $r^{-2}\mathcal M(ry)$. Call its limit $\rho$. It has no atom at zero and has quadratic upper and lower bounds for its mass up to each $y>0$, first at continuity points and then by right continuity. For every fixed $z>0$ the minimum energy for the rescaled string with spectral parameter $z$ in front of the mass integral equals
$$
 r/R_J(\sqrt z\, r^{-3/2})\ \longrightarrow\ d z^{1/3}.          \tag{4}
$$
It converges to the string minimum for $\rho$. For the upper bound test compactly supported smooth functions. For the lower bound take near-minimizers with bounded derivative energy. They are equicontinuous and bounded on each compact interval by the fixed boundary value and Cauchy–Schwarz. Pass to a locally uniform subsequence, use weak lower semicontinuity for derivatives and increasing compact cutoffs for the mass. To approximate the resulting finite-energy limit by compact trials, first clip to $[0,1]$ after taking the modulus, then cut off linearly between $D$ and $2D$. The extra derivative norm is at most $D^{-1/2}$ and the mass term cannot increase. Compact trials can be smoothed with locally uniform and derivative-norm convergence. The argument works for each fixed $z$ on the same subsequence of measures.

The minimum energy as a function of $z$ identifies the measure uniquely by [Krein's correspondence, Kwaśnicki and Mucha, Theorem 3.1 and Appendix A](https://arxiv.org/pdf/1707.02475#page=6). In these conventions the minimum is minus the right derivative at zero of the nonincreasing solution with boundary value one. This follows from the variational equation and integration by parts, with no boundary mass at zero here. The string is locally finite, of infinite length and infinite mass, so no free terminal condition is being selected. The density $2Ay$ has exactly energy $\Lambda (2Az)^{1/3}$ by the elementary Airy equation. Thus every subsequential limit has cumulative mass $A y^2$ with $A=(d/\Lambda)^3/2$. Evaluating at the continuity point $y=1$ proves the necessity in (1).

## 3. Growth exponents without assuming a limit

Put
$$
 q_-=\liminf_{x\to\infty}\frac{\log\mathcal M(x)}{\log x},
 \qquad q_+=\limsup_{x\to\infty}\frac{\log\mathcal M(x)}{\log x}.
$$
For this chain the bounds in [the cumulative estimate](lanczos/README.md) ensure $1\le q_-\le q_+\le4$. Then
$$
 \limsup_{T\to\infty}\frac{\log R_J(1/T)}{\log T}=\frac{2}{1+q_-},
 \qquad
 \liminf_{T\to\infty}\frac{\log R_J(1/T)}{\log T}=\frac{2}{1+q_+}.
                                                                    \tag{5}
$$
Indeed for large $x$ the mass is between $x^{q_--\epsilon}$ and $x^{q_++\epsilon}$. Use (3) with $x=T^{2/(1+q_\pm\pm\epsilon)}$ for the respective sides. For sharpness along either sequence of $x$, take $T=\sqrt{x\mathcal M(x)}$. Now $x/2\le R_J(1/T)\le2x$ directly from (3), even across jumps.

The upper exponent on the left in (5) also equals the upper exponent of $1+V(T)$ at dyadic times. One direction uses $V(T)\le8m_0 R_J(1/T)$. In the other direction a dyadic bound $V(t)\le Ct^b$, $b>0$, extends to all $t\ge1$ by subadditivity of $\sqrt V$ and binary decomposition with bounded remainder. The Laplace identity then gives $R_J(1/T)\le C'T^b$. No such assertion about the pointwise lower exponent of $V$ is needed.

Consequently $q_-\le3$ unconditionally. Under the extra upper bound $W(t)\le t^{2/3+o(1)}$ for the box width, the [width–height result](spatial/README.md) improves this to
$$
 q_-\le 2/b_{\rm K}-1=2.4484026266\ldots,\qquad
 b_{\rm K}=(64-\sqrt{352})/78.                                    \tag{6}
$$
This constraint is insufficient to identify a common value of the exponents, let alone the prefactor $A$.

## 4. A parity test in the natural step coordinate

Write $p_n=b_{2n+1}w_n$ and $z_n=\sum_{j<n}1/b_{2j+1}$. The bound $b_j\le C(j+1)$ gives $z_n\to\infty$. Directly,
$$
 \ell_n=\frac{\Delta z_n}{p_n},\qquad w_n=p_n\Delta z_n,\qquad
 \log(p_{n+1}/p_n)=\log\frac{b_{2n+1}b_{2n+3}}{b_{2n+2}^2}.
$$
Here $\Delta z_n=z_{n+1}-z_n$. Suppose $\Delta z_n/z_n\to0$ and $p_n^3/z_n\to D\in(0,\infty)$. Then summing the last two weights as Riemann sums gives
$$
 x_n\sim\frac{3}{2D^{1/3}}z_n^{2/3},\qquad
 \sum_{j<n} w_j\sim\frac{3D^{1/3}}4 z_n^{4/3}.
$$
Indeed on each sufficiently late interval $[z_j,z_{j+1}]$ the powers $z^{\pm1/3}$ differ from their initial values by a uniformly small relative error. The last mass is negligible. Both ratios in (2) therefore tend to $D/3$. This is one sufficient local-product test.

Conversely, if $p_n$ is eventually monotone, (1) implies $p_n^3/z_n\to3A$ and the mesh condition. To see this, join the points $(x_n,\sum_{j<n}w_j)$ linearly. Their slopes are $p_n^2$. By (2) and monotonicity of the mass, adjacent $x_n$ have ratio tending to one. Thus the interpolant is asymptotic to $Ax^2$. Eventual monotonicity of its slopes squeezes them between secants on the relative intervals to either side of $x_n$. Sending the relative size to zero gives $p_n^2\sim2Ax_n$. Summing $\Delta z_n=p_n\ell_n$ yields $z_n\sim (2/3)\sqrt{2A}\,x_n^{3/2}$, proving both conclusions. We have not established eventual monotonicity. The full two-ratio equivalence (1)–(2) does not need it.

**Missing input.** No observed early trend or matching exponent by itself proves (2). The chain-specific work here gives constraints and an equivalence, not convergence to a particular $A$.

## 5. Why increasing the finite depth alone cannot select an amplitude

There is a constructive limitation, even with exact low-order moments. Fix any finite positive Lanczos prefix consistent with the chain and any target $c>0$. At the level of even Jacobi spectral measures there is a continuation with exactly this prefix, the same leading tail growth $b_j\sim a j/\log j$ for any chosen fixed $a>0$, and transfer coefficient $c$.

Take a prefix through some even index $2N$ (extending it by one arbitrary positive coefficient if needed). Choose the odd coefficients thereafter as $b_{2n+1}=a(2n+1)/\log(2n+2)$, $n\ge N$. Compute $z_n$ from this odd sequence including the original prefix. Keep $w_N$ unchanged. For $n>N$ prescribe
$$
 w_n=\frac{(3A z_n)^{1/3}}{b_{2n+1}},\qquad
 b_{2n}=b_{2n-1}\sqrt{w_{n-1}/w_n},
$$
where $A$ is given by (1). The adjacent weight ratios tend to one, so the even coefficients have the same leading asymptotic. The mesh condition holds since $z_n$ diverges and $\Delta z_n$ goes to zero. The product test gives the required coefficient. These chains have a unique self-adjoint realization because $\sum 1/b_n$ diverges. Their normalized endpoint laws are even, and scaling the mass by $1/8$ gives the transfer convention of this note. Agreement through $2N$ preserves moments through order $4N$ by counting the steps needed to leave that prefix and return.

Even finitely many **open** positive-frequency intervals containing the actual $m(s)$ leave this ambiguity if one is allowed to retain a sufficiently long finite prefix. Take longer and longer exact prefixes of the true chain before attaching each tail. The resulting probability measures converge weakly to the true normalized current law. Indeed fixed moments eventually agree, the second moment gives tightness, and any fixed moment is uniformly integrable by a higher even moment. The true law is determinate by the linear upper bound on its coefficients. Thus for each fixed $s>0$ the integral of the bounded continuous multiplier $s^2/(s^2+\lambda^2)$ converges to its true value. A finite list of strict tolerances is met eventually. This last statement is existential and does not give a required finite depth.

These constructed continuations are abstract Jacobi operators. We make no assertion that they can arise from a local spin Hamiltonian. What distinguishes the physical answer must involve additional XXX structure at unbounded depth, or a bound uniform down to zero frequency.
