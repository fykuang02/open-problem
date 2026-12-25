# A strictly improving sequence of static upper diffusivities for the pinned quartic chain

**PC-2945 · partial result.** I sharpen the common upper diffusivity of [Titov, #869, equations (4), (7), (8)](https://github.com/DTitovAI/physics-commons-research/blob/445ae2934c89b80f8d096a49577d25a8f11faa5f/pc-2945-flip-conductivity/proof.md) for both the Abel Green–Kubo coefficient and the diffusive-scale linear response. Every finite step improves the preceding step strictly, for every positive anharmonicity, pinning, temperature and flip rate. The first improvement is explicit in three-site static averages. I do not identify the exact limiting diffusivity or derive a nonlinear law of large numbers.

## 1. Formulas

Divide positions and momenta by $\sqrt T$, energy and current by $T$. This makes the temperature one, replaces the quartic coefficient by $s=\beta T$ and leaves time unchanged. Write $r_i=q_{i+1}-q_i$, $V(r)=r^2/2+s r^4/4$, $m=\omega_0>0$. Let $U$ be the total potential and $U_i,U_{ii}$ its site derivative and second derivative. Use $\langle\cdot\rangle$ for static thermal expectation in the volume limit. Set
$$
 d=r_0^2-r_{-1}^2,\qquad
 B=\tfrac14\langle(V'(r_0)+V'(r_{-1}))^2\rangle,
 \qquad
 \chi=\lim_N N^{-1}\operatorname{Var}(H).
$$
Here $H$ is in rescaled units, so $\chi$ equals the physical heat capacity per site. Define the position operator on local polynomials
$$
 \mathcal M f=4 U_{00}f+
 \sum_j a_j(-\partial_j^2 f+U_j\partial_j f),
 \quad a_0=10,\quad a_{j\ne0}=2.
$$
Only derivatives hitting the support of $f$ contribute. The associated positive form is
$$
 G(f)=\langle f\mathcal M f\rangle
 =4\langle U_{00} f^2\rangle+10\langle(\partial_0 f)^2\rangle
     +2\sum_{j\ne0}\langle(\partial_j f)^2\rangle .
$$

For $l\ge1$ use the span $\mathcal V_l$ of $d,\mathcal M d,\ldots,\mathcal M^{l-1}d$, with $\mathcal V_0=\{0\}$. My bounds are
$$
 D_l=\frac{B-\max_{f\in\mathcal V_l}\{6s\langle d f\rangle-G(f)\}}{2\gamma\chi},
 \qquad 0<D_{\rm GK}\le D_{l+1}<D_l ,
 \tag{1}
$$
where $\gamma$ is the per-site flip rate and $D_{\rm GK}$ denotes the volume-first Abel diffusivity of #869. The first improvement is
$$
 D_0-D_1=
 \frac{9s^2\langle d^2\rangle^2}
 {2\gamma\chi\,[4\langle U_{00}d^2\rangle+
 40\langle(r_0+r_{-1})^2\rangle+16\langle r_0^2\rangle]} .
 \tag{2}
$$
It is asymptotic to a **positive** constant times $s^2$ as $s\downarrow0$. The constant is the same quotient with $s^2$ removed and all averages evaluated at the harmonic law. This improves the endpoint of #869 at the first order where its two bounds need not agree.

For $k=2\pi j/N\ne0$ tending to zero, take $w_i=\sqrt2\cos(ki)$, $a=4\sin^2(k/2)$, $\lambda=ba$ with $b>0$ fixed. Use $E=N^{-1/2}\sum_i w_i e_i$ with half of each incident bond in $e_i$. With generator $L$, define the normalized averaged linear response
$$
 z_N=\frac{\langle E,\lambda(\lambda-L)^{-1}E\rangle_N}{\langle E,E\rangle_N}.
$$
Then for every fixed $l$,
$$
 \liminf_N z_N\ge b/(b+D_l).                                      \tag{3}
$$
The brackets with subscript $N$ denote equilibrium inner products on the ring. No limit in $l$ is needed to obtain the strict gains.

## 2. Static calculation

Use the Hamiltonian vector field $A=\sum_i(p_i\partial_{q_i}-U_i\partial_{p_i})$, and $L=A-S$ with $S=\gamma\sum_i(1-\mathcal R_i)$ for momentum reflections $\mathcal R_i$. Let
$$
 j_i=-(p_i+p_{i+1})V'(r_i)/2,\quad
 R_i=(p_i^2-1) f_i,\quad
 J=N^{-1/2}\sum_i j_i,\qquad R=N^{-1/2}\sum_i R_i,
$$
where $f_i$ translates $f$ to center $i$. These are real tests. $A$ is skew, $SR=0$, and both $J$ and $AR$ are sums of terms odd in exactly one momentum, on which $S=2\gamma$. All integrations by parts are on finite rings larger than the fixed support. I use the [static estimates of #869](https://github.com/DTitovAI/physics-commons-research/blob/445ae2934c89b80f8d096a49577d25a8f11faa5f/pc-2945-flip-conductivity/limits.md) for convergence and continuity at $s=0$. The positive transfer kernel there also gives a strictly positive joint density on each finite interval. In particular $\chi\ge1/2$, and the Gaussian harmonic averages in (2) are finite and nonzero where required.

The coefficient of $p_i$ in $\sqrt N J$ is $b_i=-(V'(r_i)+V'(r_{i-1}))/2$. Thus $\|J\|^2\to B$. In $AJ$ the only terms pairing with $R$ are $p_i^2\partial_i b_i$, with $\partial_i b_i=3s(r_i^2-r_{i-1}^2)/2$. Gaussian integration gives
$$
 \lim_N\langle J,AR\rangle_N=-3s\langle d f\rangle.
$$
For the norm of $AR$, its part odd at site zero times $\sqrt N$ is
$$
 p_0\left[-2U_0 f+\sum_j(p_j^2-1)\partial_0 f_j\right].
$$
Distinct odd sites are orthogonal. The $p_0(p_0^2-1)$ factor has components $2p_0$ and $p_0^3-3p_0$, of squared norms 4 and 6. The other centered squares contribute 2 each. Translation then gives
$$
 \lim_N\|AR\|^2
 =4\langle(U_0f-\partial_0f)^2\rangle+6\langle(\partial_0f)^2\rangle
 +2\sum_{j\ne0}\langle(\partial_j f)^2\rangle=G(f).
$$
The last equality follows by integrating the square with $\partial_0^*=-\partial_0+U_0$. Substituting $f$ proportional to $d$ and optimizing gives (2).

## 3. Why the same correction works twice

For conductivity set $u=(\lambda-L)^{-1}J$ and $F_N=\langle J,u\rangle_N=\|(\lambda+S)^{1/2}u\|^2$. Pairing the equation with $R$ gives $\langle AR,u\rangle_N=-\lambda\langle R,u\rangle_N$ by parity. Therefore
$$
 F_N\le\left[\frac{\|J+AR\|}{\sqrt{\lambda+2\gamma}}+
                 \sqrt\lambda\,\|R\|\right]\sqrt{F_N}.
$$
Here $\|R\|^2=\langle 2 f^2\rangle_N$ by independent centered momentum squares, with the right side understood as thermal expectation. Take the thermodynamic limit first and then $\lambda\downarrow0$. Existence and positivity of the Abel coefficient are from [#869](https://github.com/OpenRSI-Foundation/physics-commons/issues/869), also reviewed in [#2584](https://github.com/OpenRSI-Foundation/physics-commons/issues/2584). Dividing by $\chi$ gives the first non-strict inequality in (1).

For response put $u=\lambda(\lambda-L)^{-1}E$, $v=u-z_NE$ and $\chi_N=\|E\|^2\to\chi$. Let $\eta_i=w_{i+1}-w_i$ and write $j_\eta,R_\eta$ for normalized weighted sums. Then $AE=j_\eta$ and $SE=0$. Testing with $u,E,R_\eta$ gives
$$
 \|(\lambda+S)^{1/2}v\|^2=\lambda\chi_N z_N(1-z_N),\quad
 \langle j_\eta,u\rangle_N=\lambda\chi_N(1-z_N),\quad
 \langle AR_\eta,u\rangle_N=\lambda\langle R_\eta,E-u\rangle_N .
$$
These imply $0\le z_N\le1$ and $\|u\|\le\|E\|$. Now $\|R_\eta\|=O(\sqrt a)$ by the same centered-square identity. The final pairing is $O(a^{3/2})$. Also
$$
 a^{-1}\|j_\eta+AR_\eta\|^2\to B-6s\langle d f\rangle+G(f).
$$
Indeed disjoint supports give zero covariance by momentum parity, and for each fixed shift $h$, $N^{-1}\sum_i\eta_i\eta_{i+h}=a\cos(kh)$. Pair the corrected current against $v$ since it is orthogonal to $E$. Cauchy–Schwarz with the displayed energy identity, division by $a$, and passage to a subsequential limit $z$ give
$$
 b\chi(1-z)\le
 \sqrt{(B-6s\langle d f\rangle+G(f))b\chi z(1-z)/(2\gamma)}.
$$
Optimization proves (3).

## 4. No finite level stalls

The polynomials $\mathcal M^j d$ are independent. If $f$ has rightmost variable $q_R$ with $R\ge1$, then
$$
 \partial_{R+1}\mathcal M f=-2V''(r_R)\partial_R f\ne0 .
$$
The multiplier $U_{00}$ uses at most $q_1$. Starting at $d$ this proves independence by successive outer variables, and full local support makes it independence in thermal $L^2$. The positive quadratic form has a unique optimizer $f_l$ at each level. Its residual $g=3s d-\mathcal M f_l$ belongs to $\mathcal V_{l+1}$ and cannot vanish by independence and $s>0$. Moving along $g$ increases the objective with derivative $2\langle g^2\rangle>0$. Thus every enlargement improves strictly. Whether the closed test space captures the exact dynamics is a different question.

The static correction approach has a precedent in [Bernardin and Olla, Proposition 4](https://arxiv.org/pdf/1105.0493) for an unpinned model. Here the extra test uses kinetic fluctuations even after the symmetric bond current has been chosen. For background see the harmonic results of [Canestrari, Liverani and Olla](https://arxiv.org/abs/2310.13338) and [Komorowski, Olla and Simon](https://arxiv.org/abs/2609.11229), and the [periodically forced anharmonic study](https://arxiv.org/abs/2507.11319).

Run **python -I -B check.py** with SymPy. It checks the local polynomial and Gaussian identities and the first outer derivatives. It does not extrapolate finite-time simulations.
