# PC-7157 · A two-scale obstruction to uniformly positive bounded energy

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-007157/) · [Second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8811#issuecomment-8116324160) · [Previous version](https://github.com/fykuang02/open-problem/blob/11a15752ef8e48693ed67bf1964774563350af4c/problems/PC-7157/README.md)

**Proposed correction.** I correct the previous physical interpretation of the conditional closure for nonconstant data. Below I derive an obstruction from the equation itself. For nonconstant periodic initial temperature, the two-sided uniform energy bound and the entropy estimate in that submission cannot hold together along a sequence tending to the proposed scaling limit. The slowness assumption (9) of the previous version is unnecessary for this obstruction. This is a partial result on the problem. It leaves the actual hydrodynamic limit open.

The first revision obtained a necessary wave-action deficit by subtraction. As the reviewer pointed out, this did not show that the corresponding modes can realize it. The argument here does not subtract wave actions. The logarithmic kinetic equation forces a single scalar projection to have two different orders of magnitude. The effect comes from an outgoing partner of size comparable to the acoustic scale, less common than the dominant partners but carrying a quadratic fluctuation with a definite sign.

## 1. Statement and notation

Use unit-period $x$ and $k\in(-1/2,1/2]$ with Lebesgue measure. Write $\omega=|\sin\pi k|$, $v=\omega'$, $c=\pi$, $\alpha=5/3$ and $\delta=\epsilon^{3/5}$. Consider on a fixed interval $0<t<L$ the same energy equation
$$
\delta^{8/3}\partial_t E+\delta^{5/3}v\partial_x E=Q(E)_0,\qquad
Q(E)_0=\omega_0\int\Big(\prod_{j=0}^3 E_j\Big)\Delta(\omega/E)\,d\mu_0.
\tag{1}
$$
Here the output is $k=k_0$, $\Delta f=f_0+f_1-f_2-f_3$, and $dk_0\,d\mu_0$ is the nontrivial four-phonon resonance measure of the sine dispersion with conservation of momentum modulo one and of frequency. Include any fixed positive collision normalization. The exchange branches cancel and are omitted.

**Theorem.** Suppose along a sequence $\delta\downarrow0$ there are distributional solutions with initial trace $E(0,x,k)=T_0(x)$, with constants independent of $\delta$ such that
$$
0<m\le E\le M,\qquad
\int_0^L\int dx\,dk_0\,d\mu_0\,
\Big(\prod_{j=0}^3 E_j\Big)[\Delta(\omega/E)]^2\,dt
\le C_L\delta^{8/3}.
\tag{2}
$$
Then $T_0$ is constant a.e. For such bounded solutions the entropy estimate is also the natural consequence of testing (1) with $1/E$ and symmetrizing. We retain it explicitly as in the earlier submission.

We use two established facts. Let $W(k)=\int d\mu_0$, $V=\omega^2 W$ and $P_k=W^{-1}d\mu_0$ denote the conditional probability on the other three legs. First, $W\asymp |k|^{-1/3}$ and $V(k)/|k|^{5/3}\to\nu>0$. The quadratic form $\int [\Delta(\omega f)]^2\,dk_0\,d\mu_0$ controls the squared distance in $L^2(V\,dk)$ to $\operatorname{span}(1,1/\omega)$. See [Mellet and Merino-Aceituno, Proposition 5.2 and Lemma 5.8](https://arxiv.org/pdf/1411.5246).

Second, the $k_1$ marginal of $d\mu_0$ has kernel $K_1$ and either $k_2,k_3$ marginal has kernel $K_2$, up to a common normalization. In representatives $x',y'\in[0,1]$ of the two frequencies,
$$
K_1=\frac{4\mathbf1_{\{F_->0\}}}{\sqrt{F_-}},\qquad K_2=\frac2{\sqrt{F_+}},\qquad
F_\pm=(\cos\pi x'+\cos\pi y')^2\pm4\sin\pi x'\sin\pi y'.
\tag{3}
$$
Set $K_1=0$ outside its positive domain. See [Lukkarinen and Spohn, (2.5)–(2.8), (3.16)–(3.17), Lemma 3.5](https://arxiv.org/pdf/0704.1607) and [Mellet and Merino-Aceituno, (40)](https://arxiv.org/pdf/1411.5246). The plus kernel for a specified outgoing leg comes directly from resolving the other incoming leg. For a specified incoming partner, resolving the two outgoing legs gives the minus kernel. We need these positive marginals separately.

### Entropy variables

Project $1/E$ at each $(t,x)$ to $a+b/\omega$ in $L^2(V\,dk)$ and put
$$
\theta=1/a,\quad d=E-\theta,\quad
g=\omega(1/E-a)-b.
$$
Here we clip $a$ into $[1/(2M),2/m]$ before using these definitions. Then, in space-time norms unless $k$ is specified,
$$
\|b\|_{8/3}\le C\delta,\qquad
\int |k|^{-1/3}|g|^2\,dk\,dx\,dt\le C\delta^{8/3},
\qquad
|d|\le C\min\left(1,\frac{|b|+|g|}{|k|}\right).
\tag{4}
$$
Indeed both projection coefficients are bounded by the fixed Gram matrix and the bounds on $E$. Before clipping, coercivity yields the estimate on $g$. On $0<|k|<c_1|b|$ with small fixed $c_1$, $|g|\ge |b|/2$, giving the stated moment for $b$. If clipping is needed, either $|b|$ is bounded below by a fixed constant or the weighted squared residual on a fixed annulus away from zero is bounded below. The exceptional space-time measure is therefore $O(\delta^{8/3})$, sufficient for (4) after clipping. We still have $\Delta(\omega/E)=\Delta g$ on resonance.

In particular $\|d\|_{L^2(dt\,dx\,dk)}\le C\sqrt\delta$, splitting at $|k|=\delta$ and using (4) above that frequency. Define $\bar E=\int E\,dk$. The energy equation gives
$$
\partial_t\bar E=-\partial_x J,\qquad J=\delta^{-1}\int vE\,dk,\qquad \|J\|_{L^2_{t,x}}\le C.
\tag{5}
$$
The collision energy integral vanishes by symmetrization and conservation of frequency. The small band $|k|<\delta$ costs $O(1)$ in $J$. Above it, the two projection modes are even, so the odd energy difference is bounded by $C(|g(k)|+|g(-k)|)/\omega(k)$. Use (4) and $\int_\delta^{1/2}z^{-5/3}\,dz=O(\delta^{-2/3})$. In particular $\|\theta-\bar E\|_2=O(\sqrt\delta)$.

## 2. Conditional averages near zero

Denote the average over $k\in[s,2s]$ by $[\,\cdot\,]_s$ with measure $dk/s$. All bounds in this section hold also for the reflected band. Let $P_{i,s}$ be the marginal of $k_i$ under $[P_k]_s$, and $p_{i,s}(z)$ its density in $z=|k_i|$. When a function on a leg is already integrated over time and space we use $P_{i,s}f$ for its signed-frequency average.

For small $s$ and $0<z<1/2$ we have, with uniform constants,
$$
p_{i,s}(z)\le C\left(s^{-1/6}z^{-1/2}+
\mathbf1_{\{z<Cs^3\}}s^{-2/3}z^{-1/3}\right),\qquad
p_{i,s}(z)\le C s^{1/3}z^{-2}\quad(z>C_0s^{1/3}).
\tag{6}
$$
Indeed the prefactor for integrating (3) over $k$ is at most $Cs^{-2/3}$. On the same edge of $[0,1]$ both kernels are bounded for small $s$. On opposite edges $K_2\le C(kz)^{-1/2}$ in absolute frequencies. For $K_1$, positivity requires $kz\le C(k^2+z^2)^2$. If $z\le4s$ this requires $z\le Cs^3$, where the full marginal in the other direction is bounded by $Cz^{-1/3}$ by symmetry. If $z>4s$, the derivative of $F_-$ in the small absolute frequency $k$ is at most $-c_2z$. Integrating the inverse square root on its positive set costs at most $C\sqrt{s/z}$. For $z>C_0s^{1/3}$ both radicands are bounded below by a constant times $z^4$ for large enough $C_0$. This proves (6). Squaring the two bounds and splitting there gives
$$
\int_0^{1/2} p_{i,s}^2 z^{1/3}\,dz\le C s^{-2/9}.
\tag{7}
$$

For a nonnegative integrand of the full collision write $\mathcal A_s$ for integration over $t,x$ and averaging over $k\in[s,2s]$ and $P_k$. For every partner $i=1,2,3$,
$$
\mathcal A_s |g_i|\le C\delta^{4/3}s^{-1/9},\qquad
\mathcal A_s d_i^2\le C(\delta^{1/2}s^{-1/6}+s^{4/3}).
\tag{8}
$$
The first follows by (4),(7). The extra small-support term in (6) has mass $O(s^{4/3})$. For the first density bound integrate directly below $\delta$. Above $\delta$, use (4), integrating $b^2/z^2$ and bounding the residual by $\sup_{z>\delta}(Cs^{-1/6}z^{-1/2}z^{-5/3})\int z^{-1/3}|g|^2$.

## 3. A second use of the logarithmic equation

Fix a smooth nonnegative test $\varphi(t)$ supported inside $(0,L)$, to be chosen in Section 5. Write $\mathcal I f=\int\varphi(t)f\,dx\,dt$ and define a signed function of one frequency by
$$
\rho(k)=\mathcal I(\theta^3 g(k)).
$$
For each output, the tested logarithmic equation gives
$$
\mathcal I\, P_k\!\left[E_1E_2E_3\,(g_0+g_1-g_2-g_3)\right]
= -\delta^{8/3}\frac{\omega(k)}{V(k)}\mathcal I_{\varphi'}(\log E_0).
\tag{9}
$$
Here $P_k$ acts by integration and $\mathcal I_{\varphi'}$ uses the test $\varphi'$ instead of $\varphi$. Divide by $E_0$ along characteristics and integrate the streaming term over the circle. At fixed $\delta$ this is legitimate for a.e. $k$ since $Q$ is integrable by (1)–(3) and the bounds, so the characteristic representative is absolutely continuous in time.

Applying (9) on **partner** scales before using it on the final output is essential. For either sign and all small $t_0>0$,
$$
\frac1{t_0}\int_{t_0}^{2t_0}|\rho(\pm z)|\,dz\le
C_\varphi\left(\delta^{8/3}t_0^{-2/3}
+\delta^{4/3}t_0^{-1/9}
+\delta^{19/12}t_0^{-5/12}\right).
\tag{10}
$$
To isolate $\rho$, bound the three partner terms in absolute value by (8). The change of the multiplier of $g_0$ to $\theta^3$ costs at most
$$
C\delta^{4/3}t_0^{-1/3}(\delta^{1/2}t_0^{-1/6}+t_0^{4/3})^{1/2}
$$
by Cauchy–Schwarz, (4) on the output and (8). The remaining part is the time derivative in (9). This is an estimate on the absolute value **after** the signed space-time integration.

Now use either $s=\delta^{4/3}$ or $s=\delta^{3/2}$, and put
$$
p_s=\delta^{1/2}s^{-1/6},\qquad H_s=\delta p_s .
$$
We claim for each partner
$$
P_{i,s}|\rho|=o(H_s).
\tag{11}
$$
For $z<h_0=\delta^{6/5}$ use $|\rho|\le C(z+\delta)$ and (6). The cost is $O(\delta(s^{-1/6}h_0^{1/2}+s^{4/3}))=o(H_s)$. Above $h_0$ and below a fixed small constant, sum (10) on dyadic intervals starting at $t_0$, with mass bounds
$$
C\min(s^{-1/6}t_0^{1/2},s^{1/3}t_0^{-1}).
$$
These bounds apply to the interval length times the supremum density, since $h_0\gg s^3$. For the three terms in (10), respectively, the summed bounds are
$$
C_\varphi\left(
\delta^{8/3}s^{-1/6}h_0^{-1/6}
+\delta^{4/3}s^{-1/27}
+\delta^{19/12}s^{-1/6}\right).
$$
The middle term peaks at $t_0\asymp s^{1/3}$ and is $o(H_s)$ exactly for powers $s=\delta^\lambda$ with $\lambda>9/7$. The other two are smaller than $H_s$ at both chosen scales. The region bounded away from zero costs $O(s^{1/3}\delta^{4/3})$ by (4),(6). This proves (11). A single use of (7) on the final output instead would only give $\delta^{4/3}s^{-1/9}$, too large here.

## 4. The sign of the nonlinear partner contribution

Define the scalar $B_0$ and nonnegative function $N$ by
$$
B_0=\mathcal I(\theta^3 b),\qquad
N(k)=\mathcal I\left(\frac{\theta\omega(k)}{E(k)}(E(k)-\theta)^2\right).
$$
The same $B_0$ must work at both output scales. We will prove
$$
B_0=2P_{2,s}N+o(H_s),\qquad 0\le P_{2,s}N\le C H_s .
\tag{12}
$$

### Rare partners and products

The following estimates explain why the quadratic term must be retained. For fixed $R\ge1$, on $z>R\delta$ the extra term in (6) vanishes for small enough $\delta$. For each partner $i$, writing $z_i=|k_i|$,
$$
\begin{aligned}
\mathcal A_s(\mathbf1_{z_i>R\delta}d_i^2)
 &\le C p_s(R^{-3/2}+R^{-13/6}),\\
\mathcal A_s(\mathbf1_{z_i>R\delta}g_i^2)
 &\le C\delta^2p_s R^{-1/6},\\
\mathcal A_s(\mathbf1_{z_i>R\delta} z_i d_i^2)
 &\le C H_s(R^{-1/2}+R^{-7/6}),\\
\mathcal A_s(\mathbf1_{z_i>R\delta}|b d_i|)
 &\le C H_s(R^{-1/2}+R^{-5/6}).
\end{aligned}
\tag{13}
$$
For the first and third inequalities use $d_i^2\le C(b^2+g_i^2)/z_i^2$. Integrate the term with $b^2$ directly and use (4) with the supremum of the density times $z^{1/3}$ and the remaining powers of $z$ for the term with $g_i^2$. The second inequality follows this same way. For the last inequality the $b^2/z$ term is immediate. The $|b g_i|/z$ term is bounded by
$$
C\delta\cdot\delta^{4/3}
\left(\int_{R\delta}^{1/2}s^{-1/3}z^{-8/3}\,dz\right)^{1/2}.
$$
All constants here are independent of $R$. Below $\delta$, (6) gives mass $O(p_s)$ and $|g_i|\le C\delta+|b|$. Thus over the whole domain the first three quantities without indicators are $O(p_s),O(\delta^2p_s),O(H_s)$, respectively. In particular $P_{i,s}N\le C H_s$.

There is a stronger estimate for the **incoming** partner. For each fixed $R$,
$$
P_{1,s}\{z_1\le R\delta\}=o(p_s).
\tag{14}
$$
On the same edge the bound is $O_R(s^{1/3}\delta)$. On opposite edges the minus kernel needs $kz\le C(k^2+z^2)^2$. For $4s<z\le R\delta$ this would require $z^3\gtrsim s$, impossible here. For smaller $z$ the mass is $O(s^{4/3})$ by the argument for (6). Thus (13),(14) and boundedness give
$$
P_{1,s}N=o(H_s),\qquad\mathcal A_s|b d_1|=o(H_s),
\tag{15}
$$
taking first $\delta\downarrow0$ and then $R\to\infty$.

For **distinct** partners $i,j$ we have
$$
\mathcal A_s |g_i d_j|+\mathcal A_s|b d_i d_j|=o(H_s).
\tag{16}
$$
If either frequency exceeds $R\delta$, use Cauchy–Schwarz with the first two bounds of (13) and their whole-domain versions for the first product. Use boundedness and the last estimate in (13) for the second. If both frequencies are at most $R\delta$, then $z_1\le C R\delta$ by frequency conservation, including when both low ones are outgoing. The joint mass is therefore $o(p_s)$ by (14). Here $|g_i|\le C R\delta+|b|$, and the absolute costs are $o_R(H_s)$ for fixed $R$ because the event depends only on the frequencies while $\int |b|\,dt\,dx=O(\delta)$. This proves (16) without treating the partners as independent.

### Algebra of the logarithmic equation

At the output itself the right side of (9) is $O_\varphi(\delta^{8/3}s^{-2/3})=o(H_s)$. Replace every $g_i$ inside its left side by $l_i=g_i+b=\omega_i(1/E_i-a)$, which leaves the signed difference unchanged. The term with $l_0$ is $O(s)=o(H_s)$, so with $(\sigma_1,\sigma_2,\sigma_3)=(1,-1,-1)$ we get
$$
\mathcal I\left[ P_k\left(E_1E_2E_3 \sum_{i=1}^3\sigma_i l_i\right)\right]_s=o(H_s).
\tag{17}
$$
Expand the factors **other than $E_i$** in its term about $\theta$. The main sum has integrands $\sigma_i\theta^2 E_i l_i$. The error in this replacement is $o(H_s)$ after summing the three signs. Indeed terms with $g_i d_j$ for $j\ne i$ or with $b$ and two distinct deviations are covered by (16), since the remaining energy factors are bounded. The linear contributions involving $b$ and one other deviation sum to
$$
\theta^2 b\sum_{j=1}^3 d_j\sum_{i\ne j}\sigma_i=-2\theta^2 b d_1,
$$
which is negligible by (15). This cancellation is lost if each of those terms is estimated separately.

The retained term satisfies the pointwise identity
$$
\theta^2 E_i l_i=\theta^3 l_i-\frac{\theta\omega_i}{E_i}d_i^2 .
$$
Thus (17) reads
$$
-B_0+\sum_{i=1}^3\sigma_i P_{i,s}\rho
-P_{1,s}N+2P_{2,s}N=o(H_s).
$$
The outgoing marginals coincide. Equations (11),(15) prove (12). The nonnegative contribution is the difference between the linear inverse-energy fluctuation and its counterpart with the energy multiplier. It survives precisely on a leg where replacing that multiplier is too costly.

## 5. Nonconstant initial data force a strict lower bound

We now choose a **single** $\varphi$ such that for the negative acoustic band
$$
\liminf_{\delta\downarrow0}\int_1^2\mathcal I(|E(t,x,-\delta y)-\theta|^2)\,dy>0 .
\tag{18}
$$
Suppose $T_0$ is nonconstant. Choose a smooth periodic $\chi$ of mean zero with $\int\chi T_0>0$, and a periodic primitive $\Psi$ with $\Psi'=\chi$. By (5), $\int\chi\bar E(t)$ differs from its initial value by at most $C_\chi\sqrt t$ uniformly. Choose a nonnegative, nonzero, smooth interior time test $\eta$ supported sufficiently near zero and $\varphi$ a nonnegative smooth interior cutoff equal to one on its support. Then
$$
\liminf_{\delta\to0}\int\eta(t)\chi(x)\theta(t,x)\,dx\,dt>0 .
\tag{19}
$$

If (18) fails, pass to a subsequence with $E(t,x,-\delta y)-\theta\to0$ in $L^2$ on this support and $1<y<2$. Write $B=b/\delta$, bounded in $L^2$. At this scale (1) gives
$$
\delta\partial_t E_0+v(-\delta y)\partial_x E_0
=\frac{Q_0}{\delta^{5/3}}
=-\frac{\nu}{c}y^{2/3}\theta^4 B+o_{L^1}(1)
\tag{20}
$$
on that same set, where the last approximation concerns the right side. To check it, write $Q_0=(V/\omega_0)E_0 P_k(E_1E_2E_3\Delta g)$. The prefactor $(V/\omega_0)/\delta^{5/3}$ is $O(1/\delta)$. The partner terms cost $O(\delta^{4/3-1/9-1})=o(1)$ by (8). In front of $g_0$, replace the three partners by $\theta^3$ using (8), Cauchy–Schwarz and the bounded $L^2$ norm of $g_0/\delta$ on the band. Now
$$
g_0/\delta=(\omega_0/\delta)(1/E_0-a)-B=-B+o_{L^2}(1).
$$
The outer $E_0$ can be replaced by $\theta$ by the same strong convergence. Finally $V(-\delta y)/\delta^{5/3}\to\nu y^{5/3}$ and $\omega_0/\delta\to cy$ uniformly, proving (20).

Test (20) with $\eta(t)\Psi(x)w(y)$ where $\int_1^2 w=1$ and $\int_1^2 y^{2/3} w=0$. Such a bounded signed weight exists because the two functions are independent. The time term vanishes in the limit by boundedness. The leading collision term cancels exactly, with no need for convergence of $B$. The streaming term equals $c\int\eta\chi\theta+o(1)$, contradicting (19). This proves (18).

For the positive output band $k\in[s,2s]$ and an outgoing leg at $-\delta y$, $1\le y\le2$, the plus radicand in (3) is bounded above by $C(\delta^4+s\delta)\le C' s\delta$. Since $1/W(k)\asymp s^{1/3}$, the conditional density there is at least $c_3 s^{-1/6}\delta^{-1/2}$. Also $\theta\omega/E\ge c_4\delta$ there. Positivity, (18) and integration in $dk_i=\delta\,dy$ in absolute value give
$$
P_{2,s}N\ge c_5\,s^{-1/6}\delta^{3/2}=c_5 H_s
$$
for both output scales and all sufficiently small $\delta$ in the sequence.

## 6. Contradiction and scope

By (12), $c_6 H_s\le B_0\le C_6 H_s$ at both $s=\delta^{4/3}$ and $s=\delta^{3/2}$. The same test, projection and sequence are used. But
$$
H_{\delta^{4/3}}=\delta^{23/18},\qquad H_{\delta^{3/2}}=\delta^{5/4},\qquad
H_{\delta^{4/3}}/H_{\delta^{3/2}}=\delta^{1/36}\to0.
$$
This proves the theorem. For constant data the equilibrium $E=T_0$ has $N=0$ and is consistent with all identities.

Both outputs lie strictly between the scales $\delta^{8/5}$ and $\delta$. Rather than needing an asymptotic formula down to the last scale, the obstruction uses the different weights with which those two outputs sample the same acoustic fluctuations. The small power $1/36$ makes a numerical comparison potentially misleading. The proof is asymptotic. It does not say which side of the uniform bound fails for actual kinetic solutions, give a replacement infrared law, or settle convergence for the unrestricted model.

[Work record](log.md) · [Deterministic checks](check.py) · [Output](check_output.txt). The checks cover powers, cancellation signs and the acoustic test weights. They do not solve or discretize the kinetic dynamics.
