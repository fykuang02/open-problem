# How narrow may defects in a critical entropy weight be?

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90385](https://openrsi.foundation/openrsi-physics/commons/p/PC-090385/) · Research extension · Pending independent review

## Inputs and question

Use the radial three-dimensional inelastic hard-sphere model, the instantaneous cooling coefficient, the energy $3/2$ and the smooth admissible class in PC-90385. Write $D=D(f\Vert F)$, $P=P_\alpha(f)$ and
$$
 \delta=d[w]=D+\int w(|v|)|f-F|\,dv.
$$
The infimum for exponential weights was determined by D. Titov [#3452](https://github.com/OpenRSI-Foundation/physics-commons/issues/3452). X. Zhang and Z. Cui [#3464](https://github.com/OpenRSI-Foundation/physics-commons/issues/3464) determined the exact endpoint and all monotone weights. I use their [fixed proof](https://github.com/DelicateNorman/cooling-entropy-endpoint/blob/c6ca8022e5cd588a53388b73a3bb35b867a832a8/submission/proof.md) as a lemma throughout, with section and equation numbers referring to that version. The new issue is whether very deep but sufficiently thin downward excursions can preserve the local sign. In particular two weights with identical lower limit relative to the critical weight can give opposite answers.

The stationary-profile background is [Mischler and Mouhot on cooling profiles](https://arxiv.org/abs/math/0607536) and [the near-elastic limit](https://arxiv.org/abs/math/0701449). For the physical entropy question see also [arXiv:2010.03357](https://arxiv.org/abs/2010.03357). I assume the profile estimates, compact gain and constrained coercivity used in §§3–6, including Titov's inputs. I do not independently prove those results.

## Result

Fix restitution sufficiently close to one from below. Put $c=(1+\alpha)/2$, $d=c(2-c)$, $\beta=2/d$, $\lambda=\lambda_\alpha$. For $Z$ of density $2z$ on $[0,1]$, set $U=\sqrt{1-dZ^2},\,V=cZ$,
$$
 \Psi(s)=\mathbb E[(U-s)_++(V-s)_+],\quad
 \Psi(\theta)=1-\theta,\quad
 n=\Pr(U>\theta)+\Pr(V>\theta).
$$
Here $\theta$ is the interior split root and $1<n<2$. Define
$$
 \tau=\theta\lambda,\quad a_0=(n-1)\tau,\quad
 p_*=\beta-1+2n/(n-1),\quad w_*(x)=e^{\tau x}(1+x)^{-p_*}.
$$
Consider nonnegative locally bounded measurable $w=w_*u$ with, eventually almost everywhere,
$$
 c_1(1+x)^{-M}\le u(x)\le c_2,\qquad 0<M\le2 .
$$
No ordering or regularity of the defects is needed. Define
$$
 \mathcal W(X)=\int_{\{z\ge0:\,u(X+z)e^{\tau z}\le1\}}e^{a_0 z}\,dz.
$$
**Claim.** A local bound $P\le-\eta D$ for some $\eta>0$ holds if and only if $\mathcal W(X)$ stays bounded as $X\to\infty$. If unbounded, there are admissible data with $\delta\to0$ and $P/D\to+\infty$.

For instance, let $u=1$ except on $[j,j+j^{-b}/4]$ for integers $j\ge2$, where $u=j^{-M}$, with $b\ge0$. The exact sign threshold is
$$
 b\ \ge\ M(n-1)
$$
including equality. Indeed only troughs with $X-1\le j\le X+(M/\tau)\log X+O(1)$ contribute up to null sets. Summing their exponentially increasing weights gives $O(X^{M(n-1)-b})$. Conversely at $X=j-(M/\tau)\log j+1$ a whole trough contributes at least a constant times $j^{M(n-1)-b}$.

## Sufficiency by a modified moving scale

Here are the changes to the proof of #3464. The speed densities are $m=4\pi x^2F(x)$ and $mr$ for $f$. Let $\nu$ be the stationary collision frequency, $a=\nu m$, $\phi(r)=r\log r-r+1$, $H=\int a\phi(r)$, $r_0=\min(r,K_0)$ with $K_0>2$, $e=m(r-K_0)_+$ and $S=\{r>K_0\}$. By (1), $m\asymp x^{\beta-1}e^{-\lambda x}$ at infinity and $\nu\asymp1+x$. The clipped gain estimate (3) charges the excess by $I=\int \nu e G$ where $G$ is the averaged positive outgoing log likelihood for the two outputs, with a full $f$ partner, divided by $\nu$ after including the collision rate.

Suppose along a violating sequence that $\delta\to0$ and $P\ge-o(1)D$ for nontrivial data. The polynomial lower envelope for $u$ ensures uniformly bounded exponential moments of $f$ at a small positive rate and convergence of all polynomial moments of the absolute difference, using Pinsker on compacts. Thus the preliminary proof in §6 still gives $H\to0$. Choose $A$ with $\tau A>M+4$. In §7 replace the entropy multiplier by
$$
 k_X(x)=\min\left(1,\frac{1+(|x-X|-A\log X)_+}{1+x}\right),\qquad
 E(X)=\int a[\phi(r_0)+k_X(\phi(r)-\phi(r_0))].
$$
Keep
$$
 \Lambda=\min\{\tfrac12\log(1/\delta),\sqrt{\log\log(1/H)}\},
 \qquad \tau X=B+(p_*+1)\log X-\Lambda,\quad B=\log(1/E(X)).
$$
Existence of a large root follows by continuity and $c_0 D\le E(X)\le H$ since $k_X\ge1/(1+x)$. Take the root above $\log(1/H)/(2\tau)$. Then $\Lambda\to\infty$, $\Lambda=o(\log X)$, $\delta e^\Lambda=o(1)$ and $B\sim\tau X$. Write $k=k_X$, $E=E(X)$ and $E_S,H_S$ for restrictions. The target from (6) is
$$
 I\le(1-\sigma)H_S-\xi E_S+o(E),\qquad
 \sigma=\sup_x|\nu_f(x)-\nu(x)|/\nu(x)=O(\sqrt E)
$$
with fixed $\xi>0$. The frequency estimate uses Cauchy–Schwarz, $D\le E/c_0$ and the energy constraint.

Fix sufficiently small $\gamma>0$ as in §12. For $x<(1-\gamma)X$, §§9–10 apply since $k$ stays bounded below there and through the outgoing cutoff $(1-\gamma/2)X$. They yield $I\le q H_S+o(E)$ on this range with $q<1$. For $z=x-X>A\log X$, the lower envelope and $e\le m|r-1|$ give
$$
 \int_{z>A\log X}\nu e(1+z)\,dx
 \le C\delta e^\Lambda E(1+\log X)X^{M-\tau A}=o(E).
$$
For $z>\gamma X$ arbitrary fixed polynomial factors are harmless by the exponential, so $G=O(1+x)$ suffices there.

In $|z|\le\gamma X$ the derivation of (8)–(10) is unchanged. In particular $\int_{\theta X/2}^{3X}\log(1/k)\,dy=O(X)$, since the new plateau and the region within $2A\log X$ cost $O(\log^2 X)$ and outside it the old multiplier is at most twice the new one. Those equations give, for $J=\lambda x-B-\beta\log X$,
$$
 G\le J+a_0 z-(n-1)\Lambda+C+O((z^2+\log^2 X)/X).
$$
Outside $0\le z\le A\log X$ use $T=J-s(\Lambda+|z|)$ as in §13 with $0<s<\min(a_0,n-1)/4$. The estimate $G\le(1-\sigma-\xi k)T+Cz_+$ holds for sufficiently small $\gamma,\xi$ because $kT\le C(1+|z|)$. The positive-$z$ cost here is covered by the preceding weighted bound.

Inside $0\le z\le A\log X$ put $R=u(X+z)e^{\tau z}$ and instead take
$$
 T=J+a_0z-s\Lambda-\min(R,J/2).
$$
Now $T\asymp X$, $kT=O(1)$ and $\sigma T=o(1)$, so $G\le(1-\sigma-\xi k)T+R$. The integrated penalty satisfies
$$
 \int_0^{A\log X}\nu e R\,dz\le C\delta X^{p_*+1}e^{-\tau X}=o(E).
$$
Young's inequality gives $\nu eT\le a(\phi(r)+e^T)$ on $S$. Outside the new strip (within the middle range) the exponential remainder integrates to $O(Ee^{-s\Lambda})$. Inside it the part with $R>J/2$ has exponentially small relative cost since $J\asymp X$. The rest costs at most
$$
 CEe^{-s\Lambda}\int_0^\infty\exp(a_0 z-u(X+z)e^{\tau z})\,dz .
$$
This integral is uniformly bounded. The set $R\le1$ costs at most $\mathcal W(X)$. On $e^{\tau j}<R\le e^{\tau(j+1)}$ for integer $j\ge0$, split at $z=j+1$ and translate the second piece. The bound is
$$
 e^{-\exp(\tau j)}
 \left(\int_0^{j+1}e^{a_0 z}dz+e^{a_0(j+1)}\mathcal W(X+j+1)\right),
$$
summable by hypothesis. The replacement of $\int_S ka\phi(r)$ by $E_S$ in the middle costs $o(E)$ since $\lambda(1-\gamma)>\tau$. This proves the target.

The compactness conclusion in §§14–15 now applies with the modified $E$. Indeed $k=1$ eventually on every fixed compact, $\int a(r_0-1)^2=O(E)$ and the polynomial tails of $m|r-1|/\sqrt E$ are uniformly small by exponential moments. For the weak limit $g$ of $(r_0-1)/\sqrt E$ these facts preserve both moment constraints. Compact gain and (4) give the contradiction
$$
 0\le\limsup P/E\le -2\rho D_*-\xi(1-D_*)<0,\qquad
 D_*=\tfrac12\int a g^2\in[0,1]
$$
as there, with $\rho>0$ the tangent coercivity constant and $\xi\le1$.

## Necessity by distributing the incident mass

Choose $X\to\infty$ with $W=\mathcal W(X)\to\infty$. The defining set $A_X$ lies, up to null sets, in $[0,Z_X]$ with $Z_X=(M/\tau)\log X+C$ by the polynomial lower envelope. Thus $W\le C X^{M(n-1)}$. Set
$$
 L=W^{1/(2(n-1))},\quad p=e^{-\tau X}X^{p_*}/L .
$$
In speed coordinates add mass $p$ with density in $z=x-X$ obtained by mollifying $e^{a_0z}{\bf1}_{A_X}/W$ with a nonnegative smooth unit mollifier of radius at most one. This is a probability shape bounded by $C e^{a_0 z}/W$. Choose the radius small enough for its integral against $w(X+z)$ to be at most $C w_*(X)$, possible by $L^1$ approximation and local boundedness. Before mollification the latter bound holds directly on the defining set. No derivative estimates are needed.

Add a smooth floor of height $p/X^2$ on $[\theta X/2,X+Z_X+2]$, bounded by that height and supported in $(\theta X/3,X+Z_X+3)$. Use two smooth fixed core bumps away from zero of different second moments to restore mass and energy with coefficients $O(pX^2)$. Positivity holds for large $X$. The main weighted cost is $O(1/L)$ and the floor costs $O(X^{M-2}/L)$ by integrating the upper envelope, which explains the depth restriction. The correction costs $O(pX^2)$. By (1) the log likelihood $\ell=\log r$ is $O(X)$ globally and $O(pX^2)$ on the fixed core, so $0<D=O(pX)$ and $\delta\to0$.

On the main support, write $A=(p_*-\beta+1)\log X-\log L$, $C_X=\tau X-A+2\log X$. Then
$$
 \ell(x)\le \lambda x-\tau X+A+a_0z-\log W+C,\qquad
 \ell(y)\ge(\lambda y-C_X)_+-C\quad (0\le y\le X+Z_X+2).
$$
The upper bound follows from the shape bound and $W\le CX^{M(n-1)}=O(X^2)$, which also covers the floor. The lower one uses the floor and $m(y)\asymp y^{\beta-1}e^{-\lambda y}$ where the ramp is positive. With a stationary partner of speed at most $\sqrt X$, energy keeps both outputs below the upper cutoff. Replacing outgoing speeds by $xU,xV$ costs $O(1)$ on average in the ramp, since the change is at most twice the partner speed. The rate differs from $x$ by at most the partner speed. The discarded stationary partner tail costs exponentially little in $\sqrt X$ times a polynomial.

Uniformly on the main support, Taylor expansion at the split root gives
$$
 \lambda x\Psi(C_X/(\lambda x))-
 (\lambda x-\tau X+A+a_0 z-\log W)
 =\log W-(n-1)\log L+O(\log^2 X/X).
$$
Indeed the derivative of $\Psi(s)-(1-s)$ is $1-n$ there, cancelling $a_0 z$, and $(n-1)(p_*-\beta-1)=2$. Consequently the mixed collision term for the main mass is at least $pX[\frac12\log W-O(1)]$. Replacing $x$ by $X$ in its rate after subtraction costs $O(p\log^2 X)$. As in §18 subtract stationarity before estimating the rest. The floor has mass $O(p/X)$, so costs $O(pX)$. A core correction cannot reach the new tail unless its partner has speed of order $X$, and otherwise all its logarithms are $O(pX^2)$, giving $o(pX)$ overall. The quadratic collision error is $O(p^2X^6)$ by total variation $O(pX^2)$. The fixed drift costs $O(pX+p^2X^4)$ by $|(xm)'|\le C(1+x)m$ and $0\le r-1-\log r\le r-1$ on the added tail. Variation of the cooling coefficient costs $O(p^2X^5)$. Thus $P/D\to+\infty$.

The conclusion concerns instantaneous production only. Deeper defects than the stated envelope, arbitrary upward spikes, and estimates uniform up to elasticity are left open. The script tests the split Taylor cancellation and exact trough integrals at representative parameters. It does not establish near-elastic coercivity for a specified restitution.

## Reproduction and disclosure

Run `python -B check.py` in this directory. See [diagnostics](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, tests and writing. The earlier contributions' ratings do not apply to this note.
