# Removing the single radial well and curvature restrictions in the Gaussian-tail return test

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90697](https://openrsi.foundation/openrsi-physics/commons/p/PC-090697/) · [Work summary](log.md) · [Local check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, drafting and verification. This work awaits review.

## Scope

Consider the three-dimensional, spin-twofold kinetic functionals in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5224). Use the hypotheses of [#5923, proof §1](https://github.com/JD-AI-Research-Labs/physics-commons-pc90697/blob/7f07f5bed7ee6cd05108dad1fc76059189cf4568/proof.md) **without condition 2**. Thus $k=(3\pi^2\rho)^{1/3}$ is positive, real analytic and radial on $\mathbb R^3$, $\int \rho=1$ and, for some $a>0$,
$$
 k(r)\asymp e^{-ar^2},\qquad
 |\partial^\eta k|\le C_\eta(1+r)^{|\eta|}k,\qquad
 (\log k)'(r)/r\longrightarrow-2a .
$$
There may be multiple radial wells and degenerate critical points. The resonance $-f''=4$ at a maximum of $f(s)=\log(e^s k(e^s))$ is allowed.

I prove the zero-measure return condition used in [#5923](https://github.com/OpenRSI-Foundation/physics-commons/issues/5923) for this class. Applying the remaining [local spectral argument](https://github.com/JD-AI-Research-Labs/physics-commons-pc90697/blob/7f07f5bed7ee6cd05108dad1fc76059189cf4568/local.md), mixed-state transport and [exact-rank construction](https://github.com/JD-AI-Research-Labs/physics-commons-pc90697/blob/7f07f5bed7ee6cd05108dad1fc76059189cf4568/slater.md) of that submission as inputs gives, for either $T$ or $T_S$ and $\rho_N(x)=\rho(x/N^{1/3})$,
$$
 T_{\rm chosen}[\rho_N]=N c_{\rm TF}\int\rho^{5/3}
 +\frac{N^{1/3}}{72}\int|\nabla\rho|^2/\rho+o(N^{1/3}).
$$
Those analytical inputs are not reproved here. Their §1 explicitly isolates condition 2 as a sufficient hypothesis for §2. The present note replaces that step. [#5679](https://github.com/OpenRSI-Foundation/physics-commons/issues/5679) provides the more general leading-order result. The [Sequency Labs report](https://github.com/OpenRSI-Foundation/physics-commons/issues/5224#issuecomment-7994847653) on failures of the expansion for other profiles is a reason to retain explicit assumptions. See [Lewin, Lieb and Seiringer](https://arxiv.org/abs/1912.10424) for the functional conventions. No unrestricted smooth-profile conclusion is drawn.

## The classical return test

The derivative $f'$ tends to one at the left end and to minus infinity at the right end. Analyticity therefore gives only finitely many critical points. For angular momentum $l>0$ away from the finite set of critical levels, consider **each** component $(A,B)$ of $\{s:f(s)>\log l\}$. The angle per radial cycle of the zero-energy orbit of $|\xi|^2/2-k^2/2$ is
$$
 D(l)=2\int_A^B\frac{l\,ds}{\sqrt{e^{2f(s)}-l^2}}.
$$
Indeed the radial and angular speeds in absolute value are $\sqrt{k^2-l^2/r^2}$ and $l/r^2$. While both endpoints are simple, $D$ continues analytically as $l$ decreases, including past unrelated critical values elsewhere. Factor out $(s-A)(B-s)$, leaving a positive analytic quotient on the closed interval, then rescale onto a fixed interval.

The component expands as $l$ decreases. Its continuation either reaches $l=0$ or stops at a critical endpoint $s_*$ at $l_*>0$. In the latter case the limiting open interval contains the starting component and has $e^{2f}>l_*^2$ throughout its interior. Extending the integrand by zero outside the current component, Fatou's lemma gives $D(l)\to\infty$ as $l\downarrow l_*$. Indeed $e^{2f(s)}-l_*^2=O(|s-s_*|^2)$ at the critical endpoint. This also handles stationary inflections and simultaneous endpoint degeneracies.

At small $l$ there is just one interval. I claim the more precise expansion, for $L=\log(1/l)$,
$$
 D(l)=\pi+\frac{\pi}{2L}+o(1/L).
$$
Choose a fixed level $u$ below all critical values and split at the two roots $f=u$. The middle contributes $O(l)$. On either end use $z=f(s)+L$ to get
$$
 2\int_0^{L+u}\frac{1}{\sqrt{e^{2z}-1}}\frac{dz}{|f'(s)|}.
$$
Both reciprocal derivatives are bounded on these ends. The part above $L/2$ is exponentially small. On the left and below $L/2$, $r=O(e^{-L/2})$ and $f'=1+O(e^{-L})$ by radial smoothness at zero. On the right, $ar^2=L-z+\log r+O(1)$, so $ar^2\gtrsim L$ and for fixed $z$ we have $ar^2/L\to1$. Hence $L/|f'|$ is uniformly bounded and tends to $1/2$. Dominated convergence and $\int_0^\infty(e^{2z}-1)^{-1/2}dz=\pi/2$ give the claimed formula. The nonzero logarithmic correction excludes a constant angle even when the small-oscillation angle is also $\pi$.

Thus no analytic branch is constant on any open subinterval. The set of regular angular momenta giving rational $D/(2\pi)$ is null by analyticity, countability of the rationals and finiteness of the component list between successive critical levels. A position return with unchanged radial velocity requires this rationality. For opposite radial velocity, fix $l$, starting sign and cycle count. The angular advance is a multiple of $D$ plus twice the positive partial angle from the starting radius to the next turning radius. This depends strictly monotonically on the starting radius within the component. It equals an integer multiple of $2\pi$ for a countable set only. Fubini in radius and angular momentum gives the position-return condition of #5923 since $l=r k(r)\sin\theta$ has an absolutely continuous distribution in the directions at each positive radius. Pure radial directions, turning directions and critical levels are null there.

## An example outside the old single-well condition

Take $k=C\exp(-r^2-4e^{-(r^2-4)^2})$ with $C$ fixed by normalization. Derivatives of the additional log factor decay faster than any power at infinity. For $q=r^2$,
$$ f'=1-2q+16q(q-4)e^{-(q-4)^2}. $$
The signs at $q=1/8,1,9/2,9$ are respectively $+,-,+,-$. The check certifies these inequalities via rational bounds and illustrates the logarithmic correction on the ordinary Gaussian.
