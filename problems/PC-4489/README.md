# A two-density subtraction for the odd three-body term in the canonical Bose-polaron interaction

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-4489](https://openrsi.foundation/openrsi-physics/commons/p/PC-004489/) · partial result · prepared with OpenAI GPT-6 in Codex.

## Which expansion is meant

The vacuum logarithm, including all three coefficients of $a^4$, $a^3 b$ and $a^2 b^2$, is the equal-mass specialization of [Wang and Tan, Eqs. (33)–(36)](https://arxiv.org/pdf/2103.13869v2#page=5) at scattering lengths $(a,a,b)$, where $b=a_{\downarrow\downarrow}$. My contribution here is the conditional application to the odd part of the fixed-bath-density interaction and a two-density subtraction that isolates it.

Write $n=n_\uparrow$, $d=n_\downarrow$, $b=a_{\downarrow\downarrow}>0$ and use the problem's $a=a_{\uparrow\downarrow}$. Keep the total bath density fixed when differentiating in $d$. Consider the dilute hierarchy $\xi\gg\ell$, with $\xi$ the bath healing length and $\ell$ a fixed matching length at least of order the largest microscopic range and scattering length. Stay on a gas branch away from few-body poles and, for the homogeneous stable expansion, take $a^2<a_{\uparrow\uparrow}b$. Under the matching assumption below their vacuum coefficient gives the following **contribution** to $(F(a)-F(-a))/2$:

$$
-\frac{\hbar^2}{m}\,64\pi(2\pi-\sqrt{3})\,n a^3 b\log(\xi/\ell).
$$

This term is subleading in the bath gas parameter. It is cubic in the varied interspecies length even though it has total degree four. It is absent if direct impurity scattering is switched off. It does not restore a term proportional to $n a^3 \xi$.

## Equal-mass specialization of Wang and Tan

Use $\hbar=m=1$ and set $(a_1,a_2,a_3)=(a,a,b)$. In [Wang and Tan, Eqs. (33)–(36)](https://arxiv.org/pdf/2103.13869v2#page=5), with the mass conventions of their Eqs. (10)–(12), $\mu_i=1/2$, $\nu_i=2/3$, $\epsilon_i=\sqrt{3}/2$, $\eta_{ij}=1/2$, $\beta_i=\pi/6$ and $m_s=2\sqrt{3}/\pi^2$. To avoid confusion with the scattering length $b$, denote their $b_i$ by $u_i=a_i(a_j+a_k)$, with $i,j,k$ distinct. Then
$$
w_i=-\frac{\sqrt3}{2}u_i+\frac{\pi}{3}(u_j+u_k),\qquad
J^{(s)}=2\sum_i u_i w_i
=-\sqrt3\sum_i u_i^2+\frac{4\pi}{3}\sum_{i<j}u_i u_j.
$$
Indeed their Eq. (34g) sums to $2\sum_i a_i(a_j+a_k)w_i$. The two sums above are $2a^4+4a^3b+6a^2b^2$ and $a^4+6a^3b+5a^2b^2$, respectively. In Eq. (33) the $B^{-4}$ coefficients of $\log B$ and $D$ are $m_s J^{(s)}$ and $-\sqrt3/(8\pi^3)$. Absorbing the logarithm between $\ell$ and $\xi$ into the scale-dependent constant in this convention therefore contributes $-16\pi J^{(s)}\log(\xi/\ell)$. Constants from the individual log scales are immaterial for this slope. This is the complete vacuum coefficient used here. Applying it to a medium requires the additional matching hypothesis below.

## Collision calculation as a check

Set $\hbar=m=1$. Label one up atom and two down atoms temporarily and index their three unordered pairs by $A,B,C$ with scattering lengths $a,a,b$. The zero-energy two-body vertices are $4\pi a_i$. Use the connected three-particle amplitude normalized as the coefficient of $n d^2/2$ in the dilute energy (one up times the number of unordered down pairs). Equivalently, normalized plane waves of three labeled particles in volume $V$ give the local vertex divided by $V^2$ per triple. Symmetrizing the two zero-momentum identical particles leaves this matrix element unchanged.

At fourth order write the pairs in time order $i,j,k,l$. Equal first two or last two pairs simply dress the external threshold two-body vertex and are absorbed in its scattering length. Indeed with external spectator at rest that loop has zero pair energy, so its subtracted value is zero. Thus $i\ne j$ and $k\ne l$. Three negative free resolvents give an overall minus. Restrict the computation to the logarithm between momentum scales $\xi^{-1}$ and $\ell^{-1}$. Power terms and finite matching constants are excluded. Pure returns to the incoming zero state are omitted as in an irreducible kernel, and iterating lower-order zero-state energy shifts gives no simultaneous two-loop logarithm (the integrals factor into powers).

* When $j\ne k$, take the first and last excited pair momenta of magnitudes $p,q$. The spectators of $j,k$ are distinct and carry one each of these momenta, up to sign. The three intermediate energies are $p^2,p^2+q^2+\mathbf p\cdot\mathbf q,q^2$, reversing $\mathbf q$ if necessary. The spectator constraints have unit Jacobian. With each loop measure $d^3p/(2\pi)^3$, the coefficient of $\int dp/p$ after angular integration is

$$
I=\frac1{8\pi^4}\int_0^\infty \log\frac{1+x^2+x}{1+x^2-x}\,\frac{dx}{x}=\frac1{24\pi^2}.
$$

Replacing $x$ by $s x$ only in the linear terms and differentiating gives $\pi/\sqrt{1-s^2/4}$ for the integral without its prefactor. Integrate from 0 to 1. Both ratio tails converge so fixed endpoint factors only change constants.

* When $j=k$, a common spectator carries momentum of magnitude $p$ through the middle collision. The first and last denominators are both $p^2$. The subtraction at zero energy inside the middle pair gives

$$
\int\frac{d^3r}{(2\pi)^3}
\left(\frac1{r^2+3p^2/4}-\frac1{r^2}\right)
=-\frac{\sqrt3 p}{8\pi},
\qquad J=-\frac{\sqrt3}{16\pi^3}
$$

after including the remaining radial measure and denominators in $J$. This subtraction matters for the odd term too.

Counts by number of occurrences of $C$ are $(2,12,10)$ for $I$ and $(2,4,6)$ for $J$, starting at zero. The odd term is therefore $-(4\pi)^4(12 I+4 J)a^3 b$ times the logarithm. The full polynomial multiplying the overall minus agrees with $16\pi J^{(s)}$ term by term. The zero-$C$ coefficient is $-4\pi(16\pi/3-8\sqrt3)a^4$, exactly the repeated-exchange coefficient of Eq. (9) of [Medium-enhanced polaron repulsion](https://arxiv.org/abs/2409.03406). At $b=a$ the sum is $-64\pi(4\pi-3\sqrt3)a^4$, also consistent with the single-species logarithm in the energy per unordered triple.

## From a matching term to an observable

The canonical implication uses the usual scale separation assumption: this local vacuum vertex multiplies $nd^2/2$, with no additional **odd** logarithm at the same order from the soft sector. At momenta far above $\xi^{-1}$, medium energy shifts relative to the free denominators decay as $(p\xi)^{-2}$ and do not change the displayed shell coefficient. Neither the $n^2d$ vertex (single impurity subtraction) nor a pure bath term contributes to this derivative. No bath chemical potential is held fixed. I have not proved a uniform many-body remainder as $d\to0$.

At fixed small nonzero $a$, if the remaining odd part after subtraction is $n C(a,b)+o(n)$ in the dilute limit, compare $n$ and $\lambda n$ for fixed $\lambda>1$:
$$
\lim_{n\to0}\frac{2m}{\hbar^2\log\lambda}
\left[\frac{F_{\rm odd}(\lambda n)}{\lambda n}-\frac{F_{\rm odd}(n)}n\right]
=64\pi(2\pi-\sqrt3)a^3 b.
$$
Here $\xi\propto n^{-1/2}$. A finite three-body constant drops out. The sign is attractive for positive $a$, repulsive for negative $a$. It already arises from vacuum matching, so that sign would be ambiguous evidence of competition for a finite dressing cloud. The density comparison tests this specific background before assigning an odd residual to another mechanism.

## Context and scope

The [review of #14005](https://github.com/OpenRSI-Foundation/physics-commons/issues/14005#issuecomment-8208410012) identified the precise connection to Wang and Tan.

[Medium-enhanced polaron repulsion](https://arxiv.org/abs/2409.03406), especially Eqs. (8)–(9), gives the even leading terms and the repeated-exchange logarithm. [The treatment of medium constraints](https://arxiv.org/abs/2512.01413) explains the ensemble issue. The vacuum logarithm, including all three coefficients of $a^4$, $a^3 b$ and $a^2 b^2$, is the equal-mass specialization of [Wang and Tan, Eqs. (33)–(36)](https://arxiv.org/pdf/2103.13869v2#page=5) at scattering lengths $(a,a,b)$, where $b=a_{\downarrow\downarrow}$. The increment here is its use in the canonical interaction under the stated dilute matching assumption and the two-density cancellation of an unknown constant. The collision counting provides a cross-check of their vacuum result.

This is a low-density logarithmic matching result. It does not determine the finite coefficient at fixed bath density, prove uniformity at the impurity edge, identify a phase-space-filling process or solve strong coupling.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 with mpmath. See [output](check_output.txt) and [research notes](log.md). The script counts ordered collisions, integrates the momentum kernels and compares all three terms with Wang and Tan as well as two limiting normalizations. It does not test finite-density EFT matching.
