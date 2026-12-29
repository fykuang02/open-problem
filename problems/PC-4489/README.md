# An odd mixed three-body logarithm in the canonical Bose-polaron interaction

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-4489](https://openrsi.foundation/openrsi-physics/commons/p/PC-004489/) · partial result · prepared with OpenAI GPT-6 in Codex.

## Which expansion is meant

Write $n=n_\uparrow$, $d=n_\downarrow$, $b=a_{\downarrow\downarrow}>0$ and use the problem's $a=a_{\uparrow\downarrow}$. Keep the total bath density fixed when differentiating in $d$. Consider the dilute hierarchy $\xi\gg\ell$, with $\xi$ the bath healing length and $\ell$ a fixed matching length at least of order the largest microscopic range and scattering length. Stay on a gas branch away from few-body poles and, for the homogeneous stable expansion, take $a^2<a_{\uparrow\uparrow}b$. I find the following **contribution** to $(F(a)-F(-a))/2$:

$$
-\frac{\hbar^2}{m}\,64\pi(2\pi-\sqrt{3})\,n a^3 b\log(\xi/\ell).
$$

This term is subleading in the bath gas parameter. It is cubic in the varied interspecies length even though it has total degree four. It is absent if direct impurity scattering is switched off. It does not restore a term proportional to $n a^3 \xi$.

## Vacuum matching calculation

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

Counts by number of occurrences of $C$ are $(2,12,10)$ for $I$ and $(2,4,6)$ for $J$, starting at zero. The odd term is therefore $-(4\pi)^4(12 I+4 J)a^3 b$ times the logarithm. The zero-$C$ coefficient is $-4\pi(16\pi/3-8\sqrt3)a^4$, exactly the repeated-exchange coefficient of Eq. (9) of the first reference. At $b=a$ the sum is $-64\pi(4\pi-3\sqrt3)a^4$, also consistent with the single-species logarithm in the energy per unordered triple.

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

No earlier same-problem submission was found for PC-4489.

[Medium-enhanced polaron repulsion](https://arxiv.org/abs/2409.03406), especially Eqs. (8)–(9), gives the even leading terms and the repeated-exchange logarithm. [The treatment of medium constraints](https://arxiv.org/abs/2512.01413) explains the ensemble issue. See [Wang and Tan](https://arxiv.org/abs/2103.13869) for the three-body scattering context. The increment here is the mixed odd logarithm with one direct impurity pair collision and its canonical subtraction test.

This is a low-density logarithmic matching result. It does not determine the finite coefficient at fixed bath density, prove uniformity at the impurity edge, identify a phase-space-filling process or solve strong coupling.

## Reproduction

Run `python -B -X utf8 check.py` from this folder. Python 3 with mpmath. See [output](check_output.txt) and [research notes](log.md). The script counts ordered collisions, integrates the momentum kernels and compares two limiting normalizations. It does not test finite-density EFT matching.
