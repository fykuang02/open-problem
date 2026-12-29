# A two-wave-number test at marginal scaling and the role of a thermal comparison

[Physics Commons PC-4352](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4352) · Conditional results

The main conditional result is a test using two wave numbers for a nonvanishing quadratic critical response. It applies at $z=2$, where the leading fluctuation bound vanishes, and does not require a spatial cone. Below two, the fluctuation argument already assumes fixed-point scaling of $D$. An extra thermal-time tail hypothesis can bound its prefactor, giving a weaker version of the known bound. Under the usual meaning of onset, spatial moment control of any positive order suffices for this extra step. All statements concern the disorder-averaged **retarded** energy response at positive times. Establishing the inputs for a generic interacting disordered critical point remains open.

## Normalization and onset

Use $k_B=\hbar=1$, $c_V=c_* T^{d/z}$ and source convention $\chi=T c_V$ for static uniform energy susceptibility (couple a dimensionless potential to energy). Overall sign is chosen so that the Fourier-space diffusion response is $\chi D|k|^2e^{-Dt|k|^2}$. Put

$$
 b=1+d/z,\quad s=Tt,\quad w=\sqrt{Dt}/t^{1/z},
\qquad
 d\mu_{t,T}(y)= t^{1+b} R(t,x)\,d^dx,\quad y=x/t^{1/z}.
$$

The last expression denotes a pushforward. At fixed $s$ this is the critical normalization for density dimension $d+z$. Its Fourier transform is $F(q)=t^{1+b}\widehat R(t,q/t^{1/z})$. Conservation gives $F(0)=0$. Diffusion predicts

$$
 d\mu_D=c_*s^b w^{-d} f(y/w)\,d^dy,\qquad
 f(u)=(4\pi)^{-d/2}(d/2-|u|^2/4)e^{-|u|^2/4},
\quad F_D(q)=c_*s^b h(w|q|),\quad h(a)=a^2e^{-a^2}.
\tag{1}
$$

Write $\tau$ for a fixed multiple of the proposed onset. By default the stated diffusion comparisons persist at all later times in the relevant window, with the **same** $D(T)>0$. The final section separately treats the artificial restriction to data at a single instant. Constants can absorb the fixed multiple. For spatial comparisons use $A_w=\{w/2\le |y|\le w\}$ and $m_d=\int_{A_1} f(u)\,d^du>0$. Following [Qian, #7170](https://github.com/OpenRSI-Foundation/physics-commons/issues/7170), it suffices to require integrated absolute error on $A_w$ at most $m_dc_*s^b/2$. Thus

$$
 |\mu_{t,T}|(A_w)\ge m_dc_*s^b/2 .
\tag{2}
$$

Here $|\mu|$ is total variation. We use continuum scaling and annuli wide compared with the lattice spacing. For the Fourier tests below the separate accuracy requirement is $|F-F_D|\le c_*s^b/100$ for $0\le w|q|\le1$ along one direction. A global integrated error bound of that size suffices. Annular accuracy alone need not imply Fourier accuracy.

## 1. A single thermal slice below two

Suppose $t_*=1/T$ is in the critical window and for some temperature-independent finite $U$

$$
 |\mu_{t_*,T}|\{|y|>U\}<m_dc_*/2.
\tag{3}
$$

For instance, convergence on this one slice in total variation to a finite measure suffices at small $T$. No restriction on the spatial tails at $s\to0$ is required.

For $1<z<2$, assume the fixed-point law
$$
 D(T)=D_o T^{1-2/z},\qquad D_o>0,
$$
where $D_o$ is a temperature-independent amplitude. In [Delacrétaz, Sec. 4.1, Eqs. (20)–(23)](https://arxiv.org/pdf/2310.16948#page=11), Eq. (21) contains the logarithmic temperature derivative of $D$. Under Eq. (20) this derivative is $1-2/z$. Identifying the equilibration time in that result with our onset, up to a fixed convention factor, gives Eq. (22),
$$
 T\tau\ge A/D_o,\qquad
 A=\frac{\alpha_d}{4\pi}|(2-z)/z|^{4/d} c_*^{-2/d}>0 .
$$
Equivalently $D\tau\ge A T^{-2/z}$, as in Eq. (23). **The fluctuation input here relies on the stated scaling of $D$.** Its prefactor cannot be used unchanged for arbitrary $D(T)$.

At $t_*=1/T$, the identity $w_*^2=D T^{2/z-1}=D_o$ already follows from the scaling law. Suppose that $T\tau\le1$. Then diffusion applies at $t_*$ and the only role of (2) and (3) in this inference is to supply $D_o\le4U^2$. Indeed if $w_*>2U$, the entire comparison annulus is in the tail, a contradiction. Substitution into Eq. (22) gives $T\tau\ge A/(4U^2)$. Including the trivial branch $T\tau>1$ yields
$$
 \boxed{T\tau\ge c_0=\min(1,A/(4U^2))}.
 \tag{4}
$$
This is no stronger than Eq. (22) on the branch where the amplitude comparison is used. It trades knowledge of $D_o$ for an additional spatial hypothesis, and is uniform only when the required inputs are uniform. For $T\tau>1$ the tail assumption alone supplies no estimate of $D_o$. Critical exponents by themselves do not establish (3).

## 2. The marginal case

At $z=2$ the above fluctuation coefficient vanishes. Nevertheless (3) and (2) at thermal time give $\sqrt D\le2U$ whenever $T\tau\le1$. Suppose at some fixed $0<|q_0|\le 1/(2U)$ the response in critical units obeys $|F(q_0)|\ge a>0$ for $s\le s_0\le1$ in the window. This is a lower bound on a critical response, for example from a nonzero zero-temperature scaling limit. At onset, the Fourier comparison and $\sup h=1/e$ force

$$
 T\tau \ge \min\left(s_0,\left[\frac a{c_*(1/e+1/100)}\right]^{1/b}\right).
\tag{5}
$$

There is also a local alternative with **no** hypothesis (3) or spatial comparison. Assume for some $Q,a>0$, for $s\le s_0\le1$ along one direction,

$$
 |F(q)-B_{t,T}q^2|\le |B_{t,T}|q^2/10,\quad
 |B_{t,T}|\ge a,\qquad 0<q\le Q .
\tag{6}
$$

Uniform convergence of the second derivative near zero to a continuous limit nonzero at zero, with vanishing linear term, suffices after shrinking the window. For example, the quadratic coefficient is minus half the signed second moment when that expansion is justified. A nonzero coefficient is a physical input. Conservation alone only fixes the constant term.

At $t=\tau$, if $wQ\ge1$, compare $q=1/w$ and $q/2$. The ratio $|F(q/2)|/|F(q)|$ is at most $11/36$ by (6), but diffusion requires at least

$$
 \frac{e^{-1/4}/4-1/100}{e^{-1}+1/100}>0.48 .
$$

Thus $wQ<1$ and the Fourier comparison applies at $Q$. Formula (5) follows with $a$ there replaced by $0.9a Q^2$. This shape argument is valid for any $z$ under (6). It gives a diffusivity-independent bound precisely where the leading fluctuation route is silent. Neither (5) nor (6) asserts an unconditional marginal bound.

## 3. Spatial moments and the time of comparison

**Usual onset.** Let $\int |y|^m\,d|\mu_{t_*,T}|\le M$ uniformly at thermal time for any $m>0$. This includes every bound of the same form holding for all $s\le1$ in a window containing $s=1$. By the moment inequality for the positive measure $|\mu|$,
$$
 |\mu_{t_*,T}|\{|y|>U\}\le M/U^m .
$$
Taking $U>(2M/(m_dc_*))^{1/m}$ gives (3). Thus if $T\tau\le1$, Section 1 applies without a moment-order threshold. In particular, the power $d+z$ has no special status for the ordinary onset assumption.

**Comparison solely at one instant.** For clarity, consider a different inference where only data at $t=\tau$ are used, with no later diffusion comparison or thermal moment information. For $1<z<2$ let $s=T\tau\le1$. The same fluctuation input gives $w^2\ge A s^{-2/z}$. If the moment at that instant is bounded by $M$, (2) implies
$$
 M\ge \frac{m_dc_*}{2^{m+1}}s^b w^m
 \ge \frac{m_dc_* A^{m/2}}{2^{m+1}} s^{b-m/z}.
 \tag{7}
$$
Here $m>d+z$ suffices to bound $s$ away from zero by this algebra. At equality, uniform integrability at spatial infinity of that moment suffices because the annulus would escape with nonzero weighted mass. To see the limitation of (7) alone, the comparison profiles (1) at $w=\sqrt A\,s^{-1/z}$ have moments proportional to $s^{b-m/z}$. For $s\downarrow0$ these stay bounded for $m\le d+z$. This is an example for the isolated inequality. The corresponding $D_o=A/s$ would vary across profiles, so these are not a single fixed-point system with temperature-independent amplitude. No necessity claim for a physical onset follows.

For $z>2$ and ordinary fixed-point diffusion $D=D_*T^{1-2/z}$ with $D_*>0$, (2) similarly forces

$$
 \int |y|^m\,d|\mu| \ge
 2^{-m-1}m_dc_*D_*^{m/2}\,s^{b+m(1/2-1/z)}
$$

for **any** $m>0$. Even a little-oh bound relative to this growth along a sequence of unbounded hydrodynamic $s$ excludes it. A fixed thermal slice cannot establish the exclusion. A change of regime from dangerously irrelevant couplings can invalidate this comparison.

## Scope, sources and checks

[Delacrétaz](https://arxiv.org/pdf/2310.16948) already proposed eliminating $D$ by subballistic causality and excluding diffusion above two. [#7170, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7a8d459cba7967e35a2e3eb74e4fd8a5202e2795/problems/PC-004352-result/proof.md) gives the normalized onset annulus and an averaged absolute weak-link bound. [Baldwin et al.](https://arxiv.org/abs/2208.05509) and [Baldwin](https://arxiv.org/abs/2409.17242) obtain microscopic restrictions from weak links and heavy fields. [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) bound onset in a regulated thermal correlator. Here the extra inputs control the retarded commutator itself. The separate contribution is the marginal shape test. Equation (4) is an amplitude substitution in the published result. The moment calculation distinguishes a comparison persisting to thermal time from an inequality at a single instant. The constants are uniform only across systems sharing the input estimates. Restoring units replaces $T\tau$ by $k_B T\tau/\hbar$.

Run `python -B -I -X utf8 check.py`. The standard-library calculation checks the strict ratio separation by alternating Taylor bounds and compares the single-instant exponents with the any-positive-order thermal argument by rational arithmetic.
