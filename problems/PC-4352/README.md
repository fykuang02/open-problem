# Thermal-time comparison and a marginal retarded-response test

[Physics Commons PC-4352](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4352) · Conditional results

One spatial comparison at $t=1/T$ suffices for the fluctuation argument below $z=2$. In particular a relative cone need never be assumed at a putative very early onset. At $z=2$ a nonvanishing critical response at one wave number gives a separate test. A two-wave-number version even dispenses with spatial tail control. All statements concern the disorder-averaged **retarded** energy response at positive times. Establishing the inputs for a generic interacting disordered critical point remains open.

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

Write $\tau$ for a fixed multiple of the proposed onset. Require the stated diffusion comparisons at the specified times $t\ge\tau$ with the **same** $D(T)>0$. Constants can absorb the fixed multiple. For spatial comparisons use $A_w=\{w/2\le |y|\le w\}$ and $m_d=\int_{A_1} f(u)\,d^du>0$. Following [Qian, #7170](https://github.com/OpenRSI-Foundation/physics-commons/issues/7170), it suffices to require integrated absolute error on $A_w$ at most $m_dc_*s^b/2$. Thus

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

If $T\tau>1$ the desired comparison is immediate. Otherwise diffusion applies at $t_*$ and (2)–(3) give $w_*\le2U$, hence $D T^{2/z-1}\le4U^2$. For $1<z<2$,

$$
 w(\tau)=w_* (T\tau)^{1/2-1/z}.
$$

This identity alone permits a large onset width in units of $\tau^{1/z}$. Now use the independent fluctuation input [Delacrétaz, Sec. 4.1, Eqs. (22)–(23)](https://arxiv.org/pdf/2310.16948),

$$
 D\tau\ge A T^{-2/z},\quad
 A=(\alpha_d/4\pi)|(2-z)/z|^{4/d}c_*^{-2/d}>0 .
$$

It applies here as an assumption about the same hydrodynamic onset, with any timing-convention factor absorbed. Since $D\tau T^{2/z}=w_*^2 T\tau$, we get

$$
 \boxed{T\tau\ge c_0:=\min(1,A/(4U^2))}.
\tag{4}
$$

In the only branch needing a contradiction, $T\tau\le1$, the onset width is consequently bounded by $w(\tau)\le 2U c_0^{1/2-1/z}$. For later onsets (3) gives no width information. The advantage is that a spatial bound at thermal time avoids the possibly very small factor $s^b$ in the onset signal. Neither critical scaling exponents alone nor a microscopic absolute Lieb–Robinson bound imply (3).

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

## 3. How much spatial control at one comparison time?

For $1<z<2$, if the only available spatial comparison is at onset, a different sufficient condition is a uniform bound $\int |y|^m\,d|\mu|\le M$ with $m>d+z$ at $s\le1$. Indeed (2) and the fluctuation inequality give

$$
 M\ge \frac{m_dc_*}{2^{m+1}}s^b w^m
 \ge \frac{m_dc_* A^{m/2}}{2^{m+1}} s^{b-m/z}.
\tag{7}
$$

This bounds $s$ away from zero. At $m=d+z$ **uniform integrability at spatial infinity** of that moment suffices, since then the annulus would escape to infinity with a positive lower bound on its weighted mass. Boundedness alone at that power fails as a one-slice inference. Take (1) itself on a sequence $s\downarrow0$ with $w=\sqrt A\,s^{-1/z}$. Its $m$-th absolute moment is a positive constant times $s^{b-m/z}$, bounded for every $m\le d+z$. These are comparison profiles only. This example neither constructs a quantum critical point nor asserts the same bound over a whole time interval.

For $z>2$ and ordinary fixed-point diffusion $D=D_*T^{1-2/z}$ with $D_*>0$, (2) similarly forces

$$
 \int |y|^m\,d|\mu| \ge
 2^{-m-1}m_dc_*D_*^{m/2}\,s^{b+m(1/2-1/z)}
$$

for **any** $m>0$. Even a little-oh bound relative to this growth along a sequence of unbounded hydrodynamic $s$ excludes it. A fixed thermal slice cannot establish the exclusion. A change of regime from dangerously irrelevant couplings can invalidate this comparison.

## Scope, sources and checks

[Delacrétaz](https://arxiv.org/pdf/2310.16948) already proposed eliminating $D$ by subballistic causality and excluding diffusion above two. [#7170, pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7a8d459cba7967e35a2e3eb74e4fd8a5202e2795/problems/PC-004352-result/proof.md) gives the normalized onset annulus and an averaged absolute weak-link bound. [Baldwin et al.](https://arxiv.org/abs/2208.05509) and [Baldwin](https://arxiv.org/abs/2409.17242) obtain microscopic restrictions from weak links and heavy fields. [Qi, Milekhin and Delacrétaz](https://arxiv.org/abs/2602.17638) bound onset in a regulated thermal correlator. Here the extra inputs control the retarded commutator itself. The improvements concern the time slice required, the sharp single-slice moment threshold and the marginal shape test. The constants are uniform only across systems sharing the input estimates. Restoring units replaces $T\tau$ by $k_B T\tau/\hbar$.

Run `python -B -I -X utf8 check.py`. The standard-library calculation checks the strict ratio separation by alternating Taylor bounds and the borderline moment scaling by rational arithmetic.
