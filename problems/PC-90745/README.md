# No hard gap for uniform disorder down to W = 6.7 in the three-dimensional Coulomb glass

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [Physics Commons PC-90745](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90745).

For [#5756](https://github.com/OpenRSI-Foundation/physics-commons/issues/5756), in the neutral even-torus model with the stated sample midpoint, I obtain, for every fixed $W\ge 67/10$,

$$
 \underline N(\varepsilon;W)\ge \exp(-C\varepsilon^{-3})
 \qquad (0<\varepsilon\le\varepsilon_0(W)).
$$

Here $C$ can be taken absolute. This lowers the sufficient disorder in [#6875](https://github.com/OpenRSI-Foundation/physics-commons/issues/6875) from $10^6$ to $6.7$ without changing its energy exponent. It neither locates a phase boundary nor attains the stronger lower bound of Milestone 4. The core change is a maximum argument on charge **surfaces**. Harnack comparison only needs to avoid other charges of the same sign over a radius larger than the smearing radius. A separate spherical average sharpens the pinning test.

## Input and conventions

Use [#6875 §§1–3](https://github.com/wwwbxy123/physics-commons-solutions/blob/56852de842377bfce4c1dd1ee5ef63af2caf9dc6/pc-90745/PROOF.md) for the checkerboard subtraction and nested-shell strategy, and [#6292](https://github.com/OpenRSI-Foundation/physics-commons/issues/6292), [proof §5](https://github.com/sultan11th/physics-commons-research/blob/b0e18c65d8cbb79d14229cbeb6852de7cdaf251a/pc-90745/proof.md) for the prior maximum-principle approach. Write $q_i=n_i-1/2$, $p_i=(-1)^{i_1+i_2+i_3}/2$, $a_i=q_i-p_i$, $\mu$ the sample midpoint, $e_i=\varepsilon_i-\mu$. The hop inequalities imply $e_i\le m_L/2$ on occupied sites and $e_i\ge-m_L/2$ on empty ones, where $m_L=(-\min V_L)_+$. Also $m_L+|\psi_L(0)|=O(1/L)$ for $\psi_L=V_L-1/|x|$ near zero.

Smear on uniform spheres of radius $1/2$ instead of the smooth bumps in #6875. The free potential is $F_1(x)=\min(2,1/|x|)$ and $F_d(x)=d^{-1}F_1(x/d)$. Let $h$ be the periodic smeared potential of $a$ minus $\mu$ and $b_i$ the periodic smeared potential of $p$ evaluated at $i$ minus $2p_i$. By neutrality and spherical means,

$$
 e_i=\varphi_i+b_i+h(i)-2a_i-q_i\psi_L(0). \tag{1}
$$

A uniform initial bound $|h|\le M_0(W)$ follows from #6875 §2: changing the radial smear changes each potential only by the local difference of free potentials and a constant times total charge, hence by a bounded amount. In particular one may take $M_0=W+400000$ for large $L$.

We need the sign and scale of the checkerboard:

$$
 b_i=-2p_i B,\qquad
 B=\frac1{\sqrt\pi}\int_0^\infty[1-\vartheta(u)^3]\,du,\quad
 \vartheta(u)=\sum_{n\in\mathbb Z}(-1)^n e^{-n^2u^2},
 \qquad 0.84<B<2.
$$

Indeed, write the Coulomb kernel as $(2/\sqrt\pi)\int_0^\infty e^{-u^2|x|^2}du$, periodize the checkerboard and subtract the free self term before evaluating at the center. This is also obtained by splitting the integral at any positive Ewald parameter, applying Poisson summation below it and direct Gaussian summation above. The zero mode vanishes by neutrality and the period-two solution lifts to every even torus. The near-zero part converges by the dual Gaussian series, the upper part after self subtraction by exponential decay.

For $u\le1$ the dual series is at most $2\sqrt\pi\,e^{-\pi^2/4}/(1-e^{-2\pi^2})<0.31$, since each term $u^{-1}e^{-c/u^2}$ increases there for $c\ge\pi^2/4$. For $u\ge1$, $1-2e^{-u^2}\le\vartheta\le1-2e^{-u^2}+2e^{-4u^2}$ by alternation, and $\vartheta\in[0,1]$ everywhere. The lower bound uses 20 intervals per unit on $[1,3]$, certified below. For the upper bound use $1-\vartheta^3\le6e^{-u^2}$ above 1 and $\int_1^\infty e^{-u^2}du\le e^{-1}/2$.

## Local control on a tuned region

In scaled coordinates let $H$ have the same local Poisson equation as a sum of $a_j F_1(x-j)$, with checkerboard sign fixed, allowing an arbitrary harmonic remainder. Set $t_j=H(j)-2a_j$. On a tuned region assume

$$
 q_j=+1/2\Rightarrow t_j\le0.002,\qquad
 q_j=-1/2\Rightarrow t_j\ge-0.002. \tag{2}
$$

For every fixed $M$, there exists a finite $R(M)\ge10$ such that $|H|\le M$ on a radius-$R(M)$ ball and (2) throughout it imply $|H|\le A=5.90$ at the center.

Here is the maximum calculation. Suppose a maximum $P$ is attained on a positive shell about $j$, at $x$ with $|x-j|=r=1/2$, with the radius-$R$ ball about $j$ available, $R=0.914$. All other positive charges are at distance at least $\sqrt2>R+r$. Remove the central shell and replace all other shells locally by point charges, calling the resulting external field $E$. It is harmonic for $|z-j|\le R$ since other centers are at distance at least one. Only negative shells can have their interiors intersect this ball, and replacing them by points decreases the field. Thus $E\le P-1/R$ on the outer sphere. At $x$ no other shell has $x$ strictly inside, so $E(x)=P-2$, while $E(j)=t_j$.

Apply the Poisson kernel minimum in a ball to the nonnegative harmonic function $P-1/R-E$. Its value at $x$ is at least $(1-r/R)/(1+r/R)^2$ times its value at $j$. Consequently

$$
 P-t_j\le 1/R+(1+r/R)^2/r < 5.881. \tag{3}
$$

A positive deviation means occupation, so (2) excludes $P>A$.

To justify the local assertion, suppose it fails on arbitrarily large balls. Translate by integer vectors so the centers stay in a fixed unit cube, pass to subsequences with checkerboard sign and each local charge fixed, and use harmonic compactness after subtracting the finitely many local shells on each compact set. This gives a bounded entire solution with supremum at least $A$ after a possible sign reversal (reverse the checkerboard too). Repeat integer recentering at a maximizing sequence to obtain an entire solution attaining that supremum. If no maximum point lies on a positive shell, the field is subharmonic locally at every maximizer. Its maximum set is then open as well as closed. A constant field entails every $a_j=0$ by the shell sources, contradicting (2) on the occupied checkerboard sites. Otherwise (3) gives the contradiction. This proves existence of $R(M)$ without a numerical bound on its size.

The same maximum argument propagates $|H|\le A$ from an inner boundary strip of width 6 to an entire cube if all positive deviations satisfy $t_j\le0.002$ and all negative ones $t_j\ge-0.002$. A larger extremum is attained in the interior and cannot occur on the strip. In particular (3) has space to apply and the open-and-closed alternative is impossible.

## Excluding pinned deviations

At a positive deviation with the radius-$3/4$ sphere in a region of $|H|\le A$, we have

$$
 t_j\ge -A-\frac43-\frac14 . \tag{4}
$$

Indeed the self term on this sphere is $4/3$. The average of the external point field is $t_j$. Smearing increases the average only for negative charges within distance $5/4$, thus only among the six nearest lattice sites. For each such charge the increase is at most

$$
 \int_{1/4}^{1/2}(1/s-2)\frac{s}{2(3/4)}\,ds=1/24
$$

by the distance distribution on the sphere. This proves (4), and sign reversal gives the other case.

At scale $d$ a tuned site has $|\varphi_i+b_i|\le0.001/d$. A pinned site has disorder in the uppermost interval of length $0.001$ when $p_i=-1/2$ and in the lowest such interval when $p_i=1/2$. The scaled identity used below is

$$
 t_j=d(e_i-\varphi_i-b_i+q_i\psi_L(0)),\qquad i=dj. \tag{5}
$$

Take $L$ so large that $d(m_L+|\psi_L(0)|)/2\le0.001$ at all scales. A positive deviation at a pin requires $p_i=-1/2$, $b_i=B>0$, and hence $t_j\le 0.001-d(W-0.001+B)$. This satisfies the propagation condition but contradicts (4) since $6.7-0.002+0.84>5.90+4/3+1/4$. Negative deviations are excluded by symmetry. Tuned sites obey (2).

## Nesting and probability

Use $d_n=3^n$ up to the first $d_N\ge(A+2.002)/\varepsilon$ for small $\varepsilon$. Set $M_n=30$ for $n\ge1$ and use the initial bound above at $n=0$. Choose integers $R_n\ge R(M_n)$ fixed for each of the two bounds. Set $T_n=2R_n+30$, $D_n=\sum_{k=n}^N T_k d_k$, $B_n=[-D_n,D_n]^3$. Enlarge $B_n$ by $2d_{n-1}$ on each side to $E_n$ for $n\ge1$, with $E_0=B_0$, $E_{N+1}=\varnothing$. In $E_n\setminus E_{n+1}$ tune every site of $d_n\mathbb Z^3$ at scale $d_n$ and pin all remaining sites. Take $L$ larger than four times the total side length, in addition to the earlier restrictions.

On $B_n/d_n$ use, with $d=d_n$,

$$
 H_n(y)=d\left[h(dy)+\sum_{i\in\mathbb Z^3} a_i(F_d-F_1)(dy-i)\right].
$$

At entry, all deviations within distance $d/2$ of $B_n$ lie on $d\mathbb Z^3$, and $|H_n|\le M_n$. This is true initially. The correction is compactly supported at each site and makes the local sources unit shells after rescaling. At lattice centers in the scaled cube only the self correction contributes, giving (5). The checkerboard is preserved by odd scaling.

Take the concentric cube in scaled units of half-side $D_n/d-R_n-8$. Its inner strip of width six has radius-$R_n$ neighborhoods entirely within the current shell by the choice of $T_n$. All scaled sites there are tuned. Local control and propagation give $|H_n|\le A$ throughout this cube. When $n<N$, the enlarged next box $E_{n+1}/d$ has more than unit clearance inside, so (4) excludes every pinned deviation there. The next lattice thus contains every deviation within distance $3d/2$ of $B_{n+1}$. On changing scale, $H_{n+1}(y)/3-H_n(3y)$ consists only of terms $a_i(F_3-F_1)(3y-i/d)$ at these now three-spaced centers in old units. At most one term is nonzero, of magnitude at most 2, so $3(A+2)<30$ proves the next bound. At the last stage the origin is tuned and (5) gives $|e_0|\le(A+2.002)/d_N$.

Each pinned site costs probability $0.001/(2W)$ and each tuned site $0.001/(Wd_n)$. As in #6875 §4, the count of tuned sites at stage $n$ is at most $C(T_n+4)(D_0/d_n)^2$ by the six slabs of the shell. All intervals are allowed since $B<2$. Thus for each fixed $W$ this gives $\exp[-C(W)\varepsilon^{-3}]$. To make the leading constant absolute, one may widen the pin intervals to length $W/1000$ throughout: $0.999(6.7)-0.001+0.84>5.90+4/3+1/4$ still holds. Then each pin costs $1/2000$, the total tuning cost in negative log probability is $O_W(D_0^2)$ by the geometric sum, and $\limsup_{\varepsilon\downarrow0}\varepsilon D_0$ is bounded absolutely since $T_n$ for $n\ge1$ is fixed. This proves the asserted lower bound by translation invariance and the prescribed large-$L$ limit first.

The local argument uses only hop stability. It does not distinguish the low-energy scenarios of [Efros, Skinner and Shklovskii](https://arxiv.org/abs/1105.1712) and [Müller and Pankov](https://arxiv.org/abs/cond-mat/0611021), or remove the residual linear term in the uniform-disorder upper estimate of #6292.

## Reproduction

Run `python -B -X utf8 check.py` with the Python standard library. See [recorded output](check_output.txt) and the [research summary](log.md). The script checks finite calculations. The analytic argument requires expert review.
