# Exponent one half in the inverse-depth bound for gaps at the Hofstadter moth edge

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90828](https://openrsi.foundation/openrsi-physics/commons/p/PC-090828/). Related threads include [#6409](https://github.com/OpenRSI-Foundation/physics-commons/issues/6409) · [#7277](https://github.com/OpenRSI-Foundation/physics-commons/issues/7277) · [#13376](https://github.com/OpenRSI-Foundation/physics-commons/issues/13376).

Use the flux hypotheses of [the edge counting paper](https://github.com/yuema137/physics-commons-tasks/blob/b2d280706988cff012d8e2c4cba3c29be87c6db5/results/pc-090828-moth-edge/moth-edge.md). Let $\alpha$ lie in $[.19414,.19430]\times[.45447,.45463]$, put $\omega=2\alpha\bmod1$, and assume $1,\omega_1,\omega_2$ rationally independent and $\|j\omega\|_{\mathbb T^2,\infty}\ge 1/(5j)$ for all positive integers $j$. Write $S$ for the common spectrum and $B=\sup S$. My result is
$$
\sup_{B-t\le E\le B}\operatorname{dist}(E,S)\le C e^{-c/\sqrt t}
$$
for small positive $t$. The lower edge follows by changing both phases by half a turn and alternating signs of the wavefunction. In particular every gap contained in the indicated range has length at most twice this bound. The exponent in #13376 is $1/10$. The proof below does not use the interval argument of Section 6 of #7277, and does not establish the existence of any interval.

## Inputs and geometry

Use the unit-hopping chain with diagonal $2\cos(2\pi(y_{s(m)}+m\alpha_{s(m)}))$, where $s(m)=1$ on even sites and 2 otherwise. Even translations add $k\omega$ for shifts $2k$. Density of this orbit and continuity in operator norm give the same spectrum at every $y$. Put $x=(0,1/2)$. Here are the inputs from [Bai, Definition 5.1 and Theorem 5.2](https://github.com/wwwbxy123/physics-commons-solutions/blob/3ced5747be50c4f12a004311f71779f28821e8ea/pc-90828/PROOF.md), which I take as hypotheses and have not recertified.

Use $L_0=100,L_1=2000,L_{s+1}=2\lceil L_s^{1.35}/2\rceil$ for $s\ge1$. At a large scale $L=L_s$ put $M=\lfloor1.05L_{s+1}+.55L\rfloor$, $\epsilon=1/(5\cdot2.01 M)$ and $\delta_s=\nu_s\epsilon^2/16$ for $23.5\le\nu_s\le24$. Write $F_L(u)$ for the largest Dirichlet eigenvalue on $[-L,L]$ at phase $x+u$ and $B_s=F_L(0)$. Call $p=2k$ a peak if $\|y+k\omega-x\|_{\mathbb T^2,\infty}<\epsilon$. Distinct peaks have separation greater than $2M$ by the simultaneous bound.

* On the phase square $\|u\|_\infty\le\epsilon$ one has $F_L(u)\le B_s-\nu_s\|u\|_2^2/4$.
* An even-centered radius $L$ box with no peak within $1.1L$ of its center has top below $T_s=B_s-\delta_s$, and its resolvent $(T_s-h)^{-1}_{ab}$ is bounded by $\exp(.05L^{.85}-.22|a-b|)$. This remains true on subintervals and at higher energies by the nonnegative Neumann series after adding a common large positive diagonal shift.

## Crossing detuned peaks

Consider any normalized eigenvector $\psi$ of a finite Dirichlet interval at $\lambda\ge T_s$, extended by zero. At a site $n$ at least $L/2$ from all peaks,
$$
|\psi(n)|\le e^{-aL}\max_{|j-n|\le 2L+3}|\psi(j)|
$$
for some fixed $a>0$. If a peak lies within $2L$ of $n$, move the box center from $n$ away from it by $3L/4$, rounding to the nearest even site. Otherwise take a nearest even center. Separation makes the box good in either case. Intersect with the finite interval. The resolvent equation has at most two exterior sources, each nonzero one at distance at least $L/4-O(1)$ from $n$, proving the estimate.

For a site at distance less than $L/2$ from a peak $p$, suppose its full peak box has top at most $\lambda-\eta$. The inverse on that box intersected with the finite interval has norm at most $1/\eta$. The two exterior sites $p\pm(L+1)$ satisfy the preceding good-site bound whenever nonzero. Therefore for $0<\eta\le1$,
$$
|\psi(n)|\le (2/\eta)e^{-aL}\max_{|j-n|\le5L}|\psi(j)|.
$$
This also covers either truncation, since the artificial exterior sites at the original Dirichlet boundary carry zero. Applying both estimates with $\eta=e^{-aL/2}$ shows that no finite interval at any phase has top above $B_s+\eta$. Otherwise all peaks would be detuned, contradicting the maximum of the eigenvector. Finite-support trial vectors thus give
$$
0\le B-B_s\le e^{-aL/2}.
$$

## Matching the larger trial radius to the depth

Choose $s$ maximal with $\delta_s\ge16t$. Then $t\gtrsim L^{-2(1.35)^2}$ and $t\lesssim L^{-2.70}$. Put $r=\lfloor .01/\sqrt t\rfloor$, so $L=o(r)$. Consider phases $y=x+u$ in the closed square $\|u\|_\infty\le\sqrt t<\epsilon$. At every such phase the origin is a peak. Every other peak relevant to sites of $[-r,r]$ has $0<|k|\le r$ for small $t$, hence phase distance at least $1/(5r)-\sqrt t\ge19\sqrt t$. The first input puts its box top below $B_s-5t$. At $u=(\sqrt t,0)$ this last upper bound holds for the origin too.

Let $\lambda(u)$ be the largest Dirichlet eigenvalue on $[-r,r]$. At $u=(\sqrt t,0)$ it must be below $B-t$. Indeed otherwise $\lambda\ge T_s$ and every relevant peak is detuned by at least $t$, impossible by the two local inequalities since $t^{-1}$ is polynomial in $L$. At any $u$ in the square with $\lambda(u)\ge B-t$, all sites with $|n|\ge L/2$ obey the local estimate with factor at most $e^{-aL/2}$ and range $5L$. Starting at either endpoint, iterate $\lfloor r/(10L)\rfloor$ times. Every nonzero term before the last step remains at least $r/2$ from the origin. Thus endpoint amplitudes are at most $e^{-cr}$ after reducing $c$. The zero extension has full-line residual at most $\sqrt2 e^{-cr}$, giving the spectral distance bound.

## Reaching the very top

The estimate for $B-B_s$ alone would lose the new exponent. I show
$$
 B\le \max_{\|u\|_\infty\le\sqrt t}\lambda(u)+C e^{-cr}.
$$
If $B=B_s$ the claim follows from $\lambda(0)\ge B_s$ since $r\ge L$. Otherwise take finite-interval top eigenvalues $\lambda\ge B_s$ tending to $B$ and corresponding eigenvectors. For any phase all peaks whose phase distances are at least $\sqrt t$ are detuned by $t$. Consequently a site attaining the maximum amplitude $A$ must lie within $L/2$ of a peak $p$ with phase distance less than $\sqrt t$, by the local inequalities.

All sites at distance between $r/2$ and $2r$ from $p$ obey the small-factor estimate. Indeed any different relevant peak has index difference at most $2r$, and phase distance at least $1/(10r)-\sqrt t$. Iterating as before from $p\pm(r+1)$ gives exterior amplitudes at most $A e^{-cr}$. Restrict to the radius $r$ box about $p$ intersected with the original finite interval. Its residual is bounded by $\sqrt2 A e^{-cr}$ and the restricted norm is at least $A$. Hence the truncated box top is at least $\lambda-Ce^{-cr}$. Removing the truncation only increases the top. Even translation identifies this larger box with a centered one at a phase in the stated square, proving the claim by taking suprema.

Finally connect a maximizing phase by a segment in the square to $(\sqrt t,0)$. Continuity of the largest finite-volume eigenvalue realizes every energy between $B-t$ and the maximum for small $t$. Each is within $C e^{-cr}$ of $S$ by the endpoint estimate. The final sliver is controlled by $B\in S$. Since $r$ is of order $t^{-1/2}$, the assertion follows.

## Reproduction

Use Python 3 and the standard library. Run `python -B -X utf8 check.py` in this directory. See the [script](check.py), [output](check_output.txt) and [redacted research summary](log.md). These are targeted checks only.
