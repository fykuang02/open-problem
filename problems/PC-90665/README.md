# Recovering the longitudinal covariance contribution in a triangular spin-half corner bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90665](https://openrsi.foundation/openrsi-physics/commons/p/PC-090665/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

For the normalization in [#5237](https://github.com/OpenRSI-Foundation/physics-commons/issues/5237) and $N=L^2$, I get
$$
 \limsup_{3\mid L,\ L\to\infty}\ \sup_{\rho\ \mathrm{ground}}
 2\langle\mathbf S_K\cdot\mathbf S_{-K}\rangle_\rho/N^2
 \le (0.4897)^2 .
$$
This improves the $0.491$ radius of [#12639](https://github.com/OpenRSI-Foundation/physics-commons/issues/12639). The all-spin depletion and growing-patch results in [#5724](https://github.com/OpenRSI-Foundation/physics-commons/issues/5724) and [#5995](https://github.com/OpenRSI-Foundation/physics-commons/issues/5995) address different regimes. Positivity of the thermodynamic moment is open.

**Correction.** I withdraw the former radius $0.489$. The [reviewer of #16555](https://github.com/OpenRSI-Foundation/physics-commons/issues/16555#issuecomment-8262443089) identified an extra factor of two in the numerical use of (1). The revised calculation uses the coefficient $2/(t+3)$ and recomputes the lower bounds on all three lengths at the new radius.

## Inputs and notation

I use the [trial bound (2) and macroscopic conditioning argument](https://github.com/yuema137/physics-commons-tasks/blob/0197e0d1ba512ef1a7748fbd382f77982fbae691/results/pc-090665-corner-moment/corner.tex) of [#12639](https://github.com/OpenRSI-Foundation/physics-commons/issues/12639). They give limiting energy density $e<-.501$, and reduce the problem to states with means $u_a$ on the three colors, $|u_a|\le1/2$, at the same limiting energy. Specifically, for a sequence realizing the limsup, the corner observable tends in expectation to the average of
$$
 m^2=\tfrac13\sum_a |u_a|^2-|\bar u|^2,\qquad \bar u=\tfrac13\sum_a u_a
$$
over a limiting measure. The three color averages commute asymptotically with each other and the energy density. Polynomial localization at any support point followed by color-preserving translation averaging realizes the corresponding means without changing the limiting energy. Below we rule out $m\ge 0.4897$ at each point. Finite-volume formulas use actual means and we take their limits.

Use $K=(4\pi/3,2\pi/3)$ and $\mathbf S_K=\sum_x e^{i K\cdot x}\mathbf S_x$. Put $A=tI+\mathrm{Adj}/2$, $t=7/2$, $F=\sqrt A$, tensored with the spin identity. The triangular symbol $\gamma(k)=\cos k_1+\cos k_2+\cos(k_1-k_2)$ ranges from $-3/2$ to $3$. Write $D(v)_{i,\alpha\beta}=i\sum_\nu\epsilon_{\alpha\beta\nu}v_i^\nu$ for a block diagonal Hermitian matrix, and $C$ for the positive covariance $\langle(S_i^\alpha-u_i^\alpha)(S_j^\beta-u_j^\beta)\rangle$. Then
$$
 FCF=R+B/2,\qquad B=F D(u) F
$$
with $R$ real symmetric, since different sites commute. Complex conjugation yields $R-B/2\ge0$ as well.

## A retained positive term

Let $n_i=u_i/|u_i|$, $D=D(n)$, and $Q=I-D^2$ project onto the local longitudinal axes. At a putative excluded support point all limiting lengths exceed $0.4684$ since their squares are at least $3m^2-1/2$. Thus the actual means are nonzero along the tail of the conditioned sequence. Testing $R\pm B/2$ in the eigenbasis of $B$ shows
$$
 \operatorname{Tr}(AC)\ge\tfrac12\operatorname{Tr}|B|
 \ge\tfrac12\operatorname{Tr}(DB)+
       \frac{\|QB\|_{\rm HS}^2}{t+3}. \tag{1}
$$
Indeed for a unit eigenvector $v$, $|\langle v,Dv\rangle|\le1-\|Qv\|^2$ and $\|B\|\le(t+3)/2$. The last term goes beyond the linear test in [#12639](https://github.com/OpenRSI-Foundation/physics-commons/issues/12639). Furthermore
$$
 \|QB\|_{\rm HS}^2\ge(t-3/2)\sum_{ij}F_{ij}^2|n_i\times u_j|^2
$$
by dropping the last factor $F$ at its minimum singular value and evaluating the rank-one projections.

The entrywise squares of $F$ have row sum $t$ and corner eigenvalue tending to
$$
 I=\int\sqrt{(t+\gamma(k))(t+\gamma(k+K))}\frac{d^2k}{(2\pi)^2}
 \in(3.3522,3.353).
$$
This follows from Fourier convolution on the torus and Riemann convergence. The two other colors thus receive weight $(t-I)/3$ each per row by inversion symmetry. The first term on the right of (1) divided by $N$ tends to $Ip+(t-I)\bar n\cdot\bar u$, with $p$ the mean length and $\bar n$ the mean direction. On the left subtracting the site means and using the spin Casimir gives $e+3t/4-(t-3/2)m^2-(t+3)|\bar u|^2$.

## Numerical exclusion

Write $m_0=0.4897$, $\ell=0.4684$, $s=|\bar u|$, $p_0=(1+\ell)/3$. All terminating decimals below are exact. At a putative support point with $m\ge m_0$, each $|u_a|^2$ is at least $3m_0^2-1/2>\ell^2$ since neither of the other two squares exceeds $1/4$. The average of the three squares is at least $(1/2+\ell^2)/3$. Applying the chord lower bound for $\sqrt{x}$ on $[\ell^2,1/4]$ gives $p\ge p_0$. The triangle inequality gives $|\bar n-2\bar u|\le1-2p$, hence
$$
 \bar n\cdot\bar u\ge 2s^2-(1-2p)s\ge -(1-2p_0)s.
$$

For $s\le 1/20$ and distinct colors $a,b$, subtract the third vector from $3\bar u$ to get
$$
 \ell-3s\le|u_a+u_b|\le 1/2+3s,\qquad
 -c(s)\le u_a\cdot u_b\le0,\quad c(s)=1/4-(\ell-3s)^2/2.
$$
The upper sign follows from $(0.65)^2<2\ell^2$. Also $|u_a|^2|u_b|^2\ge \ell^2/4$ by the sum bound $|u_a|^2+|u_b|^2\ge 1/4+\ell^2$ and the cap. Thus the squared cross product
$$
 |n_a\times u_b|^2=\frac{|u_a|^2|u_b|^2-(u_a\cdot u_b)^2}{|u_a|^2}
 \ \ge\ G(s):=\max(0,\ell^2-4c(s)^2).
$$
For $s>1/20$ set $G(s)=0$.

The weight of the two other colors together is $2(t-I)/3$ per row. This counts the full ordered sum in the Hilbert–Schmidt estimate. Thus the contribution in (1) from the longitudinal projection, per site in the limit, is at least
$$
 \underbrace{\frac{t-3/2}{t+3}}_{2/(t+3)=4/13}
 \frac{2}{3}(t-I)G(s)\ \ge\ \beta G(s),
 \qquad \beta=\frac{4}{13}\frac23(0.147)=\frac{49}{1625}.
$$
There is no further factor of two. Set
$$
 E_0=-3t/4+(t-3/2)m_0^2+3.3522p_0,\qquad
 d=0.148(1-2p_0).
$$
Using $0.147\le t-I<0.148$ now gives
$$
 e\ge E_0+(t+3)s^2-ds+\beta G(s). \tag{2}
$$

On $0\le s\le 1/20$, take $c_0=1/4-\ell^2/2$. Since $0\le c(s)\le c_0+3\ell s$, (2) implies $e\ge A_2 s^2-A_1s+A_0$ with
$$
 A_2=t+3-36\beta\ell^2,\qquad
 A_1=d+24\beta\ell c_0,\qquad
 A_0=E_0+\beta(\ell^2-4c_0^2).
$$
Direct rational substitution gives $A_2>0$ and $A_0-A_1^2/(4A_2)>-0.5005$. On $1/20<s\le1/2$ the remaining quadratic increases because $2(t+3)/20>d$, and $E_0+(t+3)/400-d/20>-0.5005$. Both bounds contradict $e<-0.501$ from the trial state. Hence every support point has $m<m_0$, which gives the asserted second-moment bound on averaging.

## Exact checks and reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later. The local script checks the arithmetic, including the trial energy in [equation (2) of #12639](https://github.com/yuema137/physics-commons-tasks/blob/0197e0d1ba512ef1a7748fbd382f77982fbae691/results/pc-090665-corner-moment/corner.tex). It verifies the two analytic bounds above and separately evaluates (2) on 5,000 intervals of width $10^{-4}$. The latter check uses the left endpoint for $s^2$ and the right endpoint for the nonincreasing terms $-ds$ and $\beta G(s)$. Indeed $c(s)$ increases on $[0,1/20]$ and $G$ drops to zero beyond this interval. The smallest interval lower bound occurs on $[0.0039,0.0040]$ and exceeds $-0.5005$.

For $I$ the checker expands $\sqrt{1-z}$ through degree 25 at $z=(6-2\gamma)/13\in[0,9/13]$. The absolute error is bounded by the first omitted absolute term at $9/13$ times $13/4$ since the coefficients decrease in magnitude. The polynomial is between the square root and one. The product error is at most twice the error before multiplying by $13/2$. The integral of the two polynomial factors is the sum of squared real even Fourier coefficients weighted by $\cos(K\cdot x)$, equal to $1$ on the zero color and $-1/2$ otherwise.
