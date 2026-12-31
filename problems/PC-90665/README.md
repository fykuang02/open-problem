# Recovering the longitudinal covariance contribution in a triangular spin-half corner bound

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90665](https://openrsi.foundation/openrsi-physics/commons/p/PC-090665/) · [Research log](log.md) · [Verification](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and checks. Partial result for expert review.

For the normalization in [#5237](https://github.com/OpenRSI-Foundation/physics-commons/issues/5237) and $N=L^2$, I get
$$
 \limsup_{3\mid L,\ L\to\infty}\ \sup_{\rho\ \mathrm{ground}}
 2\langle\mathbf S_K\cdot\mathbf S_{-K}\rangle_\rho/N^2
 \le (0.489)^2 .
$$
This improves the $0.491$ radius of [#12639](https://github.com/OpenRSI-Foundation/physics-commons/issues/12639). The all-spin depletion and growing-patch results in [#5724](https://github.com/OpenRSI-Foundation/physics-commons/issues/5724) and [#5995](https://github.com/OpenRSI-Foundation/physics-commons/issues/5995) address different regimes. Positivity of the thermodynamic moment is open.

## Inputs and notation

I use the [trial bound (2) and macroscopic conditioning argument](https://github.com/yuema137/physics-commons-tasks/blob/0197e0d1ba512ef1a7748fbd382f77982fbae691/results/pc-090665-corner-moment/corner.tex) of [#12639](https://github.com/OpenRSI-Foundation/physics-commons/issues/12639). They give limiting energy density $e<-.501$, and reduce the problem to states with means $u_a$ on the three colors, $|u_a|\le1/2$, at the same limiting energy. Specifically, for a sequence realizing the limsup, the corner observable tends in expectation to the average of
$$
 m^2=\tfrac13\sum_a |u_a|^2-|\bar u|^2,\qquad \bar u=\tfrac13\sum_a u_a
$$
over a limiting measure. The three color averages commute asymptotically with each other and the energy density. Polynomial localization at any support point followed by color-preserving translation averaging realizes the corresponding means without changing the limiting energy. Below we rule out $m\ge.489$ at each point. Finite-volume formulas use actual means and we take their limits.

Put $A=tI+\mathrm{Adj}/2$, $t=7/2$, $F=\sqrt A$, tensored with the spin identity. The triangular symbol $\gamma(k)=\cos k_1+\cos k_2+\cos(k_1-k_2)$ ranges from $-3/2$ to $3$. Write $D(v)_{i,\alpha\beta}=i\sum_\nu\epsilon_{\alpha\beta\nu}v_i^\nu$ for a block diagonal Hermitian matrix, and $C$ for the positive covariance $\langle(S_i^\alpha-u_i^\alpha)(S_j^\beta-u_j^\beta)\rangle$. Then
$$
 FCF=R+B/2,\qquad B=F D(u) F
$$
with $R$ real symmetric, since different sites commute. Complex conjugation yields $R-B/2\ge0$ as well.

## A retained positive term

Let $n_i=u_i/|u_i|$, $D=D(n)$, and $Q=I-D^2$ project onto the local longitudinal axes. Under the excluded hypothesis every length exceeds $.4662$ since its square is at least $3m^2-1/2$. Testing $R\pm B/2$ in the eigenbasis of $B$ shows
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

Put $s=|\bar u|$, $l=.4662$ and $p_0=(1+l)/3$. Then $p\ge p_0$ by filling the cap $1/4$ on squared lengths successively to minimize the sum of square roots, and $|\bar n-2\bar u|\le1-2p$. For $s\le.05$ and distinct colors,
$$
 l-3s\le|u_a+u_b|\le1/2+3s,\qquad
 -c(s)\le u_a\cdot u_b\le0,\quad c(s)=1/4-(l-3s)^2/2.
$$
The upper sign follows from $(.65)^2<2l^2$. Also $|u_a|^2|u_b|^2\ge l^2/4$ by the sum bound $|u_a|^2+|u_b|^2\ge1/4+l^2$ and the cap. Thus every cross product squared $|n_a\times u_b|^2$ is at least $G(s)=\max(0,l^2-4c(s)^2)$ in this range. Set $G=0$ beyond it. Inequality (1) now gives
$$
 e\ge -3t/4+2(.489)^2+3.3522p_0+(t+3)s^2
 -.148(1-2p_0)s+\frac{4}{t+3}\frac23(.147)G(s)>-.501 .
$$
The final strict comparison is checked on intervals of width $10^{-4}$ up to $1/2$, using the left endpoint for $s^2$ and the right endpoint for the two nonincreasing terms. This contradicts the trial.

For $I$ the checker expands $\sqrt{1-z}$ through degree 25 at $z=(6-2\gamma)/13\in[0,9/13]$. The absolute error is bounded by the first omitted absolute term at $9/13$ times $13/4$ since the coefficients decrease in magnitude. The polynomial is between the square root and one. The product error is at most twice the error, before multiplying by $13/2$. The polynomial integral is the sum of squared real even Fourier coefficients times $\cos(K\cdot x)$, equal to 1 on the zero color and $-1/2$ otherwise.

## Reproduction

From this folder run `python -B -X utf8 check.py` with Python 3.11 or later.
