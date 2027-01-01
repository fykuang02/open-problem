# PC-90767 · A dual current bound and a linear response inequality for absolute-value SOS

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

[Physics Commons PC-90767](https://openrsi.foundation/openrsi-physics/commons/p/PC-090767/) asks for the limiting field and its endpoint amplitude. Use the free-square identification and lower bound in [#6900](https://github.com/OpenRSI-Foundation/physics-commons/issues/6900), [Theorems 1.1–1.2 and Section 3 of the fixed proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/556a85aa8d5c183ec65174ba1276278597e3183b/pc-90767/PROOF.md). Denote its variance multiplier by $v=\sigma^2$, distinct from the question's point variance. We prove

$$
 v(\beta)\le U(\beta):=\frac23\left(\frac{\coth\beta}{2\beta}+\frac1{\sinh^2\beta}\right),
 \qquad \limsup_{\beta\downarrow0}\beta^2v(\beta)<1. \tag{1}
$$

In particular at the roughening point the conditional bracket is $2/\pi\le v(\beta_R)\le\min\{U(\beta_R),1/[2\sinh^2(\beta_R/2)]\}$. The high-temperature bound in #6900 was 2 in place of 1. In fact the supremum of $\beta^2v(\beta)$ is strictly below 1 by that work's integer dilation inequality.

On each compact interval $I\subset(0,\infty)$ there is $c_I>0$ such that for $\beta_1<\beta_2$ in it,

$$
 v(\beta_1)-v(\beta_2)\ge c_I (\beta_2-\beta_1)\,v(\beta_2)^{9/4}. \tag{2}
$$

Up to and including the roughening point, the forbidden range from #6900 therefore gives a **linear** lower bound on the decrease, improving the quadratic small-increment bound there. In particular $v(\beta)-2/\pi\ge c(\beta_R-\beta)$ near the endpoint from below. Neither (1) nor (2) supplies the missing upper bound $2/\pi$ at the endpoint.

## A finite dual representation

Take an $m\times m$ square of sites, free boundary, one height fixed at zero. Orient edges right and up, and write $Y$ for the vector of integer increments. Let $B$ have the oriented boundaries of all internal unit faces as rows. Then $Y$ has independent two-sided geometric weights proportional to $e^{-\beta|k|}$ conditioned on $BY=0$. Indeed the unit cycles span the cycle space and closed integer increments integrate uniquely with the chosen pin. Write

$$
 X=m^{-1}\sum_{e\ \mathrm{horizontal}}Y_e,\qquad v_m=\mathbb E X^2 .
$$

The identification used above is $v=\lim_m v_m$. All estimates below are on these finite squares.

Represent each constraint by a Fourier angle. Put $c=\cosh\beta$ and let the angle vector $\theta$ on faces have density proportional to $\prod_e P(a_e)$ on the torus, where

$$
 a=B^T\theta,\qquad
 P(s)=\sum_{k\in\mathbb Z}e^{-\beta|k|+iks}=\frac{\sinh\beta}{c-\cos s},
 \quad V=-\log P,\quad j_e=V'(a_e).
$$

Use brackets for this positive probability law. Inserting an edge field into the characteristic function changes $P(a_e)$ to $P(a_e+t_e)$. Differentiating twice gives the matrix identity

$$
 \mathbb E YY^T=\operatorname{diag}(A_e)-\langle jj^T\rangle,\qquad
 A_e=\langle V''(a_e)\rangle\ge0. \tag{3}
$$

Angles are compact, and the series and all finite derivatives converge absolutely. In particular $A_e$ is bounded for fixed $\beta$. By rotational symmetry, if bars denote averages over the $M=2m(m-1)$ edges, then $v_m\le(1-1/m)\bar A$.

## How much current is forced by the cycles?

Let $P_B$ be orthogonal projection onto the row space of $B$. Taking the trace of (3) against this projection,

$$
 \langle\|P_B j\|^2\rangle=\sum_e(P_B)_{ee} A_e.
$$

The diagonal entries approach $1/2$ in mean absolute deviation. To see this, each such entry is bounded above by its analogue for the closed span of all square boundaries on the full lattice, by extending by zero. On that lattice Fourier transformation gives the projection onto a one-dimensional space almost everywhere. Indeed the translates of one face have transform a fixed vector with components, up to signs and phases, $1-e^{ik_2},1-e^{ik_1}$ times trigonometric polynomials. Orthogonality to every translate means pointwise orthogonality to that vector by uniqueness of Fourier coefficients. Hence the two diagonal entries sum to one and are equal by symmetry. The finite trace divided by $M$ is $(m-1)^2/M\to1/2$ by independence of face rows. Thus, with $L_m=M^{-1}\langle\|(1-P_B)j\|^2\rangle$,

$$
 \overline{\langle j_e^2\rangle}=\tfrac12\bar A+L_m+o_m(1). \tag{4}
$$

Here and below the limit in $m$ is taken first, at fixed $\beta$.

Writing $D(s)=c-\cos s$, the elementary identities

$$
 V''(s)+V'(s)^2=c/D(s)-1,\qquad
 \mathbb E|Y_e|=\sinh\beta\,\langle1/D(a_e)\rangle-\coth\beta
$$

follow from differentiation, using a separate coupling for the second identity. Furthermore

$$
 \beta\sum_e\mathbb E |Y_e|\le m^2-1. \tag{5}
$$

For a direct proof let $H(h)$ be the sum of absolute increments on real pinned heights of dimension $d=m^2-1$. The Fourier transform of $e^{-H}$ is nonnegative and decreasing on rays. Indeed each Laplace factor is a positive mixture of centered Gaussian kernels (equivalently integrate the elementary inverse-Gaussian density), and the forms span the dual space. Explicitly $e^{-|s|}=\int_0^\infty(2\pi u)^{-1/2}\exp[-u/2-s^2/(2u)]\,du$. Apply Gaussian Poisson summation before mixing and Tonelli on each side. Then $\beta^d\sum_{h\in\mathbb Z^d}e^{-\beta H(h)}$ is a sum of Fourier values at $2\pi k/\beta$, increasing in $\beta$. Differentiate the original convergent sum to obtain (5).

Combining these formulas gives

$$
 \tfrac32\bar A+L_m
 \le \coth\beta\,\frac{m^2-1}{M\beta}+\sinh^{-2}\beta+o_m(1).
 \tag{6}
$$

This proves the first bound in (1).

## Strictness at high temperature

Suppose along a sequence $\beta\downarrow0$ that $\beta^2 v\to1$, the upper limit allowed by (6). For each such sufficiently small $\beta$ and all sufficiently large $m$ we have $\beta^2\bar A\ge0.9$. Since

$$
 V''(s)=\cos s/D(s)-\sin^2s/D(s)^2\le 1/D(s),\qquad
 D(s)\ge \beta^2/2+2s^2/\pi^2\quad(|s|\le\pi),
$$

a uniformly positive fraction in edge-angle average must have $|a_e|\le4\beta$ (use principal representatives). Boundary edges can be omitted at cost $O(1/m)$.

For each remaining edge choose its tail vertex and put $F_e$ equal to the signed outgoing sum of currents there. We claim, with absolute constants,

$$
 \langle F_e^2\rangle\ge c_0\beta^{-2}\Pr_\theta(|a_e|\le4\beta).
$$

Shift its two incident face angles separately so each adds a specified increment to $a_e$. In the mixed finite difference of $F_e$ only $j_e$ survives, since no other edge is common to these two faces. On writing $a_e=\beta x$ the functions $\beta V'(\beta x)$ converge uniformly on compact sets to $f(x)=2x/(1+x^2)$. At each $x\in[-4,4]$ one can choose $u,w\in[-1,1]$ so that $f(x+u+w)-f(x+u)-f(x+w)+f(x)\ne0$. Otherwise differentiation in both increments makes this rational function affine on an interval. Continuity and compactness give a fixed finite list of pairs for which the maximum absolute difference is bounded below uniformly. Use shifts $\beta u,\beta w$ with signs appropriate to the edge. All four shifted expectations of $F_e^2$ are bounded by a constant times the unshifted expectation, since $\|V'\|_\infty=1/\sinh\beta$ and at most eight factors change counting multiplicity. Squaring the mixed difference, summing over the finite list and integrating proves the claim.

The vertex divergence annihilates the cycle projection, and its squared norm is at most eight times the squared edge norm by degree four. Each tail occurs at most twice, so $\sum_e F_e^2\le16\|(1-P_B)j\|^2$. Hence $\beta^2 L_m$ is bounded below by a positive constant along the sequence for large $m$, contradicting (6) after taking $m\to\infty$. This proves strictness.

## Linear response

For any linear observable $X$ above, the characteristic function inequality in [#6900, Lemma 2.2(b), proof of (17)](https://github.com/wwwbxy123/physics-commons-solutions/blob/556a85aa8d5c183ec65174ba1276278597e3183b/pc-90767/PROOF.md) gives

$$
 -\mathrm{Cov}(X^2,\cos(tY_e))
 \ge \frac{(\mathbb E X\sin(tY_e))^2}{\mathbb E\cos(tY_e)}
 \ge(\mathbb E X\sin(tY_e))^2.
$$

Indeed the second derivative in $s$ of $\log\mathbb E\cos(tY_e+sX)$ is at least $-v_m$ at zero. Positivity also follows from the Fourier product above. Use $|k|=(2/\pi)\int_0^\infty(1-\cos(tk))t^{-2}\,dt$. Integrability follows from finite moments. Thus

$$
 -v_m'=\sum_e\mathrm{Cov}(X^2,|Y_e|)
 \ge\frac2\pi\int_0^\infty\sum_e(\mathbb E X\sin(tY_e))^2\,\frac{dt}{t^2}. \tag{7}
$$

The important point is uniform control on the small-frequency approximation **after summing**. For the odd function $f_t(k)=\sin(tk)-tk$ put $W=m^{-1}\sum_{e\ \mathrm{horizontal}}f_t(Y_e)$. Then $\mathbb E W^2\le C_I t^6$. To verify this, in the angle integral insertion of $f_t$ at one edge multiplies the integrand by

$$
 i b_e=\frac{\sum_k f_t(k)e^{-\beta|k|+ika_e}}{P(a_e)},\qquad b_e\in\mathbb R .
$$

Insertion of $f_t^2$ gives a real multiplier $d_e$. They obey $|b_e|\le C_I t^3$ and $|d_e|\le C_I t^6$ by $|f_t(k)|\le |tk|^3/6$ and the positive minimum of $P$. The full second moment is

$$
 m^{-2}\left\langle\sum_{e\ \mathrm{horizontal}}(d_e+b_e^2)
 -\left(\sum_{e\ \mathrm{horizontal}} b_e\right)^2\right\rangle .
$$

Dropping the negative term proves the bound without any decay assumption. Consequently for $0<t\le c_I v_m^{1/4}$,

$$
 m^{-1}\sum_{e\ \mathrm{horizontal}}\mathbb E X\sin(tY_e)
 \ge t v_m-C_I t^3\sqrt{v_m}\ge t v_m/2.
$$

Cauchy–Schwarz over at most $m^2$ edges and (7) give $-v_m'\ge c'_I v_m^{9/4}$. Integrate before taking the thermodynamic limit to obtain (2).

## Verification and context

See [Lammers](https://arxiv.org/abs/2211.14365) for the delocalization problem and [the original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5814). We use #6900 for the passage from free squares to the problem's field, without rechecking its full scaling proof. No assumption of differentiability of the infinite-volume multiplier enters. Run `python -I -B check.py` to compare a constrained four-edge sum with the angle formula and test the nonlinear covariance bound. This is a finite numerical check only.
