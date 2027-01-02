# Separating the endpoint and path contributions to a static-field response

**[Updated version · 2027-01-02](revision-19336/README.md)** · [Revision log](revision-19336/log.md)

The single-mode test below applies at finite volume. See the revised thermodynamic hypotheses and worked example.


For overdamped particles the response to a static field present **also in the preparation** has two pieces. Measuring one extra endpoint correlation makes the unresolved squared response at small wavevector at most order $|q|^4$ times the residual four-point variance. This gives an interval for the response curvature and an explicit sufficient condition for matching length exponents. An ideal gas illustrates why even the sign of the curvature cannot be identified from the spontaneous variance alone.

[Laudicina et al.](https://arxiv.org/abs/2208.07578) study inhomogeneous GMCT, and [Laudicina, Janssen and Szamel](https://arxiv.org/abs/2512.13092) treat fluctuations in the beta regime. See also [Janssen](https://arxiv.org/abs/1806.01369) for context. I use the path information approach of [Dechant and Sasa](https://arxiv.org/abs/1804.08250). The additions are an endpoint projection, an interaction-dependent bound after subtraction and a curvature test. No closure for the four-point function or ideal glass criticality is assumed.

## Observables and information budget

On a periodic box in any dimension take $N$ particles, canonical equilibrium with smooth dimensionless pair energy $U=\sum_{i<j}u(x_i-x_j)$, and backward generator
$$
 {\cal L}=D(\Delta-\nabla U\cdot\nabla),\qquad D>0 .
$$
Use a nonzero reciprocal vector $q$, $Q=|q|^2$ and normalized real density $V=\sqrt{2/N}\sum_i\cos(q\cdot x_i)$. Write $S=\langle V^2\rangle$, $F=\langle V_0 V_t\rangle$, $B=(S+F)/2$. The field changes $U$ to $U-\epsilon V$ in the canonical law and drift. Take a real field-independent square-integrable observable $A$ of the endpoints at separation $t$, with
$$
 G=\operatorname{Var} A,\quad C=\partial_\epsilon\langle A\rangle_\epsilon|_0,
 \quad U_e=(V_0+V_t)/2,\quad b=\operatorname{Cov}(A,U_e).
$$
For example take a real quadrature of $\rho_{k+q/2}(t)\rho_{-k+q/2}(0)$, with $\rho_k=\sum_j e^{ik\cdot x_j}$, suitable normalization and reciprocal component wavevectors. Then $G$ is an entry or contraction of the covariance of two density products and $C$ is the off-diagonal two-time response. For a connected fourth cumulant convention restore pair contractions to obtain this covariance. Taking only terms with equal particle labels gives a self-mobility version. All statistics must use the **same** observable. A field derivative of a field-dependent normalization would need an extra term.

The log likelihood derivative on paths is
$$
 Z=V_0+\sqrt{D/2}\int_0^t\nabla V_s\cdot dW_s
 = U_e-\tfrac12\int_0^t{\cal L}V_s\,ds .
$$
Indeed differentiating the initial Gibbs weight gives $V_0$ by translation invariance. For the drift shift $D\epsilon\nabla V$, the exponential change of Brownian measure has the displayed stochastic integral as its linear term, with bounded integrand on the finite box. The second equality is Itô's formula. Thus $C=\operatorname{Cov}(A,Z)$ and
$$
 I=\operatorname{Var} Z=S+DtQ/2,\qquad
 \langle Z U_e\rangle=S,\qquad \langle U_e^2\rangle=B.
$$
The stochastic integral is orthogonal to the initial state and $\langle|\nabla V|^2\rangle=Q$. The middle equality follows by differentiating the equilibrium mean of each endpoint. Hence with $R=G-b^2/B$ and $H=I-S^2/B$,
$$
 |C-(S/B)b|^2\le H R.                                                        \tag{1}
$$
This is Cauchy–Schwarz after removing the $U_e$ direction from both variables. For a list of $A$'s the outer product of the response residual is bounded as a matrix by $H$ times the residual covariance. Apply (1) to every real linear combination. When $H>0$ this yields a second rank-one lower bound in addition to $bb^\top/B$ for the four-point matrix. It need not be sharp for observables confined to the endpoints.

## A fourth-order budget with no dynamical closure

A reversible semigroup gives $F=\int e^{-\lambda t}\,d\mu_V(\lambda)$ with moments $S,DQ,J=\langle({\cal L}V)^2\rangle$. Thus $0\le DtQ-(S-F)\le t^2J/2$. Exact subtraction gives
$$
 0\le H=\tfrac12[DtQ-(S-F)]-\frac{(S-F)^2}{4B}
 \le \frac{t^2J}{4}-\frac{(S-F)^2}{4B}.                                    \tag{2}
$$
To estimate $J$ one need not subtract two quantities of order $Q$. Integration by parts twice gives
$$
 J/D^2=\langle \|\nabla^2 V\|_F^2 +\nabla V^\top (\nabla^2 U)\nabla V\rangle
 =Q^2+\frac1N\sum_{i<j}\left\langle
 |e^{iq\cdot x_i}-e^{iq\cdot x_j}|^2 q^\top(\nabla^2u)(x_i-x_j)q\right\rangle .
$$
For the first identity commute each derivative through the generator, then integrate the gradient Dirichlet forms. For the second, translate both positions by a common uniform shift before averaging the squared sine difference. Use shortest periodic separations $r_{ij}$ and a smooth periodic pair potential. Consequently $J\le D^2 Q^2(1+M)$ with
$$
 M=N^{-1}\sum_{i<j}\langle |r_{ij}|^2\|\nabla^2u(r_{ij})\|_{\rm op}\rangle.
$$
This bound uses cancellation of pair forces and is uniform in size when $M$ stays bounded. It does not directly apply to discontinuous hard cores.

## A measurable curvature interval

Take thermodynamic limits through nonzero modes in a fixed direction before taking $Q\downarrow0$. The zero mode at fixed particle number is excluded. Assume the indicated limits exist, $M$ stays bounded, $S_0,G_0>0$, $b_0\ne0$, $t$ is fixed for this expansion and $J_*=\limsup J/Q^2$ is finite. With subscript zero denoting the limit, (2) gives $F=S-DtQ+O(Q^2)$ and
$$
 \limsup H/Q^2\le(t^2/4)(J_*-D^2/S_0).
$$
In particular $C_0=b_0$. Define signed squared lengths $\ell_X^2=-\partial_Q\log|X|_{0+}$ for $X=C,G,S$ where differentiable, and set $h=\partial_Q\log[b^2/(BG)]_{0+}$. This last slope measures change in the fraction of spontaneous variance projected on endpoint density. Then
$$
 \left|2\ell_C^2-\ell_G^2-\ell_S^2+\frac{Dt}{2S_0}+h\right|
 \le \frac{t}{|b_0|}\sqrt{(J_*-D^2/S_0)R_0}.                               \tag{3}
$$
Indeed $2\log|(S/B)b|=2\log S-\log B+\log G+\log[b^2/(BG)]$, with $B=S-DtQ/2+O(Q^2)$. The difference from $2\log|C|$ is controlled to first order by (1). The sign convention allows a maximum or a minimum at the origin.

Along a sequence of states and observation times, if $\ell_C^2$ diverges positively and $\ell_S^2-Dt/(2S_0)-h$ and the right side of (3) are both $o(\ell_C^2)$, then $\ell_G^2/\ell_C^2\to2$. A response exponent $1/4$ then transfers with a factor $\sqrt2$ for the length. Another amplitude ratio requires retaining the measured slopes. At the relaxation time the explicit factor $t$ can make the test weak. No numerical agreement in three dimensions is asserted.

## A free-particle check and failure of curvature matching

Take $U=0$, $q/2$ reciprocal, and the real self field
$$
 A=\sqrt{2/N}\sum_j \cos\!\left(q\cdot(x_j(t)+x_j(0))/2\right)
                  \cos\!\left(k\cdot(x_j(t)-x_j(0))\right).
$$
Averaging over the initial uniform phase gives $G=(1+e^{-4D|k|^2t})/2$ independent of $Q$. With $z=Dt\,k\cdot q$, Gaussian increments give
$$
 \langle A V_s\rangle=e^{-Dt(|k|^2+Q/4)}\cosh((1-2s/t)z).
$$
The variance of the midpoint displacement relative to time $s$ in any direction is $Dt/2$ and its covariance with the full displacement is $D(t-2s)$. Since ${\cal L}V=-DQ V$, integration yields
$$
 C=e^{-Dt(|k|^2+Q/4)}\left[\cosh z+\frac{DtQ}{2}\frac{\sinh z}{z}\right].
$$
Thus $\ell_G^2=0$ while $\ell_C^2=-Dt/4-(Dt\,k\cdot\hat q)^2/2$. Here $S=1$ and $J_*=D^2$ so (3) holds with zero width. The example is a control for the projection criterion. It does not model a glass or refute an asymptotic critical prediction.

## Research record

[PC-3246](https://openrsi.foundation/openrsi-physics/commons/p/PC-003246/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy quadrature checks the pair Hessian identity on the two-particle torus. Direct perturbation of the free Fourier semigroup checks the response and the two residual inequalities.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
