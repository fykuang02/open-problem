# Exponential synchronization of both Wick drift measures on expanding balls

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-12656](https://openrsi.foundation/openrsi-physics/commons/p/PC-012656/). Related threads include [#3057](https://github.com/OpenRSI-Foundation/physics-commons/issues/3057).

Use [the invariant-law proof, Sections 1 and 4–7](https://github.com/bochencs/pc12656-massless-sinh-gordon-langevin-uniqueness/blob/296620eae2898ce06288605dfc0eb2dfdda915ef/PROOF.md), including its comparison and uniform killing estimate. Write $a=1/(2\pi)$, $\beta=2|b|$, $0<\beta^2/2<1$, $c=\mu/(2\beta)>0$, $D=\partial_t-a\Delta$. Let $U$ be any global solution in the measure-valued Wick class there and $G$ the stationary reference driven by the same noise in that coupling. Write $N^\pm,M^\pm$ for their respective positive Wick measures, including the time differential. Put $w=U-G$ and let $\kappa>0$ be the common annealed killing exponent of Section 6.

For $p\ge0$ put $Q_n=[n,n+1]\times B(0,n^p)$. Almost surely, simultaneously for every such $p$,
$$
\limsup_{n\to\infty}\frac1n\log\left(
\|w\|_{L^\infty(Q_n)}+
\sum_{\pm}|N^\pm-M^\pm|(Q_n)\right)\le-\kappa .
$$
Here $n$ is integral, the norm is essential supremum, vertical bars on measures denote total variation and $\log0=-\infty$. Only the difference is viewed as a function. The individual fields can be distributions.

## Full dissipation

By Section 4, $w$ is locally bounded on interior cylinders with time bounded away from zero and $N^\pm=e^{\pm\beta w^*}M^\pm$ with the almost-every-time spatially continuous representative. Hence $Dw=-c(N^+-M^+)+c(N^--M^-)$. Add the positive and negative Kato inequalities of Section 4.2 before estimating the exponentials by tangents. On $\{w^*>0\}$ the first difference is nonnegative and the second nonpositive, with signs reversed on $\{w^*<0\}$. Both vanish on the zero set. Thus as distributions
$$
D|w|\le -c\sum_{\pm}|N^\pm-M^\pm|. \tag{1}
$$

## Localized expectation

Fix $s=1$ and $A_m=\{|w_s(x)|\le m(1+|x|)^m\ \text{a.e.}\}$ for positive integers $m$. These events exhaust a full probability set by (12) of #3057. For either $u=(\pm w)_+$ and deterministic nonnegative continuous compact tests $f,g$, the inputs of Section 7, (13), and Section 6.1 are
$$
\int f u_{s+T}\le\liminf_{\eta\downarrow0}Y_\eta(u_s),\qquad
\mathbb E Y_\eta(g)\le e^{-\kappa T}\|f\|_2\|g\|_2
$$
along a fixed sequence of small regularizations. Here $Y_\eta(g)$ pairs $f$ with the backward killed heat propagator for the smoothed potential $c\beta\,\rho_\eta*M^\pm$ applied to $g$. It is positive and dominated on nonnegative inputs by free heat propagation.

For $R,T\ge1$ take $0\le f\le1$ equal to one on $B_R$ and supported in $B_{R+1}$. Multiply the deterministic polynomial envelope by a cutoff equal to one through $R+1+LT$ and zero past $R+2+LT$ to obtain $g$. On $A_m$ the contribution beyond that cutoff to $Y_\eta(u_s)$ is bounded by
$$
 C_{m,L}(R+1)^2(1+R+T)^m e^{-L^2T/(8a)}.
$$
Indeed $\lvert y-x\rvert\ge LT$ in the discarded integral. Split the heat exponential in half and integrate the polynomial against the remaining Gaussian of twice the variance. Choose fixed $L$ with $L^2/(8a)>\kappa$. Multiplying by the event indicator, applying Fatou, and dropping the indicator only on the nonnegative deterministic-input propagator gives, after adding signs,
$$
\mathbb E\left[\mathbf1_{A_m}\int_{B_R}|w_{s+T}|\right]
\le C_m e^{-\kappa T}
\left[(R+1)(1+R+T)^{m+1}+(R+1)^2(1+R+T)^m\right].
$$
No independence between the reference and $A_m$ was used.

## From mass to both observables

Put $Q_n'=(n-2,n+3)\times B(0,n^p+3)$. For large $n$ the expectation of $\mathbf1_{A_m}\int_{Q_n'}|w|$ is at most a polynomial in $n$ times $e^{-\kappa n}$ by time integration. By (1) and a nonnegative cutoff equal to one on $Q_n$ supported in $Q_n'$ with uniformly bounded first time and second space derivatives,
$$
 c\sum_{\pm}|N^\pm-M^\pm|(Q_n)\le C\int_{Q_n'}|w|.
$$
The same right hand side controls the essential supremum up to a constant. Indeed a nonnegative subcaloric function at a Lebesgue point is bounded by a constant times its mass in a fixed backward unit cylinder. To see this, mollify it on a slightly larger interior region, multiply by a translated space-time cutoff equal to one near the point and zero at the bottom and sides, then integrate the heat equation against the backward kernel. The source has nonpositive contribution. Move the gradient in the product term onto the kernel and cutoff. All cutoff derivatives lie away from the pole, giving a uniform bound by the local mass. Let the mollifier radius go to zero. Each required larger cylinder fits inside $Q_n'$.

For any rational $0<\kappa'<\kappa$ the Markov bounds for exceeding $e^{-\kappa'n}$ on $A_m$ are summable. Borel–Cantelli followed by countable intersection over $m$, integer $p$ and rational rates proves the assertion by monotonicity of balls. The argument needs no integrability of the random growth constant.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
