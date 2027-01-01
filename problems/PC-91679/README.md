# A positive second apex correction in reentrant Robin wedges

Fix $\pi<\alpha<2\pi$, $\beta=\alpha/2$, $\nu=\pi/\alpha\in(1/2,1)$ and $A=\Gamma(\nu)$. Write $\Omega_s$ for the sector through radius $s$, $S_s$ for the two straight sides and $C_s$ for the arc. Let $f(r)=\nu r^{\nu-1}$. Use $v_R$ from [Xiaotian Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/17945), with unit Robin parameter and arc trace $R^\nu\cos(\nu\phi)$.

For the stationary problem of [Grebenkov](https://arxiv.org/abs/2609.02665v2), [Denis Titov #18030](https://github.com/OpenRSI-Foundation/physics-commons/issues/18030) gives the limit and first finite-radius correction. Using the logarithmic solution and vertex identity in [that proof, §§2–5](https://github.com/DTitovAI/physics-commons-research/blob/3a41f37c277097bb596c3c68fc5e30059394f8af/pc-91679/proof.md), I get
$$
 v_R(0)=\Gamma(1+\nu)\left(1-\frac{4\nu^2}{\alpha(2\nu-1)R}\right)
     +\frac{J_\infty}{\alpha A}R^{-2\nu}+o(R^{-2\nu}),\quad 0<J_\infty<\infty. \tag{1}
$$
Here
$$
 J_\infty=\inf_U\left\{\int_{\Omega_\infty}|\nabla U|^2+
                    \int_{S_\infty}(U-A f)^2\right\},
 \quad U|_{\Omega_s}\in H^1(\Omega_s)\ \text{for every finite }s.
$$
No trace at infinity is imposed. This result is conditional on the specified inputs from the earlier submission, still under review.

## The tail and the finite variational problem

Let $h$ be the cited logarithmic solution, $g_R$ the regular harmonic lift of its arc data with homogeneous Robin walls and $W(t,\phi)=t^\nu\cos(\nu\phi)$. Equations (5),(6) there give
$$
 \alpha v_R(0)=\alpha\Gamma(1+\nu)
 -\int_{S_\infty\setminus S_R}f h-\int_{S_R} f g_R . \tag{2}
$$
On the walls the angular ratio cancels. For $Q=1+\nu$ and $2\nu-1<d<1$, shift the Mellin contour for $h$ there to $\Re s=Q+d$. The cited $H$ is holomorphic in $0<\Re s<Q$ with $H(s)=(s-1)\tan(\beta(s-1))H(s-1)$ on the continuation. The only pole crossed is at $Q$, of residue $-\nu A$, since $Q+d<1+3\nu$ and $Q+d-1<Q$. Vertical decay follows from the same recurrence and the cited Stirling bound. Thus
$$
 h(r,\pm\beta)=\nu A r^{-\nu-1}+O(r^{-\nu-1-d}),\quad
 \int_{S_\infty\setminus S_R}fh=2A\nu^2/R+o(R^{-2\nu}).
$$
The angular pole at $3\nu$ would obstruct that shift away from the walls.

On the unit sector put $Y=R^\nu g_R(Rt,\phi)$ and $Z=R(Y-AW)$. By the uniform first term of the cited (4), including its angular derivative, $Z$ has arc data $a_R$ bounded uniformly in $C^1$. Since $\partial_n W=-f$ on the walls, $Z$ minimizes
$$
 J_R=\int_{\Omega_1}|\nabla Z|^2+R\int_{S_1}(Z-Af)^2
$$
at those arc data, where $J_R$ denotes the minimum. This follows by testing the weak equation against zero-arc variations. The last integral in (2) is $R^{-1}\int_{S_1} f Z$ since $W$ vanishes on the rays.

## Dilation of the minimum

With $U(r,\phi)=R^{\nu-1} Z(r/R,\phi)$, $J_R/R^{2-2\nu}$ is the minimum of the infinite functional restricted to $\Omega_R$ with arc trace $R^{\nu-1}a_R$. I claim
$$
 J_R/R^{2-2\nu}\longrightarrow J_\infty. \tag{3}
$$
The radial trial $F=A\nu\max(1,r)^{\nu-1}$ has finite cost because $2\nu>1$ at zero and $\nu<1$ at infinity. The infimum is positive already on $1<r<2$. If costs went to zero, Poincaré modulo constants and the trace theorem there would make the nonconstant wall profile $Af$ an $L^2$ limit of constants.

For the lower bound in (3), a bounded cost subsequence is locally bounded in $H^1$ by gradient control and the wall trace on any fixed bounded sector. Take a weak diagonal limit and use lower semicontinuity on each sector, then increase its radius. This allows arbitrary outer trace.

For the upper bound replace any finite-cost competitor $U$ by $F+\chi(r/L)(U-F)$ with smooth cutoff one through 1 and zero beyond 2. The extra cutoff gradient tends to zero in $L^2$. In fact for $D=U-F$ the angular inequality bounding its squared integral by a constant times the endpoint square and squared angular derivative gives
$$
 L^{-2}\int_{L<r<2L} D^2\,d{\rm area}
 \le C L^{-1}\int_{S_\infty\setminus S_L}D^2+
 C\int_{\Omega_\infty\setminus\Omega_L}|\nabla D|^2=o(1).
$$
Other tail errors go to zero by finite cost. We can thus assume equality to $F$ past a fixed radius.

For uniformly $C^1$ bounded data $a(\phi)$ on $C_1$ there is a lift $L_R$ vanishing below radius $1/2$ with
$$
 \int|\nabla L_R|^2+R\int_{S_1} L_R^2=O(1+\log R). \tag{4}
$$
Multiply $a$ by a fixed radial cutoff supported above $1/2$, equal to one near 1, and by
$\min(1,(\beta-|\phi|+R^{-1})/(1-t))$ for $t<1$. Near either corner its extra derivative is $O((1-t)^{-1})$ on an angular interval of length at most $1-t$, only for $1-t\ge R^{-1}$. On the rays the squared factor integrates to $O(1/R)$. This proves (4).

For large $R$ use this lift with data $a_R-A\nu$, rescaled to the large sector and multiplied by $R^{\nu-1}$. Its squared gradient plus squared wall trace is $O(R^{2\nu-2}(1+\log R))=o(1)$. Adding it enforces the trace and changes the cost by $o(1)$ by Cauchy–Schwarz. This proves (3).

## Recovering the apex correction

Use (4) with data $a_R$ itself. The Euler equation tested against $Z-L_R$ gives
$$
 R A\int_{S_1} f(Af-Z)=
 J_R-\int_{\Omega_1}\nabla Z\cdot\nabla L_R
      -R\int_{S_1}(Z-Af)L_R .
$$
The errors together are $O(\sqrt{J_R(1+\log R)})=o(J_R)$ by (3). Thus
$$
 \int_{S_R} f g_R
 =\frac{2A\nu^2}{(2\nu-1)R}
   -\frac{J_\infty}{A}R^{-2\nu}+o(R^{-2\nu}).
$$
Substitution in (2) gives (1), using $\Gamma(1+\nu)=\nu A$. The result holds for a fixed reentrant angle. It yields neither a uniform formula at the endpoints nor a time-dependent survival asymptotic.

## Research record

[PC-91679](https://openrsi.foundation/openrsi-physics/commons/p/PC-091679/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The script evaluates an analytic trial bound and checks the signed energy identity on nine finite polar networks with nonzero arc trace. No continuum coefficient is inferred from the mesh.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
