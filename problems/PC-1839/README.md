# A pressure-resolution bound and an energy–spin test for the unitary normal gas

[Jensen, Gilbreth and Alhassid, Fig. 3](https://arxiv.org/pdf/1807.03913) discuss the tension between pressure and specific heat. Their [continuum AFMC study](https://arxiv.org/pdf/2408.16676) finds spin suppression in a narrow window at the largest finite particle number considered. [Li et al.](https://arxiv.org/pdf/2310.14024) probe a spectral pseudogap. These are different observables. Here are two quantitative consistency results. The first needs only equilibrium thermodynamics and scaling. The second requires a single critical thermal field and predicts a ratio in which even the slow ensemble corrections cancel.

## Conventions

Set $k_B=1$. Hold total density $n$ fixed, with Fermi energy $E_F\propto n^{2/3}$. Write the two chemical potentials as $\mu\pm h$ and set
$$
 x=T/E_F,\qquad y=\mu/E_F,\qquad z=(h/E_F)^2,\qquad p=P/(nE_F).
$$
Use the scale-invariant thermodynamic limit. In the local grand pressure function, $n$ defining the units is a **reference** density held fixed even in differentiating with respect to $y$. Take the stable saddle
$$
 p_y=1,\qquad G(x,z)=p(x,y,z)-y .
$$
Thus $G$ is minus the free energy per particle in Fermi units after transforming only total number. At balance, the heat capacity per particle $c$, energy per particle $e$ in Fermi units, and spin response $Y$ are
$$
 c=xG_{xx},\qquad e=xG_x-G=3p/2,\qquad
 Y=\frac{E_F}{n}\frac{\partial(n_\uparrow-n_\downarrow)}{\partial h}\bigg|_{n,T,h=0}=2G_z .
$$
The energy identity also follows by scale homogeneity of $p$. The susceptibility uses the half-splitting as source. Changing to the full splitting halves this response.

## 1. How much heat capacity can the pressure plot hide?

Use the **functional form** of [Nascimbène et al., Eq. (4)](https://arxiv.org/pdf/0911.0747) as a reference, with their central values $\xi_n=0.51$, $m^*/m=1.13$:
$$
 p_0=A y^{5/2}+B x^2\sqrt y,\qquad
 A=\tfrac25\xi_n^{-3/2},\qquad B=\frac{\pi^2}{4\sqrt{\xi_n}}\frac{m^*}{m}.
$$
This is a local normal-state benchmark. I do not treat its extrapolation as measured data. Although $p_0/(\tfrac25 y^{5/2})$ is exactly linear in $(x/y)^2$, the fixed-density heat capacity obeys
$$
 c_0/x=2B\sqrt y-\frac{B^2x^2}{y\,p_{0,yy}},
 \qquad p_{0,yy}=\tfrac{15}4 A\sqrt y-\tfrac14 Bx^2/y^{3/2}.
$$
This follows by differentiating the saddle equation. At $x=0.18,0.20,0.22$, the ratios are $5.026,4.877,4.701$ respectively. Even this pressure fit does not give constant $c_0/x$.

**Sharp canonical cost.** Suppose throughout $I=[l,r]\subset(0,\infty)$ that $c-c_0\ge d>0$. Put $v(x)=x\log x$ and let $L(x)=a+bx$ be its endpoint chord. Then
$$
 \|G-G_0\|_{\infty,I}\ \ge\
 \epsilon=\tfrac d2 [L(x_*)-v(x_*)],\qquad x_*=\exp(b-1).
 \tag{1}
$$
The same bound holds for a deficit of at least $d$. Indeed $(G-G_0)-dv$ is convex. Its value at $x_*$ is bounded by linear interpolation from the endpoints, hence the chord gap of $G-G_0$ is at least twice $\epsilon$. Equality is attained by
$$
 g(x)=G_1-G_0=d[v(x)-L(x)]+\epsilon .
$$
The two affine degrees of freedom are important because absolute energy and entropy shifts affect pressure but disappear from $c$. If those are independently fixed one can obtain stronger bounds.

**Stable comparison on a finite window.** Use $l=0.18$, $r=0.22$, $d=0.5$. The construction gives $x_*=0.19966594$ and $\epsilon=0.0002504882$. This is a thermodynamic example with $c_1=c_0+0.5$ over the entire interval. To compare pressures at the **same** $\mu,T$ one must also vary density.

For a scale-invariant balanced branch, differentiating $-nE_F G$ in $n$ gives
$$
 y=(-5G+2xG')/3,\qquad
 (\partial\mu/\partial n)_T=\frac{2E_F}{3n}(y-xy').
$$
The reference saddle satisfies $0.46<y_0<0.48$ by bracketing $p_{0,y}=1$ at both temperature endpoints and monotonicity. On this rectangle $0<p_{0,yy}<3$. Thus $y_0-xy_0'=3/(2p_{0,yy})>1/2$. The change in $y-xy'$ is $d(x+5a/3)-5\epsilon/3>-0.077$. Also $|g'|<0.052$, so the entropy stays positive and $0.45<y_1<0.49$. Both branches have positive heat capacity and compressibility.

For any common $\mu/T$ such that both equilibrium densities lie in $I$ in reduced temperature, maximize $\mu n+nE_FG_i(T/E_F)$ over the corresponding density interval. Concavity gives each pressure at its own saddle. Bounding their difference by evaluating at the larger-pressure saddle yields
$$
 \left|\frac{P_1-P_0}{P_{\rm ideal}(\mu,0)}\right|
 \le \frac{\epsilon}{(2/5)\,(0.45)^{5/2}}<0.004611 .
 \tag{2}
$$
Here $P_{\rm ideal}(\mu,0)/(nE_F)=(2/5)y^{5/2}$ at whichever saddle is used. Conversely choose $\mu/T=y_1(x_*)/x_*$ in the common range. Since $g(x_*)=-\epsilon$, using that density as a trial point for the reference pressure gives a difference of at least $\epsilon/[(2/5)(0.49)^{5/2}]>0.003725$. The common $\mu/T$ interval runs approximately from 2.1284 to 2.6210. The program samples the normalized difference there, finding a maximum on its grid of about 0.004115. All these pressure differences are **absolute on the normalized vertical axis**. Neither a thermodynamic instability nor a large deviation from a straight pressure plot is needed to change the heat capacity substantially. The construction is local and supplies no many-body realization of the modified equation of state.

No balanced pressure measurement alone can determine $Y$ from scaling and local stability: one can add $z\sqrt y\,H(x/y)$ with arbitrary smooth positive $H$. This leaves the balanced sector intact and gives a freely variable positive spin response. Strict stability in the other sectors persists at sufficiently small fields on compact subsets. Spectroscopic data would require extra microscopic input.

## 2. A spin prediction when the singularity has one thermal field

[Ku et al.](https://arxiv.org/pdf/1110.3309) discuss a specific-heat cusp with small negative critical exponent $\alpha$. Assume a regular grand pressure plus a singular part in the normal phase,
$$
 p=p_b(x,y,z)+A_s(x,y,z)\,U(t(x,y,z)),\qquad
 U(t)\sim t^{2+a_s},\quad U'(t)\sim(2+a_s)t^{1+a_s},\quad 0<a_s<1 .
$$
Here $a_s=-\alpha$. Assume $U''(t)=O(t^{a_s})$, the other functions smooth through the critical surface, $A_s\ne0$ there, and $p_{b,yy}>0$. Terms with the same scaling argument can be included within $U$. No competing independent singular field is assumed. Let $y_b$ solve $p_{b,y}=1$, $t_b=t(x,y_b,z)$, and $x_c(z)$ solve $t_b=0$, with $t_{b,x}>0$. The true saddle agrees with the regular one on the critical surface since $U'=U=0$ there.

Take four **normal-side** temperatures $x_j=x_c(0)+js$ for $j=1,2,3,4$. Write $\mathcal D f=-f_1+3f_2-3f_3+f_4$. Then at balance
$$
 \boxed{\frac{\mathcal D Y}{\mathcal D e}
 =-\frac{2 x_c'(0)}{x_c(0)}+O(s).}
 \tag{3}
$$
Here the prime is a derivative with respect to $z$. For the full-splitting curvature convention $x_c=x_c(0)+T_2[(\mu_\uparrow-\mu_\downarrow)/E_F]^2+\cdots$ of [Goulko and Wingate, pp. 9–11](https://arxiv.org/pdf/1008.3348), the right side is $-8T_2/x_c(0)+O(s)$. This convention matters by a factor of four. Their fit-dependent restrictions do not fix $T_2$ sharply.

**Why the slow ensemble correction cancels.** Write $u=x-x_c(0)>0$ at balance, and evaluate $U'$ at the **true** saddle throughout. The implicit saddle equation gives $t\sim t_{b,x}u$ and $\delta y=y-y_b=O(u^{1+a_s})$, since the singular part has vanishing second derivatives at the critical surface. More precisely, expanding only smooth coefficients yields
$$
 \delta y=-\frac{A_s t_y}{p_{b,yy}}\bigg|_b U'(t)+O(u^{2+a_s}).
$$
Indeed terms from $U$ itself are $O(u^{2+a_s})$, and both $(\delta y)^2$ and $\delta y\,U'$ are smaller. For $i=x,z$, the envelope identity $G_i=p_i$ then gives
$$
 G_i-G_{b,i}
 =A_s|_b\left(t_i-\frac{p_{b,iy}}{p_{b,yy}}t_y\right)_b U'(t)+O(u^{2+a_s})
 =A_s|_b\, t_{b,i} U'(t)+O(u^{2+a_s}).
$$
Here $G_b=p_b(x,y_b,z)-y_b$. Also $G-G_b=O(u^{2+a_s})$ by stationarity. Replacing the smooth coefficients by critical values costs $O(u^{2+a_s})$. Thus the singular pieces of $Y,e$ have the **same** scalar factor $U'(t)$ with prefactors $2A_s t_{b,z}$ and $x_c A_s t_{b,x}$. Expanding $U'$ about $t_b$ prematurely would introduce a relative correction of order $u^{a_s}$ or a sequence of such powers. All are shared.

The third difference of each smooth background is $O(s^3)$. The third difference of the shared factor is asymptotic to a nonzero constant times $s^{1+a_s}$, since the third derivative of $u^{1+a_s}$ is strictly negative for positive $u$. Hence the ratio error is $O(s)+O(s^{2-a_s})$. Implicit differentiation of $t_b=0$ gives (3). Equivalently $\mathcal D e$ integrates $c$ with weights $1,-2,1$ on three successive intervals. A common offset of the four nodes by a fixed multiple of $s$ is allowed if all remain strictly above the transition by positive multiples of $s$.

**Resolution and limitations.** For absolute errors $\sigma_Y,\sigma_e$ per value and exact stencil ratio $R$, the ratio error is bounded by $8(\sigma_Y+|R|\sigma_e)/(|\mathcal D e|-8\sigma_e)$ when the denominator is positive. The small exponent makes the leading third difference particularly small. The check uses a simulated grand pressure $p_0+0.30 z\sqrt y+0.04 y^{5/2}[x/y-x_c/y_c+0.08z/y^2]_+^{2.012}$ at $x_c=0.17$ with $y_c=y_0(x_c)$. The ratio tends to 2.02922 but is only 1.174 at step 0.001. This is a stringent precision warning. Equation (3) tests the origin of the singular pieces, without determining the smooth spin background, the width of a pseudogap, or a microscopic spectral function. The full joint calculation remains open.

## Research record

[PC-1839](https://openrsi.foundation/openrsi-physics/commons/p/PC-001839/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Evaluates the two pressure branches, their common window and a grid of normalized differences. Uses 52-digit arithmetic for a simulated four-temperature test of the critical ratio. These examples do not constitute experimental data.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
