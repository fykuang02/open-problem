# The sharp translation tail and two diffusion profiles for normal relaxation in Active Model B+

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12570](https://openrsi.foundation/openrsi-physics/commons/p/PC-012570/) · Research extension · Independent review pending.

## Setting and result

I consider **only normal perturbations**, with transverse frequency exactly zero. For the quartic potential $f(\phi)=a\phi^2/2+b\phi^4/4$, $a<0<b$, $K>0$, set $\nu=\lambda-\zeta/2$ with both active parameters finite. Take the increasing coexistence profile $P$ and write
$$
 g=P',\quad w=e^{-2\nu P/K},\quad l=wg,\quad
 J=\int g,\quad I=\int l,\qquad
 A=-K\partial_x^2+2\nu g\partial_x+f''(P),\quad L=\partial_x^2 A .
$$
Let $D_\pm=f''(P(\pm\infty))>0$, $\gamma_\pm=D_\pm^{-1/2}$, and $S=\gamma_++\gamma_-$. Write $\gamma(x)=\gamma_\pm$ on the respective half-lines.

The profile and normal stability question in [Fausti et al.](https://arxiv.org/abs/2103.15563) and [the review](https://arxiv.org/abs/2412.02854) are treated in [Abylkairov, #7182](https://github.com/OpenRSI-Foundation/physics-commons/issues/7182). That result proves spectral stability and $O(t^{-1/2})$ decay in $L^p$, $2\le p\le\infty$, for zero-mass data with finite first absolute moment. I take its [profile, spectral theorem and resolvent decomposition](https://github.com/sultan11th/physics-commons-research/blob/71ed66da9dae8ab41925646f0cef909b226b1a4b/pc-12570/proof.md) as inputs. This note removes the first-moment condition for convergence, identifies the exact leading coefficient and resolves the next spatial scale. My [earlier transverse calculation](https://github.com/fykuang02/open-problem/blob/b9763758eb1df4b1f510888fc4b38ffac7cabd6a/problems/PC-12570/README.md) is separate.

Let $h\in L^1\cap L^2$ have zero integral and use $N_j=\|h\|_2+\int(1+|x|)^j|h(x)|\,dx$. Then
$$
 \|e^{tL}h\|_2+\|e^{tL}h\|_\infty=o(1).
$$
When $N_1<\infty$, put
$$
 \mu=\int y h(y)\,dy,\qquad
 F(x)=\frac12\int |x-y|h(y)\,dy+
              \frac{\gamma_+-\gamma_-}{2S}\mu,\quad
 f_*=\frac1I\int l(x)F(x)\,dx ,
$$
$$
 A_*=-S f_*/J,\qquad b_+=f_*+\gamma_-\mu/S,\qquad b_-=f_*-\gamma_+\mu/S .
$$
The limit in $L^2\cap L^\infty$ is
$$
 \sqrt{\pi t}\ e^{tL}h\longrightarrow A_* g . \tag{1}
$$
In particular $f_*=0$ is necessary and sufficient for decay faster than $t^{-1/2}$. The coefficient can be nonzero even when $\mu=0$. Take $h=\eta''$ for any nonzero nonnegative smooth compactly supported $\eta$. Then $F=\eta$ and $f_*>0$.

For $N_3<\infty$, $t\ge1$, the following pointwise profiles hold with norm bounds on the remainder:
$$
 e^{tL}h(x)=\frac{A_*g(x)}{\sqrt{\pi t}}+
 \frac{\gamma_\pm^3 b_\pm |x|}{2\sqrt{\pi}\,t^{3/2}}
 e^{-\gamma_\pm^2 x^2/(4t)}+\mathcal R_t(x),\qquad \pm x>0 ,
 \tag{2}
$$
$$
 \|\mathcal R_t\|_\infty\le C t^{-3/2}N_3,\qquad
 \|\mathcal R_t\|_2\le C t^{-5/4}N_3 .
$$
Constants may depend on the fixed model and profile. When $f_*=0$ and $\mu\ne0$ the sharp orders are $t^{-1}$ in $L^\infty$ and $t^{-3/4}$ in $L^2$. If both moments vanish only the remainder remains. For nonzero mass first subtract $(\int h)g/J$ from the input and add that same term to the solution, since $Lg=0$.

## 1. The slow variable

Use $\sigma=\kappa^2$, $s=|\kappa|$ small, $|\arg\kappa|\le3\pi/8$. Put $u=(\sigma-L)^{-1}h$, $m=Au$, and use brackets for bilinear integration, without conjugation. Then $\langle l,m\rangle=0$. Let $\beta_0=\gamma^2$ and take a smooth $\beta$ equal to $\beta_0$ outside $[-1,1]$. Use $B$ for the reduced inverse of $A$ furnished by Lemma 9 of #7182. Its kernel is bounded by $C e^{-c|x-y|}$.

The Green kernel of $(\partial_x^2-\kappa^2\beta_0)^{-1}$, denoted $G_\kappa$, is symmetric in its arguments. For $x,y>0$ it is
$$
 -\frac{1}{2\kappa\gamma_+}
 \left(e^{-\kappa\gamma_+|x-y|}+
 \frac{\gamma_+-\gamma_-}{S}e^{-\kappa\gamma_+(x+y)}\right).
$$
For $x>0>y$ it equals $-e^{-\kappa(\gamma_+x-\gamma_-y)}/(\kappa S)$, and reflection interchanges the labels. Let $e_\kappa(x)=e^{-\kappa\gamma(x)|x|}$. The column at $y=0$ is $-e_\kappa/(\kappa S)$. We use the bounds from these formulas
$$
 |G_\kappa(x,y)|\le Cs^{-1}e^{-cs|x-y|},\qquad
 |\partial_xG_\kappa|+|\partial_yG_\kappa|\le Ce^{-cs|x-y|} .
$$

In the notation of equations (9)–(14) of #7182,
$$
 u=\beta m+\alpha g+p_1+p_2,\qquad
 m=\kappa^2\alpha G_\kappa g-G_\kappa h+
      \kappa^2G_\kappa(R+p_2),\quad R=p_1+(\beta-\beta_0)m ,
 \tag{3}
$$
$$
 p_1=B(-r_0m-r_1m'-K\beta h),\quad p_2=\kappa^2 K B(\beta u),
 \quad
 r_0=f''(P)\beta-1-K\beta''+2\nu g\beta',\quad
 r_1=-2K\beta'+2\nu g\beta .
$$
Both $r_i$ decay exponentially. The estimates **before** using the first moment there give
$$
 |\alpha|\le C(s^{-1}\|G_\kappa h\|_\infty+\|h\|_1),\qquad
 \|m\|_\infty+\|m'\|_\infty\le C(s|\alpha|+\|h\|_1+\|G_\kappa h\|_\infty).
 \tag{4}
$$
These inequalities apply first to smooth compactly supported data of zero mass. All bounds below in a stated data norm pass to its closure, using compact approximation and a fixed compact bump to correct the integral. The resolvent is continuous from $L^2$ to $H^4$ at each fixed $\sigma$ in this sector.

With only $N_0$, the two bounds in (4) are $O(s^{-2}N_0)$ and $O(s^{-1}N_0)$ respectively. Thus $\|R\|_1+\|p_1\|_\infty\le Cs^{-1}N_0$. By $\|G_\kappa\|_{1\to2}\le Cs^{-3/2}$ and $\|G_\kappa\|_{2\to2}\le Cs^{-2}$,
$$
 \|m\|_2\le Cs^{-3/2}N_0+Cs^2\|u\|_2 .
$$
Absorb the $p_2$ contribution in (3), using boundedness of $B$ in both norms. This gives $\|u\|_{2}+\|u\|_\infty\le Cs^{-2}N_0$. The sectorial contour of Section 8 in #7182 (rays at angles $\pm3\pi/4$ joined by an arc of radius $s_0^2/t$) therefore gives a **uniform** $C N_0$ bound for the evolution at $t\ge1$. Indeed the small-ray integral of $e^{-tr/\sqrt2}/r$ is bounded after the substitution $v=tr$, the arc is bounded and the remaining contour costs exponentially little by the large-parameter estimate. Approximate by zero-mass data with a finite first moment and use the decay from #7182 to prove convergence for $N_0<\infty$.

## 2. The translation coefficient

Temporarily normalize $N_3\le1$. All $O$ estimates below are uniform in the given sector. With $\int h=0$ the first derivative bound on $G_\kappa$ gives $\|G_\kappa h\|_\infty\le C$. We get $\alpha=O(s^{-1})$, $\|m\|_\infty+\|m'\|_\infty=O(1)$ and $\|u-\alpha g\|_\infty=O(1)$ by (3)–(4). Also $\|p_1\|_\infty+\int (1+|x|)|R|\,dx\le C$ and $\|p_2\|_2+\|p_2\|_\infty=O(s)$ by Proposition 10 of #7182. A useful sharper bound is
$$
 \|\kappa^2 G_\kappa p_2\|_\infty=O(s^2). \tag{5}
$$
Indeed $p_2=\kappa^2 K\alpha B(\beta g)+\kappa^2 K B(\beta(u-\alpha g))$. The first term has $L^1$ norm $O(s)$ and the second has sup norm $O(s^2)$. Use the $1\to\infty$ and $\infty\to\infty$ Green bounds separately.

Pointwise for the next computation, the kernel expansion is
$$
 G_\kappa(x,y)=-\frac1{\kappa S}+
 \frac{|x-y|}2+\frac{\gamma_+-\gamma_-}{2S}(x+y)
 +\kappa G_1(x,y)+O(s^2(|x|+|y|)^3).
 \tag{6}
$$
Here $G_1$ is the second Taylor coefficient of $\kappa G_\kappa$, bounded by $C(|x|+|y|)^2$. The segment of each exponential argument stays in the closed left half-plane, giving these global polynomial error bounds. Consequently
$$
 \langle l,G_\kappa h\rangle=I f_*+\kappa c_h+O(s^2),\qquad
 \kappa^2\langle l,G_\kappa g\rangle=-\kappa I J/S+\kappa^2 c_g+O(s^3)
$$
for constants $c_h,c_g$ independent of $\kappa$.

Pair (3) with $l$. Since $\langle l,m\rangle=0$, the preceding formulas and $\kappa^2G_\kappa R=O(s)$ in sup norm yield $\alpha=A_*/\kappa+O(1)$. Inserting this into (3) gives the local limits, with a polynomial allowance,
$$
 m=m_0+O(s(1+|x|)^2),\quad m'=m_0'+O(s(1+|x|)),\qquad m_0=f_*-F.
$$
Indeed (6) through constant order gives the first estimate with a quadratic Taylor bound, and its first derivative in $x$ through constant order has error at most $Cs(|x|+|y|)$ off the diagonal. For differentiated source terms use $\|\partial_xG_\kappa\|_{1\to\infty}\le C$, $\|\partial_xG_\kappa\|_{\infty\to\infty}\le C/s$. Thus
$$
 p_1=p_{10}+O_{L^1\cap L^\infty}(s),\qquad R=R_0+O_{L^1}(s),
$$
where $p_{10},R_0$ are obtained by substituting $m_0$ for $m$. The exponentially localized coefficients and kernel of $B$ give these estimates and $\int(1+|x|)|R_0|\,dx\le C$.
Hence
$$
 \kappa^2\langle l,G_\kappa R\rangle=-\kappa (I/S)\int R_0+O(s^2).
$$
Pairing (3) once more, using (5) and dividing by the just-computed denominator, gives
$$
 \alpha=A_*/\kappa+B_*+O(s)
$$
for a $\kappa$-independent scalar $B_*$. Only the existence of this second coefficient is needed.

## 3. Diffusive scale and inversion

For the global profile keep the full exponentials. The estimates on the first derivative give
$$
 \kappa G_\kappa g=-J e_\kappa/S+E_g,\qquad
 \|E_g\|_\infty\le Cs,\quad \|E_g\|_2\le Cs^{1/2}.
$$
For the $L^2$ bound use $\|\partial_yG_\kappa(\cdot,y)\|_2\le Cs^{-1/2}$. For the perturbation put
$$
 T_h(x)=\int_{xy>0}(|y|-|x|)_+ h(y)\,dy .
$$
It belongs to $L^1\cap L^\infty$ by the second moment. On $\pm x>0$ we have
$$
 G_\kappa h=\mu q_\pm e_\kappa+T_h+E_h,\qquad
 q_+=-\gamma_-/S,\quad q_-=\gamma_+/S,
 \qquad \|E_h\|_\infty\le Cs,\quad \|E_h\|_2\le Cs^{1/2}.
$$
Indeed integrate the identity $\partial_y^2G_\kappa=\delta_x+\kappa^2\beta_0(y)G_\kappa$ twice from zero to $y$ for each fixed $x\ne0$. The derivative at zero is $q_\pm e_\kappa$. The point mass produces $T_h$ and the kernel term is bounded using $s^2\|G_\kappa(\cdot,y)\|_\infty\le Cs$, $s^2\|G_\kappa(\cdot,y)\|_2\le Cs^{1/2}$ and $\int y^2|h(y)|\,dy\le1$.

In (3), $\kappa^2G_\kappa R$ has the same error bounds and $\kappa^2G_\kappa p_2$ is $O(s)$ in $L^2$ by the $2\to2$ estimate. Combining these estimates with the refined $\alpha$ gives
$$
 m=b_\pm e_\kappa-T_h+O_{L^\infty}(s),\qquad
 \|m-b_\pm e_\kappa+T_h\|_2=O(s^{1/2}).
$$
Since $\beta-\beta_0$ has compact support, the local limit there gives the composite expansion
$$
 u=\frac{A_*}{\kappa}g+\gamma_\pm^2 b_\pm e_\kappa+U_0+E,\qquad
 U_0=B_*g+p_{10}+(\beta-\beta_0)m_0-\beta_0 T_h,\qquad
 \|E\|_\infty\le Cs,\quad\|E\|_2\le Cs^{1/2}.
$$
In particular $U_0$ belongs to both spaces and is independent of $\kappa$.

Invert on the same contour as before. A constant contributes zero at positive time, by the primitive of $e^{t\sigma}$. The terms $\sigma^{-1/2}$ and $e^{-z\sqrt\sigma}$ for $z>0$ invert to $1/\sqrt{\pi t}$ and $z e^{-z^2/(4t)}/(2\sqrt\pi\,t^{3/2})$ by the Gaussian integral. The latter identity suffices almost everywhere on the two half-lines. On the rays away from zero the actual and subtracted terms are bounded in both norms and cost exponentially little after integration. The small-frequency errors integrate to $O(t^{-3/2})$ and $O(t^{-5/4})$ respectively since $s=|\sigma|^{1/2}$. This proves (2) after rescaling the data. The diffusion terms have norms of orders $t^{-1}$ and $t^{-3/4}$ when at least one $b_\pm\ne0$. Thus (1) follows first with three moments, then for all $N_1<\infty$ by density, boundedness of $A_*$ in $N_1$, and the first-moment estimate of #7182.

## Scope and checks

The leading profiles have the correct mass cancellation $JA_*+\gamma_+b_++\gamma_-b_-=0$ and first-moment coefficient $b_+-b_-=\mu$. Run **python -B check.py** for exact tests of these identities and the two-sided Green kernel expansion. See [output](check_output.txt) and [research record](log.md). These are internal algebra checks. The spectral hypotheses concern the entire linearized operator and depend on #7182. No nonlinear stability conclusion is asserted. OpenAI Codex assisted the derivation, writing and checks.
