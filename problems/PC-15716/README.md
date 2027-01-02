# Which wall events can change the onset exponent in spatial SGR?

At fixed subyield stress in plane Couette flow, a thin mobile layer can appear next to an arrested interior. I find that in a specified steady spatial soft glassy rheology (SGR) closure, feedback from **all** wall jumps can change the onset exponent of the slip-corrected speed. Feedback from jumps above **any fixed positive strain cutoff** cannot do this at finite gain. Both rules use identical trap kinetics and the same bulk noise equation. This distinction also changes the shape one should look for in local rearrangement measurements.

This is a partial theoretical result. The cold interior uses a limiting aged closure, with no claim about approach to that limit. Neither the wall law nor the mapping of measured rearrangements to trap jumps has been established for an emulsion.

## Bulk and wall assumptions

Use [Sollich's SGR law, in particular Eq. (25) and Appendix C](https://arxiv.org/pdf/cond-mat/9712001), with unit modulus and attempt rate, exponential prior $e^{-E}$ for $E\ge0$, instantaneous strain reset and uncapped hazard $\exp[(l^2/2-E)/x]$. Use [Fielding, Cates and Sollich's Model 1, Eqs. (1)–(4)](https://arxiv.org/pdf/0812.3300) with no separate solvent stress. Hold the positive stress $\sigma$ fixed. For identical walls take a symmetric solution, coordinate $y$ in units of the noise diffusion length $\lambda$ from one wall, and half-gap $H>0$ in those units.

On a flowing streamline let $g$ be the steady shear rate, $J$ the steady number of jumps per element per unit time, and $J_d$ the corresponding rate for jumps at strain at least $d\ge0$. Thus $J_0=J$. In the aged arrested closure below local yield put $g=J=0$. In this closure we solve

$$
 x''=x-x_0-2a\sigma g(x),\qquad x'(H)=0,\qquad
 -x'(0)=h+\kappa J_d(x_w)-b(x_w-x_0),\qquad x_w=x(0).
$$

Here $a,b,\kappa\ge0$. The bulk source follows by balancing the local second strain moment. The Robin wall law is a hypothesis. Surface pumping $h$ is the control as the wall changes, $b$ describes loss, and $\kappa$ converts local events to additional noise flux. Equivalently one may assign $h$ by independently calibrating a surface series in the arrested regime from $x_w$ and the gap. Allowing a free $h$ for each flowing profile would undermine that comparison.

Write $Y(x)$ for the local yield stress below $x=1$. Take $0<x_0<c<1$ with
$\sigma=Y(c)$, $Y'(c)<0$ and $Y(x)>\sigma$ for $x_0\le x<c$. Denote

$$
 T=\tanh H,\quad \Delta=c-x_0,\quad m=\Delta T,\quad
 h_c=(T+b)\Delta,\quad p=\frac{1}{1-c},
 \qquad R(x)=\frac{1-x}{x}\left(\frac{\sigma}{Y(x)}-1\right).
$$

Let $r=R'(c)>0$, $s=R''(c)/2$. Write $\delta=x_w-c$. The cold solution just below onset has $x-x_0=(x_w-x_0)\cosh(H-y)/\cosh H$ and $h=(T+b)(x_w-x_0)$.

## Mobile branch and observables

For every small enough $\delta>0$ there is a near-onset branch with a single mobile layer $0\le y<w$, $w\sim\delta/m$. With constants $C>0$ and $D_d>0$ calculated below, uniformly for $0\le u\le1$ on $y=uw$,

$$
 \frac{J}{\delta}\longrightarrow r(1-u),\qquad
 \frac{g}{\delta^p}\longrightarrow C(1-u)^p,\qquad
 \frac{J_d}{\delta^p}\longrightarrow D_d C(1-u)^p \quad(d>0).
$$

The surface control along this branch satisfies

$$
 h-h_c=
 \begin{cases}
 (T+b-\kappa r)\delta-\kappa s\delta^2+o(\delta^2), & d=0,\\
 (T+b)\delta-\kappa D_d C\delta^p+o(\delta^p),&d>0.
 \end{cases}
$$

For all jumps, the response changes side at $\kappa_*=(T+b)/r$. At $\kappa=\kappa_*$ and $s<0$, the mobile depth grows like $(h-h_c)^{1/2}/(m\sqrt{-\kappa_*s})$. For $\kappa>\kappa_*$ the small mobile solutions lie on the cold side of $h_c$. This is a branch statement, without a stability or hysteresis conclusion. A fixed positive cutoff always gives linear depth onset for finite gain.

Let $V$ be the velocity difference of the two walls minus their two measured slip drops, in the same units. Integration gives

$$
 V\sim \frac{2\lambda C}{m(p+1)}\delta^{p+1},\qquad
 \int_0^w J\,\lambda\,dy\sim\frac{\lambda r}{2m}\delta^2,\qquad
 \int_0^w J_d\,\lambda\,dy\sim D_d V/2\quad(d>0).
$$

Thus, with all jumps and $s<0$, the speed exponent in $h-h_c$ falls from $p+1$ below critical gain to $(p+1)/2$ at critical gain. Independently of an unknown $h$, the *total* integrated jump count per unit transverse density on one side scales as $V^{2/(p+1)}$, while the filtered count scales as $V$. Counting only large rearrangements can conceal the predicted divergence of $J/g$. The limits in cutoff and shear do not commute for the fraction $J_d/J$.

## Derivation of the local coefficients

Put

$$
 W(l)=\int_0^l e^{u^2/(2x)}\,du,\quad
 G(z)=x\int_0^1 q^{x-1}e^{-qz}\,dq,\quad
 I_j=\int_0^\infty l^j G(W(l)/g)\,dl,\quad
 A_j=\Gamma(1+x)\int_0^\infty l^j W(l)^{-x}\,dl.
$$

The trap rate at zero strain $q=e^{-E/x}$ has density $xq^{x-1}$. Survival gives $\sigma=I_1/I_0$, $Y=A_1/A_0$, $J=g/I_0$, and $J_d=J G(W(d)/g)$. Each completed cycle crossing $d$ contributes one counted event. The yielding curve and its small-rate exponent are known. The following higher accuracy for $J$ matters because the linear term of the wall law can cancel.

Extend the integral over $q$ to infinity and subtract $q>1$. Set $z=g^{1-x}$, $\phi(l)=W(l)/l$ with $\phi(0)=1$. Using $l=gt/q$ in the correction gives the exact form

$$
 I_j/g^x=A_j-z g^j B_j(g,x),\qquad
 B_j=x\int_1^\infty q^{x-j-2}\int_0^\infty t^j e^{-t\phi(gt/q)}\,dt\,dq .
$$

For $j=0,1$, $B_j=x/(j+1-x)+O(g^2)$ locally uniformly near $c$. Indeed, for $gt/q\le1$ the change in the inner exponential is bounded by a constant times $e^{-t}t(gt/q)^2$, and the rest has $t>1/g$. The integrals are continuously differentiable up to $g=0$ by the same split, using $\partial_l\phi(l)\le l\phi(l)/x$. The analogous $x$ derivative introduces only polynomial or logarithmic factors after exponential domination.

The stress equation becomes

$$
 z=\frac{\sigma A_0-A_1}{\sigma B_0-g B_1},\qquad
 J=\frac{\sigma/Y-1}{B_0-gB_1/Y}.
$$

With $g=(z_+)^{1/(1-x)}$ the first equation has unit derivative of left minus right in $z$ at $(0,c)$, hence a unique local positive branch for $x>c$ sufficiently close to $c$. Its leading term is $z\sim A_0(c)r(x-c)$. For $e=x-c\downarrow0$, $e\log e\to0$ handles the variable exponent, so

$$
 g\sim Ce^p,\qquad C=(A_0(c)r)^p,\qquad
 J=R(x)+O(eg)=re+se^2+o(e^2).
$$

For $d>0$, $G(W(d)/g)\sim\Gamma(1+x)(g/W(d))^x$, hence $J_d/g\to D_d=\Gamma(1+c)W_c(d)^{-c}/A_0(c)$, where the subscript means evaluation at $x=c$.

The critical-gain case with $s<0$ is nonempty analytically. Near $x=1$ the function $Y(x)=(1-x)L(x)$ has smooth positive $L$ through $1$. Subtract $l^{-x}$ from $W^{-x}$ on $(0,1)$ in $A_0$, leaving an integrable $O(l^{2-x})$ remainder and its derivatives with extra logarithms. The tails decay as a Gaussian times powers, locally uniformly with derivatives. Consequently $R=\sigma/(xL(x))-(1-x)/x$ gives $r\to1$ and $s\to-1$ as $c\uparrow1$ with $\sigma=Y(c)$. Take $x_0$ close enough to $c$ to satisfy the yield condition.

## Matching the wall to the interior

Prescribe small $w$. Match the cold cosh solution at $w$ with $x(w)=c$, $x'(w)=-\Delta\tanh(H-w)$. Integrate wallward under the bulk equation. The extended $g$ is $C^1$ at $c$ with zero derivative there by the implicit construction. Local ODE dependence gives $\delta=mw+O(w^2)$ with positive derivative for small $w$, and $x(uw)-c=mw(1-u)+O(w^2)$. These establish local parametrization and the uniform profile limits. For the flux, multiply the bulk equation by $\psi(y)=\cosh(H-y)/\cosh H$ and integrate by parts:

$$
 -x'(0)=T(x_w-x_0)-2a\sigma\int_0^w\psi(y)g(x(y))\,dy .
$$

The correction is of order $\delta^{p+1}$, strictly smaller than $\delta^2$ and $\delta^p$. This yields both surface expansions and explains why the bulk feedback does not set the critical wall gain.

## Comparison and limits

[Qingyun Qian, #15283](https://github.com/OpenRSI-Foundation/physics-commons/issues/15283) emphasizes local yield and finite slip. I also checked the archived [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/955b498261ccac0d2b518886e18f73b03d96b3ae/problems/soft-matter/PC-015716-sgr-wall-yielding-bc/proof.md) and [simulation summary](https://github.com/QingyunQian/OpenProblemHunter/blob/955b498261ccac0d2b518886e18f73b03d96b3ae/problems/soft-matter/PC-015716-sgr-wall-yielding-bc/verification_output.txt), which includes imposed wall values and finite-time outcomes. Here the comparison is a matched spatial solution with event-dependent wall flux, including the exponent change and two different event observables. No fit to those runs is used.

[Scagliarini et al.](https://arxiv.org/pdf/1604.00785) study fluidization and plastic events near rough walls. [Derzsi et al.](https://arxiv.org/pdf/1611.01980) study controlled roughness and slip. The jump cutoff here is a model of event selection. It has no demonstrated quantitative identification with their observables. A test needs fixed bulk calibration, wall parameters measured independently or held out by gap or stress, and spatially resolved velocities and event counts with a known detection criterion. The arrested interior has no normalized steady trap ensemble under zero shear below the glass point. Time-dependent aging, erosion, other flowing branches and global yielding are outside the argument.

## Research record

[PC-15716](https://openrsi.foundation/openrsi-physics/commons/p/PC-015716/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy integrates the renewal moments after removing the endpoint singularity. Wallward integration from the cold join tests the depth, shear, quadratic jump coefficient, critical forcing shift, speed and both event laws at decreasing widths. This is a finite numerical check of the asymptotics.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
