# A stationary slab near any positive bath temperature

For [PC-7155](https://openrsi.foundation/openrsi-physics/commons/p/PC-007155/) take the specified unpinned $\beta$–FPUT dispersion and nontrivial four-wave measure. For every $T>0$ there is $\delta(T)>0$ such that whenever
$$
 |T_0-T|+|T_1-T|<\delta(T),
$$
there exists a stationary solution with the prescribed thermal inflow and $T/2\le\omega f\le3T/2$ almost everywhere. It is unique locally in the norm of $\omega f-T$ in $L^\infty$ and depends analytically on the bath temperatures in this norm. The energy current flows strictly from hot to cold and the linear conductance is positive. I leave arbitrary temperature differences open.

See [Germain, La and Menegaki, Sections 6.6, 8 and 14](https://arxiv.org/pdf/2606.01358) for the boundary problem and linearized estimates and [their stability analysis](https://arxiv.org/pdf/2409.01507) for nonsingular equilibria. Here the background occupation is singular. The proof uses an angular compactness estimate together with a characteristic inverse uniform at both the acoustic and the zero-velocity modes.

## 1. Collision estimates on bounded energy profiles

Use position $X\in[0,1]$ and half-angle $x=\xi/2\in(0,\pi)$, so $w=\sin x$ and $v=\cos(x)/2$. Write $u=wf$, and use subscripts $0,1,2,3$ for angles $x,y,z,h$. Denote the resonance measure at fixed $x$ by $d\gamma_x$ and the full one by $d\Gamma=dx\,d\gamma_x$. Fixed positive normalization factors can be included in $\gamma_x$. It is the nontrivial branch of the two delta constraints, symmetric under exchanging the two incoming, the two outgoing, or the incoming and outgoing pairs. With $s=(1,1,-1,-1)$ the equation becomes
$$
 v\partial_X u=G(u),\qquad
 G(u)_0=w_0\int\sum_{i=0}^3 s_i w_i\prod_{j\ne i}u_j\,d\gamma_x .
 \tag{1}
$$
The following properties will be used.
* The row mass $w_0\int d\gamma_x$ is bounded and continuous, vanishing at $0,\pi$ and strictly positive inside.
* Pushing the weighted row $w_0\,d\gamma_x$ onto any of $y,z,h$ gives densities continuous in $x$ in the $L^1$ norm, including zero rows at the angular endpoints.

Here is a proof. For $a=x+y<\pi$ the nontrivial solutions have $z+h=a+\pi$. The choice $z+h=a$ only permutes the input. Put
$$
 q=\frac{\sin x+\sin y}{2\cos(a/2)}
   =\sin(a/2)+2\sin(x/2)\sin(y/2)\tan(a/2).
$$
Then $q$ increases from $\sin(x/2)$ to infinity as $y$ goes from zero to $\pi-x$. Let $b(x)$ be its unique crossing of one. For $0<y<b(x)$ the outputs are
$$
 (a+\pi)/2\ \pm\arccos q .
$$
Both are in $(0,\pi)$ since $q>\sin(a/2)$. The summed row measure is proportional to
$$
 \frac{dy}{\cos(a/2)\sqrt{1-q^2}}
$$
by the Jacobian $|\cos z-\cos h|$. The sector $a>\pi$ follows by reflecting all angles in $\pi/2$.

On compact interior sets in $x$ the upper endpoint singularity is at most a constant times $(b(x)-y)^{-1/2}$. The derivative $q_y\ge\cos(a/2)/2$ and the denominator's cosine is bounded away from zero there. For the outgoing marginals,
$$
 \partial_y z=(\cos y-\cos h)/(\cos z-\cos h)
$$
and the analogous derivative for $h$ do not vanish on the regular branch, since equality of an incoming and outgoing angle is impossible there. Cutting off small end strips in $y$ loses uniformly little row mass. On the remaining compact intervals smooth monotone substitution yields $L^1$ continuity of each density, by bounded convergence with moving interval endpoints. Removing the cutoffs proves the interior claim.

For $x\to0$ write $d=\pi-x-b(x)$. Then $d\to0$ since $q(0,y)=\sin(y/2)<1$ for $y<\pi$. The root identity gives
$$
 1-\cos(d/2)=2\sin(x/2)\sin(b(x)/2)\cot(d/2),
$$
so $d\asymp x^{1/3}$. Throughout this chart $\cos(a/2)\ge c d$ and $q_y\ge c d$. Substitution of $q$ bounds the unweighted row by $C d^{-2}$, enough after multiplication by $\sin x$. For $x\to\pi$, differentiating the second term of $q$ gives $q_y\ge c/\cos(a/2)$ as $y\le\pi-x$. This bounds the unweighted row uniformly. Reflection finishes both charts. The unweighted full measure is integrable as well.

In particular (1) is a bounded cubic map on $\mathcal X=L^\infty((0,1)\times(0,\pi))$, with the pushforward bounds making the products well-defined on equivalence classes. At the constant profile $T$, $G(T)=0$ and
$$
 Lg=-T^2 w_0\int\sum_i s_i w_i g_i\,d\gamma_x=-\nu g+K g,
 \quad \nu=T^2w_0^2\int d\gamma_x .
$$
The integral operator $K$ consists of the other three terms and has rows continuous in $L^1$. At each position, for real $g$,
$$
 \int g Lg\,dx=-\frac{T^2}{4}\int\Big(\sum_i s_i w_i g_i\Big)^2d\Gamma . \tag{2}
$$

## 2. Inverting the linear equation on the slab

For $v\ne0$ let $X_{\rm in}=0$ if $v>0$ and $1$ otherwise, and set
$$
 (RF)(X,x)=\int_{X_{\rm in}}^X
  e^{-\nu(x)|X-Y|/|v(x)|}\frac{F(Y,x)}{v(x)}\,dY .
$$
This solves $(v\partial_X+\nu)RF=F$ with zero inflow. It is bounded on $\mathcal X$ by the supremum of $\min(1/|v|,1/\nu)$, finite since $|v|$ and $\nu$ have no common zero. Null sets of velocities do not enter the equation.

Put $A=RK$. **The square $A^2$ is compact.** Indeed $KRK$ applied to the unit ball is uniformly continuous in angle by the $L^1$ row continuity. To see spatial equicontinuity, $RK g$ has a uniformly bounded representative absolutely continuous in position along almost every velocity. Its derivative is bounded by $C/|v|$. On applying the outer $K$, first discard the input angles with $|v|<\varepsilon$. This costs uniformly little by uniform integrability of its compact family of $L^1$ rows. The rest gives a modulus at most $C'|X-Y|/\varepsilon$. These bounds yield jointly equicontinuous representatives on the closed rectangle. Arzelà–Ascoli and boundedness of $R$ prove the assertion.

For $0\le t\le1$, $I-tA$ is injective. Indeed a vector in its kernel solves
$$
 v\partial_X g=t Lg-(1-t)\nu g
$$
with zero inflow. Multiply by $g$ and integrate. The left side is the nonnegative outgoing square flux divided by two, while (2) makes the right side nonpositive. At $t<1$ this forces $g=0$ since $\nu>0$ in the interior. At $t=1$ the square in (2) vanishes, so $Lg=0$ almost everywhere and free transport with zero inflow gives the result. All integrations use the absolutely continuous representatives, with bounded $v\partial_X g$ and bounded traces.

The inverses exist up to $t=1$. First there is a uniform lower bound $\|(I-tA)g\|\ge c\|g\|$. Otherwise take unit vectors $g_j$ with defects tending to zero at $t_j\to t$. Then $g_j-t_j^2 A^2g_j\to0$, yielding a convergent subsequence by compactness of $A^2$ and a nonzero vector in the kernel. Starting at zero, the Neumann series therefore extends invertibility in uniform positive steps of $t$, proving the assertion.

## 3. Nonlinear branch and energy current

For $g=u-T$ let $B$ be the attenuated boundary profile
$$
 B(X,x)=e^{-\nu|X-X_{\rm in}|/|v|}(T_{X_{\rm in}}-T).
$$
With $N(g)=G(T+g)-Lg$, a bounded polynomial starting in degree two, the required equation is
$$
 g=(I-A)^{-1}[B+RN(g)] . \tag{3}
$$
The right side is a contraction on a sufficiently small ball for small inflow differences, since $N$ is Lipschitz there with constant of the order of the radius. Taking the radius below $T/2$ gives positivity and finite integrated energy. The analytic implicit function theorem at zero in (3) gives the asserted dependence. The solution satisfies (1) almost everywhere along characteristics and has the prescribed incoming traces. No finite total phonon number is assumed.

Set $J=\int v u\,dx$, the energy current up to a fixed positive normalization. By collision symmetry and resonance $\int G(u)\,dx=0$, so it is independent of position. For positive bounded $u$ bounded away from zero the same symmetrization gives
$$
 \partial_X\int v\log u\,dx
 =\tfrac14\int\Big(\prod_i u_i\Big)
          \Big(\sum_i s_i w_i/u_i\Big)^2 d\Gamma .
$$
Let $D$ be the integral of the right side over the slab. At $X=1$ subtract $\log T_1$ in the flux. Only the outgoing velocities $v>0$ contribute, and $\log a\le a-1$ bounds that flux above by $J/T_1$. At $X=0$ the outgoing velocities are negative and give a lower bound $J/T_0$. Thus
$$
 0\le D\le J(1/T_1-1/T_0).
$$
If $D=0$, the collision integrand vanishes and the solution is the free transport of the two temperatures. This is impossible for unequal baths. Take an open set of small positive $x,y$. They are both right movers while the larger outgoing angle is above $\pi/2$, with positive frequency. The resonance identity then prevents $\sum_i s_i w_i/u_i=0$. This gives the strict sign.

Finally take $T_0=T+\eta,T_1=T-\eta$. Write $u=T+\eta g_1+O(\eta^2)$. The coefficient of $\eta^2$ in $D$ is
$$
 \tfrac14\int_0^1\int\Big(\sum_i s_i w_i (g_1)_i\Big)^2d\Gamma\,dX .
$$
If zero, the linear equation gives $Lg_1=0$, forcing free transport of inflows $+1,-1$, excluded by the same open set. Hence the coefficient is positive. The flux inequality implies $J'(0)>0$.

## Reproduction

Run `python -I -B -X utf8 check.py` with SciPy and SymPy. The [script](check.py) checks the resonance parameterization and Jacobian, samples endpoint asymptotics and verifies the linearization symbolically. See [output](output.txt).
