# PC-13744 · A controlled Fourier window through the onset of folding

[Physics Commons PC-13744](https://openrsi.foundation/openrsi-physics/commons/p/PC-013744/) · Partial result

Take the number of potential periods $k$ fixed, with $N\to\infty$ at fixed packing fraction in $(0,1)$. Keep the two Gaussian peaks of fixed positive width in units of their central speed, however small. For a deterministic kinetic equation on the contracted circle I prove a simultaneous time and frequency error bound. It includes any fixed number of Euler times after the nominal onset of folding and also a growing window. A consequence is that a genuine inverse-square Fourier tail cannot persist arbitrarily far into a specified polynomial band in this limit.

This statement is compatible with a long intermediate inverse-square range at the simulated parameters. It does not give an accurate numerical cutoff for cold peaks, control a zero-temperature limit or reach the diffusive return to thermal equilibrium.

## 1. Scaling, initial data and theorem

Write $s=t p_0/\ell$, $x=x_{\rm phys}/\ell$, $p=p_{\rm phys}/p_0$, $\delta=d/\ell$, $D=N\delta$ and $C=k-D>0$. The dimensionless force is

$$
F(x)=2\pi (V_0/p_0^2)\sin(2\pi x).
$$

Write $B=\|F\|_\infty$. Use $N$ independent uniform contracted points in $[0,C)$, equivalently a uniform Poisson process conditioned on the count. Attach independent marks with density $h$ the equal mixture of normals of means $\pm1$ and variance $T_0/p_0^2$. For the ordered points add $\delta(i-(N+1)/2)$ at rank $i=1,\ldots,N$ and an independent uniform common offset $U$ modulo $k$. This gives the homogeneous initial ensemble. Indeed the cyclic contracted spacings seen from a uniformly chosen particle have the law obtained by putting that point at zero and sorting $N-1$ independent uniform points, so the excess gaps are uniform on their simplex. The common offset removes any preference for the cut.

For the kinetic law take one initial point $(Y_0,P_0)$ uniform on $[0,C)$ times $h$. Use the lifts on the line and define, conditional on $U$,

$$
\begin{aligned}
\dot Y_s&=P_s,\qquad \dot P_s=F(X_s(Y_s)),\\
X_s(y)&=U+y+D\,\mathbb E[\psi(y-Y_s)],\\
\psi(r)&=\lfloor r/C\rfloor+1/2\quad(r\notin C\mathbb Z),\qquad
\psi(nC)=n .
\end{aligned} \tag{1}
$$

The physical law $\rho_s$ is the probability law of $(X_s(Y_s)\bmod k,P_s)$. Let $\rho_s^N$ be the actual empirical **probability** measure of position and momentum of the rods. With $\widehat\rho$ denoting the characteristic function in momentum after integration over position, set $K_T=A\exp(A(1+T)^{3/2})$ for a sufficiently large parameter-dependent constant $A$. For $T\ge0$,

$$
\sup_{0\le s\le T}\ \sup_{\|\phi\|_\infty,\operatorname{Lip}\phi\le1}
\mathbb E\left|\int\phi\,d(\rho_s^N-\rho_s)\right|\le K_T/\sqrt N .\tag{2}
$$

Here the suprema are outside the expectation. In momentum one has the stronger uniform bound

$$
\mathbb E\sup_{\substack{0\le s\le T\\|\xi|\le N}}
\frac{|\widehat\rho_s^N(\xi)-\widehat\rho_s(\xi)|}{1+|\xi|}
\le K_T\sqrt{\frac{\log(2N)}{N}},\qquad
|\widehat\rho_s(\xi)|\le\frac{K_T}{1+|\xi|^3}\quad(0\le s\le T).
\tag{3}
$$

In particular for $0<\epsilon<1/12$ and $T_N=o((\log N)^{2/3})$,

$$
\mathbb E\sup_{\substack{0\le s\le T_N\\ N^\epsilon\le|\xi|\le N^{1/6-\epsilon}}}
 |\xi|^2|\widehat\rho_s^N(\xi)|\longrightarrow0. \tag{4}
$$

Indeed the two errors are bounded by a constant times $K_{T_N}(N^{-3\epsilon}\sqrt{\log(2N)}+N^{-\epsilon})$. The point of (4) is to distinguish an intermediate spectrum from an asymptotic nonsmooth marginal at fixed nonzero initial temperature.

## 2. An exact periodic crossing representation

Give each free mark a continuous momentum and lifted position $Y_i^N$. Define

$$
 X_i^N=U+Y_i^N+\frac D N\sum_j\psi(Y_i^N-Y_j^N).
$$

Use $\dot Y_i^N=P_i^N,\ \dot P_i^N=F(X_i^N)$ between contacts. The **lifts** in this sum are important. If $Y_i^N=y_i+C n_i$ for $0\le y_i<C$ and $y_i$ has rank $r_i$, then away from ties

$$
 X_i^N=U+y_i+\delta(r_i-(N+1)/2)+k n_i-\delta\sum_j n_j .
$$

This follows by the unit increments of $\psi$ and the midpoint convention for the self term. It gives exactly the ordered hard-rod gaps on the physical circle. Between crossings all rank corrections in the lifted expression are constant. When two points cross modulo $C$ their physical positions at contact differ by $\delta$ modulo $k$ in cyclic order. The two representatives carrying momenta jump to the opposite centers, implementing the elastic velocity exchange. A winding past the coordinate cut alone produces no jump. At a contact use the incoming or outgoing one-sided rule, not the midpoint for distinct tied labels.

Regular trajectories suffice. For fixed $N$ and bounded energy the allowed phase volume is finite. The flux over a finite time into the binary faces is finite too, bounded by integrating the incoming normal speed against face area, bounded velocities and elapsed time. This counts all regular hits with initial Liouville weight, since backward propagation from a hit with its time recovers the initial point, and regular flights and reflections preserve phase volume. Equivalently apply this change of variables up to the first $m$ hits then increase $m$. Grazing and multiple hits have zero flux. Thus infinite collision counts on a finite interval have zero volume. Exhausting energy bounds applies this conclusion to the absolutely continuous initialization. At any deterministic time contacts have probability zero.

## 3. Kinetic law and its physical form

Equation (1) gives $X_s(y+C)=X_s(y)+k$, so the contracted force is periodic. For a given bounded periodic trial force of modulus at most $B$ and finite spatial Lipschitz constant, solve the characteristic equation and project $Y_s$ onto the circle of length $C$. Let $f_s(y,p)$ be the transported density there, $n_s=\int f_s\,dp$ and $j_s=\int p f_s\,dp$. The flow preserves area and $|P_s-P_0|\le Bs$. Therefore

$$
f_s(y,p)\le C^{-1}\sup_{|v-p|\le Bs}h(v),
\qquad \|n_s\|_\infty\le A_0(1+s).
$$

The second estimate follows by integrating the broadened Gaussian envelope. The distributional derivatives of the staircase in (1) give

$$
\partial_y X_s=1+D n_s,\qquad \partial_s X_s=-D j_s . \tag{5}
$$

For the second identity differentiate against the lifted law. Each step crossed contributes its signed probability flux. Equivalently smooth the staircase, differentiate inside the expectation and use the projected current. This also fixes the additive time-dependent constant that would be undetermined by a circle density alone.

Here is a construction on each $[0,T]$. Iterate trial forces by sending the previous characteristics into (1) and using $F\circ X_s$ as the next force. The forces are uniformly Lipschitz there by (5). If two trial trajectories with the same initial data are uniformly within $r$ in position, monotonicity of $\psi$ brackets one expected staircase by the other's values at $y\pm r$. The difference is at most $A_0(1+T)r$ by (5), even over multiple periods. Thus the sup over initial data of successive trajectory differences in positions and velocities satisfies
$e_{l+1}(s)\le A_T\int_0^s(e_{l+1}(v)+e_l(v))\,dv$.
The initial difference is bounded by the bounded accelerations. Gronwall gives an iterated integral bound with factorial denominator, hence convergence. The same estimate proves uniqueness. The resulting flow is area preserving and obeys the same envelope. The density is continuous by inverse transport, and (5) then supplies a continuously differentiable spatial force. Repeated spatial differentiation bootstraps regularity as detailed in Section 5.

The physical law is independent of $U$. To compare with $U=0$ put $b=UC/k$ and start the zero-offset characteristic at $Y_0+b-Cm$, where $m=\lfloor(Y_0+b)/C\rfloor$. It has the same initial distribution. From its entire path subtract $b-Cm$ to form the candidate path at offset $U$. In (1) the physical positions then differ by $U-b-D\mathbb E m+km=km$ since $\mathbb E m=b/C$. Periodicity and uniqueness prove the assertion.

The physical density is $f_s/(1+D n_s)$ at $x=X_s(y)$. By (5) its transport equation is

$$
 \partial_s\rho+\partial_x(v_{\rm eff}\rho)+F(x)\partial_p\rho=0,
\qquad
 v_{\rm eff}=\frac{p-D\int p'\rho(x,p')\,dp'}
                    {1-D\int\rho(x,p')\,dp'} .
$$

This is Euler hard-rod GHD in probability normalization. The argument below compares it directly with the exact particle dynamics, without a gradient expansion.

## 4. Comparing the microscopic and kinetic trajectories

Couple each initial point to its independent copy $(Y_i^*,P_i^*)$ following (1), conditional on $U$. Put

$$
e_y(s)=\max_i |Y_i^N-Y_i^*|,\qquad e_p(s)=\max_i |P_i^N-P_i^*|,\qquad
d_s=\sup_y\left|N^{-1}\sum_i\psi(y-Y_i^*)-\mathbb E\psi(y-Y_s)\right|.
$$

For fixed $s$, $\mathbb E d_s\le A_1(1+s^2)/\sqrt N$. In fact $\psi(r)-r/C$ is periodic with variation at most two around the circle. Its empirical error is bounded by twice the empirical CDF discrepancy of the projected points, by integration by parts with one-sided conventions at jumps. The expected CDF discrepancy is at most $4/\sqrt N$. For example introduce an independent copy of the sample, use Jensen, then randomly swap each pair to symmetrize the difference. After the triangle inequality each of the two resulting signed empirical processes is bounded by the maximum absolute partial sum of independent random signs in sample order divided by $N$. The martingale maximal $L^2$ inequality gives the bound. The linear part costs only the error in the mean of the lifted points divided by $C$. Their standard deviation is at most a constant times $1+s^2$ by bounded acceleration.

Monotonicity brackets the empirical sum for particle $i$ between the independent empirical sums evaluated at $Y_i^*\pm2e_y$. Using (5) gives, away from collisions,

$$
 |X_i^N-X_s(Y_i^*)|\le (1+2D A_0(1+s))e_y+D d_s .
$$

The mark positions and momenta are continuous. For almost every $s\le T$, with $L_T=\sqrt{1+T}$, we therefore have

$$
 \frac{d}{ds}(L_T e_y+e_p)
 \le A_2 L_T(L_T e_y+e_p)+A_2 d_s .
$$

The initial differences vanish. Integrating and taking the expectation, using the fixed-time bound on $d_s$ inside the time integral, yields $\mathbb E\sup_{s\le T}(L_T e_y+e_p)\le K_T/\sqrt N$ with an enlarged constant. At a deterministic time the position estimate and the usual $N^{-1/2}$ mean error for a bounded test on independent samples give (2).

For momentum the coupled characteristic functions differ by at most $|\xi| e_p$. To compare the independent empirical characteristic function to its expectation uniformly, take a grid of mesh $N^{-3}$ in both time and frequency on $[0,T]\times[-N,N]$. At a fixed grid point the real and imaginary errors have tails at most $2e^{-N u^2/2}$ each by the bounded independent-variable inequality. A union bound and integration give expected maximum $O(\sqrt{\log(2N(1+T))/N})$. Interpolation costs at most a constant times $N^{-3}(BN+\mathbb E|P_0|+BT)$ in expectation by bounded acceleration and the empirical first absolute moment. This proves the first part of (3).

## 5. A regularity bound with growing time

Here we bound the momentum derivatives needed for the second part of (3). Use the weight
$w_s(p)=(1+(|p|-Bs)_+)^3$.
It is nonincreasing along characteristics. For $s\le T$ let

$$
 H_m(s)=\max_{a+b=m} L_T^{-a}
 \|w_s\partial_y^a\partial_p^b f_s\|_\infty,\qquad
 G_s=F\circ X_s .
$$

For $m=0$ this is bounded uniformly by the initial weighted norm. We claim that $\sup_{s\le T} H_m(s)\le A_m e^{A_m (1+T)^{3/2}}$ for $m=1,2,3$. The bounds can be obtained inductively for the characteristic flow. Given bounded weighted derivatives through order $m-1$, the spatial derivatives of $G_s$ through order $m$ exist continuously by (5), differentiation under the velocity integral and the chain rule. In particular $\|G_s'\|_\infty\le A_F L_T^2$, and for $2\le l\le m$ the bound on $\|G_s^{(l)}\|_\infty$ is a polynomial in $L_T$ and the preceding derivative bounds, since $\int w_s^{-1}\,dp=O(1+T)$. Smooth dependence of the finite-time flow on its initial point then gives derivatives of $f_s$ through order $m$. The differentiated transport equation along each characteristic has source terms

$$
-b\,\partial_y^{a+1}\partial_p^{b-1} f_s
-\sum_{l=1}^a\binom al G_s^{(l)}
 \partial_y^{a-l}\partial_p^{b+1} f_s ,
$$

where the first term is absent for $b=0$. This identity also follows by differentiating the characteristic map and its inverse. After rescaling and weighting, the first and the $l=1$ terms together are bounded by a constant times $L_T H_m$. All others have lower derivative order and obey the asserted exponential bound with a changed constant. Gronwall proves the claim.

Consequently $\int_0^C dy\int dp\,|\partial_p^3 f_s|\le K_T$. The integrated momentum law is the same in the contracted and physical descriptions. Three integrations by parts give (3), with the boundary terms vanishing by the weighted estimates.

## Sources and checks

[Biagetti, Cecile and De Nardis](https://arxiv.org/pdf/2307.05379#page=4) report a turbulent interval and a finite band of inverse-square behavior. The constants here can be very large for cold preparations. The estimate limits how that band can persist when $N$ increases at fixed peak width and fixed period count. It does not show that a finite-band cusp diagnostic or entropy observable is well approximated at accessible sizes. For the role of correlations beyond Euler transport see [Diffusive hydrodynamics of hard rods from microscopics](https://arxiv.org/pdf/2503.07794) and [Simulating generalised fluids via interacting wave packets evolution](https://arxiv.org/pdf/2505.21000). At fixed parameters the diffusive time in these scaled units grows linearly in $N$. Approximating that regime and its crossover remains open here.

Run `python -B -I check.py` with Python 3 (standard library). The [script](check.py) checks the exact winding correction, representatives at a collision and the staircase discrepancy on finite rational samples. These are kinematic checks, independent of the analytic error estimates. [Recorded output](check_output.txt) · [Work log](log.md)
