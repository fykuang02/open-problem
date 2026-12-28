# Weak-activity order bound and a nonlinear prethermal window in the nonreciprocal XY model

Partial results for [Ma's PC-90872](https://github.com/OpenRSI-Foundation/physics-commons/issues/7235). The drift is
$$
 b_x=\sum_{a=\pm e_1,\pm e_2}(1+A\,a\cdot p(\theta_x))\sin(\theta_{x+a}-\theta_x),\qquad
 p(u)=(\cos u,\sin u).
$$
The noise amplitude is $\sqrt{2T}$, $0\le A\le1$. Use the stationary law on the periodic square of side $L\ge3$ for Results I and II, and the infinite lattice for III.

**I.** For $0<T\le 2\pi$ set $\eta=T/(2\pi)$. Uniformly in $L,A$,
$$
 \boxed{\displaystyle Q_L(A,T)\le C_T\left[L^{-\eta}+
 \left(\frac{A}{\log(e/A)}\right)^{\eta/(2+\eta)}\right].} \tag{1}
$$
The second term is zero at $A=0$. In particular the thermodynamic upper limit vanishes as activity goes to zero, even at fixed arbitrarily low positive temperature. This bounds the size of any order at small $A$. It allows positive order at each fixed $A>0$.

**II.** For $T>3.096+3A$, with $d$ the graph distance on the torus,
$$
 |\mathbb E e^{i(\theta_0-\theta_x)}|
 \le128\left(\frac{3.096+3A}{T}\right)^{d(0,x)}. \tag{2}
$$
In this region $Q_L=O_{A,T}(L^{-2})$. This improves the high-temperature threshold, without reaching $T\le 1/2$ in Milestone 2.

**III.** Start at any uniform angle $\varphi$ on $\mathbb Z^2$, let $h=\log(1/T)$, and send $T$ to zero. Uniformly in $A,\varphi$:
* For any $t\to\infty$ with $t\le c/(Th^2)$ for a sufficiently small absolute $c$,
$$
 1-\left|\mathbb E e^{i\theta_0(t)}\right|
 \sim \frac{T}{8\pi}\log t . \tag{3}
$$
* For any $s_T=o(T^{-3/2}h^{-3})$,
$$
 \mathbb E\sup_{0\le t\le s_T}
 |e^{i\theta_0(t)}-e^{i\varphi}|^2\longrightarrow0. \tag{4}
$$

These are results for the nonlinear equations. The time in (4) is polynomial. It leaves the exponential time in Milestone 1 open.

[Dopierala et al.](https://arxiv.org/abs/2503.14466) and [the lattice study of defect cloaking](https://arxiv.org/abs/2503.06480) discuss the ordering issue. [Sun, #7990](https://github.com/OpenRSI-Foundation/physics-commons/issues/7990), [fixed manuscript](https://github.com/DavetheSlayer/physics-commons-solutions/blob/0b316d4faa5c7a158d19a94d7e854ffc771f4dfc/pc-90872/proof.md), gives reflection coupling at $T>8+(4+2\sqrt2)A$, a calculation of the linearized Gaussian fluctuations, and a complex shift argument at $A=0$. Here we bound the shift error for the driven stationary law, use the charge hierarchy for (2), and bound the nonlinear remainder before iterating a comparison argument for (4). We do not use the zero-temperature winding discussion in #7990.

## 1. A complex shift with a controlled stationary error

Write $\pi_0$ for the positive Gibbs density proportional to $\exp(\sum_{\langle xy\rangle}\cos(\theta_x-\theta_y)/T)$ over unoriented edges, and $\mu$ for the stationary density at $A$. Both are smooth and strictly positive by compact ellipticity. Set $R=\mu/\pi_0$, $b=T\nabla\log\pi_0+A b^{(1)}$ with $|b_x^{(1)}|\le4$. Testing stationarity against $\log R$ and integrating by parts gives
$$
 T\mathbb E_\mu|\nabla\log R|^2
 =A\mathbb E_\mu b^{(1)}\cdot\nabla\log R.
$$
Translation invariance and Cauchy–Schwarz imply $\|\partial_y\log R\|_{L^2(\mu)}\le 4A/T$ at every site. This bound does not grow with $L$.

For $F=e^{i(\theta_0-\theta_x)}$, a real shift vector $g$ and $0\le u\le1$, set
$$
 I(u)=\int R(\theta)(F\pi_0)(\theta+iug)\,d\theta .
$$
This is a version of the [McBryan–Spencer shift](https://haltasaki.github.io/OL/ATSP/pdf/ATSP_2DXY_4.pdf) in which the unknown ratio remains at the real argument. Differentiate the analytic factor and integrate its real directional derivative by parts on the torus. Defining
$$
 D(u)=-u(g_0-g_x)+T^{-1}\sum_{\langle yz\rangle}
 (\cosh(u(g_y-g_z))-1),
$$
we have
$$
 |I(1)|\le e^{D(1)},\qquad
 |I'(u)|\le (4A/T)\|g\|_1 e^{D(u)}. \tag{5}
$$
Indeed the modulus of the shifted factor divided by $\pi_0(\theta)$ is bounded by $e^{D(u)}$. Only first derivatives of the real ratio are required.

Use an integer radius $2\le n\le |x|_\infty/4$ with cyclic distances. At zero place
$$
 g_y=\eta\left(\log \frac n{\max(1,|y|_2)}\right)_+
$$
and add the negative translate centered at $x$. The supports are disjoint and nonadjacent and lie inside Euclidean charts. Then $\|g\|_1\le C\eta n^2$ and
$$
 \sum_{\langle yz\rangle}(g_y-g_z)^2=4\pi\eta^2\log n+O(\eta^2),\qquad
 \sum_{\langle yz\rangle}(g_y-g_z)^4=O(\eta^4).
$$
For one bump, the two forward squared differences divided by $\eta^2$ sum to $|y|_2^{-2}+O(|y|_2^{-3})$ away from the center and the width-two rim, by Taylor expansion. The rim contributes $O(1/n)$ and the center $O(1)$. Integrating $|y|_2^{-2}$ over unit cells outside radius two incurs summable error $O(|y|_2^{-3})$, giving $2\pi\log n+O(1)$. The fourth powers are summable directly. Inserting these estimates in (5), using bounded edge increments,
$$
 D(u)\le \eta(-2u+u^2)\log n+C_T\le-\eta u\log n+C_T.
$$
So
$$
 |\mathbb E_\mu F|=|I(0)|\le C_T(n^{-\eta}+A n^2/\log n).
$$
Choose $n$ by rounding down the smaller of $|x|_\infty/4$ and $(\log(e/A)/A)^{1/(2+\eta)}$, with the latter infinite at $A=0$. If this falls below two the trivial estimate suffices. Otherwise $n^2/\log n$ is increasing, and the displayed bound is at most
$$
 C_T\left[(1+|x|_\infty)^{-\eta}+
 (A/\log(e/A))^{\eta/(2+\eta)}\right].
$$
Sum over the torus and divide by $L^2$ to obtain (1).

## 2. Fourier contraction including the active torque

For integer charges $k=(k_x)$ write $f_k=\exp(i\sum k_x\theta_x)$ and $m(k)=\mathbb E_\mu f_k$. The generator has diagonal diffusion coefficient $-T\sum k_x^2$ and drift terms $c(k,k') f_{k'}$. Keep separate terms from different bonds. Use the weight
$$
 W(k)=\prod_x w(k_x),\qquad
 (w(0),w(1),w(2),w(3),w(\ge4))=(1,0.9144,0.5417,0.2675,0.1257)
$$
with $w(-u)=w(u)$. Then
$$
 \sum_{k'} |c(k,k')| W(k')\le
 (3.096+3A)\left(\sum_x k_x^2\right) W(k). \tag{6}
$$

Here is the finite certificate. At the ends of an edge in positive direction $a$ write the charges $u,v$ and put $w_{ij}=w(i)w(j)$. The ordinary drift multiplier is $i(u-v)\sin(\theta_y-\theta_x)$ and the active one is $i A [u\,a\cdot p(\theta_x)+v\,a\cdot p(\theta_y)]\sin(\theta_y-\theta_x)$. Thus the weighted absolute coefficients on the pair are bounded by $P+A B$, where
$$
 \begin{aligned}
 P&=\tfrac12|u-v|(w_{u-1,v+1}+w_{u+1,v-1}),\\
 4B&=|u|(w_{u,v+1}+w_{u-2,v+1}+w_{u,v-1}+w_{u+2,v-1})\\
 &\quad+|v|(w_{u-1,v}+w_{u-1,v+2}+w_{u+1,v}+w_{u+1,v-2}).
 \end{aligned}
$$
Divide by $(u^2+v^2)w_{uv}$ when nonzero. Over $|u|,|v|\le31$ the two exact maxima at $A=0,1$ are $129343889/167225472$ and $60941/40000$ by [enumeration](check.py). For $m=\max(|u|,|v|)\ge32$ the larger charge stays on the constant weight tail in all terms. The other weight increases by a factor below eight. The ratios are bounded by $16(1+A)/m$. Interpolate at the two endpoints to get $0.774+0.75A$ and sum over the four edges per site.

Take $\rho=(3.096+3A)/T<1$. At fixed $L$ the supremum of $|m(k)|/W(k)$ is finite since $W(k)\ge0.1257^{L^2}$. Stationarity and (6) bound each nonzero-charge-vector ratio by $\rho$ times the supremum. Hence $|m(k)|\le W(k)$, using $m(0)=1$.

For disjoint supports of $k,l$, write $C(k,l)=m(k+l)-m(k)m(l)$. In stationarity the equation for $C$ has diagonal divisor $T\sum_x(k_x^2+l_x^2)$, and on the right the sum of $c(k,k')C(k',l)$ and $c(l,l')C(k,l')$. Indeed the diffusion product term vanishes on disjoint supports. After division by $W(k)W(l)$, the absolute recursion has row sum at most $\rho$. Stop it at first contact, discarding empty-support pairs whose covariance vanishes. One step can add only one new support site, at distance one from a previous site. At first contact the intersection is a single site and
$$
 |C(k,l)|/(W(k)W(l))\le 1+0.1257^{-2}<128.
$$
This follows from the preceding one-vector bound applied to $k+l$. An uncontacted remainder tends to zero because the normalized covariance is bounded at fixed $L$. Equivalently, bound paths hitting contact by a substochastic walk after factoring out $\rho$ at each step. Contact requires at least the initial separation in steps. Single charges $+1,-1$ have zero individual means by translation and simultaneous spatial and spin quarter-turn symmetry. This proves (2).

## 3. A nonlinear time window

Use real lifts starting at $\varphi$, put $u=\theta-\varphi$ and $P_t=\exp(tD)$ for the linearization
$$
 D=\Delta+A\sum_{j=1,2}p_j(\varphi)(\tau_{e_j}-\tau_{-e_j}).
$$
Here $\tau_a u_x=u_{x+a}$. Work first on a periodic square with side $L=\lceil T^{-3}\rceil$. The single-block time will be $H=c/(Th^2)$. All norm estimates below are uniform in $\varphi,A$. Write $Z$ for the linear Gaussian solution with zero initial condition and the same noises.

**Heat bounds.** The linear semigroup is a Markov convolution. For first and second lattice differences,
$$
 \|\nabla^j P_t\|_{\infty\to\infty}\le C(1+t)^{-j/2},\quad j=1,2, \tag{7}
$$
where the bounds hold for the absolute kernel sums. In each coordinate one jump direction has rate at least one. Factor off a rate-one Poisson walk in that direction. The absolute sum of its successive probability differences is twice its largest point mass by unimodality, hence at most $C(1+t)^{-1/2}$ by Stirling. Convolution and periodization do not increase the sum. Split the time into halves for second differences.

**Gaussian bounds.** At any site and $0\le t\le H$ the linear variance equals
$$
 \mathbb E Z_x(t)^2=\frac T{4\pi}\log(1+t)+O(T),\qquad
 \mathbb E|\nabla Z_x(t)|^2\le C T. \tag{8}
$$
Indeed the covariance is $2T\int_0^t \exp(2s\Delta)\,ds$ since $D$ commutes with its transpose. For the first estimate the infinite-lattice return kernel at time $2s$ is $1/(8\pi s)+O(s^{-2})$ for $s\ge1$. In its Fourier integral, replacing $4\sum_j\sin^2(k_j/2)$ by $|k|^2$ costs at most $C s\int |k|^4 e^{-c' s|k|^2}d^2 k=O(s^{-2})$. Periodic images have negligible integrated weight by the Poisson tail for at least $L$ moves with mean at most $8H$. For the difference variance, divide the squared Fourier difference multiplier by the Laplacian eigenvalue, which bounds the ratio by one with zero contribution from the zero mode.

For a sufficiently large fixed $B$, with failure probability $O(T^{20})$,
$$
 \sup_{t\le H}\|Z(t)\|_\infty\le B\sqrt T\,h,\qquad
 \sup_{t\le H}\|\nabla Z(t)\|_\infty\le B\sqrt{Th}. \tag{9}
$$
Take a time mesh of step $T$ and use (8) at the polynomially many space-time points. On each mesh interval the same bounds with adjusted constants follow by applying the Brownian maximum estimate and Grönwall to the equation and to its differences, since $\|D\|_{\infty\to\infty}\le 8$. This choice can be made before fixing $c\le1$.

**Flux identity.** Write $U=\sup_{s\le t}\|u(s)\|_\infty$, $G=\sup_{s\le t}\|\nabla u(s)\|_\infty$. For $G\le1$, the nonlinear drift after subtracting $D u$ is a sum of discrete divergences with flux bounded by $C(U^2+G^2)$ and an ordinary remainder bounded by $C G^3$. For the reciprocal term the flux is $\sin\delta-\delta$ on each edge. For an edge $x,y=x+e_j$ put $\delta=\theta_y-\theta_x$, and $Q=(\sin,-\cos)$, so $Q'=p$. Its active contributions divided by $A$ are $p_j(\theta_x)\sin\delta$ and $p_j(\theta_y)\sin\delta$ at its two ends. Their half difference is an antisymmetric flux of size $O(\delta^2)$. Their mean is
$$
 (Q_j(\theta_y)-Q_j(\theta_x))\cos^2(\delta/2).
$$
Dropping the cosine squared costs $O(|\delta|^3)$. The remaining difference summed at a site is the centered difference of $Q_j$, whose constant and linear terms give precisely the active linearization. Its Taylor remainder in the flux has size $O(U^2)$. This separates the leading quadratic effect from an ordinary quadratic source.

Duhamel and (7) now yield, in space-time supremum through $t$,
$$
 \begin{aligned}
 \|u-Z\|_\infty&\le C\sqrt{1+t}\,(U^2+G^2)+CtG^3,\\
 \|\nabla(u-Z)\|_\infty&\le C\log(2+t)(U^2+G^2)+C\sqrt{1+t}\,G^3 .
 \end{aligned} \tag{10}
$$
On (9), bootstrap $U\le2B\sqrt T\,h$ and $G\le2B\sqrt{Th}$. The first right side at $H$ is bounded by $C_B(\sqrt c\,\sqrt T\,h+c\sqrt{Th})$ for small $T$. The second is $O_B(T h^3)=o(\sqrt{Th})$. Choose $c>0$ small and then $T$ small. Continuity gives strict improvement up to $H$.

**One-point accuracy.** Let $\mathcal E$ denote (9). For the flux term $O(U^2)$ the pointwise bound actually uses only the squared angle deviations at a bounded number of nearby sites. Put $X=\sup_{x,t\le H}\|\mathbf1_{\mathcal E}u_x(t)\|_{L^4}$. Bounding one factor by the bootstrap and applying the absolute kernel estimates gives
$$
 X\le C\sqrt{Th}+C_B\sqrt{1+H}\,(\sqrt T\,h X+Th)+C_B H(Th)^{3/2}.
$$
After decreasing $c$ if necessary, $X\le C_B\sqrt{Th}$. Reapply the same convolution bound in $L^2$, using $X^2$ for the squared angle term. Thus
$$
 \sup_{x,t\le H}\|\mathbf1_{\mathcal E}(u_x(t)-Z_x(t))\|_{L^2}
 \le C_B\left(\sqrt{1+H}\,Th+H(Th)^{3/2}\right)=O(\sqrt T).
$$
Off $\mathcal E$, the pointwise real displacement is bounded by $4H+\sqrt{2T}|W_x(t)|$ since the drift is bounded by four. Cauchy–Schwarz and Gaussian moments make its exceptional second moment negligible, as also for $Z$. Consequently the standard deviations of $u_x(t)$ and $Z_x(t)$ differ by $O(\sqrt T)$, and $\operatorname{Var}u_x(t)\sim (T/4\pi)\log t$ in (3). For an independent copy $u'$ use $1-|\mathbb E e^{iu}|^2=\mathbb E(1-\cos(u-u'))$. On the two good events the quadratic approximation has vanishing relative error, and the other events have negligible contribution both to the variance and to the bounded expectation. This proves (3) on the growing torus.

## 4. Concatenation by local comparison

While all lifted angles lie in $[\varphi-1/2,\varphi+1/2]$ the off-diagonal drift derivatives are nonnegative because the kernel is nonnegative and every angle difference has positive cosine. Solutions driven by identical noises preserve componentwise order while in this interval. This follows by subtracting the noises and applying the cooperative ODE comparison on the interval, or by bounding the sum of squared positive parts of the differences using the off-diagonal signs.

Write $a=2B\sqrt T\,h$ and divide $[0,s_T]$ into at most $N=\lceil s_T/H\rceil$ blocks. On block $j=1,\dots,N$ run two comparison solutions driven by the actual noises, started uniformly at $\varphi\pm(j-1)a$. With probability $1-O(NT^{20})$ every comparison path remains within $a$ of its own initial angle, by the one-block estimate. Since $Na=o(1)$ by hypothesis, all are strictly in the comparison interval. The actual path is trapped between them by induction up to its possible first exit, which the bounds preclude. Thus its maximal deviation is at most $Na$ on this event.

Finally, couple the torus and the infinite system with identical noises in a centered square of radius $\lfloor L/3\rfloor$. Their real differences at the boundary are bounded by $8t$. In the interior the integrated differences obey a nearest-neighbor Lipschitz bound including the site itself, with a fixed sum of coefficients $C$. Iterating $m=\lfloor L/3\rfloor$ times bounds the discrepancy at the center through time $s$ by $8s(Cs)^m/m!$, smaller than every power of $T$ for $s\le H+s_T$. This transfers (3) and (4) to infinite volume. The comparison cost grows linearly in the number of blocks. This argument gives no exponential-time estimate.

## Reproduction

Run `python -B -I -X utf8 check.py` in this directory. The [standard-library checks](check.py) test both flux contributions on rational unit vectors and certify the finite charge inequalities by exact enumeration. [Output](check_output.txt) · [Research log](log.md). The probabilistic limits use the analytic estimates above.
