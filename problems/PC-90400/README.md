# Kinetic and uniform ladder patterns are exponentially distinguishable at every interior jam density

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90400](https://openrsi.foundation/openrsi-physics/commons/p/PC-090400/) · Research extension · Not independently refereed

[Zhang and Cui, #3432](https://github.com/OpenRSI-Foundation/physics-commons/issues/3432) derive the run weights and [Titov, #3546](https://github.com/OpenRSI-Foundation/physics-commons/issues/3546) resolves the sharp curvature question for layer averages. Here we keep the count **fixed** and compare the laws of labelled patterns within the layer. See also the [ladder RSA setting](https://arxiv.org/abs/2312.02747).

Let $h/n\to\rho\in(0,1/2)$ through feasible hole counts on the open two-row ladder. Write $U$ for the uniform law on jammed patterns with this count and $P$ for the random greedy kinetic law conditioned on that same count. A static activity depending only on total occupancy also gives $U$ when conditioned. In nats,
$$
 -n^{-1}\log(1-\|P-U\|_{\rm TV})\ \longrightarrow\
 \max_{0\le s\le1}\{(1-s)f(0)+sf(1)-f(s)\}>0 .
$$
The formula below for $f$ uses only one run. Neither law is approximated by unconditioned independent runs.

## Run series

A pattern has $h+1$ positive run lengths summing to $n-h$, with either first row and thereafter alternating particle rows across all occupied columns. Give each site an independent uniform priority, highest first. A specified maximal independent set is the result precisely when each outsider has a higher-priority selected neighbor, by following the priority order. After conditioning on selected priorities, the outsider tests are independent. In a hole the two test probabilities multiply to the product of the flanking priorities. The weights thus factor over runs, as in [the proposal proof](https://github.com/DelicateNorman/ladder-jamming-curvature/blob/50c1d54a8bff85803b63ee41d316a07d04c00622/proof.md). Define
$$
 W_j^{ab}=\int_{[0,1]^j} x_1^a x_j^b
 \prod_{i=1}^j\max(x_{i-1},x_i,x_{i+1})\,dx,\qquad x_0=x_{j+1}=0 .
$$
Write $w_j=W_j^{11}$ for an interior run, $e_j=W_j^{01}$ for either end by reflection. Let $W$ be the resulting full pattern probability before count conditioning. For $s\in[0,1]$ put
$$
 S_s(z)=\sum_{j\ge1}w_j^s z^j,\quad E_s(z)=\sum_{j\ge1}e_j^s z^j,\quad
 Z_s=\sum_{\text{layer}}W^s=2[z^{n-h}] E_s(z)^2 S_s(z)^{h-1}.
$$

The run weights satisfy
$$
 w_jw_k\le w_{j+k}\le9w_jw_k,\qquad w_j\le e_j\le 2w_j.
$$
For the lower product bound, joining the runs drops two seam factors and can only increase the maxima. For the upper bound, replace both seam maxima of the joined integrand by 1. The result factors. On each side restoring its own maximum and missing flag costs at most a factor three, since the two factors together dominate the square of that endpoint priority and the remaining integrand is increasing. Positive association for independent uniforms gives the comparison, including singleton runs. Restoring a single flag similarly costs at most two. Superadditivity of $\log w_j$ and subadditivity of $\log(9w_j)$ now give some $\gamma\in(0,1]$ with $\gamma^j/9\le w_j\le\gamma^j$.

## Thermodynamic tilt and strictness

Let $z_s\in(0,\gamma^{-s})$ solve
$$
 z_s S'_s(z_s)/S_s(z_s)=(1-\rho)/\rho .
$$
The left side starts at one, has positive derivative in $\log z$ equal to the variance of $J$ under $\Pr(J=j)=w_j^s z^j/S_s(z)$, and diverges at the radius by the geometric comparison. Set
$$
 f(s)=\rho\log S_s(z_s)-(1-\rho)\log z_s .
$$
Then $n^{-1}\log Z_s\to f(s)$. For the upper bound evaluate the positive series at $z_s$. For the lower bound fix both end lengths at 1 and tilt the $h-1$ interior runs to mean $(n-h-2)/(h-1)$. The required tilt converges to $z_s$. Their sum hits its integer mean with probability asymptotic to $1/\sqrt{2\pi(h-1)\operatorname{Var}(J)}$. To see uniformity, the tilts eventually lie in a compact subinterval of convergence, hence have a uniform third-moment bound, positive variance bounded away from zero and masses at 1 and 2 bounded below. Fourier inversion away from zero is exponentially small by those two masses. Near zero the centered characteristic functions have quadratic term $-\operatorname{Var}(J)u^2/2$ with uniformly bounded cubic error and a Gaussian envelope after rescaling by $\sqrt{h-1}$. This proves the asserted local estimate and suffices for the rate.

Termwise differentiation is justified locally by the geometric bounds, also across $s=0,1$. At the limiting tilt, with $L=\log w_J$,
$$
 f''(s)=\rho\left(\operatorname{Var}(L)-\frac{\operatorname{Cov}(L,J)^2}{\operatorname{Var}(J)}\right)>0 .
$$
This follows by differentiating the fixed mean to eliminate $(\log z_s)'$. Strictness follows from $w_1=1/4,w_2=1/6,w_3=1/8$ by elementary integration, so $L$ is not affine in $J$.

## Exact overlap exponent

Let $X=\log(P/U)$ on the layer. The log moment generating function under $U$, divided by $n$, tends to $g(s)=f(s)-(1-s)f(0)-sf(1)$ by the identity $\sum U^{1-s}P^s=Z_s/(Z_0^{1-s}Z_1^s)$. There is a unique interior minimizer $s_*$ with $g'(s_*)=0$. The overlap $\sum\min(P,U)$ is bounded above by this moment at $s_*$. Under the normalized tilted law proportional to $U^{1-s_*}P^{s_*}$, exponential Markov bounds at $s_*\pm\eta$ show $|X|\le n\epsilon$ with probability tending to one for any $\epsilon>0$. Indeed, $g(s_*\pm\eta)-g(s_*)=o(\eta)$. On that event $\min(P,U)\ge e^{-n\epsilon}U^{1-s_*}P^{s_*}$. Taking logs and sending $\epsilon$ to zero proves the matching exponent. No endpoint-density claim is made.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The script independently enumerates random greedy outcomes through length nine, checks the run weights and prints truncated-series diagnostics. The numerical rates are not certified bounds. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
