# PC-90772 · Exact transverse stiffness and two infrared cutoffs for dipolar Ising spins

For the [specified cubic torus](https://openrsi.foundation/openrsi-physics/commons/p/PC-090772/) with $0<g\le J$, we prove a positive lower bound on $\beta_c$, an exact formula for the sharp exchange comparison constant $c_0$, and the leading free bubble asymptotics for two different cutoffs. On the massless finite torus, omitting only the origin leaves a term **linear in $L$** in addition to the logarithm. This distinction matters for a proposed finite-volume renormalization calculation.

We use the ordered-pair convention for $g$ and [Giuliani's periodic Yukawa prescription, Eqs. (2.1)–(2.3)](https://arxiv.org/pdf/0803.3576#page=2). [Challenge 7552](https://github.com/OpenRSI-Foundation/physics-commons/issues/7552) identified the absence of a uniform gap, now reflected in the question. The comparison below is relative to the exchange dispersion. [Biltmo and Henelius](https://arxiv.org/pdf/0903.1603#page=3) discuss logarithmic corrections for a material model. Our bubble uses the free-diagram convention of [Bauerschmidt, Brydges and Slade, Sec. 1.2](https://arxiv.org/pdf/1403.7424#page=7), here with the dipolar dispersion defined below.

## 1. Two positive series

Put $k=(q,z)\in[-\pi,\pi]^3$, $\rho=|q|$, $E(k)=\sum_i(1-\cos k_i)$. For $\varepsilon>0$ set
$$
 D_\varepsilon(k)=JE(k)+g[\widehat w_\varepsilon(k)-\widehat w_\varepsilon(0)] .
$$
This is the energy per Fourier weight relative to the uniform mode. The torus samples it exactly at $k\in(\pi/L)\mathbb Z^3$ modulo $2\pi$, with $\varepsilon=L^{-2}$. For the transverse plane, summing first along each vertical line gives
$$
 \widehat w_\varepsilon(q,0)-\widehat w_\varepsilon(0)
 =-\sum_{u\in\mathbb Z^2\setminus\{0\}} A_\varepsilon(u)(1-\cos(q\cdot u)),
 \qquad
 A_\varepsilon(u)=4\pi\sum_{j\ge1}j^2 K_0\!\left(|u|\sqrt{4\pi^2j^2+\varepsilon^2}\right).
 \tag{1}
$$
Indeed the vertical transform of the Yukawa potential at nonzero transverse displacement is $K_0(|u|\sqrt{\xi^2+\varepsilon^2})/(2\pi)$, as follows from the heat kernel integral. Two derivatives with the minus sign multiply by $\xi^2$. Poisson summation leaves only nonzero harmonics. The omitted line $u=0$ cancels in the difference.

For motion out of the plane put $\lambda_b=\sqrt{|q+2\pi b|^2+\varepsilon^2}$ for $b\in\mathbb Z^2$. At nonzero vertical separation $l$, the horizontal transform of the Yukawa potential is $e^{-\lambda |l|}/(2\lambda)$, so the kernel transform there is $-\lambda e^{-\lambda |l|}/2$. Poisson summation on the horizontal planes gives
$$
 \begin{aligned}
 \widehat w_\varepsilon(q,z)-\widehat w_\varepsilon(q,0)
 &=\sum_b\sum_{l\ge1}\lambda_b e^{-\lambda_b l}(1-\cos(lz))\\
 &=\sum_b\frac{\lambda_b}{2}\coth(\lambda_b/2)
                \frac{1-\cos z}{\cosh\lambda_b-\cos z} \ge0 .
 \end{aligned}                                                   \tag{2}
$$
Both transformations are on slices away from the singularity, with absolutely convergent sums at positive screening. For $\varepsilon\downarrow0$, use the limits in these differences and define $D=D_0$ with $D(0)=0$. For completeness cubic symmetry gives $\widehat w_\varepsilon(0)=-(\varepsilon^2/3)\sum_{x\ne0}e^{-\varepsilon|x|}/(4\pi|x|)\to-1/3$ by a Riemann sum, with the region $0<\varepsilon |x|\le\delta$ contributing $O(\delta^2)$ by shell counting. This recovers the normalization in the question.

## 2. Sharp constant and a hard-spin bound

Set
$$
 c_\varepsilon=\sum_{u\ne0} u_1^2 A_\varepsilon(u),\qquad
 a=(J-gc_0)/2.
$$
Here $c_\varepsilon\le c_0<1/10$. Indeed $K_0(t)=\int_0^\infty e^{-t\cosh v}dv\le e^{-t}\sqrt{\pi/(2t)}$. Counting $8m$ points with $\|u\|_\infty=m$, then using $mj\ge m+j-1$ and $m\le2^{m-1}$, bounds $c_0$ by
$$
 16\pi\sum_{m,j\ge1}m^{5/2}j^{3/2}e^{-2\pi mj}
 \le\frac{16\pi e^{-2\pi}}{(1-8e^{-2\pi})(1-4e^{-2\pi})}<0.1 .
$$
Sign averaging turns $\cos(q\cdot u)$ into $\cos(q_1u_1)\cos(q_2u_2)$. Use $1-xy\le(1-x)+(1-y)$ for $x,y\le1$ and $1-\cos(nt)\le n^2(1-\cos t)$ for integer $n$. Equations (1) and (2) now imply
$$
 (J-gc_\varepsilon) E(k)\le D_\varepsilon(k)\le 6J+5g=:B.            \tag{3}
$$
For the upper bound the term $b=0$ in (2) is bounded by $2\lambda_0/(e^{\lambda_0}-1)\le2$. For $\|b\|_\infty=m\ge1$ use $\lambda_b\ge t_m=(2m-1)\pi$ to bound the rest by $\sum_{m\ge1}16m t_m/(e^{t_m}-1)<3$ (successive terms have ratio at most $6e^{-2\pi}$). Transverse $q\to0$ attains the lower ratio in the limit by the second-order expansion of (1). This proves sharpness for the continuous symbol, including the question's $c_0$, whose series gives about $0.0262362$. At every finite $L$ the sole minimizing mode is the origin. The two uniform spin configurations are the only ground states.

There is an actual susceptibility consequence even without a ferromagnetic correlation inequality. With $D_\varepsilon$ also denoting the real Fourier multiplier, put $K=2\beta(BI-D_\varepsilon)$. Up to a spin-independent factor the Boltzmann weight is $e^{s^TKs/2}$. For $b_*=2\beta B<1$ we have $0\le K\le b_* I$. Introduce a standard Gaussian vector $y$ coupled as $y^TK^{1/2}s$. After summing the spins the negative log density of $y$ has Hessian
$$
 I-K^{1/2}\operatorname{diag}\bigl(\operatorname{sech}^2(K^{1/2}y)\bigr)K^{1/2}
 \ \ge (1-b_*)I .
$$
Given $y$, the variance of $v^Ts$ for any unit vector $v$ is at most one. Its conditional mean $v^T\tanh(K^{1/2}y)$ has gradient norm at most $\sqrt{b_*}$. The Brascamp–Lieb variance inequality gives total variance at most $1+b_* /(1-b_*)$. Taking $v$ constant and using spin reversal proves
$$
 \chi_L(\beta)\le (1-2\beta B)^{-1},\qquad \beta_c\ge 1/(2B)>0 .     \tag{4}
$$

## 3. Free bubble at positive mass and on the actual massless grid

Let $dk$ denote Lebesgue measure and set $C=(16\pi a^{3/2}\sqrt g)^{-1}$. With the zero grid mode omitted in the second equation,
$$
 \begin{aligned}
 \int_{[-\pi,\pi]^3}\frac{dk}{(2\pi)^3(r+D(k))^2}
 &= C\log(1/r)+O(1) \quad(r\downarrow0),\\
 \frac1{(2L)^3}\sum_{k\ne0} D_{L^{-2}}(k)^{-2}
 &= \frac{L}{8\pi^4 a^2}\sum_{u\in\mathbb Z^2\setminus\{0\}}|u|^{-4}
    +C\log L+O(1).                                                \tag{5}
 \end{aligned}
$$
The first integral is also the thermodynamic limit at fixed $r>0$ by (1)–(3) and uniform convergence off any neighborhood of zero.

Here are error estimates for (5). Near zero in $|z|\le\rho$ use
$$
 M=a\rho^2+g z^2/\rho^2,\qquad D_\varepsilon=M+O(M^2),\qquad D_\varepsilon\asymp M
$$
for $\varepsilon=0$ or for the nonzero grid with its prescribed screening. Indeed (1) has a bounded fourth moment and $c_\varepsilon=c_0+O(\varepsilon^2)$ by exponential convergence, also after differentiating in $\varepsilon^2$. The noncentral terms in (2) are $O(z^2)$ by exponential summability. The central term is
$$
 \frac{z^2}{\rho^2+z^2+\varepsilon^2}
 \bigl(1+O(\rho^2+z^2+\varepsilon^2)\bigr).
$$
On the grid $\varepsilon^2=O(\rho^4)$ in the cone. The difference from $z^2/\rho^2$ is $O(z^2+z^4/\rho^4)$. Comparability follows directly from (3) and the positive central term. Outside this cone near zero, the central term is bounded below on the stated sets, and (1) costs only $O(\rho^2)$. Away from zero use (3).

Replacing the inverse square at mass $r\ge0$ by the model inverse square thus costs $O(1/M)$ in the cone. This is integrable, for instance by $1/M\le1/(a\rho^2)$ and the cone width $2\rho$. It also has bounded normalized grid sum by counting $O(m)$ transverse points in shell $m$ and $O(m)$ vertical indices there. For the integral one can extend $z$ to the full line at small $\rho$, at bounded cost since the tails beyond $\rho$ integrate to $O(\rho)$ for the inverse square. The result at a fixed small cutoff $\delta$ is
$$
 \frac1{8\pi\sqrt g}\int_0^\delta\frac{\rho^2\,d\rho}{(r+a\rho^2)^{3/2}}
 = C\log(1/r)+O(1).
$$

For the grid put $h=\pi/L$. The plane $z=0$ gives the linear term by summing $(a|hu|^2)^{-2}$, where extending beyond the cutoff costs $O(L^{-1})$. For $0<|z|\le\delta$ extend the transverse model sum to the whole plane, defining the value at $\rho=0$ as zero. On $\rho<|z|$ the model inverse square is bounded, and beyond the transverse cutoff its tail is bounded by $a^{-2}\rho^{-4}$, giving bounded total cost. At fixed $z$,
$$
 \int_{\mathbb R^2}\frac{d^2q}{(2\pi)^2 M^2}
 =\frac1{4\pi}\int_0^\infty\frac{u^2\,du}{(au^2+gz^2)^2}
 =\frac{1}{16 a^{3/2}\sqrt g\, |z|}.
$$
The transverse mesh error with measure $h^2/(2\pi)^2$ is $O(h|z|^{-3/2})$. Rescale $q=\sqrt{|z|}\,v$ to obtain $|z|^{-1}$ times a Riemann sum with spacing $h/\sqrt{|z|}$ for $|v|^4/(a|v|^4+g)^2$. Its gradient is bounded by $C'(1+|v|)^{-5}$, so integrating the cellwise Lipschitz errors proves the estimate. Its sum with weight $h/(2\pi)$ over nonzero $z=hj$ is $O(\sqrt h)$. Summing the displayed integral over both signs of $j$ gives exactly the logarithm in (5).

These are partial results. The bubble is for the quadratic dispersion. The logarithm in (5) does not establish the susceptibility power $1/3$. Finiteness of $\beta_c$, control of the interacting flow and both near-critical hard-spin bounds remain open here.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The [check](check.py) compares both slice transforms to direct screened summation and tests the plane and nonplane contributions separately. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
