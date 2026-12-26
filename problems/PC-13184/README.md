# PC-13184 · Brownian bridges with thermally meandering SOS steps

[The degenerate-slope problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013184/) concerns fixed positive temperature. The following partial theorem locates a window in which the full SOS surface retains a one-dimensional limit despite a nonvanishing abundance of step meanders. It also computes their first effect on the variance. The distinction between zero and nonzero second slope is discussed in [Laslier and Lubetzky, Sec. 1.3](https://arxiv.org/pdf/2409.08745#page=14) and for the [Ising interface](https://arxiv.org/pdf/2611.16943#page=12).

**Theorem in a joint limit.** Root at $(0,0)$, take $\Theta=\Theta_1$ with $\Theta/n\to\theta>0$, $\Theta_2=0$, and use the SOS energy in the question. Suppose
$$
 z_n=e^{-\beta_n},\qquad nz_n\longrightarrow\lambda\in[0,\infty).
$$
On the unit square with linear interpolation in each coordinate,
$$
 \frac{h(i,j)+i\Theta/n}{\sqrt n}
 \ \Longrightarrow\ \sigma(\theta,\lambda)\,B(i/n)
$$
in the uniform topology, with $B$ a standard Brownian bridge. At $i/n\to t$ the variance divided by $n$ converges to $\sigma^2 t(1-t)$, uniformly over the choice of the vertical index. The coefficient is strictly positive, with
$$
 \sigma^2(\theta,\lambda)
 =\theta(1+\theta)-\frac{2\theta^2}{1+\theta}\lambda^2+O_\theta(\lambda^4)
 \qquad(\lambda\downarrow0).                                      \tag{1}
$$
For every $\lambda>0$ a positive fraction of columns have nonconstant heights in the vertical direction with probability tending to one. Thus the result goes beyond conditioning on a ground state. We give the proof and a transfer formula valid for arbitrary finite $\lambda$.

## 1. An exact column decomposition

Write $h(i,j)=H_i+w_i(j)$, $H_i=h(i,0)$, $w_i(0)=w_i(n)=0$ and $d_i=H_i-H_{i+1}$. Columns are cyclic for $w$, while $\sum_i d_i=\Theta$. Given all $w,d$ there is just one rooted height profile. With $z=z_n$, let $\nu_n$ denote the probability on single-column integer bridges proportional to $z^{\sum_j|\Delta w(j)|}$. Put
$$
 M(w,v)=\max_{0\le j<n}(v(j)-w(j))\ge0,\qquad
 A_d(w,v)=\sum_{j=0}^{n-1}(v(j)-w(j)-d)_+ .
$$
Since the sum of horizontal descents is $n\Theta$, the residual horizontal weight after extracting $z^{n\Theta}$ is $\prod_i z^{2A_{d_i}(w_i,w_{i+1})}$. In particular the exact transfer kernel for a real fugacity $0<s<1$, $s>z^2$, on $L^2(\nu_n)$ is
$$
 T_n(s;w,v)=\sum_{d\in\mathbb Z}s^d z^{2A_d(w,v)}
 =\frac{s^{M(w,v)}}{1-s}+E_n(s;w,v),\qquad
 |E_n|\le |s|^{M(w,v)}\frac{z^2}{|s|-z^2}.                      \tag{2}
$$
The bound holds also for complex $s$ in that annulus, since $A_{M-k}\ge k$ for $k\ge1$. The trace of the $n$th power normalizes a cyclic ensemble with unrestricted total descent. Conditioning on total descent $\Theta$ cancels the fugacity and gives the exact SOS law. This keeps all horizontal backsteps in the calculation.

## 2. Limiting transfer and the winding parameter

The limiting $\nu_\lambda$ is the law of the difference of independent Poisson counting processes of rates $\lambda$ on $[0,1]$, conditioned on equality at time one. For $\lambda=0$ it is a point mass. Indeed before conditioning the increments for $\nu_n$ have probabilities $(1-z)z^{|k|}/(1+z)$ at $k\in\mathbb Z$. The chance of any jump larger than one vanishes. The two unit-jump counts converge to independent Poisson variables and, given the counts, the ordered positions converge to ordered uniform locations. The conditioning event has probability bounded away from zero, as is already seen by requiring all increments zero. Total variation of a single path (sum of absolute increments) has uniformly bounded exponential moments of every fixed order for sufficiently large $n$ by the same unconditioned calculation.

Define the compact operator on $L^2(\nu_\lambda)$ with kernel
$$
 T(s;w,v)=s^{M(w,v)}/(1-s)
$$
using the continuous-time maximum. The finite and limiting operators can be realized on one probability space. Couple the counts to be eventually equal almost surely, and the ordered jump times to converge, using the convergence above (or a Skorokhod representation of the finite lists). In this coupling one may discard jumps of size above one only on events of vanishing probability. Equivalently couple the full signed lists, which converge to unit-jump lists. For two independent copies the limiting jump times have no coincidences across paths, hence the maximum difference is eventually the same. Lifting kernels to this common space preserves nonzero spectra and cyclic integrals, since the lift acts through conditional expectation onto the path. By (2) and dominated convergence, $T_n\to T$ in Hilbert–Schmidt norm locally uniformly for $0<|s|<1$, also with derivatives by analyticity.

At positive real $s$ the kernels are strictly positive. The compact positive-operator Perron theorem gives a simple leading eigenvalue $r_n(s)$ or $r(s)$ strictly separated in modulus. Put
$$
 P_n(\alpha)=\log r_n(e^\alpha),\qquad P(\alpha)=\log r(e^\alpha).
$$
The functions and derivatives converge locally near each real $\alpha<0$ by the contour formula for a simple isolated eigenvalue. In particular
$$
 P(\alpha)=-\log(1-e^\alpha)+\log r_U(e^\alpha),\qquad U(s;w,v)=s^{M(w,v)} .
$$
The second term is nondecreasing and convex in $\alpha$ by Hölder applied to the cyclic integrals of $U$ followed by taking log per column. As $s\downarrow0$, it is trapped between $\log\nu_\lambda(\{0\})$ and zero by keeping all columns zero and by the bound $U\le1$. Its derivative thus tends to zero at the left endpoint. It follows that $P'$ increases from zero to infinity and $P''\ge s/(1-s)^2$. Choose the unique $\alpha$ with $P'(\alpha)=\theta$. Then
$$
 \sigma^2=P''(\alpha),\qquad P_n'(\alpha_n)=\Theta/n,\qquad \alpha_n\to\alpha .
$$
A nearby real root $\alpha_n$ exists for all large $n$ by the derivative convergence. Write $s_n=e^{\alpha_n}$ below. An eigenvalue $r_n$ written without an argument denotes its value at $s_n$.

## 3. Conditioning a cyclic chain

We include details to control a triangular array whose column space changes with $n$. Let $S_k=\sum_{i<k}d_i$, starting at column zero. The unrestricted characteristic function for the full sum is $\operatorname{Tr}T_n(s_n e^{it})^n/\operatorname{Tr}T_n(s_n)^n$. The denominator is $r_n^n(1+O(\eta^n))$ for some $\eta<1$. The same spectral approximation holds near $t=0$ with the complex leading eigenvalue (an additive $O(r_n^n\eta^n)$ error). Indeed the remaining spectral radius divided by $r_n$ is uniformly smaller than one, by norm convergence and continuity of the separating contour. Powers of that remainder have uniform exponential bounds by the resolvent integral, and two factors with bounded Hilbert–Schmidt norms control traces. The estimates persist in a small complex neighborhood. Taylor expansion yields
$$
 P_n(\alpha_n+it)-P_n(\alpha_n)
 =it\Theta/n-\tfrac12 t^2 P_n''(\alpha_n)+O(|t|^3).
$$
Away from zero on $[-\pi,\pi]$, (2) bounds the absolute kernel by $c\,T_n(s_n)$ with $c<1$ uniform on each closed region excluding zero. This uses $(1-s_n)/|1-s_n e^{it}|<1$ and the relative error $O(z^2)$ there. Fourier inversion with $t=u/\sqrt n$, the Gaussian bound from the Taylor expansion, and this strict contraction give
$$
 \Pr(S_n=\Theta)\sim(2\pi n\sigma^2)^{-1/2}.                      \tag{3}
$$

For consecutive blocks of positive limiting length fractions $b_j$ summing to one, insert phases $t+x_j/\sqrt n$ in the respective kernel powers inside the trace and center each block by its length times $\Theta/n$. Fourier inversion for the same total now has, after rescaling, the integrand
$$
 \exp\left[-\frac{\sigma^2}{2}\sum_j b_j(u+x_j)^2\right].
$$
Indeed the product of the simple eigenprojections has trace tending to one since all approach the same rank-one projection. The remainder estimates apply to each long block, and the modulus of the leading integrand is dominated by $C_x e^{-c'u^2}$ near zero. Outside that region use the pointwise contraction for every block. Dividing the integral by its value at $x=0$ gives the Gaussian characteristic function with covariance $\sigma^2(\operatorname{diag} b-bb^T)$. The sign change from descent to height preserves this law.

For tightness, with $1\le k\le n/2$ and small real $u$, Fourier inversion also gives
$$
 \mathbb E[e^{u(S_k-k\Theta/n)}\mid S_n=\Theta]\le C e^{C k u^2}.
 \tag{4}
$$
To verify it, split the trace into powers of lengths $k,n-k$. The first has Hilbert–Schmidt norm at most $C r_n(s_n e^u)^k$ by pointwise domination by the real kernel and the uniform spectral estimate. The second has norm bounded by $C r_n^{n-k}(e^{-c'(n-k)t^2}+\eta^{n-k})$ on $[-\pi,\pi]$, using the same two regions as above. Bound the trace by the product of norms. The phase integral costs $O(n^{-1/2})$, canceled by (3), and the linear term in the first log eigenvalue cancels by centering. Taking $u=\pm c''/\sqrt k$ proves a fourth centered moment bound $Ck^2$. By cyclic invariance this controls every short interval, and complements cover the rest. Linear interpolation gives tightness by the fourth moment criterion and uniform integrability of squared rescaled heights.

Finally the unrestricted marginal of a column is bounded by $C\nu_n$ since the diagonal of $T_n^n$ is bounded by $Cr_n^{n-2}$ using bounded first and last kernels and the operator norm estimate for the intervening power. Equation (3), a union bound and exponential path moments imply
$$
 \Pr\!\left(\max_i\sum_j|\Delta w_i(j)|>v\mid S_n=\Theta\right)
 \le C n^{3/2}e^{-v}.
$$
The maximum is $O(\log n)$ in every fixed positive moment norm. This gives the uniform field and variance claims. To see the abundance of nonconstant columns for $\lambda>0$, multiply each kernel row by $\exp(-b\,1_{\{w\ne0\}})$ for fixed $b>0$. The limiting leading eigenvalue strictly decreases by positivity of both Perron vectors and positive mass of nonzero paths. Its trace ratio is therefore exponentially small, even after the polynomial conditioning cost. Markov's inequality excludes a sufficiently small fraction of nonzero columns.

## 4. Small activity expansion

Under $\nu_\lambda$ the zero path has mass $p_0=1-\lambda^2+O(\lambda^4)$ and paths with one up and one down jump have mass $\lambda^2+O(\lambda^4)$. For the latter $M(0,w)+M(w,0)=1$. Split $U$ into the zero atom and its complement. On the complement its block has norm $O(\lambda^2)$ and each cross block has norm $O(\lambda)$. The Schur complement at the eigenvalue near one gives
$$
 r_U=p_0+\frac{p_0}{r_U}\int_{w\ne0}s^{M(0,w)+M(w,0)}\,d\nu_\lambda(w)
 +O(\lambda^4)=1+(s-1)\lambda^2+O(\lambda^4).
$$
All bounds hold in a small complex neighborhood of $s_0=\theta/(1+\theta)$, so the expansion can be differentiated. Solving $\theta=s/(1-s)+s\lambda^2+O(\lambda^4)$ gives $s=s_0-s_0(1-s_0)^2\lambda^2+O(\lambda^4)$. Substitution into $P''=s/(1-s)^2+s\lambda^2+O(\lambda^4)$ proves (1).

At fixed finite $\beta$, $nz_n$ diverges, and the uniform path estimates and spectral gap here need not survive. The fixed-temperature SOS scale and the bubble-erased Ising interface remain unresolved. Run `python -B -I -X utf8 check.py` with NumPy. The [check](check.py) compares direct height sums and cyclic extraction, and independently tests the small-activity coefficient. [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
