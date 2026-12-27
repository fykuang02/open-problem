# PC-12948 · A quadratic growth alternative and a uniform hard-sphere scattering rate

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012948/). **Partial result.** Use ordinary surface area measure on the full sphere and kernel $|(v-w)\cdot n|$ with no extra prefactor. Write $A(t)=\|f^\#(t)\|_M$ for a nonnegative global mild solution as in the question. Either

* $A$ is bounded and $f^\#(t)$ has a limit in the **global** Gaussian norm with error $O((1+t^2)^{-1})$, or
* $\displaystyle \liminf_{t\to\infty}\frac{A(t)}{1+t^2}\ge\frac1{8\pi^3}$.

Thus even a sequence of times with subquadratic growth excludes an unbounded forward solution. The proof does not determine whether the second alternative occurs. The constant for the integrated collision frequency below is asymptotically sharp. Optimality of the threshold for solutions is not claimed.

The setting comes from [Moini's scattering problem](https://link.springer.com/article/10.1007/s00023-026-01780-2), see also [Moini's earlier framework](https://arxiv.org/abs/2010.06092). The question describes scattering on bounded position sets. The uniform tail estimate here includes characteristics with arbitrarily large position and velocity. The comparison argument avoids any continuity assumption in the Gaussian norm.

## 1. Sharp integrated frequency

At physical position $X$ let $G_t(X,v)=\exp(-|X-tv|^2-|v|^2)$ and $G=G_0$. Elastic conservation of momentum and energy implies $G_t(X,v')G_t(X,w')=G_t(X,v)G_t(X,w)$ for the collision pair. Thus for either gain or loss on $G_t,G_t$ the transported integrand divided by $G(x,v)$ is
$$
 B(t,x,v)=2\pi\int_{\mathbb R^3}|v-w|e^{-|w|^2-|x+t(v-w)|^2}\,dw .
$$
Put $K(T)=\sup_{x,v}\int_T^\infty B(t,x,v)\,dt$. I claim
$$
 \frac{2\pi^3}{1+T^2}\le K(T)
 \le \frac{2\pi^3}{1+T^2}
 \left[1+\frac{1+2/\sqrt\pi}{\sqrt\pi}\left(\frac\pi2-\arctan T\right)\right],\qquad T\ge0.
$$

Set $\theta=\arctan t$, $y=x\cos\theta+v\sin\theta$, $z=v\cos\theta-x\sin\theta$. Completing the square in $w$ gives
$$
 B\,dt=2\pi^{5/2}\cos^2\theta\ e^{-|y|^2}J(z)\,d\theta,\qquad
 J(z)=\pi^{-3/2}\int e^{-|u|^2}|z-u|\,du .
$$
In particular $|z|\le J(z)\le |z|+2/\sqrt\pi$. By diagonalizing the two-column Gram matrix, a phase shift $\varphi=\theta-\theta_0$ gives $|y|^2=a^2+b^2\sin^2\varphi$ and $|z|^2=a^2+b^2\cos^2\varphi$ with $a,b\ge0$. Use $|z|\le a+b|\cos\varphi|$. The term $ae^{-a^2}$ costs at most one per unit angle. The integral of
$$
 b|\cos\varphi| e^{-b^2\sin^2\varphi}
$$
over an interval of length at most $\pi$ is at most $\sqrt\pi$ by periodicity and substitution on $[-\pi/2,\pi/2]$. Since $\cos^2\theta\le(1+T^2)^{-1}$ on the integration interval, this proves the upper estimate.

For the lower bound take collinear $x,v$ giving $y=b\sin(\theta-\theta_0)e_1$ for $\theta_0$ strictly between $\arctan T$ and $\pi/2$. Use $J(z)\ge |z|$ and substitute $u=b\sin(\theta-\theta_0)$. As $b\to\infty$ the lower integral tends to $2\pi^3\cos^2\theta_0$ by dominated convergence. Move $\theta_0$ down to $\arctan T$.

## 2. Comparison starting at a late time

Suppose $4A(T)K(T)\le1$ and put $b=2A(T)$. The trial function $bG_t$ is an integrated supersolution for the gain term starting at time $T$, since $A(T)+b^2K(T)\le b$. We show $f\le bG_t$ for all future times. The scalar quadratic inequality for the supremum alone would allow a jump to its upper branch.

On any bounded interval $[T,S]$, take $C_0$ with $0\le f\le C_0 G_t$ and $b\le C_0$. Let $h=(f-bG_t)_+$. Subtract the integrated supersolution from the mild equation and drop loss. The product difference in gain is bounded above by
$$
 C_0\,[h(X,v')G_t(X,w')+G_t(X,v')h(X,w')] .
$$
Here and below the time argument of $h$ is understood. If $h^\#(s)\le H(s)G^{1/2}$, each product is bounded by $H(s)G_t(X,v)^{1/2}G_t(X,w)^{1/2}$ by the same elastic identity. For $|v|\le R$ integrate against the kernel using $G_t(X,w)^{1/2}\le e^{-|w|^2/2}$. For $|v|>R$ simply use $h^\#/G^{1/2}\le C_0e^{-R^2/2}$. Thus from any nonnegative majorant $H$ one obtains the new majorant
$$
 C_0 e^{-R^2/2}+C C_0(1+R)\int_T^t H(s)\,ds .
$$
Iterating from $H=C_0$ at fixed $R$ gives $C_0\exp[-R^2/2+C C_0(1+R)(t-T)]$ in the limit by the exponential series. Sending $R\to\infty$ proves comparison pointwise, also for $b=0$. This avoids differentiating a supremum or assuming the weighted norm is continuous.

Consequently unboundedness forces $A(T)>1/(4K(T))$ at **every** time $T$, which gives the stated lower coefficient. In the bounded case let $B_*=\sup A(t)$. The gain and loss terms on any tail are each majorized after transport by $B_*^2 G B(t,x,v)$. Thus the weighted norm difference between any two times beyond $T$ is at most $2B_*^2K(T)$, proving the rate and uniform convergence by completeness. Only forward evolution was used. For a solution defined on the whole real line the analogous statement towards negative time follows by reversing the integral, using the loss term as the positive term and applying the same product comparison.

[Check](check.py) · [Output](check_output.txt) · [Record](log.md). Quadrature checks the integrated Gaussian frequency and near-extremizing rays. It does not construct a nonlinear solution.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
