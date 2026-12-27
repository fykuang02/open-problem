# PC-10887 · A one-sided velocity-shell criterion for hard-sphere energy conservation

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010887/) · [Record](log.md) · [Test](check.py) · [Output](check_output.txt)

**Conditional result.** For the admissible solutions in the question, take $D_0=\{|v|<2\}$ and $D_j=\{2^j\le |v|<2^{j+1}\}$ for $j\ge1$. On each finite time interval define

$$
 h_j(t,x)=2^{3j/2}\int_{D_j} f(t,x,v)\,dv .
$$

If $\sup_{j\ge0} h_j\in L^2_{t,x}$ on each such interval, then $E(t)=E(0)$ at **every** time. A weaker subsequence test and a necessary signature of energy loss appear below. No weighted third moment or pointwise bound in space is needed. I do not prove the hypothesis from admissibility.

The problem is the large-data conservation gap discussed in the [2026 hard-sphere paper, introduction and §5.2](https://arxiv.org/pdf/2610.31570). The argument uses a one-sided test exploiting the given global upper bound on energy. Its sharp pair estimate removes much of the contribution from collisions of very unequal speeds.

## 1. A sharp angular estimate

Let $a\ge b$ be the two incoming squared speeds, $S=a+b>0$, and $\phi_r(y)=\min(y,r)$ for $r>0$. Let $\Delta_r$ be the sum of $\phi_r$ on the outgoing squared speeds minus the incoming sum. Average over impact normals with probability proportional to $|(v-v_*)\cdot\omega|$. Then

$$
 [-\mathbb E_\omega\Delta_r]_+
 \le {\bf1}_{S>r}\frac{\min(b,r)^2}{S}.
 \tag{1}
$$

Here the negative part is taken **after** angular averaging. Zero relative velocity has zero collision weight.

Indeed, writing $g=v-v_*$, the reflected $g'=g-2(g\cdot\omega)\omega$ is uniform on its sphere. With $u=|\hat g\cdot\omega|$, its density under the normalized weight is $2u$ on $[0,1]$, so $1-2u^2$ is uniform on $[-1,1]$ and the azimuth is uniform. The outgoing squared speeds are $S/2\pm(v+v_*)\cdot g'/2$. Each is uniform on a centered subinterval of $[0,S]$, possibly degenerate. For concave $\phi_r$ its mean is smallest on the whole interval, by pairing points symmetric around $S/2$. For $S\le r$ there is no change. Otherwise the outgoing mean sum is at least $2r-r^2/S$.

If $r\le b$, subtracting this from the incoming sum gives $r^2/S$. If $r\ge a$, the difference is $(S-r)^2/S\le b^2/S$. For $b\le r\le a$ it is $b-r(S-r)/S\le b^2/S$ by $r(S-r)\ge ab$. This proves (1). The constant one is attained for perpendicular incoming velocities and $r\le b$, when the outgoing energy interval is the full one.

## 2. De-renormalization for the capped identity

Fix $T$ and assume finite total collision rate on $[0,T]$,

$$
 \mathcal C_T=\int_0^T\int f(t,x,v) f(t,x,v_*)|v-v_*|
 \,dx\,dv\,dv_*\,dt<\infty .
 \tag{2}
$$

The shell hypothesis implies this, since both $\int f\,dv$ and $\int |v|f\,dv$ are bounded pointwise by a constant times $\sup_j h_j$, using convergent geometric sums. Conversely, (2) alone suffices in this section.

The integrals of $Q^\pm$ are both $2\pi\mathcal C_T$ by the collision change of variables and angular normalization. Apply the renormalized equation to $\beta_M(z)=M\log(1+z/M)$ and pass to the limit $M\to\infty$. On compact tests the left converges by $0\le\beta_M\le z$ and the right by $|\beta_M'|\le1$ and (2). Thus the ordinary equation holds in distributions. For smooth compact phase-space tests the scalar identities hold between any two times by weak $L^1$ continuity, including the given trace at zero.

Now test with $\phi_r(|v|^2)$. One may first smooth and truncate in velocity, keeping a uniform bound, and insert a spatial cutoff at radius $L$. The transport boundary term is bounded by $CrL^{-1}\int_0^T\int |v|f$, tending to zero by the given mass and energy bounds. All other limits follow by bounded convergence against $f$ at the endpoints and $Q^\pm$ in spacetime. Symmetrizing in the pair gives for $0\le t\le T$

$$
 \int \phi_r(|v|^2)(f(t)-f(0))\,dx\,dv
 =\pi\int_0^t\int ff_* |g|\,\mathbb E_\omega\Delta_r\,dx\,dv\,dv_*\,ds .
 \tag{3}
$$

A first consequence of (1)–(3) is conservation if, in addition to (2), the integral of $ff_* |g|\,b^2/S$ over the same variables up to $T$ is finite (take zero for $S=0$). The negative part vanishes by dominated convergence and the global energy inequality supplies the other sign. This suppresses collisions with small relative speed as well as those with $b\ll a$.

## 3. A scale-local test

One can avoid integrability of that last majorant. Put

$$
 G_n=\sum_{j\ge0}2^{-3|j-n|/2}h_j .
$$

Under (2) it suffices that $\liminf_{n\to\infty}\|G_n\|_{L^2([0,T]\times\mathbb R^3)}=0$. In fact, for every $0\le t\le T$,

$$
 2(E(0)-E(t))\le C\liminf_{n\to\infty}
 \int_0^t\int G_n^2\,dx\,ds .
 \tag{4}
$$

To see this use $r=2^{2n}$, $n\ge2$, in (3). Sort shells as $j\ge k$. For $S>r$ necessarily $j\ge n-1$. We have $|g|\le\sqrt{2S}$ and $\sqrt S\ge2^j$. By (1), the negative part from this shell pair, after integrating velocities at fixed $(s,x)$, is bounded up to an absolute constant by

$$
 2^{4\min(k,n)-5j/2-3k/2} h_j h_k
 \le 16\cdot2^{-3|j-n|/2-3|k-n|/2} h_j h_k .
$$

For $k\le n$ the exponent on the left equals $-5(j-n)/2-5(n-k)/2$, and for $k\ge n$ it equals $-5(j-n)/2-3(k-n)/2$. These also justify the factor 16 when $j=n-1$. Summing both orders and using monotone convergence of the two endpoint energies proves (4).

Finally $h_j\to0$ a.e. since the local second moment is finite a.e. and $h_j\le2^{-j/2}\int |v|^2 f\,dv$ for $j\ge1$. Hence $G_n\to0$ pointwise by the summable kernel. Dominated convergence under the stated shell supremum condition proves the theorem. Conversely, any energy loss under finite collision rate forces a strictly positive lower bound on these squared shell averages at **all** sufficiently high scales.

## 4. Comparing assumptions

The supremum condition is strictly weaker as a function-space test than $\int (1+|v|^{3/2})f\,dv\in L^2_{t,x}$. It is also implied by integrability of the product of local mass and local moment of order three including mass, by Cauchy–Schwarz.

For separation, choose disjoint spatial sets $A_m$ of volume $2^{-4m}$ in a bounded cube, $m\ge1$. On $A_m$ assign mass $2^{2m}2^{-3j/2}/m$ uniformly in each velocity shell $1\le j\le m$, zero elsewhere, constant on a unit time interval. The squared supremum integrates to $\sum m^{-2}$, whereas the squared local moment of order $3/2$ has a contribution bounded below by a positive constant from each $A_m$. Total mass, second moment and absolute entropy are finite by geometric summation (the log density on occupied shells is $O(m)$ in absolute value). This comparison profile is not asserted to solve the equation. The result does not establish unconditional conservation, local energy balance or propagation of the shell condition from initial data.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
