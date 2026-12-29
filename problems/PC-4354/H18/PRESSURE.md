# A supporting chemical-potential interval for the repulsive Hubbard model

Use the free dispersion, density convention and zero-temperature
$\mu_f=\mu_{\rm free}$ of [DENSITY.md](DENSITY.md). Put $q=7/16$,
$n=2q=7/8$ and $\bar\mu=\mu_f+Uq$. On a square torus of $V$ sites let

$$
 H=H_0+U\sum_i n_{i\uparrow}n_{i\downarrow},\qquad
 H_0=\sum_{k,\sigma}\epsilon(k)c^\dagger_{k\sigma}c_{k\sigma},\qquad
 N=\sum_{i,\sigma}n_{i\sigma}.
$$

Let $p_{U,T}(\mu)$ be the thermodynamic pressure per site, given by the
supremum of $\mu\langle N\rangle-\langle H\rangle+T S$ over density
matrices, divided by $V$, followed by the limit in volume. At $T=0$
the entropy term is absent. For the respective finite-volume pressures
the variational principle bounds the effect of removing a bond by
$2/V$ because the two-spin hopping has norm at most two. Cutting
a large open square into disjoint equal squares of side $L$ therefore
costs at most $4/L$ per site for exact tilings. Decoupled pressures
are additive since the terms are even and the partition functions
factor. Comparing two sizes via a common multiple proves convergence,
and periodic seams cost $O(1/L)$. The pressure is convex in $\mu$.

**Theorem.** For $0\le U\le 0.006$ and $0\le T\le10^{-4}$, the set of
$\mu$ with $n\in\partial p_{U,T}(\mu)$ is nonempty. Every such $\mu$ obeys

$$
 |\mu-\bar\mu|<0.0099,\qquad -0.25<\mu<-0.224 .
 \tag{1}
$$

The statement concerns the original interacting model. It locates one
scalar parameter and does not establish convergence of a vertex expansion
or identify the interacting Fermi surface.

## 1. A finite-volume bound by the canonical anticommutation relations

For any state define $x_{k\sigma}$ to be $\langle c^\dagger_{k\sigma}
c_{k\sigma}\rangle$ when $\epsilon(k)\ge\mu_f$, and
$\langle c_{k\sigma}c^\dagger_{k\sigma}\rangle$ otherwise. Let
$q_V=V^{-1}\#\{k:\epsilon(k)<\mu_f\}$. For one spin $\sigma$ write
$\tau$ for the other and put

$$
 D_i=n_{i\tau}-q,\qquad
 F_k=V^{-1/2}\sum_i e^{-\mathrm i k\cdot i} c_{i\sigma}D_i .
$$

With the same Fourier sign for $c_{k\sigma}$, the $D_i$ commute with
each other and with the entire $\sigma$ algebra. Consequently

$$
 \{F_k,F_k^\dagger\}=V^{-1}\sum_i D_i^2\le (1-q)^2 I,\qquad
 \{F_k,c^\dagger_{k\sigma}\}=V^{-1}\sum_i D_i .
$$

The first inequality bounds both $\|F_k\|$ and $\|F_k^\dagger\|$ by
$1-q$. In the sum of $\langle c^\dagger_{k\sigma} F_k\rangle$ change
the order for the modes below $\mu_f$, retaining their anticommutator.
Parseval and Cauchy-Schwarz give

$$
 \begin{aligned}
 C_V
 &=V^{-1}\sum_i\langle(n_{i\uparrow}-q)(n_{i\downarrow}-q)\rangle\\
 &=V^{-1}\left(\sum_{\epsilon(k)\ge\mu_f}\langle c^\dagger_{k\sigma}F_k\rangle
  -\sum_{\epsilon(k)<\mu_f}\langle F_k c^\dagger_{k\sigma}\rangle\right)
  +(q_V-q)V^{-1}\sum_i\langle D_i\rangle ,\\
 |C_V|&\le\frac{1-q}{2V}\sum_{k,\sigma}\sqrt{x_{k\sigma}}
        +(1-q)|q_V-q| .
 \end{aligned}
 \tag{2}
$$

For the last line average the two bounds obtained with opposite choices
of $\sigma$. No spin symmetry or translation invariance of the state is
used. Since the free level set has zero area, $q_V\to q$.

## 2. Interaction and entropy costs

Let $d(k)=|\epsilon(k)-\mu_f|$. Subtracting $\bar\mu N$ from $H$
centers the interaction at $q$ and adds the constant $-Uq^2V$. The
free grand-energy excess above its minimum is $\sum_{k,\sigma}
d(k)x_{k\sigma}$. The entropy is bounded by
$\sum_{k,\sigma}h(x_{k\sigma})$ with $h(x)=-x\log x-(1-x)\log(1-x)$,
by dephasing in the momentum occupation basis and using classical
subadditivity. Take $\lambda=9/10$, $\alpha=(1-q)U/2$,
$\beta=\alpha^2/(4\lambda)$. For $0\le x\le1$,

$$
 \begin{aligned}
 \alpha\sqrt{x}-\lambda d x&\le\min(\alpha,\beta/d),\\
 Th(x)-(1-\lambda)d x&\le T\log(1+e^{-(1-\lambda)d/T})
 \le T e^{-(1-\lambda)d/T}.
 \end{aligned}
$$

The first inequality follows by maximizing the quadratic in $\sqrt x$.
At $d=0$ use $\alpha$ for the first bound, and at $T=0$ use zero for
the second. Applying (2), taking the volume limit and integrating in
normalized torus measure gives

$$
 0\le p_{U,T}(\bar\mu)-p_{0,0}(\mu_f)-Uq^2
 \le 2\int \left[\min(\alpha,\beta/d(k))+
 T e^{-(1-\lambda)d(k)/T}\right]\frac{d^2k}{(2\pi)^2}.
 \tag{3}
$$

The lower bound uses the free Fermi sea for both spins. Its double
occupancy per site tends to $q^2$.

By [DENSITY.md, §§1–2](DENSITY.md), the one-spin density of states
$\nu$ at $-4<E<0$ satisfies
$$
 |2\pi^2\nu(E)-\log(16/|E|)|\le |E|/8 .
$$
In particular, $\nu(E)<C=0.28$ for $|E-\mu_f|\le R=0.15$ and
$\nu(E)>0.2$ on $[-0.25,-0.224]$. Both integrands in (3) increase
with their respective parameters. Evaluate the upper bound at
$U=0.006$, $T=0.0001$, so $R\alpha/\beta=320$. In the window use
$\nu\le C$ and integrate separately below and above $\beta/\alpha$.
On the complement of the window use unit mass and $d\ge R$. Thus the
right side of (3) is at most
$$
 2\beta\left[R^{-1}+2C(1+\log 320)\right]
 +\frac{4CT^2}{1-\lambda}
 +2T e^{-(1-\lambda)R/T}
 <17\cdot10^{-6}.
 \tag{4}
$$

## 3. Strict pressure comparisons on both sides

Let $e_0(r)$ be the thermodynamic free Fermi-sea energy per site at
density $r$ including both spins. Its derivative is the free chemical
potential, by the integrated density of states and the corresponding
energy integral. On the interval within $0.01$ of $\mu_f$ the free
density derivative is $2\nu>0.4$. Therefore for
$|\Delta|\le0.004$, the free inverse density function exists throughout
$[n-|\Delta|,n+|\Delta|]$ with Lipschitz constant at most $5/2$.
Integrating its difference from $\mu_f$ gives

$$
 e_0(n+\Delta)-e_0(n)-\mu_f\Delta\le(5/4)\Delta^2.
$$

At chemical potential $\bar\mu+\sigma d_0$, with $\sigma=\pm1$ and
$d_0=0.0099$, use a free Fermi sea of density $n+\sigma\Delta$ with
$\Delta=0.004$ as trial state. Its double occupancy tends to
$(q+\sigma\Delta/2)^2$. Consequently
$$
 \begin{aligned}
 p_{U,T}(\bar\mu+\sigma d_0)
  &\ge p_{0,0}(\mu_f)+Uq^2+\sigma n d_0+
    d_0\Delta-(5/4+U/4)\Delta^2,\\
 d_0\Delta-(5/4+U/4)\Delta^2&\ge0.000019576>17\cdot10^{-6}.
 \end{aligned}
$$

By (4), the convex function $p_{U,T}(\mu)-n\mu$ is strictly larger
at both endpoints than at $\bar\mu$. Its minimum exists and every
minimizer lies strictly between the endpoints, proving the first
inequality in (1). The second follows by inserting the bounds from
[DENSITY.md](DENSITY.md).

Run `python -IBSO check_pressure.py` alongside
[check_density.py](check_density.py). The [pressure checker](check_pressure.py)
replays the free-level certificate, bounds logarithms and exponentials
by rational series, and verifies (4), the trial gain and the endpoint
inequalities. The operator and thermodynamic arguments are analytic.
