# Transverse spin at arbitrary magnetic bias

Use the Haldane–Shastry ring and the sign of the Fourier modes
in [the moment proof](moments.md). The product state $\omega_p$
has up probability $p$ and down probability $1-p$. Write
$s=p-1/2$, $a=2s$, and
$$
  S_m^\pm=\sum_{j=1}^N z_j^m S_j^\pm,\qquad
  z_j=\exp(-2\pi\mathrm i j/N),\qquad
  E(q)=Jq(2\pi-q)/4 .
$$
For $0<p<1$ let $U$ have the beta distribution of parameters
$1+a,1-a$, and put $X=2U-1$. Its density on $(-1,1)$ is
$$
     \frac{1}{2\,\mathrm B(1+a,1-a)}
                    \left(\frac{1+x}{1-x}\right)^a .
$$
For any sequence $0\le m<N$ with $2\pi m/N\to q\in[0,2\pi]$ and
any fixed $t$,
$$
 \boxed{\displaystyle
   \lim_{N\to\infty}\frac1N
        \omega_p\big(S_{-m}^-\,\alpha_t(S_m^+)\big)
       =(1-p)\,\mathbb E e^{\mathrm i t E(q)X}.}                  \tag{X1}
$$
The normalized frequency law converges weakly to the law of $E(q)X$.
The reversed choice of signs follows by interchanging $p,1-p$,
so the prefactor becomes $p$ and $X$ is reflected. At $p=1/2$
this reduces to the uniform law. At $p=0$ the raised-spin law
is the single mass at $-E(q)$, while at $p=1$ the raised-spin
correlator vanishes. The bias enters the state only. Time evolution
in (X1) has no Zeeman term.

## 1. The degree bounds

For $0\le p<1$ and $1\le m<N$ replace the trace moments (M1) by
$$
 M_{n,p}^+(N,m)=
    \frac{1}{N(1-p)}
      \omega_p\big(S_{-m}^-\,(-\operatorname{ad}_G)^n S_m^+\big).
$$
Here $H_N=-J(\pi/N)^2G$. Positivity and unit mass of the normalized
spectral measure follow since the state commutes with $H_N$ and
$\omega_p(S_j^-S_j^+)=1-p$. Equations (M2) through (M7) apply with
this product state and normalization. Indeed the probe $S_j^-$
has zero one-site expectation, the product density commutes with
the swap and with the collision conjugation, and all spin rotations
used in (M2) are operator identities. No rotation of the state is
required. The joint degree proof (H2) through (H6) also applies,
so $M_{n,p}^+$ has degree at most $n$ in $N$ and total degree at
most $2n$ in $N,m$. Reflection remains valid at each $p$.
Odd moments need not vanish in this pairing.

## 2. What survives on a tree

As in [the longitudinal argument](filling.md), the coefficient
of $N^n$ uses only the constant term on $n+1$ distinct labels,
prior to any identifications, divided by $(n+1)!(1-p)$. Expand
$(-2\mathcal D)^n S_m^+$ in the original derivation. At every
step a new vertex must be introduced by one edge. The resulting
tree starts at the site $i$ of $S_i^+$, and the final probe is at
some vertex $j$. Fix any strict ordering of the radii of the
variables. Every factor is expanded in the ratio of the smaller
to the larger radius.

There are two independent constraints on a nonzero constant term.

* The exponents on the edges are uniquely determined by the
  external powers $z_i^m z_j^{-m}$. They are zero off the
  unique simple path $i\to j$, and on that path they require
  the ratio $(z_{\rm next}/z_{\rm previous})^m$ at each step.
  Thus the radii strictly decrease along the path. Every exchange
  edge lies on the path, since its factor $g$, even after Euler
  differentiation, has zero constant term.
* Local spin charge also has to balance. Expand each exchange
  into its diagonal and two transfer terms. Each transfer contributes
  a unit of charge at one endpoint and its negative at the other,
  while the derivative edges carry no spin charge. A trace in the
  diagonal product state vanishes unless all site charges balance.
  Thus every edge of the path must be a transfer, by cutting the
  tree at that edge and summing the charges on one component.
  When $i=j$ the path is empty and there are no exchanges.

It follows that the exchanges are exactly the path, taken in order
as new vertices are added. In the commutator at an active vertex
$v$, for a new site $w$ the spin factor is
$$
 -[\mathbf S_v\cdot\mathbf S_w,S_v^+]
                =S_v^3S_w^+-S_v^+S_w^3 .
$$
Only the first term transfers the charge. It leaves a single
$S_v^3$ whose one-site expectation is $s$. The terminal probe
contributes $1-p$, canceled by the normalization. The edge series
$g=4\sum_{l\ge1}l(z_w/z_v)^l$ gives $4m$ on the specified power.
Thus a transfer has weight $4ms$.

The derivative edges need a product-rule check. Fix the final
edge powers just described, and use the convergent series in the
given ordering of radii **before** applying the Euler derivatives.
Differentiation preserves each edge power. At any intermediate
stage the selected monomial of the factors already present,
including the initial $z_i^m$ and excluding the final probe, is
$z_v^m$ times a constant, where $v$ is the current endpoint of
the exchange path. The earlier transfer powers telescope, and
every off-path edge has power zero. Thus the sum of all Leibniz
terms of the next $-2\partial$ can only attach a new leaf at
$v$. Its coefficient for a new label $w$ is $-m$ times the
constant term of $W_{vw}$. This is $-m$ if the radius of $v$
is larger, and $+m$ otherwise. This calculation includes all
ways to differentiate earlier exchange factors. It also rules
out further branches from the derivative leaves.

## 3. Averaging the orders of the radii

Specify $k$ transfers and nonnegative numbers $d_0,\ldots,d_k$
of derivative steps at the successive path sites, with
$\sum d_b=n-k$. This determines the temporal sequence of operations.
Each assignment of the $n+1$ distinct labels to the initial vertex
and successive new vertices is counted once. The factor
$1/(n+1)!$ therefore amounts to averaging a uniformly random
order of their radii. Generate the order by independent uniform
variables on $(0,1)$ attached to the vertices. Write
$u_0,\ldots,u_k$ for the path variables. They must occur in
decreasing order, and each derivative leaf at $u_b$ contributes
the conditional mean $m(1-2u_b)$. We obtain
$$
 \begin{aligned}
 [N^n]M_{n,p}^+(N,m)&=m^n c_n,\\
 c_n&=\sum_{k=0}^n(4s)^k
    \int_{1>u_0>\cdots>u_k>0}
       \sum_{d_0+\cdots+d_k=n-k}
              \prod_{b=0}^k(1-2u_b)^{d_b}\,d\mathbf u .
 \end{aligned}                                                    \tag{X2}
$$
The sum over the $d_b$ is symmetric in the path variables, so
one can integrate over the whole cube and divide by $(k+1)!$.
In particular $c_0=1$ and $c_1=2s$.

In the generating series for the $c_n$ each path vertex now
contributes $\int_0^1 [1-z(1-2u)]^{-1}\,du=\operatorname{arctanh}(z)/z$.
Therefore
$$
 \begin{aligned}
   \sum_{n\ge0}c_n z^n
     &=\sum_{k\ge0}\frac{(4sz)^k}{(k+1)!}
              \left(\frac{\operatorname{arctanh}z}{z}\right)^{k+1}\\
     &=\frac{[(1+z)/(1-z)]^a-1}{2az} .                           \tag{X3}
 \end{aligned}
$$
At $a=0$ take the continuous limit. For $|a|<1$ this is
$\mathbb E(1-zX)^{-1}$. Indeed put $r=2z/(1+z)$ and use
$\mathbb E U^b=(1+a)_b/(2)_b$ with rising factorials from the
beta integral. The required series is
$$
     \frac1{1+z}\sum_{b\ge0}\frac{(1+a)_b}{(2)_b} r^b
       =\frac{(1-r)^{-a}-1}{a r(1+z)}
$$
by the binomial series. At $a=-1$ the result is $1/(1+z)$,
giving the single mass at $-1$ in normalized units.

Finally the two degree bounds and reflection imply that the
homogeneous degree-$2n$ part is $c_n[m(N-m)]^n$ exactly as in
(H7). This includes odd $n$. Multiplication by $(J\pi^2/N^2)^n$
and passage to the limit therefore give all the moments
$E(q)^n c_n$. Compact support of the identified law and the
higher even moment bounds justify weak convergence. At $m=0$
the total spin commutes with $G$. This completes (X1).
