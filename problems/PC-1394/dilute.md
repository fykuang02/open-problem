# A ballistic window and noncommuting limits

We use the convention of [the width bound](lower.md). Put $n=2p$ for the total probability of the measured doublet, so that $\chi=n/4$. In the supersymmetric $t$–$J$ model the hole probability is $1-n$. For fixed nonzero exchange $g$ set
$$
 S(k,t)=\chi^{-1}\sum_x e^{-ikx} C(x,t),
 \qquad
 K(t)=\chi^{-1}\sum_x\omega(\alpha_t j_x^s\, j_0^s).
$$
In the $t$–$J$ chain the following estimates hold uniformly in $k$, $t\ge1$ and $0<n\le1/2$, with $J_j$ the Bessel function of order $j$.
$$
 \begin{aligned}
 \sum_x(1+x^2/t^2)\big|C(x,t)/\chi-J_x(2gt)^2\big|&\le C_g nt,\\
 |S(k,t)-J_0(4gt\sin(k/2))|
     &\le C_g nt,\\
 |K(t)-2g^2|&\le C_g nt.
 \end{aligned}                                                       \tag{D1}
$$
In particular whenever $t\to\infty$ and $nt\to0$,
$$
     S(u/t,t)\to J_0(2gu),\qquad M_2(t)/t^2\to2g^2.                \tag{D2}
$$
The first limit is the characteristic function of the arcsine law on $[-2|g|,2|g|]$. These are statements about the signed response, with no positivity assumption. For fixed nonzero $n$ the asymptotic limit on that spatial scale is instead concentrated at zero in the Fourier sense, by subballisticity. The limits in $n$ and $t$ do not commute.

## Proof

We first prove the profile estimate, using the conditional difference (K3) from [the collision limit](kinetic.md). Write $f_x=C(x,t)/\chi$. Let $f_{x,L}$ be the same conditional difference with all other electrons initially restricted to $[-L,L]$ and the infinite chain used for the evolution. Set it to zero for $|x|>L/2$ when used as a sequence. For $L\ge A_g t$ with a sufficiently large constant, locality gives
$$
       \sum_x(1+x^2/t^2)|f_{x,L}-f_x|\le C_g e^{-cL},
$$
uniform in $0\le n\le1$ including the conditional definition at zero. Inside the test interval, truncating evolution to distance $L/3$ removes dependence on the outside initial sites. Outside the test interval the conditional difference is exponentially small by truncating to avoid the origin. All polynomial factors can be absorbed by reducing $c$.

The same estimate for the **difference** of successive sizes $L,2L$ holds for its first derivative in $n$ up to polynomial factors, by the polynomial derivative bound in [the uniform density expansion](collision.md). Indeed each fixed site expression is a polynomial of degree at most $4L$. Thus the entire tail after telescoping is Lipschitz in $n$ with constant $C_g e^{-c'L}$ in the weighted norm. This step removes an additive error even for arbitrarily small $n$.

At the first size $L=\lceil A_g t\rceil$ condition on the number $m$ of other electrons. With none present the evolution is single-particle hopping of amplitude $g$ with a scalar shift. With $m\ge1$ the sum over all sites of the absolute conditional difference is at most $m+1$, since in the fixed sector $\sum_x |s_x|=(m+1)/2$. The weight on the test interval is bounded by a constant depending only on $g$. Comparing with no other electrons thus costs at most
$$
   C_g\,\mathbb E[(m+2){\bf1}_{m\ge1}]
        \le 3C_g\,\mathbb E m=O_g(nt).
$$
Together with the derivative bound for the tail this gives the first claim, since the free amplitude has squared modulus $J_x(2gt)^2$ by Fourier transformation. Its characteristic function is
$$
 \int_{-\pi}^\pi
 \exp\{2igt(\cos v-\cos(v+k))\}\,\frac{dv}{2\pi}
       = J_0(4gt\sin(k/2)).
$$
This proves the second claim. The current bound follows from (C4)–(C6) of [the force calculation](collision.md) by the first derivative estimate. For that calculation, the static variance on a ring in the sector of $m$ electrons is $g^2m/2$. In fact the currents on distinct bonds have zero pairing since a nonzero action exchanges two different labels, and a different bond cannot undo the swap. The one-bond square is $g^2(s_x-s_{x+1})^2$. The spins are independent fair signs given the positions. This proves the stated variance directly.

The small-argument sine limit and the free second moment $2g^2t^2$ give (D2). The same profile argument works in the near-polarized EKS limit of (K1), replacing $n$ by the total non-background probability $r$ and bounding the absolute spin sum by half the number of non-background particles. The other single-occupancy color has measured spin zero.

## What the delay measures

For all sufficiently small $n$ the first time the normalized current correlation falls below $g^2$ is bounded below by $c_g/n$. The same holds for the first time $M_2(t)/t^2$ falls below $g^2$. Also at $k=u/t^{2/3}$ with fixed $u\ne0$ the normalized response tends to zero in the joint limit in (D2), by the large-argument decay of $J_0$. Thus no continuous normalized KPZ Fourier profile with a fixed finite nonzero scale can describe that entire window uniformly down to zero density. This leaves open a density-dependent rescaling and the eventual shape at fixed filling.

The preasymptotic motion here occurs already in sectors with one member of the doublet. A hole background permits coherent propagation until other doublet particles become appreciable in the region reached in time $t$. [The threshold theorem](threshold.md) supplies matching upper time bounds. This proves a density-dependent delay close to the empty-electron limit. It does not establish monotonicity at generic densities or that coupling to ballistic normal modes controls the leading correction to KPZ scaling. For the EKS chain a single member of the measured doublet can see a nontrivial, fluctuating two-color background. The reduction to one free hopping band used here does not apply to such a background.
