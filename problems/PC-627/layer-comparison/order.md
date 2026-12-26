# Layer comparison under an order of graph Laplacians

## Finite theorem

Consider a finite spin set $V$, spins $\pm1$, and two ferromagnetic models $A,B$ on it. Their log weights are
$$
 \sum_{\{x,y\}}K_{xy}\sigma_x\sigma_y+\sum_x h_x\sigma_x ,
 \qquad K_{xy}\ge0 .
$$
Each unordered edge occurs once. Missing edges have coupling zero. The vector $h$ is the same in both models. Let $L_K$ have quadratic form $\sum_{\{x,y\}}K_{xy}(v_x-v_y)^2$. Write $D=L_B-L_A$.

Suppose a common permutation group preserves both weighted graphs. Call its orbits layers, and write $U$ for the space of functions constant on each layer. Assume
$$
 D\succeq0,\qquad D U=0,\qquad h\in U,\quad h\ge0 .
 \tag{1}
$$
For every $x\in V$ and every layer $P$,
$$
 \langle\sigma_x\rangle_B\ge\langle\sigma_x\rangle_A,\qquad
 \sum_{y\in P}\langle\sigma_x\sigma_y\rangle_B
 \ge\sum_{y\in P}\langle\sigma_x\sigma_y\rangle_A .
 \tag{2}
$$
The second comparison is for raw moments. A plus pin of whole layers is allowed by taking fields to infinity. In the transitive case $U$ consists of constants, so $DU=0$ is automatic and (2) compares the zero-field susceptibility and the full uniform-field magnetization curve.

**Proof.** Interpolate the couplings linearly from $A$ to $B$. Add one spin $g$ with bonds of strength $h_x$ to $x$, working at zero field in the enlarged model. The old means are $\langle\sigma_x\sigma_g\rangle$, and all old even moments are unchanged. The common group still acts, fixing $g$. Write $D=\sum_\ell v_\ell v_\ell^\top$ with $v_\ell\perp U$, and set $W_\ell=\sum_x v_{\ell,x}\sigma_x$. For $T=\sigma_g$ or $T=\sum_{y\in P}\sigma_y$ one has $\langle W_\ell T\rangle=0$ by invariance. The derivative of the log weight with respect to interpolation time, up to a constant, is $-\tfrac12\sum_\ell W_\ell^2$.

For any fixed real spin linear combination $W$, [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) bounds every pair covariance in the signed tilt by $\exp(uW)$ by its value at zero. This applies in the enlarged zero-field model. Sum this inequality with the nonnegative coefficients of $T$ and differentiate twice at the maximum $u=0$. Spin flip symmetry gives
$$
 \operatorname{Cov}(\sigma_xT,W^2)
 \le 2\langle \sigma_x W\rangle\langle T W\rangle .
 \tag{3}
$$
It also holds when the pair has a repeated vertex. For each $W_\ell$ the right side vanishes. Thus $d\langle\sigma_x T\rangle/ds\ge0$ throughout the interpolation. This proves both claims. The ghost is essential to this argument with a nonzero field, since the signed-tilt maximum in (3) is taken at zero field.

## Application to direction-dependent nearest-neighbour interactions

Take the two identifications and the thresholds in [the two-cell computation](cell.md). In a common third-coordinate layer the generators acting on the first two coordinates are transitive. The interlayer edges agree exactly, so $D$ kills functions constant on each layer. Multiply all couplings by a common $\beta\ge0$. The comparisons in (2) hold at all finite sizes specified there, with a common field $h_z\ge0$ that can vary between layers. This also works for a finite stack with free ends and identical vertical bonds between corresponding sites. For uniform fields the same comparison holds with any larger third coupling in $B$, by the usual Griffiths inequalities or by using transitivity of the full tori.

For example,
$$
 A=(1,1,1),\qquad B=(9/16,73/16,1)
 \tag{4}
$$
satisfy the alternating-pair test. Here $\varepsilon=1/8$, the two required vertical costs in the paired coordinates are $(5+\sqrt{17})/2$ and $71/16$, and $33^2>64\cdot17$ verifies the first bound. Neither vector dominates the other, even up to permutations.

The infinite-volume conclusions are
$$
 m_B(\beta,h)\ge m_A(\beta,h)\quad(h>0),\quad
 m_B^+(\beta)\ge m_A^+(\beta),\quad \beta_c(B)\le\beta_c(A),
 \tag{5}
$$
and, for $0<\beta<\beta_c(B)$,
$$
 \chi_B(\beta)\ge\chi_A(\beta),\qquad
 S_{B,3}(n)\ge S_{A,3}(n)\quad(n\in\mathbb Z),\qquad
 \xi_{B,3}(\beta)\ge\xi_{A,3}(\beta).
 \tag{6}
$$
Here $S_{J,3}(n)=\sum_{x_3=n}\langle\sigma_0\sigma_x\rangle$ at zero field, and $\xi_{J,3}$ is the length defined from the exponential decay along $e_3$.

**Passage to the limit.** Take all side lengths to infinity. The derivative of the pressure on a transitive torus is the common mean. For positive fields it is increasing and concave by the GHS inequality, so its derivative is at most $1/h$. The pressure per site has the same limit in periodic, free and plus boxes by the boundary energy comparison and tiling. Equicontinuity on compact positive field intervals then gives convergence of the means there to the derivative of this pressure. Indeed any subsequential limit integrates to the same pressure differences. At a differentiability point the plus state mean agrees, by convexity of the finite plus pressures. In fact their field derivatives average the finite plus means. These dominate the infinite plus mean and, at sites at distance at least $r+1$ from the boundary, are at most the center mean in a plus cube of radius $r$. Let the boxes grow and then send $r$ to infinity. The positive-field plus means decrease to the zero-field plus mean as $h\downarrow0$ by monotonicity and the upper bound by each fixed finite plus box. This proves (5).

Below both transitions, sharpness and uniqueness give summable infinite-volume correlations and local convergence. To justify summing periodic correlations, choose a fixed cube of radius $l$ with its free Simon–Lieb exit sum $\Phi_l<1$ by exponential decay. The first-exit inequality [Currents §2](../fixed-ratios/current.md) works on a sufficiently large torus. Summing gives $\chi_T\le\chi_l/(1-\Phi_l)$. The sum over periodic sup distances at least $n>l$ is at most $\Phi_l$ times the corresponding sum for $n-l-1$. Thus the tails vanish uniformly and (2) gives the first two comparisons in (6). Finally $S_{J,3}(n)^{1/n}\to e^{-1/\xi_{J,3}}$ by [Planes §2](../fixed-ratios/planes.md), proving the last. Sharpness and exponential decay are used in the form of [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9).

## What this comparison does at matched levels

For $M>1$ let $b_J(M)$ solve $\chi_J(\beta)=M$. Then $b_B(M)\le b_A(M)$, with strict ordering of the functions in the inverse-temperature variable within each shape. This bounds the **location** of every susceptibility level. Write $d_J(M)=\beta_c(J)-b_J(M)$. The difference
$$
 d_A(M)-d_B(M)=[\beta_c(A)-\beta_c(B)]-[b_A(M)-b_B(M)]
$$
is a difference of nonnegative quantities. The theorem gives no relative error estimate for this subtraction. In particular (6) alone does not compare lengths at the same reduced distance from two different transitions.

There is a useful obstruction even for this explicit construction. If the ratios are retuned and the pair test holds strictly in both horizontal bounds, with the third coupling of $B$ strictly larger as well, a small uniform reduction of $B$ still satisfies the test. Consequently the two vectors cannot both have critical inverse temperature one, by (5) and homogeneity. At equality in some test the obstruction by strict slack no longer applies. Sharpness of the matrix test does not imply coincidence of transition points.
