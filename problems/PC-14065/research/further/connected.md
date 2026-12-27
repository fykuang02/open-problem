# A long-time connected bound for spatially averaged transfers

[Unsmoothed target and prior fourth moment](../push/area.md) · [Time cancellation for the original charge](bound.md) · [Packet recursion](cut.md)

Let $s\ge r\ge1$ be dyadic. Use the spin and current conventions from the linked notes. Let
$$
 Y_i=[B(s)]^r_i,\qquad P_i=(U_sY_i)\times Y_i .
$$
For the component $P_i^z$, define $\kappa_r(x,s)$ by expanding $\omega(P_0^z P_x^z)$ in ordered traces and subtracting all products of two-point traces within each ordered term. Means vanish by rotations. The following estimate holds for **all** $s\ge r$ on these grids. Assume the putative slow upper envelope $W(s)\le Cs^\nu$ with $1/2<\nu<2/3$ as in [the width argument](bound.md). For every $\epsilon>0$,
$$
 \sum_{x\in\mathbb Z}|\kappa_r(x,s)|
 \le C_\epsilon\min\left\{
 s^{1+2\nu}\log^2(2s),\ s^{3+2\nu+\epsilon}r^{2\nu-4}
 \right\}.                                                        \tag{1}
$$
The constants may depend on the hypothesized envelope. The same bound holds for the entire covariance. The second term improves the propagation-cone estimate once $r$ is larger than $s^{1/(2-\nu)}$ by a fixed power. In particular it is below $s^2$ by a power for
$$
 r\ge s^{(1+2\nu)/(4-2\nu)+\eta},\qquad \eta>0.
$$
At $\nu=2/3$ the threshold tends to $7/8$. This includes ratios $s/r$ diverging as powers. It still leaves a gap at $r\asymp s^\nu$ and at the unsmoothed bond $r=1$. Equal-width box averaging is part of the definition of $P_i$, not a cutoff imposed after computing its covariance.

## Proof

For all sufficiently large fixed even $p$ the packet recursion [equation (4)](cut.md) gives
$$
 \|[B^a(r)]^r_i\|_p\le C_p r^{\nu-1/2}.
$$
Indeed at a time equal to the box length, the variance estimate on a length-$b$ subbox equals $Cb^{\nu-1/2}$ at the level of the second norm. The induction coefficient for the top moment is $C_p n^{1/p-(\nu-1/2)}$, made small by fixing $1/p<\nu-1/2$ and then taking a sufficiently large fixed dyadic $n$. Subdividing time from $r$ to $s$ yields
$$
 \|Y_i^a\|_p\le C_p s r^{\nu-3/2},\qquad
 \|Y_i^a\|_2\le C s^\nu/\sqrt r .
$$
Interpolation at order four, with weight $p/(2p-4)$ on the first bound, gives
$$
 \|Y_i^a\|_4^2\le C_p s^{1+\nu} r^{\nu-2}
       (s/r)^{2(1-\nu)/(p-2)} .
$$
The last exponent can be made less than $\epsilon/2$. Alternatively the [single-cut moment estimate](../push/area.md) and the triangle inequality give $Cs^\nu\log(2s)$ for the squared fourth norm.

By Hölder, every ordered four-factor expectation and every disconnected product is bounded by a constant times the fourth power of the component fourth norm. This sums at most $C s$ terms up to distance $C_*s$. Beyond that distance, localize each packet to its original support enlarged by $|x|/4$ at both ends. Since $r\le s$, the supports of the two groups are disjoint for sufficiently large $C_*$. The localized connected part vanishes by product trace, and the whole localized covariance vanishes by rotational centering. The errors are at most $C(1+s)^4 e^{2v s-c|x|/4}$ from finite-range localization and integration. Their total is exponentially small. This proves (1).

The same proof applies to the convolution of two length-$r$ boxes by convexity and the enlarged support. In [the time cancellation](bound.md), the residual $E$ includes cross products with just one smoothed leg. The estimate for two smoothed legs cannot be applied to those terms before spatial averaging. This is why the main theorem uses the exact reindexing and the clipped probe.
